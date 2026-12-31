# ode_batch.jl — Selective epithelial ODE activation and multithreaded `Rodas5P` batch integration.

"""
    maybe_wake_epithelial_csr!(agent, fields, fp_idx, lo, hi, ...)

Activate ODE integration (`solve_ode = true`) for a quiescent viable epithelial cell when
any footprint-averaged field (`V`, `TNF`, `IFN_I`, `IFN_III`, `IFN_II`, `DAMP`) crosses its
wakeup threshold.
"""
@inline function maybe_wake_epithelial_csr!(
    agent::TissueAgent, fields, fp_idx::Vector{Int32}, lo::Integer, hi::Integer,
    theta_V::Float64 = 1.0e-4,
    theta_TNF::Float64 = 1.0e-4,
    theta_IFN_I::Float64 = 2.0 * tonic_ifn1_nM(),
    theta_IFN_III::Float64 = 2.0 * tonic_ifn3_nM(),
    theta_IFN_II::Float64 = 1.0e-4,
    theta_DAMP::Float64 = 1.0e-2,
)
    (agent.life != Alive || agent.solve_ode) && return nothing
    if footprint_mean_csr(fields.V, fp_idx, lo, hi) >= theta_V ||
       footprint_mean_csr(fields.TNF, fp_idx, lo, hi) >= theta_TNF ||
       footprint_mean_csr(fields.IFN_I, fp_idx, lo, hi) >= theta_IFN_I ||
       footprint_mean_csr(fields.IFN_III, fp_idx, lo, hi) >= theta_IFN_III ||
       footprint_mean_csr(fields.IFN_II, fp_idx, lo, hi) >= theta_IFN_II ||
       footprint_mean_csr(fields.DAMP, fp_idx, lo, hi) >= theta_DAMP
        agent.solve_ode = true
    end
    return nothing
end

# --- Per-worker reusable `Rodas5P` integrator pool ---
const _INTEGRATOR_POOLS = Dict{Tuple{Int, Int, DataType}, Any}()
const _INTEGRATOR_LOCK  = ReentrantLock()

function _get_integrator_pool(u_proto::AbstractVector{Float64},
                              tspan::Tuple{Float64, Float64},
                              proto_p, nworkers::Int)
    key = (nworkers, length(u_proto), typeof(proto_p))
    lock(_INTEGRATOR_LOCK) do
        pool = get(_INTEGRATOR_POOLS, key, nothing)
        if pool === nothing
            first_integ = make_cell_integrator(u_proto, tspan, proto_p)
            vec = Vector{typeof(first_integ)}(undef, nworkers)
            vec[1] = first_integ
            for w in 2:nworkers
                vec[w] = make_cell_integrator(u_proto, tspan, proto_p)
            end
            _INTEGRATOR_POOLS[key] = vec
            return vec
        end
        return pool
    end
end

function _run_active_ode_workers!(pool::Vector{I}, model::TissueModel, ode_params,
                                  epi::Vector{TissueAgent},
                                  failed_of::BitVector, export_rate_of::Vector{Float64},
                                  tspan::Tuple{Float64, Float64}, dt_sub::Float64,
                                  P_idx, k_vir_exp::Float64, f_vir_inf::Float64,
                                  theta_v::Float64, theta_tnf::Float64,
                                  theta_ifn1::Float64, theta_ifn3::Float64,
                                  theta_ifn2::Float64, theta_damp::Float64,
                                  ::Type{PType}) where {I, PType}
    n_epi = length(epi)
    nworkers = min(length(pool), max(1, cld(n_epi, 16)))
    cursor = Threads.Atomic{Int}(1)
    fields = model.pde_fields
    fp_idx = model.epi_fp_idx
    fp_ptr = model.epi_fp_ptr

    @sync for w in 1:nworkers
        Threads.@spawn begin
            integ = pool[w]
            while true
                lo = Threads.atomic_add!(cursor, 16)
                lo > n_epi && break
                hi = min(lo + 15, n_epi)
                @inbounds for i in lo:hi
                    agent = epi[i]
                    slot = Int(agent.ode_slot)
                    fp_lo = fp_ptr[slot]
                    fp_hi = fp_ptr[slot + 1] - Int32(1)
                    maybe_wake_epithelial_csr!(agent, fields, fp_idx, fp_lo, fp_hi,
                                               theta_v, theta_tnf, theta_ifn1, theta_ifn3,
                                               theta_ifn2, theta_damp)
                    agent.solve_ode || continue

                    damp_ext = footprint_mean_csr(fields.DAMP, fp_idx, fp_lo, fp_hi)
                    u_slice = @view model.ode_matrix[:, slot]
                    ace2_scale = agent.ace2_positive ? 1.0 : 0.0
                    local_p = with_inputs(
                        with_traces(
                            with_receptor(ode_params, ace2_scale, Float64(agent.momp_scale)),
                            cell_traces(model, slot, dt_sub));
                        cGAMP = 0.0,
                        DAMP  = damp_ext,
                    )

                    P_before = P_idx === nothing ? 0.0 : u_slice[P_idx]
                    retcode = if local_p isa PType
                        advance_cell_cached!(integ, u_slice, tspan, local_p)
                    else
                        advance_cell!(u_slice, tspan, local_p)
                    end
                    ok = SciMLBase.successful_retcode(retcode)
                    ok || (failed_of[i] = true)

                    if ok && P_idx !== nothing && k_vir_exp > 0.0
                        export_rate_of[i] = 0.5 * k_vir_exp * f_vir_inf * (P_before + u_slice[P_idx])
                    end
                end
            end
        end
    end
    return nothing
end

"""
    step_active_odes!(model, ode_params; P_idx = nothing) -> (n_failed, secreted)

Integrate active epithelial ODEs over `dt_abm` in parallel across CPU threads driven by
substepped `ReceptorTrace` checkpoints and local `DAMP`, and queue non-lytic virion export.
"""
function step_active_odes!(model::TissueModel, ode_params; P_idx = nothing)
    t_start = model.time
    t_end   = t_start + model.dt_abm
    dt      = model.dt_abm

    mass_rescale = Float32(model.subvoxels_per_cell)
    dt_sub = Float64(model.dt_abm) / max(1, size(model.exch_traj, 4) - 1)
    k_vir_exp = Float64(ode_params.rates.virus.k_vir_exp)
    f_vir_inf = Float64(ode_params.rates.virus.f_vir_inf)
    cell_vol_um3 = Float32(Float64(model.voxel_volume) * model.subvoxels_per_cell)
    fno_V = findfirst(==(:V), keys(model.pde_fields))
    secreted_total = 0.0

    epi = model.epi_agents
    n_epi = length(epi)
    n_epi == 0 && return (n_failed = 0, secreted = 0.0)
    proto_slot = 0
    @inbounds for i in 1:n_epi
        if epi[i].life == Alive
            proto_slot = Int(epi[i].ode_slot)
            break
        end
    end
    proto_slot == 0 && (proto_slot = Int(epi[1].ode_slot))

    failed_of = falses(n_epi)
    export_rate_of = zeros(Float64, n_epi)

    proto_p = with_inputs(
        with_traces(
            with_receptor(ode_params, 1.0),
            cell_traces(model, proto_slot, dt_sub));
        cGAMP = 0.0,
        DAMP  = 0.0,
    )
    tspan = (t_start, t_end)
    nworkers = max(1, Threads.nthreads())
    pool = _get_integrator_pool(view(model.ode_matrix, :, proto_slot), tspan, proto_p, nworkers)
    num = ode_params.rates.numerical
    m_tonic = Float64(num.m_ifn_wake_tonic)
    theta_ifn1 = m_tonic * tonic_ifn1_nM(ode_params.rates)
    theta_ifn3 = m_tonic * tonic_ifn3_nM(ode_params.rates)
    _run_active_ode_workers!(pool, model, ode_params, epi, failed_of, export_rate_of,
                             tspan, dt_sub, P_idx, k_vir_exp, f_vir_inf,
                             Float64(num.theta_v_wake), Float64(num.theta_tnf_wake),
                             theta_ifn1, theta_ifn3,
                             Float64(num.theta_ifn_ii_wake), Float64(num.theta_damp_wake),
                             typeof(proto_p))

    fp_idx = model.epi_fp_idx
    fp_ptr = model.epi_fp_ptr
    @inbounds for i in 1:n_epi
        export_rate = export_rate_of[i]
        export_rate > 0.0 || continue
        slot = Int(epi[i].ode_slot)
        deposit_rate_csr!(model, fno_V, fp_idx, fp_ptr[slot], fp_ptr[slot + 1] - Int32(1),
                          Float32(export_rate / cell_vol_um3) * mass_rescale)
        secreted_total += export_rate * dt
    end
    n_failed = count(failed_of)

    return (n_failed = n_failed, secreted = secreted_total)
end
