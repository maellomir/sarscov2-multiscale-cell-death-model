# pde_solver.jl — 3D backward-Euler locally one-dimensional (LOD) reaction-diffusion solver.

"""
    thomas_factors(n, β, lo_leak, hi_leak) -> (cp, inv_m)

Precompute Thomas tridiagonal factors `(cp, inv_m)` for 1D implicit backward-Euler diffusion
along a line of length `n` with dimensionless Robin boundary permeabilities `lo_leak`, `hi_leak`.
"""
function thomas_factors(n::Int, β::Float32, lo_leak::Float32, hi_leak::Float32)
    cp = Vector{Float32}(undef, n)
    inv_m = Vector{Float32}(undef, n)

    @inbounds begin
        diag(i) = 1.0f0 + 2.0f0 * β +
                  (i == 1 ? lo_leak - β : 0.0f0) +
                  (i == n ? hi_leak - β : 0.0f0)

        m = diag(1)
        inv_m[1] = 1.0f0 / m
        cp[1] = -β * inv_m[1]
        for i in 2:n
            m = diag(i) + β * cp[i - 1]
            inv_m[i] = 1.0f0 / m
            cp[i] = -β * inv_m[i]
        end
    end
    return cp, inv_m
end

"""
    sweep_x!(f, cpx, imx, β, nx, ny, nz, use_threads)
    sweep_y!(f, cpy, imy, β, nx, ny, nz, use_threads)
    sweep_z!(f, cpz, imz, β, nx, ny, nz, use_threads)

In-place 3D implicit Thomas sweeps along `x`, `y`, and `z`, clamping concentrations to `max(0, ·)`
after the `z` back-substitution.
"""
@inline function _sweep_x_slab!(f::Array{Float32, 3}, z::Int,
                                cpx::Vector{Float32}, imx::Vector{Float32},
                                β::Float32, nx::Int, ny::Int)
    @inbounds for y in 1:ny
        d = f[1, y, z] * imx[1]
        f[1, y, z] = d
        for x in 2:nx
            d = (f[x, y, z] + β * d) * imx[x]
            f[x, y, z] = d
        end
        for x in (nx - 1):-1:1
            f[x, y, z] -= cpx[x] * f[x + 1, y, z]
        end
    end
    return nothing
end

function sweep_x!(f::Array{Float32, 3}, cpx::Vector{Float32}, imx::Vector{Float32},
                  β::Float32, nx::Int, ny::Int, nz::Int, use_threads::Bool)
    if use_threads
        Threads.@threads :static for z in 1:nz
            _sweep_x_slab!(f, z, cpx, imx, β, nx, ny)
        end
    else
        for z in 1:nz
            _sweep_x_slab!(f, z, cpx, imx, β, nx, ny)
        end
    end
    return nothing
end

@inline function _sweep_y_slab!(f::Array{Float32, 3}, z::Int,
                                cpy::Vector{Float32}, imy::Vector{Float32},
                                β::Float32, nx::Int, ny::Int)
    @inbounds begin
        im1 = imy[1]
        for x in 1:nx
            f[x, 1, z] *= im1
        end
        for y in 2:ny
            imy_y = imy[y]
            for x in 1:nx
                f[x, y, z] = (f[x, y, z] + β * f[x, y - 1, z]) * imy_y
            end
        end
        for y in (ny - 1):-1:1
            cpy_y = cpy[y]
            for x in 1:nx
                f[x, y, z] -= cpy_y * f[x, y + 1, z]
            end
        end
    end
    return nothing
end

function sweep_y!(f::Array{Float32, 3}, cpy::Vector{Float32}, imy::Vector{Float32},
                  β::Float32, nx::Int, ny::Int, nz::Int, use_threads::Bool)
    if use_threads
        Threads.@threads :static for z in 1:nz
            _sweep_y_slab!(f, z, cpy, imy, β, nx, ny)
        end
    else
        for z in 1:nz
            _sweep_y_slab!(f, z, cpy, imy, β, nx, ny)
        end
    end
    return nothing
end

@inline function _sweep_z_slice!(f::Array{Float32, 3}, y::Int,
                                 cpz::Vector{Float32}, imz::Vector{Float32},
                                 β::Float32, nx::Int, nz::Int)
    @inbounds begin
        im1 = imz[1]
        for x in 1:nx
            f[x, y, 1] *= im1
        end
        for z in 2:nz
            imz_z = imz[z]
            for x in 1:nx
                f[x, y, z] = (f[x, y, z] + β * f[x, y, z - 1]) * imz_z
            end
        end
        for z in (nz - 1):-1:1
            cpz_z = cpz[z]
            for x in 1:nx
                v_next = f[x, y, z + 1]
                f[x, y, z] -= cpz_z * v_next
                f[x, y, z + 1] = max(0.0f0, v_next)
            end
        end
        for x in 1:nx
            f[x, y, 1] = max(0.0f0, f[x, y, 1])
        end
    end
    return nothing
end

function sweep_z!(f::Array{Float32, 3}, cpz::Vector{Float32}, imz::Vector{Float32},
                  β::Float32, nx::Int, ny::Int, nz::Int, use_threads::Bool)
    if use_threads
        Threads.@threads :static for y in 1:ny
            _sweep_z_slice!(f, y, cpz, imz, β, nx, nz)
        end
    else
        for y in 1:ny
            _sweep_z_slice!(f, y, cpz, imz, β, nx, nz)
        end
    end
    return nothing
end

"""
    step_pde_diffusion!(model, k_apical_clear, n_substeps = 1, k_basal_clear = 0.0;
                        exch_plan = nothing, extracellular = nothing) -> NamedTuple

Advance all 11 extracellular PDE fields across `dt_abm` over `n_substeps` uniform substeps,
combining exact biochemical and stromal vascular decay, coupled Picard cell-field exchange,
and 3D LOD diffusion with apical salivary washout and lateral/basal Robin radiation boundaries.
"""
function step_pde_diffusion!(model::TissueModel, k_apical_clear::Real,
                              n_substeps::Integer = 1, k_basal_clear::Real = 0.0;
                              exch_plan = nothing, extracellular = nothing)
    n_sub = max(1, Int(n_substeps))
    dt_full = Float32(model.dt_abm)
    dt = dt_full / Float32(n_sub)
    dx = model.pde_dx
    dx2 = dx * dx

    fields = model.pde_fields
    props = extracellular === nothing ? pde_field_properties() : pde_field_properties(extracellular)
    nx, ny, nz = size(fields.V)

    compact_uptake!(model)
    have_uptake = !isempty(model.uptake_span)
    uptake_requested = 0.0
    uptake_taken = 0.0
    uptake_returned = 0.0

    npair = exch_plan === nothing ? 0 : length(exch_plan)
    exch_bound = zeros(Float64, npair)
    exch_released = zeros(Float64, npair)

    req_field = zeros(Float64, length(fields))
    taken_field = zeros(Float64, length(fields))
    ret_field = zeros(Float64, length(fields))
    if have_uptake
        @inbounds for k in 1:length(fields)
            lo = Int(model.uptake_span[k])
            hi = Int(model.uptake_span[k + 1]) - 1
            hi >= lo || continue
            fk = fields[k]
            for p in lo:hi
                c = Float64(fk[model.uptake_idx[p]])
                kh = Float64(model.uptake_khalf[p])
                lam_p = kh < 0.0 ? Float64(model.uptake_cap[p]) :
                                   Float64(model.uptake_cap[p]) / (kh + c)
                req_field[k] += lam_p * c * Float64(dt_full)
            end
        end
    end

    exch_n = 0
    exch_scale = exch_fieldno = nothing
    exch_iters = 0
    if exch_plan !== nothing
        phi64 = Float64(model.phi_porosity)
        cb64 = (1.0 - phi64) / phi64
        cell_vol = Float64(model.voxel_volume) * model.subvoxels_per_cell
        exch_scale = Tuple(exchange_scales(pl.conv, phi64, cb64, cell_vol, model.subvoxels_per_cell)
                           for pl in exch_plan)
        fnames_all = keys(fields)
        exch_fieldno = Tuple(Int(findfirst(==(pl.field), fnames_all)) for pl in exch_plan)
        size(model.exch_traj, 4) == n_sub + 1 || (model.exch_traj =
            zeros(Float32, 6, length(exch_plan), size(model.exch_traj, 3), n_sub + 1))
        exch_n = collect_exchange_cells!(model, exch_plan, Float64(model.cell_radius))
    end

    field_no = 0
    leak_apical = Float32(k_apical_clear) * dt / dx

    iz_stroma = 0
    @inbounds while (iz_stroma + 0.5f0) * dx < Float32(model.stroma_height) && iz_stroma < nz
        iz_stroma += 1
    end
    k_str = Float32(k_basal_clear)

    use_threads = Threads.nthreads() > 1 && (nx * ny * nz >= 32_768)
    lam = model.sink_demand
    qsrc = model.sink_source

    for (field_name, f) in pairs(fields)
        pr = getfield(props, field_name)
        β = Float32(pr.D) * dt / dx2

        field_no += 1
        u_lo, u_hi = have_uptake ? (Int(model.uptake_span[field_no]),
                                    Int(model.uptake_span[field_no + 1]) - 1) : (1, 0)
        u_lin_hi = (have_uptake && field_no <= length(model.uptake_lin_end)) ?
                   Int(model.uptake_lin_end[field_no]) : (u_lo - 1)

        if !(β > 0.0f0)
            decay_full     = exp(-Float32(pr.k_deg) * dt_full)
            decay_str_full = exp(-(Float32(pr.k_deg) + k_str) * dt_full)
            if decay_full != 1.0f0 || decay_str_full != 1.0f0
                @inbounds for z in 1:nz
                    d = z <= iz_stroma ? decay_str_full : decay_full
                    d == 1.0f0 && continue
                    base = (z - 1) * nx * ny
                    @simd for i in 1:(nx * ny)
                        f[base + i] *= d
                    end
                end
            end
            continue
        end

        decay_sub     = exp(-Float32(pr.k_deg) * dt)
        decay_str_sub = exp(-(Float32(pr.k_deg) + k_str) * dt)
        has_decay_sub = (decay_sub != 1.0f0 || decay_str_sub != 1.0f0)

        leak_lateral = Float32(sqrt(Float64(pr.D) * Float64(pr.k_deg))) * dt / dx
        cpx, imx = thomas_factors(nx, β, leak_lateral, leak_lateral)
        cpy, imy = thomas_factors(ny, β, leak_lateral, leak_lateral)
        leak_basal = Float32(sqrt(Float64(pr.D) *
                                  (Float64(pr.k_deg) + Float64(k_str)))) * dt / dx
        cpz, imz = thomas_factors(nz, β, leak_basal, leak_apical)

        k_exch = exch_n > 0 ? findfirst(==(field_no), exch_fieldno) : nothing
        has_exch = k_exch !== nothing
        sinky = u_hi >= u_lo
        anysink = sinky || has_exch
        vox = anysink ? build_exchange_voxels!(model, u_lo, u_hi, has_exch; u_lin_hi = u_lin_hi) :
                        model.exch_vox

        for sub in 1:n_sub
            # --- 1. Analytical biochemical and stromal microvascular/lymphatic decay ---
            if has_decay_sub
                if use_threads
                    Threads.@threads :static for z in 1:nz
                        @inbounds begin
                            d = z <= iz_stroma ? decay_str_sub : decay_sub
                            if d != 1.0f0
                                base = (z - 1) * nx * ny
                                @simd for i in 1:(nx * ny)
                                    f[base + i] *= d
                                end
                            end
                        end
                    end
                else
                    @inbounds for z in 1:nz
                        d = z <= iz_stroma ? decay_str_sub : decay_sub
                        d == 1.0f0 && continue
                        base = (z - 1) * nx * ny
                        @simd for i in 1:(nx * ny)
                            f[base + i] *= d
                        end
                    end
                end
            end

            # --- 2. Coupled implicit receptor-field Picard exchange and leukocyte uptake ---
            if anysink
                t, ret, nit, b, ub = exchange_operator!(f, lam, qsrc, model,
                    has_exch ? exch_plan[k_exch] : nothing,
                    has_exch ? k_exch : nothing,
                    has_exch ? exch_scale[k_exch][1] : 1.0,
                    has_exch ? exch_scale[k_exch][2] : 1.0,
                    exch_n, u_lo, u_hi, Float64(dt), sub, vox;
                    u_lin_hi = u_lin_hi)
                taken_field[field_no] += t
                ret_field[field_no] += ret
                uptake_returned += ret
                exch_iters < nit && (exch_iters = nit)
                if has_exch
                    exch_bound[k_exch] += b
                    exch_released[k_exch] += ub
                end
            end

            # --- 3. 3D locally one-dimensional (LOD) implicit diffusion sweeps ---
            sweep_x!(f, cpx, imx, β, nx, ny, nz, use_threads)
            sweep_y!(f, cpy, imy, β, nx, ny, nz, use_threads)
            sweep_z!(f, cpz, imz, β, nx, ny, nz, use_threads)
        end
    end

    clear_uptake!(model)
    vox_vol = Float64(dx)^3

    @inbounds for k in eachindex(req_field)
        uptake_requested += req_field[k]
        uptake_taken += taken_field[k]
    end
    @inbounds for k in eachindex(taken_field)
        taken_field[k] *= vox_vol
        ret_field[k] *= vox_vol
    end
    return (requested = uptake_requested * vox_vol, taken = uptake_taken * vox_vol,
            returned = uptake_returned * vox_vol,
            taken_by_field = taken_field, returned_by_field = ret_field,
            exch_bound = exch_bound, exch_released = exch_released,
            exch_iters = exch_iters, exch_cells = exch_n)
end
