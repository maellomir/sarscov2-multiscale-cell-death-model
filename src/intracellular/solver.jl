# solver.jl — Parameter assembly (`make_params`), substep receptor interpolation
# (`ReceptorTrace`), intracellular ODE right-hand side (`cell_death_model!`),
# stiff `Rodas5P` integrators, and homeostatic steady state (`resting_state`).

# --- Substep receptor trajectories for spatially coupled 3D tissue runs -------

const TRAJ_BOUND   = 1
const TRAJ_INT     = 2
const TRAJ_UPTAKE  = 3
const TRAJ_RECRUIT = 4
const TRAJ_C1      = 5
const TRAJ_C1UB    = 6
const N_TRAJ       = 6

const PAIR_TNF  = 1
const PAIR_IFNG = 2
const PAIR_IFNI = 3
const PAIR_IFNL = 4
const PAIR_V    = 5
const N_PAIRS   = 5

"""Qualified state names `(free, bound, internal)` for the five surface receptor pairs."""
const PAIR_STATES = (
    (free = "tnf_nfkb.TNFR1_free",   bound = "tnf_nfkb.aTNFR1",    internal = "tnf_nfkb.TNFR1_int"),
    (free = "signaling.IFNGR_free",  bound = "signaling.aIFNGR",   internal = "signaling.IFNGR_int"),
    (free = "signaling.IFNAR_free",  bound = "signaling.aIFNAR",   internal = "signaling.aIFNAR_int"),
    (free = "signaling.IFNLR_free",  bound = "signaling.aIFNLR",   internal = "signaling.IFNLR_int"),
    (free = "virus.ACE2_free",       bound = "virus.V_ACE2",       internal = "virus.ACE2_int"),
)

"""
    ReceptorTrace

Substep receptor state checkpoints for a single cell across a cellular macro-step,
supporting linear interpolation during stiff ODE integration.
"""
struct ReceptorTrace{A <: AbstractArray{Float32, 3}}
    data::A
    inv_dt::Float64
    n::Int
end

"""Linearly interpolate trajectory channel `q` of receptor pair `k` at local time `t`."""
@inline function trace_at(tr::ReceptorTrace, q::Int, k::Int, t::Real)
    x = Float64(t) * tr.inv_dt
    x <= 0.0 && return Float64(@inbounds tr.data[q, k, 1])
    i = floor(Int, x) + 1
    i >= tr.n && return Float64(@inbounds tr.data[q, k, tr.n])
    f = x - (i - 1)
    a = Float64(@inbounds tr.data[q, k, i])
    return a + f * (Float64(@inbounds tr.data[q, k, i + 1]) - a)
end

# --- Parameter assembly and lightweight modifiers -----------------------------

function _has_nested_key(nt::NamedTuple, grp::Symbol, key::Symbol)
    haskey(nt, grp) && haskey(getfield(nt, grp), key)
end

function _propagate_derived_rates(r::NamedTuple, patch::NamedTuple)
    isempty(patch) && return r

    ace2_on_dirty = _has_nested_key(patch, :virus, :rho_ace2_surf) ||
                    _has_nested_key(patch, :virus, :R_ace2_capture) ||
                    _has_nested_key(patch, :extracellular, :D_v) ||
                    _has_nested_key(patch, :epithelium, :V_epi) ||
                    _has_nested_key(patch, :mechanics, :f_porosity)
    ace2_ci_dirty = _has_nested_key(patch, :signaling, :k_endo_exit)
    ace2_s_dirty  = _has_nested_key(patch, :virus, :rho_ace2_surf) ||
                    _has_nested_key(patch, :epithelium, :V_epi) ||
                    _has_nested_key(patch, :virus, :k_ace2_deg) ||
                    _has_nested_key(patch, :virus, :k_ace2_ci) ||
                    _has_nested_key(patch, :virus, :f_ace2_rec) ||
                    ace2_ci_dirty

    !(ace2_on_dirty || ace2_ci_dirty || ace2_s_dirty) && return r

    vir = r.virus
    new_ci = (ace2_ci_dirty && !_has_nested_key(patch, :virus, :k_ace2_ci)) ?
             0.25 * Float64(r.signaling.k_endo_exit) : vir.k_ace2_ci
    new_on = (ace2_on_dirty && !_has_nested_key(patch, :virus, :k_ace2_on)) ?
             kon_ace2_derived(r) : vir.k_ace2_on
    new_s  = if ace2_s_dirty && !_has_nested_key(patch, :virus, :s_ace2_basal)
        area = sphere_area(sphere_radius(r.epithelium.V_epi))
        Float64(vir.rho_ace2_surf) * area *
            (Float64(vir.k_ace2_deg) + Float64(new_ci) * (1.0 - Float64(vir.f_ace2_rec)))
    else
        vir.s_ace2_basal
    end

    vir_upd = merge(vir, (s_ace2_basal = new_s, k_ace2_on = new_on, k_ace2_ci = new_ci))
    return merge(r, (virus = vir_upd,))
end

"""
    make_params(; rates, inputs, ace2_scale, momp_scale, validate)

Assemble an immutable parameter bundle for the intracellular ODE system and 3D tissue model.
"""
function make_params(; rates::NamedTuple = NamedTuple(),
                       inputs::NamedTuple = NamedTuple(),
                       ace2_scale::Float64 = 1.0,
                       momp_scale::Float64 = 1.0,
                       validate::Bool = true)
    r = _propagate_derived_rates(merge_nt(default_rates(), rates), rates)

    tonic_patch = _has_nested_key(rates, :epithelium, :s_ifn_i_epi_basal) ||
                  _has_nested_key(rates, :epithelium, :s_ifn_iii_epi_basal) ||
                  _has_nested_key(rates, :extracellular, :k_ifn_i_deg) ||
                  _has_nested_key(rates, :extracellular, :k_ifn_iii_deg) ||
                  _has_nested_key(rates, :mechanics, :f_porosity)
    base_inputs = (validate || tonic_patch) ? resting_inputs(r) : resting_inputs()
    i = merge_nt(base_inputs, inputs)

    if validate
        validate_rates(r)
        r.caspase_switch.k_casp8_flipl_on >= r.caspase_switch.k_casp8_plat_on ||
            throw(ArgumentError("k_casp8_flipl_on ($(r.caspase_switch.k_casp8_flipl_on)) must be >= " *
                                "k_casp8_plat_on ($(r.caspase_switch.k_casp8_plat_on))"))
        for (grp, key) in ((:virus, :n_vrna_rep), (:necroptosis, :n_mlkl),
                           (:stress, :n_ros_damp), (:stress, :n_baxbak_ros),
                           (:apoptosis, :n_momp), (:pyroptosis, :n_gsdme))
            n = getfield(getfield(r, grp), key)
            (n isa Real && n >= 1) ||
                throw(ArgumentError("$grp.$key = $n: Hill exponent must be real and >= 1"))
        end
        r.signaling.k_endo_exit > 0.0 ||
            throw(ArgumentError("signaling.k_endo_exit must be > 0"))
        for (grp, frac) in ((:virus, :f_ace2_rec),
                            (:tnf_nfkb, :f_tnfr1_rec),
                            (:signaling, :f_ifngr_rec),
                            (:signaling, :f_ifnlr_rec))
            f = getfield(getfield(r, grp), frac)
            (0.0 <= f <= 1.0) ||
                throw(ArgumentError("$grp.$frac = $f: recycling fraction must lie in [0, 1]"))
        end
    end

    receptor = (ace2_scale = ace2_scale, momp_scale = momp_scale)
    ax = ComponentArrays.getaxes(state_template(r, receptor))[1]

    return (rates = r, inputs = i, receptor = receptor, traces = nothing, axis = ax)
end

"""Update extracellular inputs without rebuilding the state axis or rate constants."""
with_inputs(p; kwargs...) = merge(p, (inputs = merge(p.inputs, values(kwargs)),))

"""Update cell-specific surface ACE2 status and MOMP threshold multiplier."""
with_receptor(p, ace2_scale::Real, momp_scale::Real = 1.0) =
    merge(p, (receptor = (ace2_scale = Float64(ace2_scale), momp_scale = Float64(momp_scale)),))

"""Attach or clear a precomputed substep `ReceptorTrace` (`nothing` for standalone ODE runs)."""
with_traces(p, tr) = merge(p, (traces = tr,))

# --- Intracellular ODE right-hand side ----------------------------------------

@inline _data(x::ComponentArray) = ComponentArrays.getdata(x)
@inline _data(x) = x

"""
    cell_death_model!(du, u, p, t)

Evaluate the 84-equation intracellular epithelial cell-fate ODE right-hand side in place.
"""
function cell_death_model!(du, u, p, t)
    du .= 0

    u_c  = ComponentVector(_data(u),  p.axis)
    du_c = ComponentVector(_data(du), p.axis)

    virus_module!(du_c, u_c, p, t)
    stress_module!(du_c, u_c, p, t)
    signaling_module!(du_c, u_c, p, t)
    tnf_nfkb_module!(du_c, u_c, p, t)
    caspase_switch_module!(du_c, u_c, p, t)
    necroptosis_module!(du_c, u_c, p, t)
    apoptosis_module!(du_c, u_c, p, t)
    pyroptosis_module!(du_c, u_c, p, t)

    return nothing
end

# --- Stiff ODE solver configuration -------------------------------------------

"""Domain predicate rejecting trial steps where any state component drops below `-tol`."""
nonnegative_domain(tol::Real) = (u, p, t) -> any(<(-tol), u)

"""Construct an `ODEProblem` for a single epithelial cell."""
cell_ode_problem(u0, tspan, p) = ODEProblem(cell_death_model!, u0, tspan, p)

"""Fifth-order L-stable Rosenbrock-Wanner solver (`Rodas5P`) with finite-difference Jacobian."""
cell_solver() = Rodas5P(autodiff = AutoFiniteDiff())

"""Integrate a single-cell `ODEProblem` with state non-negativity enforcement."""
function solve_cell(prob; alg = cell_solver(), abstol = 1e-9, reltol = 1e-7,
                          domain_tol = abstol, kwargs...)
    return solve(prob, alg;
                 isoutofdomain = nonnegative_domain(domain_tol),
                 abstol = abstol, reltol = reltol, kwargs...)
end

"""Advance epithelial state vector `u` over `tspan` in place."""
function advance_cell!(u, tspan, p; kwargs...)
    sol = solve_cell(cell_ode_problem(u, tspan, p); save_everystep = false,
                     dense = false, kwargs...)
    if SciMLBase.successful_retcode(sol)
        u .= sol.u[end]
    end
    return sol.retcode
end

"""Pre-allocate a reusable `Rodas5P` integrator for thread-local batch ABM execution."""
function make_cell_integrator(u_proto::AbstractVector{Float64}, tspan::Tuple{Float64, Float64}, p_proto;
                              alg = cell_solver(), abstol = 1e-9, reltol = 1e-7,
                              domain_tol = abstol)
    u_buf = Vector{Float64}(u_proto)
    prob = ODEProblem{true, SciMLBase.FullSpecialize}(cell_death_model!, u_buf, tspan, p_proto)
    return SciMLBase.init(prob, alg;
                          save_everystep = false,
                          save_start = false,
                          save_end = false,
                          dense = false,
                          isoutofdomain = nonnegative_domain(domain_tol),
                          abstol = abstol,
                          reltol = reltol)
end

"""Advance state vector `u` over `tspan` using a cached `Rodas5P` integrator `integ`."""
function advance_cell_cached!(integ, u::AbstractVector{Float64},
                              tspan::Tuple{Float64, Float64}, p)
    integ.p = p
    SciMLBase.reinit!(integ, u;
                      t0 = tspan[1], tf = tspan[2],
                      erase_sol = false, reset_dt = true,
                      reinit_callbacks = false)
    SciMLBase.solve!(integ)
    rc = integ.sol.retcode
    if SciMLBase.successful_retcode(rc)
        copyto!(u, integ.u)
    end
    return rc
end

# --- Homeostatic resting steady state and saturating reference scales ---------

"""
    resting_state(p; abstol, reltol, maxtime, verify_tol)

Compute the exact uninfected steady state (`du/dt = 0`) under tonic mucosal
interferon concentrations (`resting_inputs(p.rates)`).
"""
function resting_state(p; abstol = 1e-12, reltol = 1e-10,
                          maxtime = 1.0e5, verify_tol = 1e-8)
    p0 = merge(p, (inputs = resting_inputs(p.rates),))
    u_guess = Vector{Float64}(ComponentArrays.getdata(state_template(p0)))

    prob = SteadyStateProblem(cell_death_model!, u_guess, p0)
    sol  = solve(prob, DynamicSS(cell_solver(); tspan = maxtime);
                 abstol = abstol, reltol = reltol,
                 isoutofdomain = nonnegative_domain(abstol))

    SciMLBase.successful_retcode(sol) ||
        error("failed to find resting steady state: retcode = $(sol.retcode)")

    u_rest = Vector{Float64}(sol.u)

    du = similar(u_rest)
    cell_death_model!(du, u_rest, p0, 0.0)
    scale = max(maximum(abs, u_rest), 1.0)
    resid = maximum(abs, du) / scale
    resid < verify_tol ||
        error("resting steady state did not converge: max|du/dt|/scale = $resid > $verify_tol")

    neg = findall(<(-verify_tol * scale), u_rest)
    isempty(neg) ||
        error("negative concentrations in resting steady state: " *
              join(state_labels(p0)[neg], ", "))

    @inbounds for i in eachindex(u_rest)
        u_rest[i] < 0.0 && (u_rest[i] = 0.0)
    end

    return u_rest
end

"""
    _uninfected_ifn_signaling_ss(q, inp)

Closed-form uninfected (`vRNA = 0`) steady state of the `IFNGR`/`IFNAR`/`IFNLR`
receptor trafficking and `JAK-STAT1/STAT2-ISGF3-IRF1` signaling subsystem.
"""
@inline function _uninfected_ifn_signaling_ss(q::NamedTuple, inp::NamedTuple)
    k_endo = Float64(q.k_endo_exit)
    k_endo > 0.0 || error("signaling.k_endo_exit must be > 0")

    # Steady-state receptor occupancy across IFNGR, IFNAR, and IFNLR
    denom_bg = Float64(q.k_ifngr_off) + Float64(q.k_ifngr_int) + Float64(q.k_ifngr_deg)
    alpha_g  = denom_bg > 0.0 ? (Float64(q.k_ifngr_on) * Float64(inp.IFN_II)) / denom_bg : 0.0
    f_lyso_g = 1.0 - Float64(q.f_ifngr_rec)
    denom_rg = Float64(q.k_ifngr_deg) + f_lyso_g * Float64(q.k_ifngr_ci) +
               (Float64(q.k_ifngr_deg) + f_lyso_g * Float64(q.k_ifngr_int)) * alpha_g
    occ_ifngr = denom_rg > 0.0 ? alpha_g * (Float64(q.s_ifngr_basal) / denom_rg) : 0.0

    denom_ba = Float64(q.k_ifnar_off) + Float64(q.k_ifnar_int) + Float64(q.k_ifnar_deg)
    alpha_a  = denom_ba > 0.0 ? (Float64(q.k_ifnar_on) * Float64(inp.IFN_I)) / denom_ba : 0.0
    denom_ra = Float64(q.k_ifnar_deg) + Float64(q.k_ifnar_ci) +
               (Float64(q.k_ifnar_deg) + Float64(q.k_ifnar_int)) * alpha_a
    aIFNAR   = denom_ra > 0.0 ? alpha_a * (Float64(q.s_ifnar_basal) / denom_ra) : 0.0
    occ_ifnar = aIFNAR * (1.0 + Float64(q.k_ifnar_int) / k_endo)

    denom_bl = Float64(q.k_ifnlr_off) + Float64(q.k_ifnlr_int) + Float64(q.k_ifnlr_deg)
    alpha_l  = denom_bl > 0.0 ? (Float64(q.k_ifnlr_on) * Float64(inp.IFN_III)) / denom_bl : 0.0
    f_lyso_l = 1.0 - Float64(q.f_ifnlr_rec)
    denom_rl = Float64(q.k_ifnlr_deg) +
               (Float64(q.k_ifnlr_deg) + f_lyso_l * Float64(q.k_ifnlr_int)) * alpha_l
    occ_ifnlr = denom_rl > 0.0 ? alpha_l * (Float64(q.s_ifnlr_basal) / denom_rl) : 0.0

    # Steady-state STAT1/pSTAT1, STAT2/pSTAT2, aISGF3, and IRF1 balance at vRNA = 0
    A1 = Float64(q.k_stat1_act_ifngr) * occ_ifngr +
         Float64(q.k_stat1_act_ifnar) * occ_ifnar +
         Float64(q.k_stat1_act_ifnlr) * occ_ifnlr
    A2 = Float64(q.k_stat2_act_ifnar) * occ_ifnar +
         Float64(q.k_stat2_act_ifnlr) * occ_ifnlr

    k_s1_deg = Float64(q.k_stat1_deg)
    k_s2_deg = Float64(q.k_stat2_deg)
    S1_tot = Float64(q.s_stat1_basal) / k_s1_deg
    S2_tot = Float64(q.s_stat2_basal) / k_s2_deg

    F1 = A1 * S1_tot
    F2 = A2 * S2_tot
    D1 = A1 + Float64(q.k_pstat1_deact) + k_s1_deg
    D2 = A2 + Float64(q.k_pstat2_deact) + k_s2_deg
    ka = Float64(q.k_isgf3_asm)

    if ka <= 0.0
        pSTAT1 = F1 / D1
        pSTAT2 = F2 / D2
        aISGF3 = 0.0
    else
        P = D1 * D2
        df = F1 - F2
        disc = P * P + 2.0 * P * ka * (F1 + F2) + (ka * df) * (ka * df)
        sdisc = sqrt(disc)

        b1 = P - ka * df
        pSTAT1 = b1 >= 0.0 ? (2.0 * D2 * F1) / (b1 + sdisc) : (-b1 + sdisc) / (2.0 * D1 * ka)

        b2 = P + ka * df
        pSTAT2 = b2 >= 0.0 ? (2.0 * D1 * F2) / (b2 + sdisc) : (-b2 + sdisc) / (2.0 * D2 * ka)

        aISGF3 = (ka * pSTAT1 * pSTAT2) / Float64(q.k_isgf3_dis)
    end

    STAT1 = max(0.0, S1_tot - pSTAT1)
    STAT2 = max(0.0, S2_tot - pSTAT2)
    IRF1  = (Float64(q.s_irf1_basal) + Float64(q.k_irf1_syn_pstat1) * pSTAT1) / Float64(q.k_irf1_deg)

    return (STAT1 = STAT1, pSTAT1 = pSTAT1, STAT2 = STAT2, pSTAT2 = pSTAT2,
            aISGF3 = aISGF3, IRF1 = IRF1)
end

function _saturating_level(p, input::Symbol, c_sat::Float64, state::String)
    inp_sat = merge(resting_inputs(p.rates), NamedTuple{(input,)}((c_sat,)))
    ss = _uninfected_ifn_signaling_ss(p.rates.signaling, inp_sat)

    level = if state == "signaling.IRF1"
        ss.IRF1
    elseif state == "signaling.aISGF3"
        ss.aISGF3
    elseif state == "signaling.pSTAT1"
        ss.pSTAT1
    elseif state == "signaling.pSTAT2"
        ss.pSTAT2
    elseif state == "signaling.STAT1"
        ss.STAT1
    elseif state == "signaling.STAT2"
        ss.STAT2
    else
        throw(ArgumentError("_saturating_level supports only the closed IFN-JAK-STAT subsystem, requested: $state"))
    end

    (isfinite(level) && level > 0.0) ||
        error("saturating $state level under $input is non-positive ($level): unresponsive pathway")
    return level
end

"""Steady-state `IRF1` concentration (nM) under saturating `IFN_II = factor * Kd(IFNGR)`."""
function saturating_irf1(p; factor = 100.0)
    q = p.rates.signaling
    if q.k_ifngr_on <= 0.0 || q.s_ifngr_basal <= 0.0 ||
       q.k_stat1_act_ifngr <= 0.0 || q.s_stat1_basal <= 0.0 ||
       q.k_irf1_syn_pstat1 <= 0.0
        def_sig = default_rates().signaling
        sig_wt = merge(q, (
            k_ifngr_on = q.k_ifngr_on <= 0.0 ? def_sig.k_ifngr_on : q.k_ifngr_on,
            s_ifngr_basal = q.s_ifngr_basal <= 0.0 ? def_sig.s_ifngr_basal : q.s_ifngr_basal,
            k_stat1_act_ifngr = q.k_stat1_act_ifngr <= 0.0 ? def_sig.k_stat1_act_ifngr : q.k_stat1_act_ifngr,
            s_stat1_basal = q.s_stat1_basal <= 0.0 ? def_sig.s_stat1_basal : q.s_stat1_basal,
            k_irf1_syn_pstat1 = q.k_irf1_syn_pstat1 <= 0.0 ? def_sig.k_irf1_syn_pstat1 : q.k_irf1_syn_pstat1,
        ))
        p_wt = merge(p, (rates = merge(p.rates, (signaling = sig_wt,)),))
        return _saturating_level(p_wt, :IFN_II, factor * sig_wt.k_ifngr_off / sig_wt.k_ifngr_on,
                                 "signaling.IRF1")
    end
    return _saturating_level(p, :IFN_II, factor * q.k_ifngr_off / q.k_ifngr_on,
                             "signaling.IRF1")
end

"""Steady-state `aISGF3` concentration (nM) under saturating `IFN_I = factor * Kd(IFNAR)`."""
function saturating_aisgf3(p; factor = 100.0)
    q = p.rates.signaling
    if q.k_ifnar_on <= 0.0 || q.s_ifnar_basal <= 0.0 ||
       q.k_stat1_act_ifnar <= 0.0 || q.k_stat2_act_ifnar <= 0.0 ||
       q.s_stat1_basal <= 0.0 || q.s_stat2_basal <= 0.0 ||
       q.k_isgf3_asm <= 0.0
        def_sig = default_rates().signaling
        sig_wt = merge(q, (
            k_ifnar_on = q.k_ifnar_on <= 0.0 ? def_sig.k_ifnar_on : q.k_ifnar_on,
            s_ifnar_basal = q.s_ifnar_basal <= 0.0 ? def_sig.s_ifnar_basal : q.s_ifnar_basal,
            k_stat1_act_ifnar = q.k_stat1_act_ifnar <= 0.0 ? def_sig.k_stat1_act_ifnar : q.k_stat1_act_ifnar,
            k_stat2_act_ifnar = q.k_stat2_act_ifnar <= 0.0 ? def_sig.k_stat2_act_ifnar : q.k_stat2_act_ifnar,
            s_stat1_basal = q.s_stat1_basal <= 0.0 ? def_sig.s_stat1_basal : q.s_stat1_basal,
            s_stat2_basal = q.s_stat2_basal <= 0.0 ? def_sig.s_stat2_basal : q.s_stat2_basal,
            k_isgf3_asm = q.k_isgf3_asm <= 0.0 ? def_sig.k_isgf3_asm : q.k_isgf3_asm,
        ))
        p_wt = merge(p, (rates = merge(p.rates, (signaling = sig_wt,)),))
        return _saturating_level(p_wt, :IFN_I, factor * sig_wt.k_ifnar_off / sig_wt.k_ifnar_on,
                                 "signaling.aISGF3")
    end
    return _saturating_level(p, :IFN_I, factor * q.k_ifnar_off / q.k_ifnar_on,
                             "signaling.aISGF3")
end
