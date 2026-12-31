# observables.jl — Diagnostic observables, death-platform stoichiometries,
# trajectory queries, and cell-death commitment threshold rules.

"""
    perforated_fraction(u, p) -> (total, mlkl, gsdme)

Dimensionless fraction of epithelial plasma membrane area occupied by inserted
`mpMLKL` and `mGSDME` pore lumens, together with pathway-specific shares.
"""
function perforated_fraction(u::ComponentArray, p::NamedTuple)
    qn = p.rates.necroptosis
    qp = p.rates.pyroptosis
    V_epi = Float64(p.rates.epithelium.V_epi)
    copies_per_nM = COPIES_PER_UM3_PER_NM * V_epi
    membrane_area_nm2 = sphere_area(sphere_radius(V_epi)) * 1.0e6

    mlkl  = u.necroptosis.mpMLKL * copies_per_nM / qn.N_mlkl_pore *
            qn.A_mlkl_pore / membrane_area_nm2
    gsdme = u.pyroptosis.mGSDME * copies_per_nM / qp.N_gsdme_pore *
            qp.A_gsdme_pore / membrane_area_nm2
    return (total = mlkl + gsdme, mlkl = mlkl, gsdme = gsdme)
end

perforated_fraction(u::AbstractVector, p::NamedTuple) =
    perforated_fraction(ComponentVector(u, p.axis), p)

"""
    commitment_thresholds(u, p) -> (lytic, apoptotic)

Critical commitment thresholds for lytic membrane damage (`theta_mem_crit`)
and cumulative apoptotic proteolysis (`1.0`).
"""
function commitment_thresholds(u::ComponentArray, p::NamedTuple)
    return (lytic = p.rates.stress.theta_mem_crit, apoptotic = 1.0)
end

commitment_thresholds(u::AbstractVector, p::NamedTuple) =
    commitment_thresholds(ComponentVector(u, p.axis), p)

"""
    disc_composition(u, p; min_pool = 1e-12) -> (FADD, CASP8, FLIP, casp8_per_fadd, flip_per_fadd)

Stoichiometric composition of assembled FADD death platforms (`proCASP8` and
`cFLIP` isoforms per `FADD` molecule).
"""
function disc_composition(u::ComponentArray, p::NamedTuple; min_pool::Real = 1e-12)
    cs = u.caspase_switch
    fadd  = cs.RIPK1_FADD + cs.CASP8_platform + cs.CASP8_FLIPL + cs.CASP8_FLIPS
    casp8 = 2 * cs.CASP8_platform + cs.CASP8_FLIPL + cs.CASP8_FLIPS
    flip  = cs.CASP8_FLIPL + cs.CASP8_FLIPS
    ok = fadd > min_pool
    return (FADD = fadd, CASP8 = casp8, FLIP = flip,
            casp8_per_fadd = ok ? casp8 / fadd : NaN,
            flip_per_fadd  = ok ? flip  / fadd : NaN)
end

disc_composition(u::AbstractVector, p::NamedTuple; kwargs...) =
    disc_composition(ComponentVector(u, p.axis), p; kwargs...)

"""
    necrosome_composition(u, p; min_pool = 1e-12) -> (necrosome, RIPK3, ripk3_per_ripk1)

Stoichiometric `RIPK3 / RIPK1` ratio across combined seed and mature necrosomes.
"""
function necrosome_composition(u::ComponentArray, p::NamedTuple; min_pool::Real = 1e-12)
    n = u.necroptosis
    seeds     = n.sNecrosome_Z + n.sNecrosome_R
    matures   = n.aNecrosome_Z + n.aNecrosome_R
    necrosome = seeds + matures
    ripk3     = seeds + p.rates.necroptosis.N_ripk3_anec * matures
    ok = necrosome > min_pool
    return (necrosome = necrosome, RIPK3 = ripk3,
            ripk3_per_ripk1 = ok ? ripk3 / necrosome : NaN)
end

necrosome_composition(u::AbstractVector, p::NamedTuple; kwargs...) =
    necrosome_composition(ComponentVector(u, p.axis), p; kwargs...)

"""
    time_to_pmlkl(sol, p; frac = 0.05) -> Float64

First time (h) at which phosphorylated MLKL (`pMLKL + mpMLKL`) reaches fraction
`frac` of total cellular MLKL (`Inf` if never reached).
"""
function time_to_pmlkl(sol, p::NamedTuple; frac::Real = 0.05)
    i_mlkl = state_index(p, "necroptosis.MLKL")
    i_p    = state_index(p, "necroptosis.pMLKL")
    i_mp   = state_index(p, "necroptosis.mpMLKL")
    u1 = sol.u[1]
    tot1 = u1[i_mlkl] + u1[i_p] + u1[i_mp]
    d_prev = (u1[i_p] + u1[i_mp]) - frac * tot1
    (tot1 > 0 && d_prev >= 0) && return sol.t[1]
    for k in 2:length(sol.t)
        uk = sol.u[k]
        totk = uk[i_mlkl] + uk[i_p] + uk[i_mp]
        d_cur = (uk[i_p] + uk[i_mp]) - frac * totk
        if totk > 0 && d_cur >= 0
            w = -d_prev / (d_cur - d_prev)
            return sol.t[k - 1] + w * (sol.t[k] - sol.t[k - 1])
        end
        d_prev = d_cur
    end
    return Inf
end

"""
    pool_fractions(u, p; min_pool = 1e-12) -> (RIPK1_in_necrosomes, RIPK3_in_necrosomes, MLKL_membrane)

Fractions of total cellular `RIPK1` and `RIPK3` incorporated into necrosomes
and fraction of total `MLKL` inserted into the plasma membrane (`mpMLKL`).
"""
function pool_fractions(u::ComponentArray, p::NamedTuple; min_pool::Real = 1e-12)
    n  = u.necroptosis
    tn = u.tnf_nfkb
    cs = u.caspase_switch
    c  = u.core
    per = p.rates.necroptosis.N_ripk3_anec

    seeds   = n.sNecrosome_Z + n.sNecrosome_R
    matures = n.aNecrosome_Z + n.aNecrosome_R
    nec     = seeds + matures

    ripk1_total = c.RIPK1 + tn.TNFR1_RIPK1 + tn.TNFR1_RIPK1_Ub + tn.rRIPK1 +
                  cs.RIPK1_FADD + cs.CASP8_platform + cs.CASP8_FLIPL + cs.CASP8_FLIPS +
                  n.aZBP1_RIPK1 + nec
    ripk3_total = c.RIPK3 + seeds + per * matures
    mlkl_total  = n.MLKL + n.pMLKL + n.mpMLKL

    frac(x, tot) = tot > min_pool ? x / tot : NaN
    return (RIPK1_in_necrosomes = frac(nec, ripk1_total),
            RIPK3_in_necrosomes = frac(seeds + per * matures, ripk3_total),
            MLKL_membrane       = frac(n.mpMLKL, mlkl_total))
end

pool_fractions(u::AbstractVector, p::NamedTuple; kw...) =
    pool_fractions(ComponentArray(u, p.axis), p; kw...)

# --- Trajectory query helpers and leading cell-death pathway rules ------------

"""Saved trajectory values of state variable `field` across `sol`."""
state_trace(sol, p::NamedTuple, field::AbstractString) =
    (i = state_index(p, field); [u[i] for u in sol.u])

"""Peak value of state variable `field` along trajectory `sol`."""
peak_value(sol, p::NamedTuple, field::AbstractString) = maximum(state_trace(sol, p, field))

"""Time (h) of peak value for state variable `field` along trajectory `sol`."""
function peak_time(sol, p::NamedTuple, field::AbstractString)
    v = state_trace(sol, p, field)
    return sol.t[argmax(v)]
end

"""Interpolated value of state variable `field` at time `t` (h)."""
value_at(sol, p::NamedTuple, field::AbstractString, t::Real) = sol(t)[state_index(p, field)]

"""First upward crossing time (h) of threshold `thr` by state variable `field` (`Inf` if none)."""
function crossing_time(sol, p::NamedTuple, field::AbstractString, thr)
    i = state_index(p, field)
    u1 = sol.u[1]
    l1 = thr isa Function ? thr(u1) : thr
    d_prev = u1[i] - l1
    d_prev >= 0 && return sol.t[1]
    for k in 2:length(sol.t)
        uk = sol.u[k]
        lk = thr isa Function ? thr(uk) : thr
        d_cur = uk[i] - lk
        if d_cur >= 0
            w = -d_prev / (d_cur - d_prev)
            return sol.t[k - 1] + w * (sol.t[k] - sol.t[k - 1])
        end
        d_prev = d_cur
    end
    return Inf
end

"""Normalized ratios of current membrane damage and proteolysis to commitment thresholds."""
@inline commitment_ratios(damage, proteolysis, damage_crit) =
    (lytic = damage / damage_crit, apoptotic = proteolysis)

"""Leading regulated cell-death pathway from normalized commitment ratios and pore areas."""
@inline function leading_pathway(ratio_lytic, ratio_apop, perf_mlkl, perf_gsdme)
    ratio_lytic >= ratio_apop || return :apoptosis
    return lytic_label(perf_mlkl, perf_gsdme)
end

"""Classify lytic commitment as `:necroptosis` or `:pyroptosis` by dominant pore area."""
@inline lytic_label(perf_mlkl, perf_gsdme) =
    perf_mlkl >= perf_gsdme ? :necroptosis : :pyroptosis
