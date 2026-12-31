# Unified benchmark evaluation framework and 3D tissue test harness
# shared across the calibration and independent validation suites.

using ComponentArrays
using Printf
using StaticArrays
using Agents
using LinearAlgebra: norm
using Statistics: mean, median, var
using Random: Xoshiro

if !isdefined(@__MODULE__, :ModelParameters) || !isdefined(@__MODULE__, :Intracellular) || !isdefined(@__MODULE__, :Tissue)
    include(joinpath(@__DIR__, "..", "src", "Sarscov2CellDeathModel.jl"))
end

using .ModelParameters
using .Intracellular
using .Tissue

# --- Experimental target intervals and observable descriptors -----------------

"""Experimental reference interval `[lo, hi]` backed by evidence cards (`NaN` bounds denote a diagnostic readout)."""
struct Expected
    lo::Float64
    hi::Float64
    cards::String
    note::String
end

"""Construct a two-sided or one-sided experimental target interval `[lo, hi]`."""
span(lo::Real, hi::Real, cards::AbstractString; note::AbstractString = "") =
    Expected(Float64(lo), Float64(hi), String(cards), String(note))

"""Construct a multiplicative tolerance band `[v / factor, v * factor]` around a single-point measurement `v`."""
point(v::Real, cards::AbstractString; factor::Real = 2.0, note::AbstractString = "") =
    Expected(Float64(v) / Float64(factor), Float64(v) * Float64(factor), String(cards),
             isempty(note) ? @sprintf("point %.4g, tolerance x%.2g", Float64(v), Float64(factor)) : String(note))

"""Construct an unscored diagnostic readout (`lo = hi = NaN`) evaluated without a scalar target window."""
nomeasure(cards::AbstractString = ""; note::AbstractString = "") =
    Expected(NaN, NaN, String(cards), String(note))

has_measure(e::Expected) = !isnan(e.lo)

"""
Single benchmark observable mapping cached protocol outputs (`runs::Dict{Symbol,Any}`)
to a scalar model prediction compared against `expected`.
"""
struct Obs
    id::String
    scenario::String
    scale::Symbol
    group::String
    protocols::Vector{Symbol}
    unit::String
    compute::Function
    expected::Expected
    role::Symbol
    label::String
    comment::String
end

function Obs(id::AbstractString, group::AbstractString, protocols::Vector{Symbol},
             unit::AbstractString, compute::Function, expected::Expected;
             role::Symbol = :calib,
             scenario::AbstractString = !has_measure(expected) ? "DIAG" : (role === :valid ? "VAL" : "CAL"),
             scale::Symbol = :intracellular,
             label::AbstractString = id,
             comment::AbstractString = "")
    return Obs(String(id), String(scenario), scale, String(group), protocols,
               String(unit), compute, expected, role, String(label), String(comment))
end

short_id(id::AbstractString) = String(id)

# --- Trajectory interpolation and quadratic extremum refinement ---------------

"""Evaluate state `field` at time `t` (hours)."""
at(run, field::AbstractString, t::Real) = value_at(run.sol, run.p, field, t)

"""Evaluate state `field` at the initial time point of `run`."""
start(run, field::AbstractString) = run.sol.u[1][state_index(run.p, field)]

series(run, field::AbstractString) = state_trace(run.sol, run.p, field)
tcross(run, field::AbstractString, thr::Real) = crossing_time(run.sol, run.p, field, thr)
final(run, field::AbstractString) = series(run, field)[end]

"""Three-point parabolic refinement of an interior discrete extremum at index `k` on uniform or non-uniform grids."""
@inline function _parabolic_extremum(ts, ys, k::Int; is_max::Bool = true)
    n = length(ts)
    (k <= 1 || k >= n) && return (Float64(ts[k]), Float64(ys[k]))
    t1, t2, t3 = Float64(ts[k - 1]), Float64(ts[k]), Float64(ts[k + 1])
    y1, y2, y3 = Float64(ys[k - 1]), Float64(ys[k]), Float64(ys[k + 1])
    h1 = t2 - t1
    h2 = t3 - t2
    (h1 <= 0.0 || h2 <= 0.0) && return (t2, y2)
    s1 = (y2 - y1) / h1
    s2 = (y3 - y2) / h2
    a = (s2 - s1) / (t3 - t1)
    abs(a) <= 1e-30 && return (t2, y2)
    b = (h2 * s1 + h1 * s2) / (h1 + h2)
    delta = clamp(-b / (2.0 * a), -0.5 * h1, 0.5 * h2)
    y_ext = y2 + b * delta + a * delta * delta
    if is_max
        y_ext >= y2 || return (t2, y2)
    else
        y_ext <= y2 || return (t2, y2)
    end
    return (t2 + delta, y_ext)
end

function peak(run, field::AbstractString)
    ys = series(run, field)
    isempty(ys) && return NaN
    k = argmax(ys)
    return _parabolic_extremum(run.sol.t, ys, k; is_max = true)[2]
end

function peaktime(run, field::AbstractString)
    ys = series(run, field)
    isempty(ys) && return NaN
    k = argmax(ys)
    return _parabolic_extremum(run.sol.t, ys, k; is_max = true)[1]
end

"""First downward crossing below threshold `thr` (hours) with within-step linear interpolation."""
function tfall(run, field::AbstractString, thr::Real)
    i = state_index(run.p, field)
    ts = run.sol.t
    y_prev = Float64(run.sol.u[1][i])
    y_prev <= thr && return Float64(ts[1])
    for k in 2:length(ts)
        y_cur = Float64(run.sol.u[k][i])
        if y_cur <= thr
            denom = y_prev - y_cur
            w = denom > 0.0 ? (y_prev - thr) / denom : 0.0
            return Float64(ts[k - 1]) + clamp(w, 0.0, 1.0) * Float64(ts[k] - ts[k - 1])
        end
        y_prev = y_cur
    end
    return Inf
end

"""Fold change of `field` at time `t` relative to the start of `run`."""
fold(run, field::AbstractString, t::Real) = at(run, field, t) / max(start(run, field), 1e-30)

"""Sum of multiple state variables at time `t`."""
sum_at(run, fields, t::Real) = sum(at(run, f, t) for f in fields)

"""Parabolically refined maximum of the sum of `fields` over `run`."""
function peak_sum(run, fields)
    idx = [state_index(run.p, f) for f in fields]
    ys = [sum(u[i] for i in idx) for u in run.sol.u]
    k = argmax(ys)
    return _parabolic_extremum(run.sol.t, ys, k; is_max = true)[2]
end

"""Transition duration for `field` to rise from fraction `lo` to `hi` of its trajectory peak."""
function span_between(run, field::AbstractString, lo::Real, hi::Real)
    pk = peak(run, field)
    pk <= 0 && return NaN
    t_lo = tcross(run, field, lo * pk)
    t_hi = tcross(run, field, hi * pk)
    (isfinite(t_lo) && isfinite(t_hi)) || return NaN
    return t_hi - t_lo
end

"""Parabolically refined minimum of the sum of `fields` over `run`."""
function min_sum(run, fields)
    idx = [state_index(run.p, f) for f in fields]
    ys = [sum(u[i] for i in idx) for u in run.sol.u]
    k = argmin(ys)
    return _parabolic_extremum(run.sol.t, ys, k; is_max = false)[2]
end

"""Time (hours) of the parabolically refined minimum of the sum of `fields`."""
function min_sum_time(run, fields)
    idx = [state_index(run.p, f) for f in fields]
    ys = [sum(u[i] for i in idx) for u in run.sol.u]
    k = argmin(ys)
    return _parabolic_extremum(run.sol.t, ys, k; is_max = false)[1]
end

const MIN_PER_H = 60.0

# --- Shared parameter override state and protocol cache -----------------------

OVERRIDES = NamedTuple()

"""
Merge two nested `rates` override `NamedTuple`s by module block.
Protocol-specific perturbations (`b`) take precedence over calibration overrides (`a`).
"""
function merge_group_rates(a::NamedTuple, b::NamedTuple)
    isempty(a) && return b
    isempty(b) && return a
    groups = union(keys(a), keys(b))
    return NamedTuple{Tuple(groups)}(
        Tuple(merge(get(a, g, NamedTuple()), get(b, g, NamedTuple())) for g in groups))
end

"""Build model parameters merging active calibration `OVERRIDES` beneath protocol-specific `rates`."""
function bp(; rates::NamedTuple = NamedTuple(), kw...)
    merged = merge_group_rates(OVERRIDES, rates)
    return make_params(; validate = isempty(merged), rates = merged, kw...)
end

P0 = bp()
U_REST = Array(resting_state(P0))

"""Cached simulation outputs indexed by protocol symbol; automatically cleared by `set_overrides!`."""
const RUNS = Dict{Symbol, Any}()

"""Registry of named simulation protocol thunks shared across intracellular and spatial benchmarks."""
const PROTOCOLS = Dict{Symbol, Function}()

"""Update global calibration rate overrides, recompute resting state `(P0, U_REST)`, and invalidate `RUNS`."""
function set_overrides!(ov::NamedTuple)
    global OVERRIDES = ov
    global P0 = bp()
    global U_REST = Array(resting_state(P0))
    empty!(RUNS)
    return P0
end

# --- Benchmark scoring, logarithmic distance, and CSV export ------------------

"""Evaluated benchmark record pairing the simulated value with its target interval `[lo, hi]`."""
struct Scored
    id::String
    scenario::String
    scale::Symbol
    group::String
    role::Symbol
    unit::String
    label::String
    cards::String
    value::Float64
    lo::Float64
    hi::Float64
    err::String
end

Scored(id::AbstractString, group::AbstractString, role::Symbol, unit::AbstractString,
       value::Real, lo::Real, hi::Real, err::AbstractString = "") =
    Scored(String(id), role === :valid ? "VAL" : (isnan(lo) ? "DIAG" : "CAL"),
           :intracellular, String(group), role, String(unit), String(id), "",
           Float64(value), Float64(lo), Float64(hi), String(err))

judged(s::Scored) = isempty(s.err) && !isnan(s.lo)
inside(s::Scored) = judged(s) && s.lo <= s.value <= s.hi

"""
Dimensionless logarithmic interval distance `d_i` (Materials and Methods Eq. 1):
zero inside `[lo, hi]`, `ln(lo / max(y, 1e-12))` below `lo`, `ln(y / hi)` above `hi`,
and `penalty = 10.0` if a required threshold event fails to occur (`!isfinite(y)`).
"""
function miss(s::Scored; penalty::Float64 = 10.0)
    judged(s) || return 0.0
    inside(s) && return 0.0
    isfinite(s.value) || return penalty
    s.value < s.lo && return log(s.lo / max(s.value, 1e-12))
    s.value > s.hi && return log(s.value / max(s.hi, 1e-12))
    return 0.0
end

"""Map `[lo, hi]` onto `[-1, +1]` (linear on narrow windows, logarithmic when `hi / lo >= 8`) for plotting/reporting."""
function range_norm_coord(val::Float64, lo::Float64, hi::Float64)
    (isnan(lo) || isnan(hi)) && return (0.0, "diagnostic")
    if lo == hi
        return (abs(val - lo) < 1e-9 ? 0.0 : 1.5, "exact")
    end
    if isinf(hi)
        isinf(val) && val > 0 && return (1.0, "lower_only_inf")
        !isfinite(val) && return (2.0, "lower_only")
        ratio = max(val / max(lo, 1e-12), 1e-6)
        z = -1.0 + 1.5 * min(log10(ratio) / log10(20.0), 1.25)
        return (z, "lower_only")
    end
    !isfinite(val) && return (2.0, (lo > 0.0 && hi / lo >= 8.0) ? "log" : "linear")
    if lo > 0.0 && (hi / lo) >= 8.0
        l_lo, l_hi = log10(lo), log10(hi)
        l_v = log10(max(val, 1e-30))
        return (-1.0 + 2.0 * (l_v - l_lo) / (l_hi - l_lo), "log")
    end
    return (-1.0 + 2.0 * (val - lo) / (hi - lo), "linear")
end

"""
    eval_battery(entries, protocols = PROTOCOLS; use_cache = true, verbose = false)

Execute all protocols referenced by `entries` (reusing `RUNS` when `use_cache = true`)
and evaluate each `Obs` into a `Scored` record.
"""
function eval_battery(entries::Vector{Obs},
                      protocols::Dict{Symbol, <:Function} = PROTOCOLS;
                      use_cache::Bool = true,
                      verbose::Bool = false)
    needed = sort(unique(vcat((e.protocols for e in entries)...)))
    runs = use_cache ? RUNS : Dict{Symbol, Any}()
    for prot in needed
        use_cache && haskey(runs, prot) && continue
        if !haskey(protocols, prot)
            verbose && println("  protocol $prot is not defined")
            continue
        end
        t0 = time()
        try
            runs[prot] = protocols[prot]()
            verbose && @printf("  protocol %-22s completed in %5.1f s\n", prot, time() - t0)
        catch err
            verbose && @printf("  protocol %-22s FAILED: %s\n", prot, sprint(showerror, err))
        end
    end
    rows = Vector{Scored}(undef, length(entries))
    for (k, e) in enumerate(entries)
        val = NaN
        err = ""
        if all(haskey(runs, p) for p in e.protocols)
            try
                val = Float64(e.compute(runs))
            catch ex
                err = sprint(showerror, ex)
            end
        else
            err = "missing protocol output"
        end
        rows[k] = Scored(e.id, e.scenario, e.scale, e.group, e.role, e.unit,
                         e.label, e.expected.cards, val,
                         e.expected.lo, e.expected.hi, err)
    end
    return (rows = rows, runs = runs)
end

function paint(mark::AbstractString)
    get(stdout, :color, false) || return mark
    startswith(mark, "PASS") && return "\e[32m" * mark * "\e[0m"
    startswith(mark, "FAIL") && return "\e[31m" * mark * "\e[0m"
    startswith(mark, "ERR")  && return "\e[33m" * mark * "\e[0m"
    return mark
end

"""
    run_battery(entries, protocols = PROTOCOLS; title = "BENCHMARK SUITE", use_cache = true)

Evaluate `entries`, print a grouped summary table with `PASS` / `FAIL` / `DIAG` / `ERR` markers,
and return summary counts together with the vector of `Scored` records.
"""
function run_battery(entries::Vector{Obs},
                     protocols::Dict{Symbol, <:Function} = PROTOCOLS;
                     title::AbstractString = "BENCHMARK SUITE",
                     use_cache::Bool = true)
    println("\n" * "="^108)
    println("  ", title)
    println("="^108)
    rows = eval_battery(entries, protocols; use_cache = use_cache, verbose = true).rows

    ok = bad = silent = broken = 0
    valid_ok = valid_bad = 0
    failures = String[]
    for grp in unique(e.group for e in entries)
        println("\n" * "-"^108)
        println("  ", grp)
        println("-"^108)
        @printf("%-40s %-5s %12s %22s %-12s  %s\n",
                "observable", "role", "model", "target_range", "unit", "status")
        for (e, s) in zip(entries, rows)
            e.group == grp || continue
            exp_s = has_measure(e.expected) ?
                    @sprintf("%.4g .. %.4g", s.lo, s.hi) : "---"
            mark = if !isempty(s.err)
                broken += 1
                "ERR: " * first(s.err, 42)
            elseif !has_measure(e.expected)
                silent += 1
                "DIAG"
            elseif inside(s)
                ok += 1
                e.role === :valid && (valid_ok += 1)
                "PASS"
            else
                bad += 1
                e.role === :valid && (valid_bad += 1)
                push!(failures, @sprintf("%-40s model %-12.4g vs %.4g .. %.4g %s (miss=%.4g)",
                                         short_id(e.id), s.value, s.lo, s.hi, e.unit, miss(s)))
                "FAIL"
            end
            role_tag = e.role === :valid ? "VALID" : (has_measure(e.expected) ? "CALIB" : "DIAG")
            @printf("%-40s %-5s %12.4g %22s %-12s  %s\n",
                    short_id(e.id), role_tag, s.value, exp_s, e.unit, paint(mark))
        end
    end

    println("\n" * "="^108)
    @printf("  SUMMARY: PASS = %d, FAIL = %d, DIAGNOSTIC = %d, ERROR = %d\n",
            ok, bad, silent, broken)
    if (valid_ok + valid_bad) > 0
        @printf("  HELD-OUT VALIDATION: PASS = %d / %d (FAIL = %d)\n",
                valid_ok, valid_ok + valid_bad, valid_bad)
    end
    if !isempty(failures)
        println("\n  FAILED BENCHMARKS:")
        for f in failures
            println("    ", f)
        end
    end
    println("="^108)
    return (ok = ok, bad = bad, silent = silent, broken = broken, rows = rows)
end

@inline function _csv_cell(s::AbstractString)
    str = String(s)
    (occursin(',', str) || occursin('"', str) || occursin('\n', str)) &&
        return "\"" * replace(str, "\"" => "\"\"") * "\""
    return str
end

@inline function _csv_num(x::Float64)
    isnan(x) && return ""
    isinf(x) && return (x > 0 ? "Inf" : "-Inf")
    return @sprintf("%.6g", x)
end

"""Write evaluated `Scored` records to `path` with standardized lowercase `snake_case` columns."""
function export_benchmarks_csv(path::AbstractString, rows::Vector{Scored})
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        println(io, "scenario_id,role,scale,pathway_group,obs_id,observable_label,model_val,lo,hi,unit,log_miss,z_norm,norm_mode,status,ev_cards,error")
        for s in rows
            z, nmode = range_norm_coord(s.value, s.lo, s.hi)
            status = if !isempty(s.err)
                "ERROR"
            elseif isnan(s.lo)
                "DIAGNOSTIC"
            elseif inside(s)
                "PASS"
            else
                "FAIL"
            end
            role_str = isnan(s.lo) ? "nomeasure" : String(s.role)
            println(io, join((
                _csv_cell(s.scenario),
                _csv_cell(role_str),
                _csv_cell(String(s.scale)),
                _csv_cell(s.group),
                _csv_cell(s.id),
                _csv_cell(s.label),
                _csv_num(s.value),
                _csv_num(s.lo),
                _csv_num(s.hi),
                _csv_cell(s.unit),
                @sprintf("%.6g", miss(s)),
                @sprintf("%.4f", z),
                _csv_cell(nmode),
                status,
                _csv_cell(s.cards),
                _csv_cell(s.err),
            ), ','))
        end
    end
    return path
end

# --- Direct parameter & ratio constraints (`Limit`) ---------------------------

"""Empirical bound on a parameter or a dimensionless parameter ratio (`name / over`) with multiplicative tolerance `tol`."""
struct Limit
    name::String
    group::Symbol
    unit::String
    lo::Float64
    hi::Float64
    cards::String
    note::String
    tol::Float64
    over::String
end

Limit(name::AbstractString, group::Symbol, unit::AbstractString,
      lo::Real, hi::Real, cards::AbstractString, note::AbstractString = "";
      tol::Real = 1.1, over::AbstractString = "") =
    Limit(String(name), group, String(unit), Float64(lo), Float64(hi),
          String(cards), String(note), Float64(tol), String(over))

limit_label(l::Limit) = isempty(l.over) ? l.name : l.name * " / " * l.over

function limit_value(p, l::Limit)
    g = getfield(p.rates, l.group)
    hasproperty(g, Symbol(l.name)) || return NaN
    v = Float64(getfield(g, Symbol(l.name)))
    isempty(l.over) && return v
    hasproperty(g, Symbol(l.over)) || return NaN
    d = Float64(getfield(g, Symbol(l.over)))
    return d == 0.0 ? NaN : v / d
end

function eval_limits(limits::Vector{Limit}, p)
    out = Vector{Scored}(undef, length(limits))
    for (k, l) in enumerate(limits)
        v = limit_value(p, l)
        out[k] = Scored(limit_label(l), "LIMIT", :parameter, String(l.group), :calib,
                        l.unit, limit_label(l), l.cards,
                        v, l.lo / l.tol, l.hi * l.tol,
                        isnan(v) ? "missing parameter field" : "")
    end
    return out
end

function run_limits(limits::Vector{Limit}, p)
    println("\n" * "="^108)
    println("  PARAMETER AND RATIO CONSTRAINTS")
    println("="^108)
    @printf("%-36s %13s %24s %-14s %s\n", "parameter", "model_val", "allowed_range", "unit", "status")
    rows = eval_limits(limits, p)
    ok = bad = missing_cnt = 0
    for (l, s) in zip(limits, rows)
        rng = @sprintf("%.4g .. %.4g", s.lo, s.hi)
        mark = if !isempty(s.err)
            missing_cnt += 1
            "ERR: missing"
        elseif inside(s)
            ok += 1
            "PASS"
        else
            bad += 1
            "FAIL"
        end
        @printf("%-36s %13.5g %24s %-14s %s\n", s.id, s.value, rng, s.unit, paint(mark))
    end
    println("-"^108)
    @printf("  SUMMARY: PASS = %d, FAIL = %d, MISSING = %d\n", ok, bad, missing_cnt)
    return (ok = ok, bad = bad, miss = missing_cnt)
end

# --- 3D continuous mucosal tissue test harness helpers ------------------------

ok_str(c::Bool) = c ? "PASS" : "FAIL"

"""
Build a compact 3D mucosal tissue patch from `resting_state` for fast spatial protocols,
snapping cubic lateral dimensions upward to an integer multiple of `lattice_spacing`.
"""
function build_test_model(; domain::NTuple{3, Float64} = (80.0, 80.0, 80.0),
                            cell_radius::Union{Nothing, Float64} = nothing,
                            ref::Int = 4, dt::Float64 = 0.1, seed::Int = 42,
                            resident_density::Float64 = P0.rates.macrophage.f_mac_res,
                            resident_nk_density::Float64 = 0.0,
                            stroma_height::Float64 = 40.0)
    params = bp()
    u_rest = resting_state(params)
    r_epi = cell_radius === nothing ? agent_radius(Epithelium, params.rates) : cell_radius
    spacing = lattice_spacing(params.rates)
    n_steps = maximum(ntuple(i -> max(1, ceil(Int, domain[i] / spacing)), 3))
    side = n_steps * spacing
    snapped = (side, side, side)
    model = initialize_model(u_rest, params; domain = snapped, cell_radius = r_epi, ref = ref,
                             dt_abm = dt, seed = seed, resident_density = resident_density,
                             resident_nk_density = resident_nk_density,
                             stroma_height = stroma_height)
    return model, params
end

"""Return the epithelial agent closest to `pos`."""
function nearest_epithelial_agent(model::TissueModel, pos::SVector{3, Float64})
    best = nothing
    best_d = Inf
    for a in allagents(model.abm)
        a.kind == Epithelium || continue
        d = sum((a.pos .- pos) .^ 2)
        if d < best_d
            best_d = d
            best = a
        end
    end
    return best
end

"""Deterministically place a single immune agent at `pos` via `spawn_immune!`."""
function add_immune!(model::TissueModel, params, kind::CellKind, pos::SVector{3, Float64};
                     lifespan::Real = Inf32, is_recruited::Bool = false)
    mech = params.rates.mechanics
    motility = if kind == NKKind
        q = params.rates.nk
        (q.v_nk_rest, q.tau_nk_persist, q.f_nk_bias)
    elseif kind == NeutrophilKind
        q = params.rates.neutrophil
        (q.v_neu_mig, q.tau_neu_persist, q.f_neu_bias)
    else
        q = params.rates.macrophage
        (is_recruited ? q.v_mac_rec : 0.0, q.tau_mac_persist, q.f_mac_bias)
    end
    return spawn_immune!(model.abm, kind, pos, mech,
                         agent_radius(kind, params.rates), abmrng(model.abm);
                         is_recruited = is_recruited, lifespan = lifespan,
                         birth_time = model.time,
                         migration_speed = motility[1], persistence_time = motility[2],
                         migration_bias = motility[3],
                         gzmb_hits = kind == NKKind ?
                                     last(params.rates.nk.N_nk_hits_rest)[2] : 0,
                         damp_threshold = kind == NeutrophilKind ?
                                          params.rates.neutrophil.K50_neu_net_damp : 0.0,
                         model_seed = model.seed)
end

add_macrophage!(model::TissueModel, params, pos::SVector{3, Float64}) =
    add_immune!(model, params, MacrophageKind, pos)

"""Sum of source rates deposited into `field_name` in the current macrostep buffer."""
function requested_rate(model::TissueModel, field_name::Symbol)
    fno = findfirst(==(field_name), keys(model.pde_fields))
    fno === nothing && error("Unknown PDE field: $field_name")
    acc = 0.0
    @inbounds for i in eachindex(model.uptake_src)
        model.uptake_fieldno[i] == Int8(fno) || continue
        acc += Float64(model.uptake_src[i])
    end
    return acc
end

"""Execute one step of `process_cell_fates_and_releases!` using parameters from `params`."""
function run_fates!(model::TissueModel, params)
    idx(name) = state_index(params, name)
    epi_r = params.rates.epithelium
    mac_r = params.rates.macrophage
    neu_r = params.rates.neutrophil
    process_cell_fates_and_releases!(
        model, idx("apoptosis.proteolysis"), idx("necroptosis.mpMLKL"),
        idx("pyroptosis.mGSDME"), idx("virus.vRNA"),
        epi_r.Q_epi_fms,
        epi_r.tau_epi_fms_rel,
        params.rates.mechanics.k_rep_epi_apop,
        epi_r.tau_epi_sec_nec,
        epi_r.k_corpse_deg,
        mac_r.k_phago_uptake,
        mac_r.m_mac_spare_mem,
        neu_r.m_neu_spare_mem,
        mac_r.k_phago_digest,
        epi_r.Q_epi_damp,
        epi_r.tau_epi_damp_rel;
        V_asm_idx = idx("virus.V_assembled"),
        damage_idx = idx("stress.membrane_damage"),
        rates = params.rates,
        tau_epi_rupture_min = epi_r.tau_epi_rupture_min,
        tau_epi_rupture_max = epi_r.tau_epi_rupture_max,
        f_vir_inf = params.rates.virus.f_vir_inf)
end

"""Execute one step of `secrete_epithelial_cytokines!` using parameters from `params`."""
function run_secretion!(model::TissueModel, params)
    idx(name) = state_index(params, name)
    secrete_epithelial_cytokines!(
        model,
        (aSTING = idx("signaling.aSTING"), aMDA5  = idx("signaling.aMDA5"),
         aISGF3 = idx("signaling.aISGF3"), aNFkB  = idx("tnf_nfkb.aNFkB"),
         IRF1   = idx("signaling.IRF1"),   V      = idx("virus.vRNA"),
         ROS    = idx("stress.ROS")),
        params.rates.epithelium,
        params.rates.stress)
end

"""Execute one macrostep of `step_pde_diffusion!` using constants from `params`."""
run_diffusion!(model::TissueModel, params) =
    step_pde_diffusion!(model, params.rates.extracellular.k_apical_clear,
                        params.rates.numerical.n_diffusion_substeps,
                        params.rates.extracellular.k_basal_clear;
                        extracellular = params.rates.extracellular)

"""Force a death executioner pool (`:apoptosis` or `:necroptosis`) above threshold while conserving total moiety."""
function force_death_marker!(model::TissueModel, params, agent::TissueAgent,
                             pathway::Symbol; frac::Float64 = 0.9)
    slot = agent.ode_slot
    u = model.ode_matrix
    if pathway === :apoptosis
        i_parp  = state_index(params, "apoptosis.PARP")
        i_cparp = state_index(params, "apoptosis.cPARP")
        total = u[i_parp, slot] + u[i_cparp, slot]
        u[i_cparp, slot] = frac * total
        u[i_parp, slot]  = (1 - frac) * total
    elseif pathway === :necroptosis
        i_mlkl  = state_index(params, "necroptosis.MLKL")
        i_pmlkl = state_index(params, "necroptosis.pMLKL")
        i_mp    = state_index(params, "necroptosis.mpMLKL")
        total = u[i_mlkl, slot] + u[i_pmlkl, slot] + u[i_mp, slot]
        u[i_mp, slot]    = frac * total
        u[i_mlkl, slot]  = (1 - frac) * total
        u[i_pmlkl, slot] = 0.0
    else
        throw(ArgumentError("Unknown pathway: $pathway (expected :apoptosis or :necroptosis)"))
    end
    return agent
end

"""Compute full-thickness epithelial domain dimensions snapped to `lattice_spacing`."""
function full_sheet_domain(; lateral_um::Float64 = 200.0, stroma_layers::Int = 3,
                             rates::NamedTuple = default_rates())
    a  = lattice_spacing(rates)
    nx = round(Int, lateral_um / a)
    nz = round(Int, rates.mechanics.L_epi / a)
    return (nx * a, nx * a, (nz + stroma_layers) * a), stroma_layers * a
end

"""Advance `model` by `n` macrosteps via `model_step!`."""
function advance!(model::TissueModel, params, n::Int)
    for _ in 1:n
        model_step!(model, params)
    end
    return model
end
