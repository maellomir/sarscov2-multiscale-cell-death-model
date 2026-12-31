# Shared execution, rate-override, spatial field, and CSV helpers for manuscript analyses.

using ComponentArrays
using LinearAlgebra
using Printf
using Random
using StaticArrays
using Statistics: mean, median, std
using Agents

LinearAlgebra.BLAS.set_num_threads(1)

const RELEASE_SRC_DIR = normpath(joinpath(@__DIR__, "..", "..", "src"))
const RELEASE_RESULTS_ROOT = normpath(joinpath(@__DIR__, "..", "..", "results"))

if !isdefined(@__MODULE__, :ModelParameters)
    include(joinpath(RELEASE_SRC_DIR, "ModelParameters.jl"))
end
if !isdefined(@__MODULE__, :Intracellular)
    include(joinpath(RELEASE_SRC_DIR, "intracellular", "Intracellular.jl"))
end
if !isdefined(@__MODULE__, :Tissue)
    include(joinpath(RELEASE_SRC_DIR, "tissue", "Tissue.jl"))
end

using .ModelParameters
using .Intracellular
using .Tissue

const TSC = Tissue

# --- CLI and SLURM array environment resolution -------------------------------

"""
    parse_cli_option(args, key; default = nothing)

Extract `--<key>=<value>` or `--<key> <value>` from `args`, returning `default` if absent.
"""
function parse_cli_option(args::AbstractVector{<:AbstractString}, key::AbstractString; default = nothing)
    prefix = "--" * key * "="
    flag = "--" * key
    n = length(args)
    for i in 1:n
        arg = args[i]
        if startswith(arg, prefix)
            return String(SubString(arg, ncodeunits(prefix) + 1))
        elseif arg == flag && i < n
            return String(args[i + 1])
        end
    end
    return default
end

"""
    resolve_task_id(; default = 1, cli_key = "task-id") -> Int

Resolve current array task index from CLI `--task-id`, `CLUSTER_TASK_ID`, or `SLURM_ARRAY_TASK_ID`.
"""
function resolve_task_id(; default::Int = 1, cli_key::AbstractString = "task-id")
    cli_val = parse_cli_option(ARGS, cli_key)
    cli_val !== nothing && return parse(Int, strip(cli_val))
    for env_key in ("CLUSTER_TASK_ID", "SLURM_ARRAY_TASK_ID")
        raw = strip(get(ENV, env_key, ""))
        !isempty(raw) && return parse(Int, raw)
    end
    return default
end

"""
    resolve_num_tasks(; default = 1, cli_key = "num-tasks") -> Int

Resolve total array task count from CLI `--num-tasks`, `CLUSTER_NUM_TASKS`, or `SLURM_ARRAY_TASK_COUNT`.
"""
function resolve_num_tasks(; default::Int = 1, cli_key::AbstractString = "num-tasks")
    cli_val = parse_cli_option(ARGS, cli_key)
    cli_val !== nothing && return max(1, parse(Int, strip(cli_val)))
    for env_key in ("CLUSTER_NUM_TASKS", "SLURM_ARRAY_TASK_COUNT")
        raw = strip(get(ENV, env_key, ""))
        !isempty(raw) && return max(1, parse(Int, raw))
    end
    return max(1, default)
end

"""
    resolve_output_dir(section_subdir; cli_key = "out-dir") -> String

Resolve output directory from CLI `--out-dir`, `ANALYSIS_OUT_DIR`, `CLUSTER_RESULTS_DIR`,
or `release_code/results/<section_subdir>`, creating the directory if needed.
"""
function resolve_output_dir(section_subdir::AbstractString; cli_key::AbstractString = "out-dir")
    cli_val = parse_cli_option(ARGS, cli_key)
    if cli_val !== nothing && !isempty(strip(cli_val))
        out = abspath(strip(cli_val))
        mkpath(out)
        return out
    end
    for env_key in ("ANALYSIS_OUT_DIR", "CLUSTER_RESULTS_DIR")
        raw = strip(get(ENV, env_key, ""))
        if !isempty(raw)
            out = abspath(raw)
            mkpath(out)
            return out
        end
    end
    out = normpath(joinpath(RELEASE_RESULTS_ROOT, section_subdir))
    mkpath(out)
    return out
end

"""
    resolve_analysis_mode(; default = "all", cli_key = "mode") -> String

Resolve execution mode from CLI `--mode` or `ANALYSIS_MODE`.
"""
function resolve_analysis_mode(; default::AbstractString = "all", cli_key::AbstractString = "mode")
    cli_val = parse_cli_option(ARGS, cli_key)
    cli_val !== nothing && !isempty(strip(cli_val)) && return lowercase(strip(cli_val))
    env_val = strip(get(ENV, "ANALYSIS_MODE", ""))
    !isempty(env_val) && return lowercase(env_val)
    return lowercase(String(default))
end

# --- Nested NamedTuple rate-override builders ---------------------------------

"""
    build_rates_patch(pairs_vec) -> NamedTuple

Group `(module_symbol, param_symbol, value)` triples into a nested `NamedTuple` patch
compatible with `make_params(rates = patch)`. Later entries for the same `(module, param)`
override earlier entries cleanly.
"""
function build_rates_patch(pairs_vec::AbstractVector{Tuple{Symbol, Symbol, Float64}})
    isempty(pairs_vec) && return NamedTuple()
    grp_order = Symbol[]
    by_grp = Dict{Symbol, Vector{Pair{Symbol, Float64}}}()
    for (g, p, v) in pairs_vec
        if !haskey(by_grp, g)
            push!(grp_order, g)
            by_grp[g] = Pair{Symbol, Float64}[]
        end
        vec = by_grp[g]
        idx = findfirst(pr -> first(pr) === p, vec)
        if idx === nothing
            push!(vec, p => v)
        else
            vec[idx] = p => v
        end
    end
    grps = Tuple(grp_order)
    vals = Tuple(NamedTuple(by_grp[g]) for g in grp_order)
    return NamedTuple{grps}(vals)
end

"""
    set_nested_rate(rates_nt, group, param, val) -> NamedTuple

Return an updated nested `NamedTuple` with `rates_nt[group][param]` set to `Float64(val)`.
"""
function set_nested_rate(rates_nt::NamedTuple, group::Symbol, param::Symbol, val::Real)
    sub_prev = hasproperty(rates_nt, group) ? getfield(rates_nt, group) : NamedTuple()
    sub_next = merge(sub_prev, NamedTuple{(param,)}((Float64(val),)))
    return merge(rates_nt, NamedTuple{(group,)}((sub_next,)))
end

"""
    apply_rate_overrides(pairs_vec; validate = false, kw...)

Construct a full model parameter structure with nested rate overrides from `pairs_vec`.
"""
function apply_rate_overrides(pairs_vec::AbstractVector{Tuple{Symbol, Symbol, Float64}};
                              validate::Bool = false, kw...)
    return make_params(; rates = build_rates_patch(pairs_vec), validate = validate, kw...)
end

"""
    parameter_column_lookup(rates = default_rates()) -> Dict{String, Tuple{Symbol, Symbol}}

Build a lookup table mapping both `snake_case` (`virus_k50_vrna_rep`) and dotted (`virus.K50_vrna_rep`)
column names to canonical `(module_symbol, param_symbol)` pairs in `ModelParameters`.
"""
function parameter_column_lookup(rates = default_rates())
    lut = Dict{String, Tuple{Symbol, Symbol}}()
    for mod in keys(rates)
        grp = getfield(rates, mod)
        m_str = String(mod)
        m_lc = lowercase(m_str)
        for par in keys(grp)
            p_str = String(par)
            p_lc = lowercase(p_str)
            lut["$(m_str).$(p_str)"] = (mod, par)
            lut["$(m_lc).$(p_lc)"] = (mod, par)
            lut["$(m_lc)_$(p_lc)"] = (mod, par)
            lut[normalize_snake_case("$(m_str)_$(p_str)")] = (mod, par)
        end
    end
    return lut
end

# --- Safe CSV formatting, snake_case headers, and lightweight CSV parsing -----

"""
    normalize_snake_case(col) -> String

Convert column headers to clean lowercase ASCII `snake_case`.
"""
function normalize_snake_case(col::AbstractString)
    s = lowercase(strip(String(col)))
    s = replace(s, r"[^a-z0-9]+" => "_")
    return strip(s, '_')
end

@inline fmt_csv_val(x::Bool) = x ? "1" : "0"
@inline fmt_csv_val(x::Integer) = string(x)
@inline function fmt_csv_val(x::AbstractFloat)
    isnan(x) && return "NaN"
    isinf(x) && return (x > 0 ? "Inf" : "-Inf")
    return @sprintf("%.8g", Float64(x))
end
@inline fmt_csv_val(x::Symbol) = String(x)
@inline function fmt_csv_val(x::AbstractString)
    s = String(x)
    (occursin(',', s) || occursin('"', s) || occursin('\n', s) || occursin('\r', s)) &&
        return "\"" * replace(s, "\"" => "'") * "\""
    return s
end

const fmt_val = fmt_csv_val

function write_kv_header(io::IO, kvs::AbstractVector{<:Pair}; snake_case::Bool = true)
    println(io, join((snake_case ? normalize_snake_case(String(first(p))) : String(first(p)) for p in kvs), ','))
end

function write_kv_row(io::IO, kvs::AbstractVector{<:Pair})
    println(io, join((fmt_csv_val(last(p)) for p in kvs), ','))
end

"""
    parse_csv_simple(path) -> NamedTuple{(:header, :rows)}

Read a standard comma-delimited CSV file without external package dependencies,
stripping trailing CR/LF characters cleanly.
"""
function parse_csv_simple(path::AbstractString)
    lines = readlines(path)
    isempty(lines) && error("Empty CSV file: $path")
    hdr = String[strip(c) for c in split(rstrip(lines[1], ('\r', '\n')), ',')]
    rows = Vector{Dict{String, String}}()
    sizehint!(rows, max(0, length(lines) - 1))
    for k in 2:length(lines)
        ln = rstrip(lines[k], ('\r', '\n'))
        isempty(strip(ln)) && continue
        parts = split(ln, ',')
        d = Dict{String, String}()
        for (c, v) in zip(hdr, parts)
            d[c] = strip(String(v))
        end
        push!(rows, d)
    end
    return (header = hdr, rows = rows)
end

# --- Shared 3D mucosal spatial metrics and benchmark log-miss gates -----------

"""
    stroma_z_slices(model) -> Int

Return the number of PDE z-slices whose voxel centers lie within the vascularized stroma (`z < stroma_height`).
"""
function stroma_z_slices(model)
    dx = Float64(model.pde_dx)
    _, _, nz_pde = size(model.pde_fields.V)
    iz_stroma = 0
    while (iz_stroma + 0.5) * dx < model.stroma_height && iz_stroma < nz_pde
        iz_stroma += 1
    end
    return iz_stroma
end

"""
    stroma_field_mean_and_p95!(buf, arr, iz_str) -> Tuple{Float64, Float64}

Compute the spatial mean and 95th percentile of 3D field `arr` across stromal slices `1:max(1, iz_str)`.
"""
@inline function stroma_field_mean_and_p95!(buf::Vector{Float32}, arr::Array{Float32, 3}, iz_str::Int)
    nx, ny, _ = size(arr)
    n_xy = nx * ny
    n_tot = n_xy * max(1, iz_str)
    resize!(buf, n_tot)
    idx = 0
    s = 0.0
    @inbounds for iz in 1:max(1, iz_str)
        base = (iz - 1) * n_xy
        for i in 1:n_xy
            v = arr[base + i]
            idx += 1
            buf[idx] = v
            s += Float64(v)
        end
    end
    sort!(buf)
    p95_i = clamp(ceil(Int, 0.95 * n_tot), 1, n_tot)
    return (s / max(1, n_tot), Float64(buf[p95_i]))
end

const _p95_stroma_field! = stroma_field_mean_and_p95!

"""
    gate_log_miss(val, lo, hi; penalty = 10.0) -> Float64

Zero inside `[lo, hi]`, and positive natural-log fold-violation outside `[lo, hi]`.
"""
@inline function gate_log_miss(val::Float64, lo::Float64, hi::Float64; penalty::Float64 = 10.0)
    isfinite(val) || return penalty
    val < lo && return log(lo / max(val, 1.0e-12))
    val > hi && return log(val / max(hi, 1.0e-12))
    return 0.0
end

"""
    gate_norm_z(val, lo, hi) -> Float64

Normalized log-space (if `hi / lo >= 2`) or linear-space position relative to interval `[lo, hi]`
(`|z| <= 1` corresponds to lying inside `[lo, hi]`).
"""
@inline function gate_norm_z(val::Float64, lo::Float64, hi::Float64)
    isfinite(val) || return NaN
    if lo > 0.0 && isfinite(hi) && hi / lo >= 2.0
        c = 0.5 * (log(lo) + log(hi))
        w = max(0.5 * (log(hi) - log(lo)), 1.0e-12)
        return (log(max(val, 1.0e-30)) - c) / w
    elseif isfinite(hi) && hi > lo
        c = 0.5 * (lo + hi)
        w = max(0.5 * (hi - lo), 1.0e-12)
        return (val - c) / w
    else
        return 0.0
    end
end
