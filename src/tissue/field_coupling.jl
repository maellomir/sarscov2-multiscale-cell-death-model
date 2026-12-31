# field_coupling.jl — Spherical footprint sampling/deposition, leukocyte uptake buffers,
# coupled implicit epithelial receptor-field Picard exchange, and epithelial secretion.

# ==============================================================================
# 1. Continuous and precomputed CSR footprint sampling and deposition
# ==============================================================================

"""
    trilinear_sample(field, pos, dx) -> Float64

Trilinear interpolation of `field` (grid spacing `dx`) at continuous position `pos`,
with voxel centers at `((i - 0.5)dx, (j - 0.5)dx, (k - 0.5)dx)` and clamped boundary indices.
"""
function trilinear_sample(field::Array{Float32, 3}, pos::SVector{3, Float64}, dx::Float32)
    nx, ny, nz = size(field)

    gx = clamp(pos[1] / dx + 0.5, 1.0, Float64(nx))
    gy = clamp(pos[2] / dx + 0.5, 1.0, Float64(ny))
    gz = clamp(pos[3] / dx + 0.5, 1.0, Float64(nz))

    ix0 = clamp(floor(Int, gx), 1, nx); ix1 = min(ix0 + 1, nx)
    iy0 = clamp(floor(Int, gy), 1, ny); iy1 = min(iy0 + 1, ny)
    iz0 = clamp(floor(Int, gz), 1, nz); iz1 = min(iz0 + 1, nz)

    tx = Float32(gx - ix0); ty = Float32(gy - iy0); tz = Float32(gz - iz0)

    @inbounds begin
        c000 = field[ix0, iy0, iz0]; c100 = field[ix1, iy0, iz0]
        c010 = field[ix0, iy1, iz0]; c110 = field[ix1, iy1, iz0]
        c001 = field[ix0, iy0, iz1]; c101 = field[ix1, iy0, iz1]
        c011 = field[ix0, iy1, iz1]; c111 = field[ix1, iy1, iz1]
    end

    c00 = c000 * (1 - tx) + c100 * tx
    c10 = c010 * (1 - tx) + c110 * tx
    c01 = c001 * (1 - tx) + c101 * tx
    c11 = c011 * (1 - tx) + c111 * tx

    c0 = c00 * (1 - ty) + c10 * ty
    c1 = c01 * (1 - ty) + c11 * ty

    return Float64(c0 * (1 - tz) + c1 * tz)
end

"""
    trilinear_gradient(field, pos, dx) -> SVector{3, Float64}

Central-difference gradient of `field` at `pos` with step `dx / 2` over `trilinear_sample`.
"""
function trilinear_gradient(field::Array{Float32, 3}, pos::SVector{3, Float64}, dx::Float32)
    h = Float64(dx) / 2
    ex = SVector(h, 0.0, 0.0); ey = SVector(0.0, h, 0.0); ez = SVector(0.0, 0.0, h)

    gx = (trilinear_sample(field, pos + ex, dx) - trilinear_sample(field, pos - ex, dx)) / (2h)
    gy = (trilinear_sample(field, pos + ey, dx) - trilinear_sample(field, pos - ey, dx)) / (2h)
    gz = (trilinear_sample(field, pos + ez, dx) - trilinear_sample(field, pos - ez, dx)) / (2h)

    return SVector(gx, gy, gz)
end

"""
    footprint_mean(field, pos, dx, radius) -> Float64

Mean value of `field` across voxels overlapping the sphere of `radius` around `pos`,
falling back to `trilinear_sample` if no voxel center lies inside the sphere.
"""
@inline function footprint_mean(field::Array{Float32, 3}, pos::SVector{3, Float64},
                                 dx::Float32, radius::Float64)
    nx, ny, nz = size(field)
    r2 = radius * radius
    ix0 = clamp(floor(Int, (pos[1] - radius) / dx + 0.5), 1, nx)
    ix1 = clamp(ceil(Int,  (pos[1] + radius) / dx + 0.5), 1, nx)
    iy0 = clamp(floor(Int, (pos[2] - radius) / dx + 0.5), 1, ny)
    iy1 = clamp(ceil(Int,  (pos[2] + radius) / dx + 0.5), 1, ny)
    iz0 = clamp(floor(Int, (pos[3] - radius) / dx + 0.5), 1, nz)
    iz1 = clamp(ceil(Int,  (pos[3] + radius) / dx + 0.5), 1, nz)
    acc = 0.0
    n = 0
    @inbounds for iz in iz0:iz1, iy in iy0:iy1, ix in ix0:ix1
        d2 = ((ix - 0.5) * dx - pos[1])^2 + ((iy - 0.5) * dx - pos[2])^2 +
             ((iz - 0.5) * dx - pos[3])^2
        d2 <= r2 || continue
        acc += Float64(field[ix, iy, iz])
        n += 1
    end
    n == 0 && return trilinear_sample(field, pos, dx)
    return acc / n
end

"""
    footprint_mean_gradient(field, pos, dx, radius) -> SVector{3, Float64}

Mean spatial gradient of `field` across voxels overlapping the sphere of `radius` around `pos`.
"""
@inline function footprint_mean_gradient(field::Array{Float32, 3}, pos::SVector{3, Float64},
                                          dx::Float32, radius::Float64)
    nx, ny, nz = size(field)
    r2 = radius * radius
    h = Float64(dx)
    ix0 = clamp(floor(Int, (pos[1] - radius) / dx + 0.5), 1, nx)
    ix1 = clamp(ceil(Int,  (pos[1] + radius) / dx + 0.5), 1, nx)
    iy0 = clamp(floor(Int, (pos[2] - radius) / dx + 0.5), 1, ny)
    iy1 = clamp(ceil(Int,  (pos[2] + radius) / dx + 0.5), 1, ny)
    iz0 = clamp(floor(Int, (pos[3] - radius) / dx + 0.5), 1, nz)
    iz1 = clamp(ceil(Int,  (pos[3] + radius) / dx + 0.5), 1, nz)
    gx = 0.0; gy = 0.0; gz = 0.0
    n = 0
    @inbounds for iz in iz0:iz1, iy in iy0:iy1, ix in ix0:ix1
        d2 = ((ix - 0.5) * dx - pos[1])^2 + ((iy - 0.5) * dx - pos[2])^2 +
             ((iz - 0.5) * dx - pos[3])^2
        d2 <= r2 || continue
        xp = min(ix + 1, nx); xm = max(ix - 1, 1)
        yp = min(iy + 1, ny); ym = max(iy - 1, 1)
        zp = min(iz + 1, nz); zm = max(iz - 1, 1)
        gx += (Float64(field[xp, iy, iz]) - Float64(field[xm, iy, iz])) / ((xp - xm) * h)
        gy += (Float64(field[ix, yp, iz]) - Float64(field[ix, ym, iz])) / ((yp - ym) * h)
        gz += (Float64(field[ix, iy, zp]) - Float64(field[ix, iy, zm])) / ((zp - zm) * h)
        n += 1
    end
    n == 0 && return trilinear_gradient(field, pos, dx)
    return SVector(gx / n, gy / n, gz / n)
end

"""
    footprint_mean_csr(field, fp_idx, lo, hi) -> Float64

Mean value of `field` over precomputed CSR footprint indices `fp_idx[lo:hi]`.
"""
@inline function footprint_mean_csr(field::Array{Float32, 3}, fp_idx::Vector{Int32},
                                    lo::Integer, hi::Integer)
    acc = 0.0
    @inbounds for q in lo:hi
        acc += Float64(field[fp_idx[q]])
    end
    return acc / (Int(hi) - Int(lo) + 1)
end

"""
    deposit_at!(field, pos, dx, amount, radius)

Deposit an instantaneous concentration increment uniformly across the spherical footprint of `radius` around `pos`.
"""
function deposit_at!(field::Array{Float32, 3}, pos::SVector{3, Float64}, dx::Float32,
                      amount::Float32, radius::Float64)
    nx, ny, nz = size(field)
    r2 = radius * radius
    ix0 = clamp(floor(Int, (pos[1] - radius) / dx + 0.5), 1, nx)
    ix1 = clamp(ceil(Int,  (pos[1] + radius) / dx + 0.5), 1, nx)
    iy0 = clamp(floor(Int, (pos[2] - radius) / dx + 0.5), 1, ny)
    iy1 = clamp(ceil(Int,  (pos[2] + radius) / dx + 0.5), 1, ny)
    iz0 = clamp(floor(Int, (pos[3] - radius) / dx + 0.5), 1, nz)
    iz1 = clamp(ceil(Int,  (pos[3] + radius) / dx + 0.5), 1, nz)

    n = 0
    @inbounds for iz in iz0:iz1, iy in iy0:iy1, ix in ix0:ix1
        d2 = ((ix - 0.5) * dx - pos[1])^2 + ((iy - 0.5) * dx - pos[2])^2 +
             ((iz - 0.5) * dx - pos[3])^2
        d2 <= r2 && (n += 1)
    end

    if n == 0
        ix = clamp(round(Int, pos[1] / dx + 0.5), 1, nx)
        iy = clamp(round(Int, pos[2] / dx + 0.5), 1, ny)
        iz = clamp(round(Int, pos[3] / dx + 0.5), 1, nz)
        @inbounds field[ix, iy, iz] = max(0.0f0, field[ix, iy, iz] + amount)
        return nothing
    end

    share = amount / Float32(n)
    @inbounds for iz in iz0:iz1, iy in iy0:iy1, ix in ix0:ix1
        d2 = ((ix - 0.5) * dx - pos[1])^2 + ((iy - 0.5) * dx - pos[2])^2 +
             ((iz - 0.5) * dx - pos[3])^2
        d2 <= r2 || continue
        field[ix, iy, iz] = max(0.0f0, field[ix, iy, iz] + share)
    end
    return nothing
end

"""
    deposit_rate!(model, field_no, pos, dx, rate, radius)

Queue a continuous source rate uniformly across voxels in the sphere of `radius` around `pos`
for resolution inside `exchange_operator!`.
"""
function deposit_rate!(model::TissueModel, field_no::Integer, pos::SVector{3, Float64},
                        dx::Float32, rate::Float32, radius::Float64)
    rate == 0.0f0 && return nothing
    f = model.pde_fields.V
    nx, ny, nz = size(f)
    r2 = radius * radius
    ix0 = clamp(floor(Int, (pos[1] - radius) / dx + 0.5), 1, nx)
    ix1 = clamp(ceil(Int,  (pos[1] + radius) / dx + 0.5), 1, nx)
    iy0 = clamp(floor(Int, (pos[2] - radius) / dx + 0.5), 1, ny)
    iy1 = clamp(ceil(Int,  (pos[2] + radius) / dx + 0.5), 1, ny)
    iz0 = clamp(floor(Int, (pos[3] - radius) / dx + 0.5), 1, nz)
    iz1 = clamp(ceil(Int,  (pos[3] + radius) / dx + 0.5), 1, nz)

    n = 0
    @inbounds for iz in iz0:iz1, iy in iy0:iy1, ix in ix0:ix1
        d2 = ((ix - 0.5) * dx - pos[1])^2 + ((iy - 0.5) * dx - pos[2])^2 +
             ((iz - 0.5) * dx - pos[3])^2
        d2 <= r2 && (n += 1)
    end

    if n == 0
        ix = clamp(round(Int, pos[1] / dx + 0.5), 1, nx)
        iy = clamp(round(Int, pos[2] / dx + 0.5), 1, ny)
        iz = clamp(round(Int, pos[3] / dx + 0.5), 1, nz)
        push!(model.uptake_idx, Int32(ix + nx * ((iy - 1) + ny * (iz - 1))))
        push!(model.uptake_cap, 0.0f0)
        push!(model.uptake_khalf, -1.0f0)
        push!(model.uptake_src, rate)
        push!(model.uptake_fieldno, Int8(field_no))
        return nothing
    end

    share = rate / Float32(n)
    @inbounds for iz in iz0:iz1, iy in iy0:iy1, ix in ix0:ix1
        d2 = ((ix - 0.5) * dx - pos[1])^2 + ((iy - 0.5) * dx - pos[2])^2 +
             ((iz - 0.5) * dx - pos[3])^2
        d2 <= r2 || continue
        push!(model.uptake_idx, Int32(ix + nx * ((iy - 1) + ny * (iz - 1))))
        push!(model.uptake_cap, 0.0f0)
        push!(model.uptake_khalf, -1.0f0)
        push!(model.uptake_src, share)
        push!(model.uptake_fieldno, Int8(field_no))
    end
    return nothing
end

"""
    deposit_rate_csr!(model, field_no, fp_idx, lo, hi, rate)

Queue a continuous source rate uniformly across precomputed CSR footprint indices `fp_idx[lo:hi]`.
"""
@inline function deposit_rate_csr!(model::TissueModel, field_no::Integer, fp_idx::Vector{Int32},
                                   lo::Integer, hi::Integer, rate::Float32)
    n = Int(hi) - Int(lo) + 1
    (rate == 0.0f0 || n <= 0) && return nothing
    share = rate / Float32(n)
    fno = Int8(field_no)
    @inbounds for q in lo:hi
        push!(model.uptake_idx, fp_idx[q])
        push!(model.uptake_cap, 0.0f0)
        push!(model.uptake_khalf, -1.0f0)
        push!(model.uptake_src, share)
        push!(model.uptake_fieldno, fno)
    end
    return nothing
end

"""
    sample_cell_environment(model, pos, radius) -> NamedTuple

Return footprint-averaged concentrations of the 10 non-FMS PDE fields around `pos`.
"""
function sample_cell_environment(model::TissueModel, pos::SVector{3, Float64},
                                  radius::Float64)
    dx = model.pde_dx
    fields = model.pde_fields
    return (
        V_ext = footprint_mean(fields.V, pos, dx, radius),
        TNF_ext = footprint_mean(fields.TNF, pos, dx, radius),
        IFN_I_ext = footprint_mean(fields.IFN_I, pos, dx, radius),
        IFN_III_ext = footprint_mean(fields.IFN_III, pos, dx, radius),
        IFN_II_ext = footprint_mean(fields.IFN_II, pos, dx, radius),
        DAMP_ext = footprint_mean(fields.DAMP, pos, dx, radius),
        CCL2_ext = footprint_mean(fields.CCL2, pos, dx, radius),
        CXCL10_ext = footprint_mean(fields.CXCL10, pos, dx, radius),
        CXCL8_ext = footprint_mean(fields.CXCL8, pos, dx, radius),
        IL12_18_ext = footprint_mean(fields.IL12_18, pos, dx, radius),
    )
end

# ==============================================================================
# 2. Saturating leukocyte uptake buffers and per-field compaction
# ==============================================================================

"""
    consume_fields!(model, kind, V_cell_um3, radius_um, specs)

Queue saturating Michaelis-Menten uptake demands `u_max * c / (k_half + c)` for viable
agents of lineage `kind`, resolved on every diffusion substep inside `exchange_operator!`.
"""
function consume_fields!(model::TissueModel, kind::CellKind, V_cell_um3::Float64,
                          radius_um::Float64, specs)
    n_specs = length(specs)
    n_specs == 0 && return nothing

    fnames = keys(model.pde_fields)
    dims = size(model.pde_fields.V)
    dx = model.pde_dx
    V_site = Float64(model.voxel_volume) * model.subvoxels_per_cell
    boost = cell_to_interstitial(V_cell_um3, V_site, Float64(model.phi_porosity))
    mass_rescale = Float64(model.subvoxels_per_cell)

    fieldno = ntuple(i -> Int8(findfirst(==(specs[i].field), fnames)), n_specs)

    r_capture = radius_um + Float64(dx)

    fp = model.sink_fp_idx
    for agent in allagents(model.abm)
        agent.kind == kind || continue
        agent.life == Alive || continue

        empty!(fp)
        n = collect_footprint!(fp, dims, agent.pos, dx, r_capture)

        for i in 1:n_specs
            sp = specs[i]
            cap = sp.u_max * boost * mass_rescale / n
            cap > 0.0 || continue
            for p in 1:n
                push!(model.uptake_idx, fp[p])
                push!(model.uptake_cap, Float32(cap))
                push!(model.uptake_khalf, Float32(sp.k_half))
                push!(model.uptake_src, 0.0f0)
                push!(model.uptake_fieldno, fieldno[i])
            end
        end
    end
    return nothing
end

"""
    compact_uptake!(model) -> nothing

Merge queued continuous sources (`K < 0`) and saturating uptake demands (`K >= 0`) by voxel
into contiguous per-field spans independent of agent iteration order.
"""
function compact_uptake!(model::TissueModel)
    isempty(model.uptake_fieldno) && return nothing
    n_fields = length(model.pde_fields)
    src_idx = model.uptake_idx
    src_cap = model.uptake_cap
    src_kh  = model.uptake_khalf
    src_q   = model.uptake_src
    src_fno = model.uptake_fieldno

    out_idx = model.uptake_out_idx; empty!(out_idx)
    out_cap = model.uptake_out_cap; empty!(out_cap)
    out_kh  = model.uptake_out_kh;  empty!(out_kh)
    out_q   = model.uptake_out_src; empty!(out_q)
    nl_ord  = model.uptake_nl_order
    lin_end = model.uptake_lin_end
    length(lin_end) == n_fields || resize!(lin_end, n_fields)

    span = model.uptake_span
    empty!(span)
    push!(span, Int32(1))

    lam     = model.sink_demand
    qsrc    = model.sink_source
    mark    = model.exch_mark
    lin_vox = model.exch_vox

    @inbounds for k in 1:n_fields
        empty!(lin_vox)
        empty!(nl_ord)
        fk = Int8(k)
        for p in eachindex(src_fno)
            src_fno[p] == fk || continue
            if src_kh[p] < 0.0f0
                v = src_idx[p]
                if mark[v] == 0
                    mark[v] = 1
                    push!(lin_vox, v)
                    lam[v]  = src_cap[p]
                    qsrc[v] = src_q[p]
                else
                    lam[v]  += src_cap[p]
                    qsrc[v] += src_q[p]
                end
            else
                push!(nl_ord, Int32(p))
            end
        end

        for i in eachindex(lin_vox)
            v = lin_vox[i]
            push!(out_idx, v)
            push!(out_cap, lam[v])
            push!(out_kh, -1.0f0)
            push!(out_q, qsrc[v])
            lam[v]  = 0.0f0
            qsrc[v] = 0.0f0
            mark[v] = 0
        end
        lin_end[k] = Int32(length(out_idx))

        if !isempty(nl_ord)
            sort!(nl_ord; by = p -> (src_idx[p], src_kh[p]))
            i = 1
            n_nl = length(nl_ord)
            while i <= n_nl
                p = nl_ord[i]
                v = src_idx[p]
                kh = src_kh[p]
                acc = src_cap[p]
                acc_q = src_q[p]
                i += 1
                while i <= n_nl && src_idx[nl_ord[i]] == v && src_kh[nl_ord[i]] == kh
                    acc   += src_cap[nl_ord[i]]
                    acc_q += src_q[nl_ord[i]]
                    i += 1
                end
                push!(out_idx, v)
                push!(out_cap, acc)
                push!(out_kh, kh)
                push!(out_q, acc_q)
            end
        end
        push!(span, Int32(length(out_idx) + 1))
    end
    empty!(lin_vox)

    model.uptake_idx,   model.uptake_out_idx = out_idx, src_idx
    model.uptake_cap,   model.uptake_out_cap = out_cap, src_cap
    model.uptake_khalf, model.uptake_out_kh  = out_kh,  src_kh
    model.uptake_src,   model.uptake_out_src = out_q,   src_q
    empty!(src_fno)
    return nothing
end

"""Clear queued continuous source and leukocyte uptake buffers after a diffusion step."""
function clear_uptake!(model::TissueModel)
    empty!(model.uptake_idx)
    empty!(model.uptake_cap)
    empty!(model.uptake_khalf)
    empty!(model.uptake_src)
    empty!(model.uptake_fieldno)
    empty!(model.uptake_span)
    return nothing
end

# ==============================================================================
# 3. Coupled implicit Picard co-integration of epithelial receptors and PDE fields
# ==============================================================================

"""
Five epithelial ligand-receptor systems co-integrated with overlapping PDE voxels
on diffusion substeps `δ = dt_abm / n_diffusion_substeps`.
"""
const RECEPTOR_PAIRS = (
    (field = :TNF, conv = :fluid_nM, block = :tnf_nfkb,
     free = "tnf_nfkb.TNFR1_free", bound = "tnf_nfkb.aTNFR1",
     internal = "tnf_nfkb.TNFR1_int", s_src = :s_tnfr1_basal,
     k_on = :k_tnfr1_on, k_off = :k_tnfr1_off,
     k_int = :k_tnfr1_int, f_rec = :f_tnfr1_rec,
     k_turn = :k_tnfr1_deg,
     empty = nothing, k_ci = :k_tnfr1_ci,
     platform = (recruit = :k_ripk1_rec_tnfr1, ub = :k_ripk1_ub_ciap,
                 deub = :k_ripk1_deub_cyld, release = :k_ripk1_rel_c1,
                 dis = :k_c1_dis, ub_dis = :k_c1_ub_dis,
                 c1 = "tnf_nfkb.TNFR1_RIPK1", c1ub = "tnf_nfkb.TNFR1_RIPK1_Ub",
                 ripk1 = "core.RIPK1", ciap = "tnf_nfkb.cIAP",
                 cyld = "tnf_nfkb.CYLD")),
    (field = :IFN_II, conv = :fluid_nM, block = :signaling,
     free = "signaling.IFNGR_free", bound = "signaling.aIFNGR",
     internal = "signaling.IFNGR_int", s_src = :s_ifngr_basal,
     k_on = :k_ifngr_on, k_off = :k_ifngr_off,
     k_int = :k_ifngr_int, f_rec = :f_ifngr_rec,
     k_turn = :k_ifngr_deg,
     empty = nothing, k_ci = :k_ifngr_ci,
     platform = nothing),
    (field = :IFN_I, conv = :fluid_nM, block = :signaling,
     free = "signaling.IFNAR_free", bound = "signaling.aIFNAR",
     internal = "signaling.aIFNAR_int", s_src = :s_ifnar_basal,
     k_on = :k_ifnar_on, k_off = :k_ifnar_off,
     k_int = :k_ifnar_int, f_rec = nothing,
     k_turn = :k_ifnar_deg,
     empty = "signaling.IFNAR_int", k_ci = :k_ifnar_ci,
     platform = nothing),
    (field = :IFN_III, conv = :fluid_nM, block = :signaling,
     free = "signaling.IFNLR_free", bound = "signaling.aIFNLR",
     internal = "signaling.IFNLR_int", s_src = :s_ifnlr_basal,
     k_on = :k_ifnlr_on, k_off = :k_ifnlr_off,
     k_int = :k_ifnlr_int, f_rec = :f_ifnlr_rec,
     k_turn = :k_ifnlr_deg,
     empty = nothing, k_ci = nothing, platform = nothing),
    (field = :V, conv = :copies_per_um3, block = :virus,
     free = "virus.ACE2_free", bound = "virus.V_ACE2",
     internal = "virus.ACE2_int", s_src = :s_ace2_basal,
     k_on = :k_ace2_on, k_off = :k_ace2_off,
     k_int = :k_ace2_int, f_rec = :f_ace2_rec,
     k_turn = :k_ace2_deg,
     empty = nothing, k_ci = :k_ace2_ci,
     platform = nothing),
)

"""
    build_exchange_plan(ode_params; s_src_by_slot = nothing) -> Tuple

Resolve `RECEPTOR_PAIRS` into integer `ode_matrix` indices and kinetic constants,
verifying alignment with `Intracellular.PAIR_STATES`.
"""
@inline function _resolve_s_src_by_slot(s_src_by_slot, k::Int, r)
    s_src_by_slot === nothing && return nothing
    if s_src_by_slot isa NamedTuple
        if haskey(s_src_by_slot, r.s_src)
            return getfield(s_src_by_slot, r.s_src)
        elseif haskey(s_src_by_slot, r.field)
            return getfield(s_src_by_slot, r.field)
        else
            return nothing
        end
    else
        return s_src_by_slot[k]
    end
end

function build_exchange_plan(ode_params; s_src_by_slot = nothing)
    length(RECEPTOR_PAIRS) == N_PAIRS ||
        error("Receptor pair count mismatch with Intracellular: $(length(RECEPTOR_PAIRS)) vs $N_PAIRS")
    for (k, r) in enumerate(RECEPTOR_PAIRS)
        ps = PAIR_STATES[k]
        (r.free == ps.free && r.bound == ps.bound && r.internal == ps.internal) ||
            error("Receptor pair $k mismatch with Intracellular: $(r.free)/$(r.bound)/$(r.internal) " *
                  "vs $(ps.free)/$(ps.bound)/$(ps.internal)")
    end
    Σ = Float64(ode_params.rates.signaling.k_endo_exit)
    return Tuple(
        let blk = getfield(ode_params.rates, r.block),
            f_rec = r.f_rec === nothing ? 0.0 : Float64(getfield(blk, r.f_rec)),
            slot_s_src = _resolve_s_src_by_slot(s_src_by_slot, k, r)
            (field = r.field, conv = r.conv,
             i_free = state_index(ode_params, r.free),
             i_bound = state_index(ode_params, r.bound),
             i_int = state_index(ode_params, r.internal),
             i_empty = r.empty === nothing ? 0 : state_index(ode_params, r.empty),
             k_ci = r.k_ci === nothing ? 0.0 : Float64(getfield(blk, r.k_ci)),
             s_src = Float64(getfield(blk, r.s_src)),
             s_src_by_slot = slot_s_src,
             s_src_scaled = r.field === :V,
             k_on  = Float64(getfield(blk, r.k_on)),
             k_off = Float64(getfield(blk, r.k_off)),
             k_int = Float64(getfield(blk, r.k_int)),
             k_rec = f_rec * Σ,
             k_turn = Float64(getfield(blk, r.k_turn)),
             k_lyso = (1.0 - f_rec) * Σ,
             has_platform = r.platform !== nothing,
             k_recruit = r.platform === nothing ? 0.0 : Float64(getfield(blk, r.platform.recruit)),
             k_ub = r.platform === nothing ? 0.0 : Float64(getfield(blk, r.platform.ub)),
             k_deub = r.platform === nothing ? 0.0 : Float64(getfield(blk, r.platform.deub)),
             k_release = r.platform === nothing ? 0.0 : Float64(getfield(blk, r.platform.release)),
             k_dis = r.platform === nothing ? 0.0 : Float64(getfield(blk, r.platform.dis)),
             k_ub_dis = r.platform === nothing ? 0.0 : Float64(getfield(blk, r.platform.ub_dis)),
             i_c1 = r.platform === nothing ? 0 : state_index(ode_params, r.platform.c1),
             i_c1ub = r.platform === nothing ? 0 : state_index(ode_params, r.platform.c1ub),
             i_ripk1 = r.platform === nothing ? 0 : state_index(ode_params, r.platform.ripk1),
             i_ciap = r.platform === nothing ? 0 : state_index(ode_params, r.platform.ciap),
             i_cyld = r.platform === nothing ? 0 : state_index(ode_params, r.platform.cyld))
        end
        for (k, r) in enumerate(RECEPTOR_PAIRS)
    )
end

"""
    receptor_substep!(R, B, I, E, c, s_R, ..., δ, has_empty = false)

Advance a 3-state (or 4-state when `has_empty == true` for split `IFNAR_int`) receptor
trafficking block by one implicit M-matrix substep `δ`.
"""
@inline function receptor_substep!(R::Float64, B::Float64, I::Float64, E::Float64,
                                   c::Float64, s_R::Float64,
                                   k_on::Float64, k_off::Float64, k_int::Float64,
                                   k_rec::Float64, k_turn::Float64, k_lyso::Float64,
                                   k_ci::Float64, partner_rate::Float64, δ::Float64,
                                   has_empty::Bool = false)
    u = k_on * c
    a11 = 1.0 + δ * (k_turn + u + k_ci)
    a12 = -δ * k_off
    a13 = -δ * k_rec
    a21 = -δ * u
    a22 = 1.0 + δ * (k_off + k_turn + k_int + partner_rate)
    a32 = -δ * k_int
    a33 = 1.0 + δ * (k_rec + k_lyso)

    r1 = R + δ * s_R
    r2 = B
    r3 = I
    r4 = E

    b12 = a12 - a13 * a32 / a33
    a11e = a11 - δ * δ * k_rec * k_ci / a33
    if has_empty
        c1  = r1 - a13 * r3 / a33 + δ * k_rec * r4 / a33
        det = a11e * a22 - b12 * a21
        Rn  = (c1 * a22 - b12 * r2) / det
        Bn  = (a11e * r2 - a21 * c1) / det
        In  = (r3 - a32 * Bn) / a33
        En  = (r4 + δ * k_ci * Rn) / a33
    else
        c1  = r1 - a13 * r3 / a33
        det = a11e * a22 - b12 * a21
        Rn  = (c1 * a22 - b12 * r2) / det
        Bn  = (a11e * r2 - a21 * c1) / det
        In  = (r3 + δ * k_ci * Rn - a32 * Bn) / a33
        En  = 0.0
    end

    return (Rn, Bn, In, En,
            u * Rn * δ,
            k_off * Bn * δ,
            partner_rate * Bn * δ)
end

"""
    receptor_substep_platform!(...) -> (R⁺, B⁺, I⁺, C⁺, U⁺, bind, unbind, to_platform)

Advance the 5-state `TNFR1` receptor trafficking and Complex I signaling platform block
by one implicit M-matrix substep `δ`.
"""
@inline function receptor_substep_platform!(R::Float64, B::Float64, I::Float64,
                                            C::Float64, U::Float64,
                                            c::Float64, s_R::Float64,
                                            k_on::Float64, k_off::Float64,
                                            k_int::Float64, k_rec::Float64,
                                            k_turn::Float64, k_lyso::Float64,
                                            k_rc::Float64, k_ub::Float64,
                                            k_db::Float64, k_rl::Float64,
                                            k_ds::Float64, k_uds::Float64,
                                            k_ci::Float64, δ::Float64)
    u = k_on * c
    a11 = 1.0 + δ * (k_turn + u + k_ci)
    a12 = -δ * k_off
    a13 = -δ * k_rec
    a21 = -δ * u
    a22 = 1.0 + δ * (k_off + k_turn + k_int + k_rc)
    a32 = -δ * k_int
    a33 = 1.0 + δ * (k_rec + k_lyso)
    a34 = -δ * (k_rl + k_ds)
    a35 = -δ * k_uds
    a42 = -δ * k_rc
    a44 = 1.0 + δ * (k_ub + k_rl + k_ds)
    a45 = -δ * k_db
    a54 = -δ * k_ub
    a55 = 1.0 + δ * (k_db + k_uds)

    r1 = R + δ * s_R
    r2 = B; r3 = I; r4 = C; r5 = U

    d45 = a44 * a55 - a45 * a54
    cC0 = (r4 * a55 - a45 * r5) / d45
    cCB = -a42 * a55 / d45
    cU0 = (a44 * r5 - a54 * r4) / d45
    cUB = a54 * a42 / d45

    iI0 = (r3 - a34 * cC0 - a35 * cU0) / a33
    iIB = -(a32 + a34 * cCB + a35 * cUB) / a33

    b12 = a12 + a13 * iIB
    a11e = a11 - δ * δ * k_rec * k_ci / a33
    c1  = r1 - a13 * iI0
    det = a11e * a22 - b12 * a21
    Rn = (c1 * a22 - b12 * r2) / det
    Bn = (a11e * r2 - a21 * c1) / det
    In = iI0 + iIB * Bn + (δ * k_ci / a33) * Rn
    Cn = cC0 + cCB * Bn
    Un = cU0 + cUB * Bn

    return (Rn, Bn, In, Cn, Un,
            u * Rn * δ,
            k_off * Bn * δ,
            k_rc * Bn * δ)
end

const EXCH_MAX_ITER = 32
const EXCH_TOL = 1.0e-6

"""
    exchange_scales(conv, phi, conc_boost, cell_vol, subvoxels_per_cell) -> (read_scale, write_scale)

Return `(field_to_cell, cell_to_field)` unit conversion factors for `:fluid_nM` and `:copies_per_um3`.
"""
@inline function exchange_scales(conv::Symbol, phi::Float64, conc_boost::Float64,
                                 cell_vol::Float64, subvoxels_per_cell::Integer)
    m = Float64(subvoxels_per_cell)
    if conv === :fluid_nM
        return (1.0, conc_boost * m)
    elseif conv === :copies_per_um3
        return (1.0 / (COPIES_PER_UM3_PER_NM * phi), m / cell_vol)
    else
        error("Unknown field unit convention: $conv")
    end
end

"""
    collect_exchange_cells!(model, plan, radius) -> Int

Collect all viable epithelial cells participating in substepped receptor exchange and record
the initial `sample = 1` checkpoint in `ReceptorTrace`.
"""
function collect_exchange_cells!(model::TissueModel, plan, radius::Float64)
    empty!(model.exch_fp_idx); empty!(model.exch_fp_ptr)
    empty!(model.exch_slots); empty!(model.exch_ace2)
    fill!(model.exch_of_slot, Int32(0))

    use_static_fp = (radius == Float64(model.cell_radius))
    use_static_fp || push!(model.exch_fp_ptr, Int32(1))
    dims = size(model.pde_fields.V)
    dx = model.pde_dx
    n = 0
    for agent in model.epi_agents
        agent.life == Alive || continue
        n += 1
        slot = agent.ode_slot
        model.exch_of_slot[slot] = Int32(n)
        push!(model.exch_slots, slot)
        push!(model.exch_ace2, Float32(agent.ace2_positive ? 1.0 : 0.0))
        if !use_static_fp
            collect_footprint!(model.exch_fp_idx, dims, agent.pos, dx, radius)
            push!(model.exch_fp_ptr, Int32(length(model.exch_fp_idx) + 1))
        end
        @inbounds for (k, pl) in enumerate(plan)
            model.exch_work[1, k, n] = model.ode_matrix[pl.i_free, slot]
            model.exch_work[2, k, n] = model.ode_matrix[pl.i_bound, slot]
            model.exch_work[3, k, n] = model.ode_matrix[pl.i_int, slot]
            if pl.i_empty != 0
                model.exch_work[6, k, n] = model.ode_matrix[pl.i_empty, slot]
            end
            if pl.has_platform
                model.exch_work[4, k, n] = model.ode_matrix[pl.i_c1, slot]
                model.exch_work[5, k, n] = model.ode_matrix[pl.i_c1ub, slot]
            end
            record_trace!(model, pl, k, n, slot, 1)
        end
    end
    return n
end

"""
    build_exchange_voxels!(model, u_lo, u_hi, has_exch; u_lin_hi) -> Vector{Int32}

Build the deduplicated active voxel list and dense linear sink/source buffers for the current field.
"""
function build_exchange_voxels!(model::TissueModel, u_lo::Int, u_hi::Int,
                                 has_exch::Bool; u_lin_hi::Int = u_lo - 1)
    vox      = model.exch_vox;      empty!(vox)
    lam_lin  = model.exch_lam_lin;  empty!(lam_lin)
    qsrc_lin = model.exch_qsrc_lin; empty!(qsrc_lin)
    u_epi    = model.exch_u_epi;    empty!(u_epi)
    nl_q     = model.exch_nl_q;     empty!(nl_q)

    q_of_v = reinterpret(Int32, vec(model.sink_demand))

    if has_exch
        if isempty(model.exch_fp_idx)
            epi_vox      = model.epi_vox
            epi_vox_slot = model.epi_vox_slot
            epi_vox_ptr  = model.epi_vox_ptr
            of_slot      = model.exch_of_slot
            @inbounds for u in eachindex(epi_vox)
                r_lo = epi_vox_ptr[u]
                r_hi = epi_vox_ptr[u + 1] - Int32(1)
                any_alive = false
                for r in r_lo:r_hi
                    if of_slot[epi_vox_slot[r]] != Int32(0)
                        any_alive = true
                        break
                    end
                end
                any_alive || continue
                v = epi_vox[u]
                push!(vox, v)
                q = Int32(length(vox))
                q_of_v[v] = q
                push!(lam_lin, 0.0f0)
                push!(qsrc_lin, 0.0f0)
                push!(u_epi, Int32(u))
            end
        else
            @inbounds for q_fp in eachindex(model.exch_fp_idx)
                v = model.exch_fp_idx[q_fp]
                if q_of_v[v] == Int32(0)
                    push!(vox, v)
                    q_of_v[v] = Int32(length(vox))
                    push!(lam_lin, 0.0f0)
                    push!(qsrc_lin, 0.0f0)
                    push!(u_epi, Int32(0))
                end
            end
        end
    end

    lin_hi = min(u_lin_hi, u_hi)
    @inbounds for p in u_lo:lin_hi
        v = model.uptake_idx[p]
        q = q_of_v[v]
        if q == Int32(0)
            push!(vox, v)
            q = Int32(length(vox))
            q_of_v[v] = q
            push!(lam_lin, model.uptake_cap[p])
            push!(qsrc_lin, model.uptake_src[p])
            push!(u_epi, Int32(0))
        else
            lam_lin[q]  += model.uptake_cap[p]
            qsrc_lin[q] += model.uptake_src[p]
        end
    end

    u_nl_lo = max(u_lo, lin_hi + 1)
    if u_nl_lo <= u_hi
        resize!(nl_q, u_hi - u_nl_lo + 1)
        @inbounds for p in u_nl_lo:u_hi
            v = model.uptake_idx[p]
            q = q_of_v[v]
            if q == Int32(0)
                push!(vox, v)
                q = Int32(length(vox))
                q_of_v[v] = q
                push!(lam_lin, 0.0f0)
                push!(qsrc_lin, 0.0f0)
                push!(u_epi, Int32(0))
            end
            nl_q[p - u_nl_lo + 1] = q
        end
    end

    @inbounds for i in eachindex(vox)
        q_of_v[vox[i]] = Int32(0)
    end
    resize!(model.exch_lam_q,  length(vox))
    resize!(model.exch_qsrc_q, length(vox))
    return vox
end

@inline function _exchange_cbar_cell!(cbar::Matrix{Float64}, idx::Vector{Int32},
                                      ptr::Vector{Int32}, k::Int,
                                      cnew::Array{Float32, 3}, read_scale::Float64,
                                      c::Int)
    @inbounds begin
        lo, hi = ptr[c], ptr[c + 1] - 1
        acc = 0.0
        for q in lo:hi
            acc += Float64(cnew[idx[q]])
        end
        cbar[k, c] = acc / (hi - lo + 1) * read_scale
    end
    return nothing
end

@inline function _exchange_cbar_static_cell!(cbar::Matrix{Float64}, epi_idx::Vector{Int32},
                                             epi_ptr::Vector{Int32}, slots::Vector{Int32},
                                             k::Int, cnew::Array{Float32, 3},
                                             read_scale::Float64, c::Int)
    @inbounds begin
        slot = slots[c]
        lo, hi = epi_ptr[slot], epi_ptr[slot + 1] - Int32(1)
        acc = 0.0
        for q in lo:hi
            acc += Float64(cnew[epi_idx[q]])
        end
        cbar[k, c] = acc / (hi - lo + 1) * read_scale
    end
    return nothing
end

function exchange_cbar!(model::TissueModel, k::Int, cnew::Array{Float32, 3},
                         read_scale::Float64, n_cells::Int)
    cbar = model.exch_cbar
    use_threads = Threads.nthreads() > 1 && n_cells >= 256
    if isempty(model.exch_fp_idx)
        epi_idx = model.epi_fp_idx; epi_ptr = model.epi_fp_ptr; slots = model.exch_slots
        if use_threads
            Threads.@threads :static for c in 1:n_cells
                _exchange_cbar_static_cell!(cbar, epi_idx, epi_ptr, slots, k, cnew, read_scale, c)
            end
        else
            for c in 1:n_cells
                _exchange_cbar_static_cell!(cbar, epi_idx, epi_ptr, slots, k, cnew, read_scale, c)
            end
        end
    else
        idx = model.exch_fp_idx; ptr = model.exch_fp_ptr
        if use_threads
            Threads.@threads :static for c in 1:n_cells
                _exchange_cbar_cell!(cbar, idx, ptr, k, cnew, read_scale, c)
            end
        else
            for c in 1:n_cells
                _exchange_cbar_cell!(cbar, idx, ptr, k, cnew, read_scale, c)
            end
        end
    end
    return nothing
end

@inline function _exchange_cand_platform_cell!(model::TissueModel, pl, k::Int,
                                               δ::Float64, c::Int)
    @inbounds begin
        slot = model.exch_slots[c]
        s_src = pl.s_src_by_slot === nothing ? pl.s_src : pl.s_src_by_slot[slot]
        kP = pl.k_recruit * model.ode_matrix[pl.i_ripk1, slot]
        kA = pl.k_ub      * model.ode_matrix[pl.i_ciap, slot]
        kY = pl.k_deub    * model.ode_matrix[pl.i_cyld, slot]
        R, B, I, C, U, _, _, _ = receptor_substep_platform!(
            model.exch_work[1, k, c], model.exch_work[2, k, c],
            model.exch_work[3, k, c], model.exch_work[4, k, c],
            model.exch_work[5, k, c], model.exch_cbar[k, c], s_src,
            pl.k_on, pl.k_off, pl.k_int, pl.k_rec, pl.k_turn, pl.k_lyso,
            kP, kA, kY, pl.k_release, pl.k_dis, pl.k_ub_dis,
            pl.k_ci, δ)
        model.exch_cand[1, k, c] = R
        model.exch_cand[2, k, c] = B
        model.exch_cand[3, k, c] = I
        model.exch_cand[4, k, c] = C
        model.exch_cand[5, k, c] = U
    end
    return nothing
end

@inline function _exchange_cand_simple_cell!(model::TissueModel, pl, k::Int,
                                             δ::Float64, c::Int)
    @inbounds begin
        s_base = pl.s_src_by_slot === nothing ? pl.s_src : pl.s_src_by_slot[model.exch_slots[c]]
        s_src = pl.s_src_scaled ? s_base * Float64(model.exch_ace2[c]) : s_base
        has_empty = pl.i_empty != 0
        Ein = has_empty ? model.exch_work[6, k, c] : 0.0
        R, B, I, Eo, _, _, _ = receptor_substep!(model.exch_work[1, k, c],
            model.exch_work[2, k, c], model.exch_work[3, k, c], Ein,
            model.exch_cbar[k, c], s_src,
            pl.k_on, pl.k_off, pl.k_int, pl.k_rec, pl.k_turn, pl.k_lyso,
            pl.k_ci, 0.0, δ, has_empty)
        model.exch_cand[1, k, c] = R
        model.exch_cand[2, k, c] = B
        model.exch_cand[3, k, c] = I
        if has_empty
            model.exch_cand[6, k, c] = Eo
        end
    end
    return nothing
end

function exchange_candidates!(model::TissueModel, pl, k::Int, δ::Float64,
                               n_cells::Int)
    use_threads = Threads.nthreads() > 1 && n_cells >= 256
    if pl.has_platform
        if use_threads
            Threads.@threads :static for c in 1:n_cells
                _exchange_cand_platform_cell!(model, pl, k, δ, c)
            end
        else
            for c in 1:n_cells
                _exchange_cand_platform_cell!(model, pl, k, δ, c)
            end
        end
    else
        if use_threads
            Threads.@threads :static for c in 1:n_cells
                _exchange_cand_simple_cell!(model, pl, k, δ, c)
            end
        else
            for c in 1:n_cells
                _exchange_cand_simple_cell!(model, pl, k, δ, c)
            end
        end
    end
    return nothing
end

function _fill_slot_shares!(slot_lam::Vector{Float32}, slot_src::Vector{Float32},
                            cand::Array{Float64, 3}, slots::Vector{Int32},
                            epi_ptr::Vector{Int32}, k_on_rw::Float64, k_off_w::Float64,
                            k::Int, n_cells::Int)
    fill!(slot_lam, 0.0f0)
    fill!(slot_src, 0.0f0)
    if Threads.nthreads() > 1 && n_cells >= 1024
        Threads.@threads :static for c in 1:n_cells
            @inbounds begin
                sl = slots[c]
                inv_nfp = 1.0 / Float64(epi_ptr[sl + 1] - epi_ptr[sl])
                slot_lam[sl] = Float32(k_on_rw * cand[1, k, c] * inv_nfp)
                slot_src[sl] = Float32(k_off_w * cand[2, k, c] * inv_nfp)
            end
        end
    else
        @inbounds for c in 1:n_cells
            sl = slots[c]
            inv_nfp = 1.0 / Float64(epi_ptr[sl + 1] - epi_ptr[sl])
            slot_lam[sl] = Float32(k_on_rw * cand[1, k, c] * inv_nfp)
            slot_src[sl] = Float32(k_off_w * cand[2, k, c] * inv_nfp)
        end
    end
    return nothing
end

function _copy_vox_to_cnew!(cnew::Array{Float32, 3}, f::Array{Float32, 3},
                            vox::Vector{Int32}, use_threads::Bool)
    n_vox = length(vox)
    if use_threads
        Threads.@threads :static for q in 1:n_vox
            @inbounds begin
                v = vox[q]
                cnew[v] = f[v]
            end
        end
    else
        @inbounds for q in 1:n_vox
            v = vox[q]
            cnew[v] = f[v]
        end
    end
    return nothing
end

function _direct_linear_step!(f::Array{Float32, 3}, vox::Vector{Int32},
                              lam_lin::Vector{Float32}, qsrc_lin::Vector{Float32},
                              δ32::Float32, use_threads::Bool)
    n_vox = length(vox)
    n_vox == 0 && return (0.0, 0.0)
    if use_threads
        nt = min(Threads.nthreads(), cld(n_vox, 2048))
        taken_part = zeros(Float64, nt)
        ret_part   = zeros(Float64, nt)
        Threads.@threads :static for tid in 1:nt
            q_lo = fld((tid - 1) * n_vox, nt) + 1
            q_hi = fld(tid * n_vox, nt)
            loc_t = 0.0; loc_r = 0.0
            @inbounds for q in q_lo:q_hi
                v = vox[q]
                l = lam_lin[q]
                s = qsrc_lin[q]
                c = (f[v] + s * δ32) / (1.0f0 + l * δ32)
                f[v] = c
                loc_t += Float64(l * δ32 * c)
                loc_r += Float64(s * δ32)
            end
            taken_part[tid] = loc_t
            ret_part[tid]   = loc_r
        end
        return (sum(taken_part), sum(ret_part))
    else
        taken = 0.0; returned = 0.0
        @inbounds for q in 1:n_vox
            v = vox[q]
            l = lam_lin[q]
            s = qsrc_lin[q]
            c = (f[v] + s * δ32) / (1.0f0 + l * δ32)
            f[v] = c
            taken    += Float64(l * δ32 * c)
            returned += Float64(s * δ32)
        end
        return (taken, returned)
    end
end

function _fused_static_exch_iter!(cnew::Array{Float32, 3}, f::Array{Float32, 3},
                                  vox::Vector{Int32}, lam_q::Vector{Float32},
                                  qsrc_q::Vector{Float32}, lam_lin::Vector{Float32},
                                  qsrc_lin::Vector{Float32}, u_epi::Vector{Int32},
                                  epi_vox_slot::Vector{Int32}, epi_vox_ptr::Vector{Int32},
                                  slot_lam::Vector{Float32}, slot_src::Vector{Float32},
                                  δ32::Float32, use_threads::Bool)
    n_vox = length(vox)
    n_vox == 0 && return 0.0f0
    if use_threads
        nt = min(Threads.nthreads(), cld(n_vox, 2048))
        worst_part = zeros(Float32, nt)
        Threads.@threads :static for tid in 1:nt
            q_lo = fld((tid - 1) * n_vox, nt) + 1
            q_hi = fld(tid * n_vox, nt)
            loc_w = 0.0f0
            @inbounds for q in q_lo:q_hi
                l = lam_lin[q]
                s = qsrc_lin[q]
                u = u_epi[q]
                if u != Int32(0)
                    for r in epi_vox_ptr[u]:(epi_vox_ptr[u + 1] - Int32(1))
                        sl = epi_vox_slot[r]
                        l += slot_lam[sl]
                        s += slot_src[sl]
                    end
                end
                lam_q[q]  = l
                qsrc_q[q] = s
                v = vox[q]
                old = cnew[v]
                new = (f[v] + s * δ32) / (1.0f0 + l * δ32)
                d = abs(new - old) / max(new, old, 1.0f-30)
                d > loc_w && (loc_w = d)
                cnew[v] = new
            end
            worst_part[tid] = loc_w
        end
        return maximum(worst_part)
    else
        worst = 0.0f0
        @inbounds for q in 1:n_vox
            l = lam_lin[q]
            s = qsrc_lin[q]
            u = u_epi[q]
            if u != Int32(0)
                for r in epi_vox_ptr[u]:(epi_vox_ptr[u + 1] - Int32(1))
                    sl = epi_vox_slot[r]
                    l += slot_lam[sl]
                    s += slot_src[sl]
                end
            end
            lam_q[q]  = l
            qsrc_q[q] = s
            v = vox[q]
            old = cnew[v]
            new = (f[v] + s * δ32) / (1.0f0 + l * δ32)
            d = abs(new - old) / max(new, old, 1.0f-30)
            d > worst && (worst = d)
            cnew[v] = new
        end
        return worst
    end
end

function _assemble_static_epi!(lam_q::Vector{Float32}, qsrc_q::Vector{Float32},
                               lam_lin::Vector{Float32}, qsrc_lin::Vector{Float32},
                               u_epi::Vector{Int32}, epi_vox_slot::Vector{Int32},
                               epi_vox_ptr::Vector{Int32}, slot_lam::Vector{Float32},
                               slot_src::Vector{Float32}, n_vox::Int, use_threads::Bool)
    if use_threads
        Threads.@threads :static for q in 1:n_vox
            @inbounds begin
                l = lam_lin[q]
                s = qsrc_lin[q]
                u = u_epi[q]
                if u != Int32(0)
                    for r in epi_vox_ptr[u]:(epi_vox_ptr[u + 1] - Int32(1))
                        sl = epi_vox_slot[r]
                        l += slot_lam[sl]
                        s += slot_src[sl]
                    end
                end
                lam_q[q]  = l
                qsrc_q[q] = s
            end
        end
    else
        @inbounds for q in 1:n_vox
            l = lam_lin[q]
            s = qsrc_lin[q]
            u = u_epi[q]
            if u != Int32(0)
                for r in epi_vox_ptr[u]:(epi_vox_ptr[u + 1] - Int32(1))
                    sl = epi_vox_slot[r]
                    l += slot_lam[sl]
                    s += slot_src[sl]
                end
            end
            lam_q[q]  = l
            qsrc_q[q] = s
        end
    end
    return nothing
end

function _update_cnew_dense!(cnew::Array{Float32, 3}, f::Array{Float32, 3},
                             vox::Vector{Int32}, lam_q::Vector{Float32},
                             qsrc_q::Vector{Float32}, δ32::Float32, use_threads::Bool)
    n_vox = length(vox)
    n_vox == 0 && return 0.0f0
    if use_threads
        nt = min(Threads.nthreads(), cld(n_vox, 2048))
        worst_part = zeros(Float32, nt)
        Threads.@threads :static for tid in 1:nt
            q_lo = fld((tid - 1) * n_vox, nt) + 1
            q_hi = fld(tid * n_vox, nt)
            loc_w = 0.0f0
            @inbounds for q in q_lo:q_hi
                v = vox[q]
                old = cnew[v]
                new = (f[v] + qsrc_q[q] * δ32) / (1.0f0 + lam_q[q] * δ32)
                d = abs(new - old) / max(new, old, 1.0f-30)
                d > loc_w && (loc_w = d)
                cnew[v] = new
            end
            worst_part[tid] = loc_w
        end
        return maximum(worst_part)
    else
        worst = 0.0f0
        @inbounds for q in 1:n_vox
            v = vox[q]
            old = cnew[v]
            new = (f[v] + qsrc_q[q] * δ32) / (1.0f0 + lam_q[q] * δ32)
            d = abs(new - old) / max(new, old, 1.0f-30)
            d > worst && (worst = d)
            cnew[v] = new
        end
        return worst
    end
end

function _finalize_vox_dense!(f::Array{Float32, 3}, cnew::Array{Float32, 3},
                              vox::Vector{Int32}, lam_q::Vector{Float32},
                              qsrc_q::Vector{Float32}, δ32::Float32, use_threads::Bool)
    n_vox = length(vox)
    n_vox == 0 && return (0.0, 0.0)
    if use_threads
        nt = min(Threads.nthreads(), cld(n_vox, 2048))
        taken_part = zeros(Float64, nt)
        ret_part   = zeros(Float64, nt)
        Threads.@threads :static for tid in 1:nt
            q_lo = fld((tid - 1) * n_vox, nt) + 1
            q_hi = fld(tid * n_vox, nt)
            loc_t = 0.0; loc_r = 0.0
            @inbounds for q in q_lo:q_hi
                v = vox[q]
                c = cnew[v]
                loc_t += Float64(lam_q[q] * δ32 * c)
                loc_r += Float64(qsrc_q[q] * δ32)
                f[v] = c
            end
            taken_part[tid] = loc_t
            ret_part[tid]   = loc_r
        end
        return (sum(taken_part), sum(ret_part))
    else
        taken = 0.0; returned = 0.0
        @inbounds for q in 1:n_vox
            v = vox[q]
            c = cnew[v]
            taken    += Float64(lam_q[q] * δ32 * c)
            returned += Float64(qsrc_q[q] * δ32)
            f[v] = c
        end
        return (taken, returned)
    end
end

function exchange_assemble!(lam::Array{Float32, 3}, qsrc::Array{Float32, 3},
                             model::TissueModel, pl, k::Int,
                             read_scale::Float64, write_scale::Float64,
                             n_cells::Int)
    idx = model.exch_fp_idx; ptr = model.exch_fp_ptr
    @inbounds for c in 1:n_cells
        lo, hi = ptr[c], ptr[c + 1] - 1
        nfp = hi - lo + 1
        lam_v = pl.k_on * model.exch_cand[1, k, c] * read_scale * write_scale / nfp
        src_v = pl.k_off * model.exch_cand[2, k, c] * write_scale / nfp
        for q in lo:hi
            v = idx[q]
            lam[v] += Float32(lam_v)
            qsrc[v] += Float32(src_v)
        end
    end
    return nothing
end

"""
    exchange_operator!(f, lam, qsrc, model, pl, k, read_scale, write_scale,
                       n_cells, u_lo, u_hi, δ, sample, vox; u_lin_hi)
      -> (taken, returned, iters, bound, released)

Implicit Picard fixed-point operator `c⁺ = (c + σ·δ) / (1 + λ·δ)` coupling overlapping PDE voxels,
epithelial receptor trafficking, continuous sources, and saturating leukocyte uptake.
"""
function exchange_operator!(f::Array{Float32, 3}, lam::Array{Float32, 3},
                             qsrc::Array{Float32, 3}, model::TissueModel,
                             pl, k, read_scale::Float64, write_scale::Float64,
                             n_cells::Int, u_lo::Int, u_hi::Int, δ::Float64,
                             sample::Int, vox::Vector{Int32};
                             u_lin_hi::Int = u_lo - 1)
    n_vox = length(vox)
    has_exch = k !== nothing
    (n_vox == 0 && !has_exch) && return (0.0, 0.0, 0, 0.0, 0.0)

    δ32 = Float32(δ)
    lin_hi = min(u_lin_hi, u_hi)
    u_nl_lo = max(u_lo, lin_hi + 1)
    has_nl = u_nl_lo <= u_hi
    use_vox_threads = Threads.nthreads() > 1 && n_vox >= 4096

    lam_lin  = model.exch_lam_lin
    qsrc_lin = model.exch_qsrc_lin

    if !has_exch && !has_nl
        taken, returned = _direct_linear_step!(f, vox, lam_lin, qsrc_lin, δ32, use_vox_threads)
        return (taken, returned, 1, 0.0, 0.0)
    end

    cnew   = model.exch_cnew
    lam_q  = model.exch_lam_q
    qsrc_q = model.exch_qsrc_q
    u_epi  = model.exch_u_epi
    nl_q   = model.exch_nl_q
    use_static_epi = has_exch && isempty(model.exch_fp_idx)

    _copy_vox_to_cnew!(cnew, f, vox, use_vox_threads)

    k_on_rw = has_exch ? pl.k_on * read_scale * write_scale : 0.0
    k_off_w = has_exch ? pl.k_off * write_scale : 0.0

    iters = 0
    for it in 1:EXCH_MAX_ITER
        iters = it
        if has_exch
            exchange_cbar!(model, k, cnew, read_scale, n_cells)
            exchange_candidates!(model, pl, k, δ, n_cells)
            if use_static_epi
                _fill_slot_shares!(model.exch_slot_lam, model.exch_slot_src,
                                   model.exch_cand, model.exch_slots, model.epi_fp_ptr,
                                   k_on_rw, k_off_w, k, n_cells)
            end
        end

        worst = if use_static_epi && !has_nl
            _fused_static_exch_iter!(cnew, f, vox, lam_q, qsrc_q, lam_lin, qsrc_lin,
                                     u_epi, model.epi_vox_slot, model.epi_vox_ptr,
                                     model.exch_slot_lam, model.exch_slot_src,
                                     δ32, use_vox_threads)
        else
            if use_static_epi
                _assemble_static_epi!(lam_q, qsrc_q, lam_lin, qsrc_lin, u_epi,
                                      model.epi_vox_slot, model.epi_vox_ptr,
                                      model.exch_slot_lam, model.exch_slot_src,
                                      n_vox, use_vox_threads)
            elseif has_exch
                @inbounds for q in 1:n_vox
                    v = vox[q]
                    lam[v]  = lam_lin[q]
                    qsrc[v] = qsrc_lin[q]
                end
                exchange_assemble!(lam, qsrc, model, pl, k, read_scale, write_scale, n_cells)
                @inbounds for q in 1:n_vox
                    v = vox[q]
                    lam_q[q]  = lam[v];  lam[v]  = 0.0f0
                    qsrc_q[q] = qsrc[v]; qsrc[v] = 0.0f0
                end
            else
                copyto!(lam_q, lam_lin)
                copyto!(qsrc_q, qsrc_lin)
            end

            if has_nl
                @inbounds for p in u_nl_lo:u_hi
                    q = nl_q[p - u_nl_lo + 1]
                    v = vox[q]
                    kh = model.uptake_khalf[p]
                    lam_q[q]  += kh < 0.0f0 ? model.uptake_cap[p] :
                                              model.uptake_cap[p] / (kh + cnew[v])
                    qsrc_q[q] += model.uptake_src[p]
                end
            end

            _update_cnew_dense!(cnew, f, vox, lam_q, qsrc_q, δ32, use_vox_threads)
        end
        worst < Float32(EXCH_TOL) && break
    end

    taken, returned = _finalize_vox_dense!(f, cnew, vox, lam_q, qsrc_q, δ32, use_vox_threads)
    bound = 0.0; released = 0.0
    if has_exch
        bound, released = exchange_commit!(model, pl, k, δ, n_cells, sample)
    end
    return (taken, returned, iters, bound, released)
end

@inline function _commit_cell!(model::TissueModel, pl, k::Int, δ::Float64,
                               c::Int, next_sample::Int)
    @inbounds begin
        slot = model.exch_slots[c]
        R = model.exch_cand[1, k, c]; B = model.exch_cand[2, k, c]
        I = model.exch_cand[3, k, c]
        b_c = pl.k_on * model.exch_cbar[k, c] * R * δ
        u_c = pl.k_off * B * δ
        model.exch_work[1, k, c] = R
        model.exch_work[2, k, c] = B
        model.exch_work[3, k, c] = I
        model.ode_matrix[pl.i_free, slot]  = R
        model.ode_matrix[pl.i_bound, slot] = B
        model.ode_matrix[pl.i_int, slot]   = I
        if pl.i_empty != 0
            e_val = model.exch_cand[6, k, c]
            model.exch_work[6, k, c] = e_val
            model.ode_matrix[pl.i_empty, slot] = e_val
        end
        if pl.has_platform
            c4 = model.exch_cand[4, k, c]
            c5 = model.exch_cand[5, k, c]
            model.exch_work[4, k, c] = c4
            model.exch_work[5, k, c] = c5
            model.ode_matrix[pl.i_c1, slot]   = c4
            model.ode_matrix[pl.i_c1ub, slot] = c5
        end
        record_trace!(model, pl, k, c, slot, next_sample)
        return (b_c, u_c)
    end
end

function exchange_commit!(model::TissueModel, pl, k::Int, δ::Float64,
                           n_cells::Int, sample::Int)
    n_cells == 0 && return (0.0, 0.0)
    next_sample = sample + 1
    if Threads.nthreads() > 1 && n_cells >= 1024
        nt = min(Threads.nthreads(), cld(n_cells, 512))
        bind_part = zeros(Float64, nt)
        unb_part  = zeros(Float64, nt)
        Threads.@threads :static for tid in 1:nt
            c_lo = fld((tid - 1) * n_cells, nt) + 1
            c_hi = fld(tid * n_cells, nt)
            lb = 0.0; lu = 0.0
            for c in c_lo:c_hi
                b_c, u_c = _commit_cell!(model, pl, k, δ, c, next_sample)
                lb += b_c; lu += u_c
            end
            bind_part[tid] = lb
            unb_part[tid]  = lu
        end
        return (sum(bind_part), sum(unb_part))
    else
        bind_tot = 0.0; unb_tot = 0.0
        for c in 1:n_cells
            b_c, u_c = _commit_cell!(model, pl, k, δ, c, next_sample)
            bind_tot += b_c; unb_tot += u_c
        end
        return (bind_tot, unb_tot)
    end
end

@inline function record_trace!(model::TissueModel, pl, k::Int, c::Int,
                                slot::Integer, sample::Int)
    sample <= size(model.exch_traj, 4) || return nothing
    B = model.exch_work[2, k, c]
    @inbounds begin
        model.exch_traj[TRAJ_BOUND, k, c, sample] = Float32(B)
        model.exch_traj[TRAJ_INT, k, c, sample] = Float32(model.exch_work[3, k, c])
        model.exch_traj[TRAJ_UPTAKE, k, c, sample] = Float32(pl.k_int * B)
        if pl.has_platform
            model.exch_traj[TRAJ_RECRUIT, k, c, sample] =
                Float32(pl.k_recruit * model.ode_matrix[pl.i_ripk1, slot] * B)
            model.exch_traj[TRAJ_C1, k, c, sample] = Float32(model.exch_work[4, k, c])
            model.exch_traj[TRAJ_C1UB, k, c, sample] = Float32(model.exch_work[5, k, c])
        end
    end
    return nothing
end

"""Return a `ReceptorTrace` view over substep receptor checkpoints for `slot`."""
@inline function cell_traces(model::TissueModel, slot::Integer, dt_sub::Float64)
    c = model.exch_of_slot[slot]
    c == 0 && return nothing
    return ReceptorTrace(view(model.exch_traj, :, :, Int(c), :),
                         1.0 / dt_sub, size(model.exch_traj, 4))
end

# ==============================================================================
# 4. Constitutive and inducible epithelial cytokine and DAMP secretion
# ==============================================================================

"""
    secrete_epithelial_cytokines!(model, idx, q, qs)

Queue constitutive and inducible secretion of `IFN_I`, `IFN_III`, `CCL2`, `CXCL8`,
`CXCL10`, and ROS-driven active `DAMP` release from viable epithelial cells.
"""
function secrete_epithelial_cytokines!(model::TissueModel, idx, q, qs)
    fno = (IFN_I = findfirst(==(:IFN_I), keys(model.pde_fields)),
           IFN_III = findfirst(==(:IFN_III), keys(model.pde_fields)),
           CCL2 = findfirst(==(:CCL2), keys(model.pde_fields)),
           CXCL8 = findfirst(==(:CXCL8), keys(model.pde_fields)),
           CXCL10 = findfirst(==(:CXCL10), keys(model.pde_fields)),
           DAMP = findfirst(==(:DAMP), keys(model.pde_fields)))
    conc_boost_factor = Float32(cytoplasm_to_interstitial(Float64(model.phi_porosity)))
    mass_rescale = Float32(model.subvoxels_per_cell)

    gain = conc_boost_factor * mass_rescale
    dt_step = Float32(model.dt_abm)
    kr_cxcl8  = Float32(q.k_cxcl8_epi_rel)
    dec_cxcl8 = exp(-kr_cxcl8 * dt_step)
    kr_ccl2   = Float32(q.k_ccl2_epi_rel)
    dec_ccl2  = exp(-kr_ccl2 * dt_step)
    fp_idx = model.epi_fp_idx
    fp_ptr = model.epi_fp_ptr

    @inbounds for agent in model.epi_agents
        agent.life == Alive || continue
        slot  = Int(agent.ode_slot)
        fp_lo = fp_ptr[slot]
        fp_hi = fp_ptr[slot + 1] - Int32(1)

        aNFkB_val = agent.solve_ode ? model.ode_matrix[idx.aNFkB, slot] : 0.0

        prod_cxcl8 = Float32(q.s_cxcl8_epi_basal +
                             q.k_cxcl8_epi_sec_nfkb * aNFkB_val)
        tgt_cxcl8  = prod_cxcl8 / kr_cxcl8
        was        = agent.cxcl8_store
        agent.cxcl8_store = tgt_cxcl8 + (was - tgt_cxcl8) * dec_cxcl8
        deposit_rate_csr!(model, fno.CXCL8, fp_idx, fp_lo, fp_hi,
                          (prod_cxcl8 - (agent.cxcl8_store - was) / dt_step) * gain)

        prod_ccl2 = Float32(q.s_ccl2_epi_basal +
                            q.k_ccl2_epi_sec_nfkb * aNFkB_val)
        tgt_ccl2  = prod_ccl2 / kr_ccl2
        was       = agent.ccl2_store
        agent.ccl2_store = tgt_ccl2 + (was - tgt_ccl2) * dec_ccl2
        deposit_rate_csr!(model, fno.CCL2, fp_idx, fp_lo, fp_hi,
                          (prod_ccl2 - (agent.ccl2_store - was) / dt_step) * gain)

        if !agent.solve_ode
            deposit_rate_csr!(model, fno.IFN_I,   fp_idx, fp_lo, fp_hi,
                              Float32(q.s_ifn_i_epi_basal * gain))
            deposit_rate_csr!(model, fno.IFN_III, fp_idx, fp_lo, fp_hi,
                              Float32(q.s_ifn_iii_epi_basal * gain))
            continue
        end

        aSTING_val = model.ode_matrix[idx.aSTING, slot]

        # --- Active non-lytic DAMP release under severe oxidative stress ---
        ros_val = model.ode_matrix[idx.ROS, slot]
        k_sec   = Float32(q.k_damp_epi_sec_ros *
                          hill(ros_val, q.K50_damp_sec_ros, qs.n_ros_damp))
        if k_sec > 0.0f0 && agent.damp_store > 0.0f0
            was_h = agent.damp_store
            agent.damp_store = was_h * exp(-k_sec * dt_step)
            deposit_rate_csr!(model, fno.DAMP, fp_idx, fp_lo, fp_hi,
                              (was_h - agent.damp_store) / dt_step * gain)
        end

        # --- Type I and type III interferon secretion (`aSTING + aMDA5`) ---
        aMDA5_val = model.ode_matrix[idx.aMDA5, slot]
        ifn_drive = aSTING_val + aMDA5_val

        prod_ifn1 = q.s_ifn_i_epi_basal + q.k_ifn_i_epi_sec * ifn_drive
        prod_ifn3 = q.s_ifn_iii_epi_basal + q.k_ifn_iii_epi_sec * ifn_drive
        if prod_ifn1 > 0.0
            deposit_rate_csr!(model, fno.IFN_I,   fp_idx, fp_lo, fp_hi, Float32(prod_ifn1 * gain))
        end
        if prod_ifn3 > 0.0
            deposit_rate_csr!(model, fno.IFN_III, fp_idx, fp_lo, fp_hi, Float32(prod_ifn3 * gain))
        end

        # --- CXCL10 secretion (ISRE + NF-κB + cooperative synergy) ---
        isre_drive = q.k_cxcl10_epi_sec_isgf3 * model.ode_matrix[idx.aISGF3, slot] +
                     q.k_cxcl10_epi_sec_irf1  * model.ode_matrix[idx.IRF1, slot] +
                     q.k_cxcl10_epi_sec_amda5 * aMDA5_val
        prod_cxcl10 = q.k_cxcl10_epi_sec_nfkb * aNFkB_val +
                      isre_drive +
                      q.k_cxcl10_coop_nfkb * aNFkB_val * isre_drive
        if prod_cxcl10 > 0.0
            deposit_rate_csr!(model, fno.CXCL10, fp_idx, fp_lo, fp_hi,
                              Float32(prod_cxcl10 * gain))
        end
    end

    return nothing
end
