# tissue3d_renderer.jl — Standalone multithreaded 3D ray-caster and volumetric PDE renderer in pure Julia
# (zero external graphics/GPU/X11 dependencies; full native 207x207x104 PDE grid without downsampling).
#
# Visual palette and lighting strictly follow scientific_visual_style.yaml (Paul Tol Muted).
#
#

module Tissue3DRenderer

using Base.Threads: @threads, nthreads
const _CodecZlib = Base.require(Base.PkgId(Base.UUID("944b1d66-785c-5afd-91f1-9de20f533193"), "CodecZlib"))
using StaticArrays: SVector, @SVector
using LinearAlgebra: norm, dot, cross

export Camera3D, StudioRig, ColorStop, SpherePrim,
       default_hero_camera, default_studio_rig,
       CMAP_VIRUS_WINE, CMAP_IFN3_TEAL, CMAP_IFN1_INDIGO, CMAP_DAMP_AMBER,
       CMAP_CXCL10_CYAN, CMAP_TNF_PURPLE, CMAP_CXCL8_GREEN, CMAP_IFNG_OLIVE,
       CMAP_CELL_ISG,
       sample_cmap, render_cells_rgba!, render_field_rgba!,
       composite_on_white, save_rgba_png

# ---------------------------------------------------------------------------
# 1. Color Primitives and Paul Tol Muted Colormaps
# ---------------------------------------------------------------------------

const RGBf = SVector{3, Float32}

@inline function hex_rgb(s::AbstractString)::RGBf
    h = startswith(s, "#") ? SubString(s, 2) : SubString(s, 1)
    r = parse(UInt8, SubString(h, 1, 2); base = 16) / 255.0f0
    g = parse(UInt8, SubString(h, 3, 4); base = 16) / 255.0f0
    b = parse(UInt8, SubString(h, 5, 6); base = 16) / 255.0f0
    return RGBf(r, g, b)
end

struct ColorStop
    pos::Float32
    col::RGBf
end

@inline function sample_cmap(stops::NTuple{N, ColorStop}, x::Float32)::RGBf where {N}
    t = clamp(x, 0.0f0, 1.0f0)
    t <= stops[1].pos && return stops[1].col
    @inbounds for i in 1:(N - 1)
        s0 = stops[i]
        s1 = stops[i + 1]
        if t <= s1.pos
            u = (t - s0.pos) / max(s1.pos - s0.pos, 1.0f-6)
            return s0.col + u * (s1.col - s0.col)
        end
    end
    return stops[N].col
end

# Canonical architectural tokens (scientific_visual_style.yaml)
const COL_GLASS_FILL  = hex_rgb("#88CCEE")
const COL_GRID_MAJOR  = hex_rgb("#4E88B8")
const COL_GRID_MICRO  = hex_rgb("#6BA3CF")
const COL_BOX_OUTLINE = hex_rgb("#356896")
const COL_BASAL_LINE  = hex_rgb("#44749E")

# Epithelial states and regulated cell death execution modes (Paul Tol Muted)
const COL_EPI_REST_COOL = hex_rgb("#CFE1EE")
const COL_EPI_REST_BASE = hex_rgb("#DCE5EE")
const COL_EPI_REST_WARM = hex_rgb("#E5E4EC")
const COL_EPI_INF_EARLY = hex_rgb("#E6A1AE")   # Early viral RNA replication (light Tol rose)
const COL_EPI_INF_PEAK  = hex_rgb("#CC6677")   # Peak viral RNA replication (Tol rose)
const COL_DEATH_APOP    = hex_rgb("#332288")   # Apoptosis (Tol indigo)
const COL_DEATH_NECRO   = hex_rgb("#882255")   # Necroptosis (Tol wine)
const COL_DEATH_PYRO    = hex_rgb("#AA4499")   # Pyroptosis (Tol purple)
const COL_DEATH_SECNEC  = hex_rgb("#9E3B6C")   # Secondary necrosis

# Innate leukocyte populations (Paul Tol Muted + neutral slate/graphite)
const COL_MAC_REST      = hex_rgb("#7D8B9B")   # Resting/patrolling macrophage (slate)
const COL_MAC_ACT       = hex_rgb("#232A35")   # Activated pro-inflammatory / phagocytosing macrophage (graphite)
const COL_NK_REST       = hex_rgb("#999933")   # Resting unlicensed NK cell (Tol olive)
const COL_NK_ACT        = hex_rgb("#DDCC77")   # IL-12/18-licensed cytotoxic NK cell (Tol sand)
const COL_NEU_REST      = hex_rgb("#5CA876")   # Infiltrating neutrophil (light Tol green)
const COL_NEU_ACT       = hex_rgb("#117733")   # Activated / NETosing neutrophil (Tol green)
const COL_NEU_NET_HALO  = hex_rgb("#DDCC77")   # Translucent chromatin NET halo (Tol sand)

# Intracellular ISGF3 antiviral protection gradient across epithelial cells
const CMAP_CELL_ISG = (
    ColorStop(0.00f0, hex_rgb("#DCE5EE")),
    ColorStop(0.24f0, hex_rgb("#88CCEE")),
    ColorStop(0.60f0, hex_rgb("#5BB9B0")),
    ColorStop(1.00f0, hex_rgb("#44AA99")),
)

# Sequential 3D PDE colormaps within the Paul Tol Muted family
const CMAP_VIRUS_WINE = (
    ColorStop(0.00f0, hex_rgb("#F7DCE3")),
    ColorStop(0.28f0, hex_rgb("#E7A3B3")),
    ColorStop(0.56f0, hex_rgb("#CC6677")),
    ColorStop(0.82f0, hex_rgb("#882255")),
    ColorStop(1.00f0, hex_rgb("#5C1238")),
)

const CMAP_IFN3_TEAL = (
    ColorStop(0.00f0, hex_rgb("#DCF3F5")),
    ColorStop(0.30f0, hex_rgb("#9ADAD6")),
    ColorStop(0.62f0, hex_rgb("#44AA99")),
    ColorStop(0.86f0, hex_rgb("#267E72")),
    ColorStop(1.00f0, hex_rgb("#13534B")),
)

const CMAP_IFN1_INDIGO = (
    ColorStop(0.00f0, hex_rgb("#DDE0F5")),
    ColorStop(0.26f0, hex_rgb("#969EDB")),
    ColorStop(0.55f0, hex_rgb("#5448A2")),
    ColorStop(0.82f0, hex_rgb("#332288")),
    ColorStop(1.00f0, hex_rgb("#1C1054")),
)

const CMAP_DAMP_AMBER = (
    ColorStop(0.00f0, hex_rgb("#FAF0C8")),
    ColorStop(0.28f0, hex_rgb("#DDCC77")),
    ColorStop(0.58f0, hex_rgb("#C99A2E")),
    ColorStop(0.84f0, hex_rgb("#9E6414")),
    ColorStop(1.00f0, hex_rgb("#6E3608")),
)

const CMAP_CXCL10_CYAN = (
    ColorStop(0.00f0, hex_rgb("#E3F4FC")),
    ColorStop(0.30f0, hex_rgb("#88CCEE")),
    ColorStop(0.62f0, hex_rgb("#499EC9")),
    ColorStop(0.86f0, hex_rgb("#266E9A")),
    ColorStop(1.00f0, hex_rgb("#154566")),
)

const CMAP_TNF_PURPLE = (
    ColorStop(0.00f0, hex_rgb("#F5E2F1")),
    ColorStop(0.28f0, hex_rgb("#D48DC8")),
    ColorStop(0.60f0, hex_rgb("#AA4499")),
    ColorStop(0.85f0, hex_rgb("#7C266E")),
    ColorStop(1.00f0, hex_rgb("#4F1246")),
)

const CMAP_CXCL8_GREEN = (
    ColorStop(0.00f0, hex_rgb("#DFF2E4")),
    ColorStop(0.30f0, hex_rgb("#7CC292")),
    ColorStop(0.62f0, hex_rgb("#2E8F4E")),
    ColorStop(0.86f0, hex_rgb("#117733")),
    ColorStop(1.00f0, hex_rgb("#09471D")),
)

const CMAP_IFNG_OLIVE = (
    ColorStop(0.00f0, hex_rgb("#F4F4D8")),
    ColorStop(0.30f0, hex_rgb("#CECE79")),
    ColorStop(0.62f0, hex_rgb("#999933")),
    ColorStop(0.86f0, hex_rgb("#6E6E1E")),
    ColorStop(1.00f0, hex_rgb("#47470F")),
)

# ---------------------------------------------------------------------------
# 2. Perspective Camera and Four-Point Studio Lighting Rig
# ---------------------------------------------------------------------------

struct Camera3D
    eye::SVector{3, Float32}
    fwd::SVector{3, Float32}
    right::SVector{3, Float32}
    up::SVector{3, Float32}
    tan_half_x::Float32
    tan_half_y::Float32
    width::Int
    height::Int
end

function Camera3D(;
    pos::NTuple{3, Real},
    focal::NTuple{3, Real},
    view_up::NTuple{3, Real},
    fov_y_deg::Real = 29.0,
    width::Int = 1920,
    height::Int = 1360,
)
    eye_d = SVector{3, Float64}(Float64(pos[1]), Float64(pos[2]), Float64(pos[3]))
    foc_d = SVector{3, Float64}(Float64(focal[1]), Float64(focal[2]), Float64(focal[3]))
    vup_d = SVector{3, Float64}(Float64(view_up[1]), Float64(view_up[2]), Float64(view_up[3]))

    f = (foc_d - eye_d) / norm(foc_d - eye_d)
    r = cross(f, vup_d)
    r = r / norm(r)
    u = cross(r, f)

    ty = tan(0.5 * deg2rad(Float64(fov_y_deg)))
    tx = ty * (Float64(width) / Float64(height))
    return Camera3D(
        SVector{3, Float32}(eye_d),
        SVector{3, Float32}(f),
        SVector{3, Float32}(r),
        SVector{3, Float32}(u),
        Float32(tx),
        Float32(ty),
        width,
        height,
    )
end

"""Balanced perspective camera framing the 800x800x400 um^3 mucosal block."""
function default_hero_camera(;
    width::Int = 1920,
    height::Int = 1360,
    zoom_out::Real = 1.18,
    focal_z::Real = 248.0,
    level_horizon::Bool = true,
)
    pos0 = SVector(1501.440613927912, -623.153307353818, 788.4363764234068)
    foc0 = SVector(458.18874485699934, 367.3242432469161, 297.5394835467357)
    vup0 = (-0.3383845635259102, 0.10694306523502467, 0.9349112620808012)
    # level_horizon = true enforces strictly vertical architectural edges
    # while preserving viewing azimuth and elevation.
    vup  = level_horizon ? (0.0, 0.0, 1.0) : vup0
    # Adjusting focal_z shifts vertical framing cleanly without changing camera angle.
    
    foc  = SVector(432.0, 384.0, Float64(focal_z))
    pos  = foc + (pos0 - foc0) * Float64(zoom_out)
    return Camera3D(;
        pos = (pos[1], pos[2], pos[3]),
        focal = (foc[1], foc[2], foc[3]),
        view_up = vup,
        fov_y_deg = 29.0,
        width = width,
        height = height,
    )
end

@inline function camera_ray_dir(cam::Camera3D, px::Float32, py::Float32)::SVector{3, Float32}
    ndc_x = (2.0f0 * px / Float32(cam.width) - 1.0f0) * cam.tan_half_x
    ndc_y = (1.0f0 - 2.0f0 * py / Float32(cam.height)) * cam.tan_half_y
    d = cam.fwd + ndc_x * cam.right + ndc_y * cam.up
    return d / sqrt(dot(d, d))
end

struct DirLight
    dir::SVector{3, Float32}   # Unit direction toward light source
    col::RGBf
    intensity::Float32
end

struct StudioRig
    lights::NTuple{4, DirLight}
end

function default_studio_rig()
    target = SVector(400.0f0, 400.0f0, 220.0f0)
    mk(p, hex, inten) = begin
        v = p - target
        DirLight(v / sqrt(dot(v, v)), hex_rgb(hex), Float32(inten))
    end
    return StudioRig((
        mk(SVector(1300.0f0, -1100.0f0, 1250.0f0), "#FFFFFF", 0.86f0),
        mk(SVector(-800.0f0,  -400.0f0,  750.0f0), "#F5F8FC", 0.56f0),
        mk(SVector(-250.0f0,  1450.0f0,  950.0f0), "#FFFDF9", 0.42f0),
        mk(SVector( 900.0f0,  -800.0f0, -450.0f0), "#F9F7F4", 0.34f0),
    ))
end

# ---------------------------------------------------------------------------
# 3. Tile-Based Analytic Sphere Ray-Caster (Epithelial & Leukocyte Agents)
# ---------------------------------------------------------------------------

struct SpherePrim
    center::SVector{3, Float32}
    radius::Float32
    col::RGBf
    alpha::Float32
    ambient::Float32
    diffuse::Float32
    specular::Float32
    spec_pow::Float32
end

struct ProjectedSphere
    prim_idx::Int32
    z_cam::Float32
    min_x::Int32
    max_x::Int32
    min_y::Int32
    max_y::Int32
end

@inline function shade_sphere(
    prim::SpherePrim,
    nrm::SVector{3, Float32},
    view_dir::SVector{3, Float32},
    rig::StudioRig,
)::RGBf
    ndotv = max(0.0f0, dot(nrm, view_dir))
    # Gentle equatorial rim shading separating densely packed neighboring cells
    ao = 0.78f0 + 0.22f0 * sqrt(ndotv)
    acc = prim.col * (prim.ambient * ao)
    spec_acc = RGBf(0.0f0, 0.0f0, 0.0f0)

    @inbounds for i in 1:4
        lt = rig.lights[i]
        ndotl = max(0.0f0, dot(nrm, lt.dir))
        if ndotl > 0.0f0
            diff_c = (prim.diffuse * lt.intensity * ndotl * ao) * (prim.col .* lt.col)
            h = lt.dir + view_dir
            inv_h = 1.0f0 / max(sqrt(dot(h, h)), 1.0f-6)
            ndoth = max(0.0f0, dot(nrm, h * inv_h))
            sp = (prim.specular * lt.intensity) * (ndoth ^ prim.spec_pow)
            acc += diff_c
            spec_acc += sp * lt.col
        end
    end

    # Grazing Fresnel highlight on translucent uninfected cells
    if prim.alpha < 0.75f0
        fres = 0.09f0 * (max(0.0f0, 1.0f0 - ndotv) ^ 2.4f0)
        spec_acc += RGBf(fres, fres * 1.02f0, fres * 1.05f0)
    end
    res = acc + spec_acc
    return RGBf(clamp(res[1], 0.0f0, 1.0f0), clamp(res[2], 0.0f0, 1.0f0), clamp(res[3], 0.0f0, 1.0f0))
end

@inline function trace_sphere_sample(
    prim::SpherePrim,
    eye::SVector{3, Float32},
    dir::SVector{3, Float32},
    rig::StudioRig,
)::Tuple{Bool, RGBf, Float32}
    oc = eye - prim.center
    b = dot(oc, dir)
    c = dot(oc, oc) - prim.radius * prim.radius
    disc = b * b - c
    disc <= 0.0f0 && return (false, RGBf(0.0f0, 0.0f0, 0.0f0), 0.0f0)
    t = -b - sqrt(disc)
    t <= 0.0f0 && return (false, RGBf(0.0f0, 0.0f0, 0.0f0), 0.0f0)
    hit = eye + t * dir
    nrm = (hit - prim.center) / prim.radius
    col = shade_sphere(prim, nrm, -dir, rig)
    return (true, col, prim.alpha)
end

const SUBPIX_2X2 = (
    (0.25f0, 0.25f0),
    (0.75f0, 0.25f0),
    (0.25f0, 0.75f0),
    (0.75f0, 0.75f0),
)

"""
    render_cells_rgba!(img, prims, cam, rig; draw_wireframe=true, domain=(800,800,400), cut_xy=(400,400), stroma_h=270)

Multithreaded tile-based analytic sphere ray-caster with exact front-to-back depth sorting
and adaptive 2x2 subpixel silhouette supersampling into straight-alpha UInt8 RGBA (4, width, height).
"""
function render_cells_rgba!(
    img::Array{UInt8, 3},
    prims::Vector{SpherePrim},
    cam::Camera3D,
    rig::StudioRig;
    draw_wireframe::Bool = true,
    domain::NTuple{3, Real} = (800.0, 800.0, 400.0),
    cut_xy::NTuple{2, Real} = (400.0, 400.0),
    stroma_h::Real = 270.0,
)
    W, H = cam.width, cam.height
    @assert size(img) == (4, W, H)
    fill!(img, 0x00)

    n_p = length(prims)
    proj = Vector{ProjectedSphere}(undef, 0)
    sizehint!(proj, n_p)

    half_w = 0.5f0 * Float32(W)
    half_h = 0.5f0 * Float32(H)

    @inbounds for idx in 1:n_p
        pr = prims[idx]
        pr.alpha <= 0.002f0 && continue
        rel = pr.center - cam.eye
        zc = dot(rel, cam.fwd)
        zc <= pr.radius + 1.0f0 && continue
        xc = dot(rel, cam.right)
        yc = dot(rel, cam.up)

        # Conservative screen-space bounding box of projected sphere
        denom_z = sqrt(max(zc * zc - pr.radius * pr.radius, 1.0f0))
        rx_ndc = (pr.radius / denom_z) * sqrt(1.0f0 + (xc / zc)^2) / cam.tan_half_x
        ry_ndc = (pr.radius / denom_z) * sqrt(1.0f0 + (yc / zc)^2) / cam.tan_half_y

        cx_px = half_w * (1.0f0 + xc / (zc * cam.tan_half_x))
        cy_px = half_h * (1.0f0 - yc / (zc * cam.tan_half_y))
        rx_px = half_w * rx_ndc + 2.0f0
        ry_px = half_h * ry_ndc + 2.0f0

        x0 = max(1, floor(Int, cx_px - rx_px))
        x1 = min(W, ceil(Int,  cx_px + rx_px))
        y0 = max(1, floor(Int, cy_px - ry_px))
        y1 = min(H, ceil(Int,  cy_px + ry_px))
        (x0 <= x1 && y0 <= y1) || continue

        push!(proj, ProjectedSphere(Int32(idx), zc - pr.radius, Int32(x0), Int32(x1), Int32(y0), Int32(y1)))
    end

    sort!(proj; by = s -> s.z_cam)

    TILE = 32
    ntx = cld(W, TILE)
    nty = cld(H, TILE)
    ntiles = ntx * nty
    tile_lists = [Int32[] for _ in 1:ntiles]

    @inbounds for (p_ord, ps) in enumerate(proj)
        tx0 = fld(Int(ps.min_x) - 1, TILE) + 1
        tx1 = fld(Int(ps.max_x) - 1, TILE) + 1
        ty0 = fld(Int(ps.min_y) - 1, TILE) + 1
        ty1 = fld(Int(ps.max_y) - 1, TILE) + 1
        for ty in ty0:ty1, tx in tx0:tx1
            push!(tile_lists[(ty - 1) * ntx + tx], Int32(p_ord))
        end
    end

    @threads for tid in 1:ntiles
        lst = tile_lists[tid]
        isempty(lst) && continue
        ty = fld(tid - 1, ntx) + 1
        tx = mod(tid - 1, ntx) + 1
        x_lo = (tx - 1) * TILE + 1
        x_hi = min(W, tx * TILE)
        y_lo = (ty - 1) * TILE + 1
        y_hi = min(H, ty * TILE)

        @inbounds for py in y_lo:y_hi
            py_c = Float32(py) - 0.5f0
            for px in x_lo:x_hi
                px_c = Float32(px) - 0.5f0
                dir_c = camera_ray_dir(cam, px_c, py_c)
                # Approximate single-pixel angular footprint for silhouette SSAA detection
                ang_px = 2.0f0 * cam.tan_half_y / Float32(H)

                r_acc = 0.0f0
                g_acc = 0.0f0
                b_acc = 0.0f0
                trans = 1.0f0

                for p_ord in lst
                    ps = proj[p_ord]
                    (px < ps.min_x || px > ps.max_x || py < ps.min_y || py > ps.max_y) && continue
                    pr = prims[ps.prim_idx]

                    oc = cam.eye - pr.center
                    b_val = dot(oc, dir_c)
                    c_val = dot(oc, oc) - pr.radius * pr.radius
                    disc = b_val * b_val - c_val
                    # Silhouette antialiasing band (~1.4 px) around sphere tangent
                    dist_approx = max(-b_val, 1.0f0)
                    band = 2.8f0 * pr.radius * dist_approx * ang_px

                    if disc < -band
                        continue
                    elseif disc > band
                        # Interior ray: single analytic intersection
                        t_hit = -b_val - sqrt(disc)
                        t_hit <= 0.0f0 && continue
                        hit = cam.eye + t_hit * dir_c
                        nrm = (hit - pr.center) / pr.radius
                        col = shade_sphere(pr, nrm, -dir_c, rig)
                        a = pr.alpha
                        w = trans * a
                        r_acc += w * col[1]
                        g_acc += w * col[2]
                        b_acc += w * col[3]
                        trans *= (1.0f0 - a)
                    else
                        # Silhouette edge: exact 2x2 subpixel supersampling
                        sr = 0.0f0; sg = 0.0f0; sb = 0.0f0; sa = 0.0f0
                        for (ox, oy) in SUBPIX_2X2
                            d_sub = camera_ray_dir(cam, Float32(px - 1) + ox, Float32(py - 1) + oy)
                            ok, col_s, a_s = trace_sphere_sample(pr, cam.eye, d_sub, rig)
                            if ok
                                sr += col_s[1] * a_s
                                sg += col_s[2] * a_s
                                sb += col_s[3] * a_s
                                sa += a_s
                            end
                        end
                        a_eff = 0.25f0 * sa
                        if a_eff > 0.001f0
                            inv_sa = 1.0f0 / sa
                            w = trans * a_eff
                            r_acc += w * (sr * inv_sa)
                            g_acc += w * (sg * inv_sa)
                            b_acc += w * (sb * inv_sa)
                            trans *= (1.0f0 - a_eff)
                        end
                    end

                    trans < 0.004f0 && break
                end

                alpha_out = 1.0f0 - trans
                if alpha_out > 0.002f0
                    inv_a = 1.0f0 / alpha_out
                    img[1, px, py] = round(UInt8, clamp(r_acc * inv_a, 0.0f0, 1.0f0) * 255.0f0)
                    img[2, px, py] = round(UInt8, clamp(g_acc * inv_a, 0.0f0, 1.0f0) * 255.0f0)
                    img[3, px, py] = round(UInt8, clamp(b_acc * inv_a, 0.0f0, 1.0f0) * 255.0f0)
                    img[4, px, py] = round(UInt8, clamp(alpha_out, 0.0f0, 1.0f0) * 255.0f0)
                end
            end
        end
    end

    if draw_wireframe
        draw_architectural_edges!(img, cam; domain = domain, cut_xy = cut_xy, stroma_h = stroma_h, subtle = true)
    end
    return img
end

# ---------------------------------------------------------------------------
# 4. Antialiased Architectural Wireframe (800x800x400 um^3 L-Cutaway & z = 270 um Basement Membrane)
# ---------------------------------------------------------------------------

@inline function project_point(cam::Camera3D, p::SVector{3, Float32})::Tuple{Bool, Float32, Float32}
    rel = p - cam.eye
    zc = dot(rel, cam.fwd)
    zc <= 1.0f0 && return (false, 0.0f0, 0.0f0)
    xc = dot(rel, cam.right)
    yc = dot(rel, cam.up)
    px = 0.5f0 * Float32(cam.width) * (1.0f0 + xc / (zc * cam.tan_half_x))
    py = 0.5f0 * Float32(cam.height) * (1.0f0 - yc / (zc * cam.tan_half_y))
    return (true, px, py)
end

function blend_pixel_over!(img::Array{UInt8, 3}, px::Int, py::Int, col::RGBf, a_src::Float32; behind::Bool = false)
    (1 <= px <= size(img, 2) && 1 <= py <= size(img, 3)) || return nothing
    a_src <= 0.002f0 && return nothing
    @inbounds begin
        r_d = img[1, px, py] / 255.0f0
        g_d = img[2, px, py] / 255.0f0
        b_d = img[3, px, py] / 255.0f0
        a_d = img[4, px, py] / 255.0f0
        if behind
            # Composite behind foreground cells (visible on background and through translucent epithelium)
            a_out = a_d + (1.0f0 - a_d) * a_src
            a_out <= 0.002f0 && return nothing
            r_out = (r_d * a_d + col[1] * a_src * (1.0f0 - a_d)) / a_out
            g_out = (g_d * a_d + col[2] * a_src * (1.0f0 - a_d)) / a_out
            b_out = (b_d * a_d + col[3] * a_src * (1.0f0 - a_d)) / a_out
        else
            a_out = a_src + a_d * (1.0f0 - a_src)
            a_out <= 0.002f0 && return nothing
            r_out = (col[1] * a_src + r_d * a_d * (1.0f0 - a_src)) / a_out
            g_out = (col[2] * a_src + g_d * a_d * (1.0f0 - a_src)) / a_out
            b_out = (col[3] * a_src + b_d * a_d * (1.0f0 - a_src)) / a_out
        end
        img[1, px, py] = round(UInt8, clamp(r_out, 0.0f0, 1.0f0) * 255.0f0)
        img[2, px, py] = round(UInt8, clamp(g_out, 0.0f0, 1.0f0) * 255.0f0)
        img[3, px, py] = round(UInt8, clamp(b_out, 0.0f0, 1.0f0) * 255.0f0)
        img[4, px, py] = round(UInt8, clamp(a_out, 0.0f0, 1.0f0) * 255.0f0)
    end
    return nothing
end

function draw_segment_3d!(
    img::Array{UInt8, 3},
    cam::Camera3D,
    p0::SVector{3, Float32},
    p1::SVector{3, Float32},
    col::RGBf,
    alpha::Float32,
    half_width_px::Float32;
    behind::Bool = false,
    dashed::Bool = false,
)
    ok0, x0, y0 = project_point(cam, p0)
    ok1, x1, y1 = project_point(cam, p1)
    (ok0 && ok1) || return nothing

    dx = x1 - x0
    dy = y1 - y0
    len = hypot(dx, dy)
    len < 0.5f0 && return nothing

    pad = ceil(Int, half_width_px + 1.5f0)
    ix0 = max(1, floor(Int, min(x0, x1)) - pad)
    ix1 = min(cam.width, ceil(Int, max(x0, x1)) + pad)
    iy0 = max(1, floor(Int, min(y0, y1)) - pad)
    iy1 = min(cam.height, ceil(Int, max(y0, y1)) + pad)

    inv_l2 = 1.0f0 / (len * len)
    for py in iy0:iy1, px in ix0:ix1
        fx = Float32(px) - 0.5f0
        fy = Float32(py) - 0.5f0
        t = clamp(((fx - x0) * dx + (fy - y0) * dy) * inv_l2, 0.0f0, 1.0f0)
        if dashed
            s_px = t * len
            mod(s_px, 11.0f0) > 6.5f0 && continue
        end
        qx = x0 + t * dx
        qy = y0 + t * dy
        d = hypot(fx - qx, fy - qy)
        cov = clamp(half_width_px + 0.65f0 - d, 0.0f0, 1.0f0)
        cov > 0.0f0 && blend_pixel_over!(img, px, py, col, alpha * cov; behind = behind)
    end
    return nothing
end

function draw_architectural_edges!(
    img::Array{UInt8, 3},
    cam::Camera3D;
    domain::NTuple{3, Real} = (800.0, 800.0, 400.0),
    cut_xy::NTuple{2, Real} = (400.0, 400.0),
    stroma_h::Real = 270.0,
    subtle::Bool = false,
)
    Lx, Ly, Lz = Float32.(domain)
    Cx, Cy = Float32.(cut_xy)
    Zs = Float32(stroma_h)

    # Outer perimeter of L-cutaway domain [0,Lx]x[0,Ly]x[0,Lz] \ ([Cx,Lx]x[0,Cy]x[0,Lz])
    verts_xy = (
        (0.0f0, 0.0f0),
        (Cx,    0.0f0),
        (Cx,    Cy),
        (Lx,    Cy),
        (Lx,    Ly),
        (0.0f0, Ly),
    )
    a_main  = subtle ? 0.24f0 : 0.55f0
    a_basal = subtle ? 0.28f0 : 0.46f0
    hw_main = subtle ? 0.65f0 : 0.85f0

    for i in 1:6
        j = i == 6 ? 1 : i + 1
        x0, y0 = verts_xy[i]
        x1, y1 = verts_xy[j]
        # Rear edges lie behind the tissue volume
        is_back_floor = (i >= 5)
        is_back_post  = (i == 6)
        draw_segment_3d!(img, cam, SVector(x0, y0, 0.0f0), SVector(x1, y1, 0.0f0), COL_BOX_OUTLINE,
                         a_main * (is_back_floor ? 0.34f0 : 0.72f0), hw_main; behind = (subtle || is_back_floor))
        draw_segment_3d!(img, cam, SVector(x0, y0, Lz),    SVector(x1, y1, Lz),    COL_BOX_OUTLINE,
                         a_main, hw_main; behind = subtle)
        draw_segment_3d!(img, cam, SVector(x0, y0, 0.0f0), SVector(x0, y0, Lz),    COL_BOX_OUTLINE,
                         a_main * (is_back_post ? 0.34f0 : 0.85f0), hw_main; behind = (subtle || is_back_post))
    end

    # Closed 6-edge dashed perimeter marking the epithelial-stromal basement membrane at z = 270 um
    
    for i in 1:6
        j = i == 6 ? 1 : i + 1
        x0, y0 = verts_xy[i]
        x1, y1 = verts_xy[j]
        is_back_bm = (i >= 5)
        a_seg = is_back_bm ? (a_basal * 0.36f0) : (subtle ? a_basal : 0.54f0)
        draw_segment_3d!(
            img, cam,
            SVector(x0, y0, Zs), SVector(x1, y1, Zs),
            COL_BASAL_LINE, a_seg, 0.78f0;
            behind = (subtle || is_back_bm),
            dashed = true,
        )
    end
    return nothing
end

# ---------------------------------------------------------------------------
# 5. Volumetric 3D PDE Field Ray-Marcher on Native 207x207x104 Grid
# ---------------------------------------------------------------------------

@inline function ray_aabb(
    eye::SVector{3, Float32},
    inv_d::SVector{3, Float32},
    bmin::SVector{3, Float32},
    bmax::SVector{3, Float32},
)::Tuple{Bool, Float32, Float32}
    tx1 = (bmin[1] - eye[1]) * inv_d[1]
    tx2 = (bmax[1] - eye[1]) * inv_d[1]
    tmin = min(tx1, tx2)
    tmax = max(tx1, tx2)

    ty1 = (bmin[2] - eye[2]) * inv_d[2]
    ty2 = (bmax[2] - eye[2]) * inv_d[2]
    tmin = max(tmin, min(ty1, ty2))
    tmax = min(tmax, max(ty1, ty2))

    tz1 = (bmin[3] - eye[3]) * inv_d[3]
    tz2 = (bmax[3] - eye[3]) * inv_d[3]
    tmin = max(tmin, min(tz1, tz2))
    tmax = min(tmax, max(tz1, tz2))

    hit = (tmax > max(tmin, 0.0f0) + 1.0f-3)
    return (hit, max(tmin, 0.0f0), tmax)
end

@inline function face_normal_and_grid(
    p::SVector{3, Float32},
    bmin::SVector{3, Float32},
    bmax::SVector{3, Float32},
    cut_xy::NTuple{2, Float32},
    dx::Float32,
)::Tuple{SVector{3, Float32}, Bool, Float32}
    eps = 0.06f0
    Cx, Cy = cut_xy
    # Identify intersected face and local (u, v) coordinates for voxel wireframe
    is_cut = false
    nrm = SVector(0.0f0, 0.0f0, 1.0f0)
    u = 0.0f0; v = 0.0f0
    if abs(p[1] - Cx) < eps && p[2] <= Cy + eps
        nrm = SVector(1.0f0, 0.0f0, 0.0f0); u = p[2]; v = p[3]; is_cut = true
    elseif abs(p[2] - Cy) < eps && p[1] >= Cx - eps
        nrm = SVector(0.0f0, -1.0f0, 0.0f0); u = p[1]; v = p[3]; is_cut = true
    elseif abs(p[3] - bmax[3]) < eps
        nrm = SVector(0.0f0, 0.0f0, 1.0f0); u = p[1]; v = p[2]
    elseif abs(p[3] - bmin[3]) < eps
        nrm = SVector(0.0f0, 0.0f0, -1.0f0); u = p[1]; v = p[2]
    elseif abs(p[1] - bmin[1]) < eps
        nrm = SVector(-1.0f0, 0.0f0, 0.0f0); u = p[2]; v = p[3]
    elseif abs(p[1] - bmax[1]) < eps
        nrm = SVector(1.0f0, 0.0f0, 0.0f0); u = p[2]; v = p[3]
    elseif abs(p[2] - bmax[2]) < eps
        nrm = SVector(0.0f0, 1.0f0, 0.0f0); u = p[1]; v = p[3]
    else
        nrm = SVector(0.0f0, -1.0f0, 0.0f0); u = p[1]; v = p[3]
    end

    # Cellular lattice lines every 4 voxels (15.48 um) and fine PDE grid lines (3.87 um) on cutaway planes
    cell_step = 4.0f0 * dx
    du4 = min(mod(u, cell_step), cell_step - mod(u, cell_step))
    dv4 = min(mod(v, cell_step), cell_step - mod(v, cell_step))
    d_major = min(du4, dv4)
    g_w = clamp((0.52f0 - d_major) / 0.52f0, 0.0f0, 1.0f0) * 0.24f0

    if is_cut
        du1 = min(mod(u, dx), dx - mod(u, dx))
        dv1 = min(mod(v, dx), dx - mod(v, dx))
        d_micro = min(du1, dv1)
        g_w = max(g_w, clamp((0.30f0 - d_micro) / 0.30f0, 0.0f0, 1.0f0) * 0.14f0)
    end
    return (nrm, is_cut, g_w)
end

@inline function sample_field_trilinear(
    field::Array{Float32, 3},
    px::Float32,
    py::Float32,
    pz::Float32,
    inv_dx::Float32,
)::Float32
    nx, ny, nz = size(field)
    # Voxel centers sit at (i - 0.5)*dx
    gx = clamp(px * inv_dx + 0.5f0, 1.0f0, Float32(nx))
    gy = clamp(py * inv_dx + 0.5f0, 1.0f0, Float32(ny))
    gz = clamp(pz * inv_dx + 0.5f0, 1.0f0, Float32(nz))

    ix0 = floor(Int, gx); ix1 = min(nx, ix0 + 1); fx = gx - Float32(ix0)
    iy0 = floor(Int, gy); iy1 = min(ny, iy0 + 1); fy = gy - Float32(iy0)
    iz0 = floor(Int, gz); iz1 = min(nz, iz0 + 1); fz = gz - Float32(iz0)

    @inbounds begin
        c000 = field[ix0, iy0, iz0]; c100 = field[ix1, iy0, iz0]
        c010 = field[ix0, iy1, iz0]; c110 = field[ix1, iy1, iz0]
        c001 = field[ix0, iy0, iz1]; c101 = field[ix1, iy0, iz1]
        c011 = field[ix0, iy1, iz1]; c111 = field[ix1, iy1, iz1]
    end

    c00 = c000 + fx * (c100 - c000)
    c10 = c010 + fx * (c110 - c010)
    c01 = c001 + fx * (c101 - c001)
    c11 = c011 + fx * (c111 - c011)
    c0  = c00  + fy * (c10  - c00)
    c1  = c01  + fy * (c11  - c01)
    return c0 + fz * (c1 - c0)
end

function build_block_max_halo8(field::Array{Float32, 3})::Array{Float32, 3}
    nx, ny, nz = size(field)
    nbx, nby, nbz = cld(nx, 8), cld(ny, 8), cld(nz, 8)
    bmax_arr = zeros(Float32, nbx, nby, nbz)
    @threads for bz in 1:nbz
        z0 = max(1, (bz - 1) * 8)
        z1 = min(nz, bz * 8 + 1)
        @inbounds for by in 1:nby, bx in 1:nbx
            x0 = max(1, (bx - 1) * 8); x1 = min(nx, bx * 8 + 1)
            y0 = max(1, (by - 1) * 8); y1 = min(ny, by * 8 + 1)
            m = 0.0f0
            for iz in z0:z1, iy in y0:y1, ix in x0:x1
                v = field[ix, iy, iz]
                v > m && (m = v)
            end
            bmax_arr[bx, by, bz] = m
        end
    end
    return bmax_arr
end

@inline function trace_dda_segment(
    field::Array{Float32, 3},
    blk_max::Array{Float32, 3},
    cmap::NTuple{N, ColorStop},
    inv_vmax::Float32,
    raw_thresh::Float32,
    gamma::Float32,
    sigma_scale::Float32,
    eye::SVector{3, Float32},
    dir::SVector{3, Float32},
    inv_d::SVector{3, Float32},
    t_enter::Float32,
    t_exit::Float32,
    dx::Float32,
    bmin::SVector{3, Float32},
    bmax::SVector{3, Float32},
    cut_xy::NTuple{2, Float32},
    jitter_u::Float32,
    r_acc::Float32,
    g_acc::Float32,
    b_acc::Float32,
    trans::Float32,
)::Tuple{Float32, Float32, Float32, Float32} where {N}
    inv_dx = 1.0f0 / dx
    blk_sz = 8.0f0 * dx
    inv_blk = 1.0f0 / blk_sz
    nbx, nby, nbz = size(blk_max)

    # 1. Entry glass face of cutaway bounding box
    p_in = eye + t_enter * dir
    nrm_in, is_cut_in, grid_in = face_normal_and_grid(p_in, bmin, bmax, cut_xy, dx)
    glass_a = (is_cut_in ? 0.080f0 : 0.100f0) + grid_in
    glass_col = grid_in > 0.02f0 ? (0.55f0 * COL_GLASS_FILL + 0.45f0 * COL_GRID_MAJOR) : COL_GLASS_FILL
    w_gl = trans * glass_a
    r_acc += w_gl * glass_col[1]
    g_acc += w_gl * glass_col[2]
    b_acc += w_gl * glass_col[3]
    trans *= (1.0f0 - glass_a)

    # Smooth C1 boundary feathering along cutaway planes (x = 400, y = 400)
    if is_cut_in
        p_cut = eye + (t_enter + 0.03f0) * dir
        raw0 = sample_field_trilinear(field, p_cut[1], p_cut[2], p_cut[3], inv_dx)
        v0 = clamp(raw0 * inv_vmax, 0.0f0, 1.0f0)
        if v0 > 0.004f0
            vn0 = v0 ^ gamma
            u0  = clamp((vn0 - 0.02f0) / 0.98f0, 0.0f0, 1.0f0)
            a_cut = 0.34f0 * (u0 * u0 * (3.0f0 - 2.0f0 * u0))
            if a_cut > 0.001f0
                c_cut = sample_cmap(cmap, vn0)
                shade_f = nrm_in[1] > 0.5f0 ? 1.03f0 : 0.95f0
                wc = trans * a_cut
                r_acc += wc * min(1.0f0, c_cut[1] * shade_f)
                g_acc += wc * min(1.0f0, c_cut[2] * shade_f)
                b_acc += wc * min(1.0f0, c_cut[3] * shade_f)
                trans *= (1.0f0 - a_cut)
            end
        end
    end

    # 2. Continuous trilinear Beer-Lambert integration over full 207x207x104 grid
    #    with exact empty-space skipping on 8x8x8 macroblocks
    step_s = 0.72f0 * dx
    t_cur  = t_enter + jitter_u * step_s

    @inbounds while t_cur < t_exit && trans > 0.010f0
        pm = eye + t_cur * dir
        bx = clamp(floor(Int, pm[1] * inv_blk) + 1, 1, nbx)
        by = clamp(floor(Int, pm[2] * inv_blk) + 1, 1, nby)
        bz = clamp(floor(Int, pm[3] * inv_blk) + 1, 1, nbz)

        if blk_max[bx, by, bz] <= raw_thresh
            # Empty 8x8x8 macroblock: advance ray directly to block exit
            xb = (dir[1] >= 0.0f0 ? Float32(bx) * blk_sz : Float32(bx - 1) * blk_sz)
            yb = (dir[2] >= 0.0f0 ? Float32(by) * blk_sz : Float32(by - 1) * blk_sz)
            zb = (dir[3] >= 0.0f0 ? Float32(bz) * blk_sz : Float32(bz - 1) * blk_sz)
            tx = (xb - pm[1]) * inv_d[1]
            ty = (yb - pm[2]) * inv_d[2]
            tz = (zb - pm[3]) * inv_d[3]
            dt_jump = max(step_s, min(tx, min(ty, tz)) + 0.05f0 * dx)
            t_cur += dt_jump
            continue
        end

        ds = min(step_s, t_exit - t_cur)
        raw_v = sample_field_trilinear(field, pm[1], pm[2], pm[3], inv_dx)
        if raw_v > raw_thresh
            v_lin = clamp(raw_v * inv_vmax, 0.0f0, 1.0f0)
            vn = v_lin ^ gamma
            u  = clamp((vn - 0.015f0) / 0.985f0, 0.0f0, 1.0f0)
            if u > 0.0f0
                col_v = sample_cmap(cmap, vn)
                sig   = sigma_scale * 1.45f0 * (u ^ 1.85f0)
                a_vox = 1.0f0 - exp(-sig * ds)
                wv    = trans * a_vox
                r_acc += wv * col_v[1]
                g_acc += wv * col_v[2]
                b_acc += wv * col_v[3]
                trans *= (1.0f0 - a_vox)
            end
        end
        t_cur += step_s
    end

    # 3. Exit glass face of cutaway bounding box
    if trans > 0.02f0
        p_out = eye + t_exit * dir
        _, _, grid_out = face_normal_and_grid(p_out, bmin, bmax, cut_xy, dx)
        a_back = 0.055f0 + 0.55f0 * grid_out
        c_back = grid_out > 0.02f0 ? (0.65f0 * COL_GLASS_FILL + 0.35f0 * COL_GRID_MAJOR) : COL_GLASS_FILL
        wb = trans * a_back
        r_acc += wb * c_back[1]
        g_acc += wb * c_back[2]
        b_acc += wb * c_back[3]
        trans *= (1.0f0 - a_back)
    end

    return (r_acc, g_acc, b_acc, trans)
end

"""
    render_field_rgba!(img, field, cmap, vmax, cam; dx=3.8709, cut_xy=(400,400), stroma_h=270, gamma=0.62, sigma_scale=0.018)

Render full 3D PDE field (207x207x104) inside translucent L-cutaway domain
with dashed basement membrane contour at z = stroma_h.
"""
function render_field_rgba!(
    img::Array{UInt8, 3},
    field::Array{Float32, 3},
    cmap::NTuple{N, ColorStop},
    vmax::Real,
    cam::Camera3D;
    dx::Real = 3.8709,
    cut_xy::NTuple{2, Real} = (400.0, 400.0),
    stroma_h::Real = 270.0,
    gamma::Real = 0.60,
    sigma_scale::Real = 0.018,
) where {N}
    W, H = cam.width, cam.height
    @assert size(img) == (4, W, H)
    fill!(img, 0x00)

    nx, ny, nz = size(field)
    dxf = Float32(dx)
    Lx = nx * dxf
    Ly = ny * dxf
    Lz = nz * dxf
    Cx = Float32(cut_xy[1])
    Cy = Float32(cut_xy[2])

    bmin_all = SVector(0.0f0, 0.0f0, 0.0f0)
    bmax_all = SVector(Lx, Ly, Lz)
    bmin_cut = SVector(Cx, 0.0f0, -0.5f0)
    bmax_cut = SVector(Lx + 0.5f0, Cy, Lz + 0.5f0)

    inv_vmax   = 1.0f0 / max(Float32(vmax), 1.0f-9)
    raw_thresh = 0.003f0 * max(Float32(vmax), 1.0f-9)
    gam_f      = Float32(gamma)
    sig_f      = Float32(sigma_scale)
    blk_max    = build_block_max_halo8(field)

    @threads for py in 1:H
        py_c = Float32(py) - 0.5f0
        @inbounds for px in 1:W
            px_c = Float32(px) - 0.5f0
            dir = camera_ray_dir(cam, px_c, py_c)
            inv_d = SVector(
                1.0f0 / (abs(dir[1]) > 1.0f-7 ? dir[1] : copysign(1.0f-7, dir[1])),
                1.0f0 / (abs(dir[2]) > 1.0f-7 ? dir[2] : copysign(1.0f-7, dir[2])),
                1.0f0 / (abs(dir[3]) > 1.0f-7 ? dir[3] : copysign(1.0f-7, dir[3])),
            )

            hit_all, t0, t1 = ray_aabb(cam.eye, inv_d, bmin_all, bmax_all)
            hit_all || continue

            # Subtract cutaway quadrant [Cx, Lx] x [0, Cy] x [0, Lz] -> up to 2 ray segments
            hit_cut, tc0, tc1 = ray_aabb(cam.eye, inv_d, bmin_cut, bmax_cut)
            r_acc = 0.0f0; g_acc = 0.0f0; b_acc = 0.0f0; trans = 1.0f0

            # Frame-stationary Interleaved Gradient Noise (IGN) ray jitter eliminating wood-grain artifacts
            jit_u = mod(52.9829189f0 * mod(0.06711056f0 * px_c + 0.00583715f0 * py_c, 1.0f0), 1.0f0)

            if !hit_cut || tc1 <= t0 || tc0 >= t1
                r_acc, g_acc, b_acc, trans = trace_dda_segment(
                    field, blk_max, cmap, inv_vmax, raw_thresh, gam_f, sig_f, cam.eye, dir, inv_d, t0, t1, dxf,
                    bmin_all, bmax_all, (Cx, Cy), jit_u, r_acc, g_acc, b_acc, trans,
                )
            else
                if tc0 > t0 + 0.05f0
                    r_acc, g_acc, b_acc, trans = trace_dda_segment(
                        field, blk_max, cmap, inv_vmax, raw_thresh, gam_f, sig_f, cam.eye, dir, inv_d, t0, min(t1, tc0), dxf,
                        bmin_all, bmax_all, (Cx, Cy), jit_u, r_acc, g_acc, b_acc, trans,
                    )
                end
                if tc1 < t1 - 0.05f0 && trans > 0.015f0
                    r_acc, g_acc, b_acc, trans = trace_dda_segment(
                        field, blk_max, cmap, inv_vmax, raw_thresh, gam_f, sig_f, cam.eye, dir, inv_d, max(t0, tc1), t1, dxf,
                        bmin_all, bmax_all, (Cx, Cy), jit_u, r_acc, g_acc, b_acc, trans,
                    )
                end
            end

            alpha_out = 1.0f0 - trans
            if alpha_out > 0.002f0
                inv_a = 1.0f0 / alpha_out
                img[1, px, py] = round(UInt8, clamp(r_acc * inv_a, 0.0f0, 1.0f0) * 255.0f0)
                img[2, px, py] = round(UInt8, clamp(g_acc * inv_a, 0.0f0, 1.0f0) * 255.0f0)
                img[3, px, py] = round(UInt8, clamp(b_acc * inv_a, 0.0f0, 1.0f0) * 255.0f0)
                img[4, px, py] = round(UInt8, clamp(alpha_out, 0.0f0, 1.0f0) * 255.0f0)
            end
        end
    end

    draw_architectural_edges!(
        img, cam;
        domain = (Lx, Ly, Lz),
        cut_xy = (Cx, Cy),
        stroma_h = min(Float32(stroma_h), Lz),
        subtle = false,
    )
    return img
end

# ---------------------------------------------------------------------------
# 6. White-Background Compositing and Lossless 32-Bit RGBA PNG Writer
# ---------------------------------------------------------------------------

function composite_on_white(rgba::Array{UInt8, 3})::Array{UInt8, 3}
    _, W, H = size(rgba)
    rgb = Array{UInt8, 3}(undef, 3, W, H)
    @threads for y in 1:H
        @inbounds for x in 1:W
            a = rgba[4, x, y] / 255.0f0
            ia = 1.0f0 - a
            rgb[1, x, y] = round(UInt8, rgba[1, x, y] * a + 255.0f0 * ia)
            rgb[2, x, y] = round(UInt8, rgba[2, x, y] * a + 255.0f0 * ia)
            rgb[3, x, y] = round(UInt8, rgba[3, x, y] * a + 255.0f0 * ia)
        end
    end
    return rgb
end

const _CRC32_TAB = let tab = Vector{UInt32}(undef, 256)
    for n in 0:255
        c = UInt32(n)
        for _ in 1:8
            c = (c & 0x01) != 0 ? (0xedb88320 ⊻ (c >> 1)) : (c >> 1)
        end
        tab[n + 1] = c
    end
    tab
end

function _crc32_png(tag::NTuple{4, UInt8}, data::Vector{UInt8})::UInt32
    c = 0xffffffff
    @inbounds for b in tag
        c = _CRC32_TAB[((c ⊻ b) & 0xff) + 1] ⊻ (c >> 8)
    end
    @inbounds for b in data
        c = _CRC32_TAB[((c ⊻ b) & 0xff) + 1] ⊻ (c >> 8)
    end
    return c ⊻ 0xffffffff
end

function _write_u32_be(io::IO, v::UInt32)
    write(io, UInt8((v >> 24) & 0xff), UInt8((v >> 16) & 0xff), UInt8((v >> 8) & 0xff), UInt8(v & 0xff))
end

function _write_png_chunk(io::IO, tag_str::String, data::Vector{UInt8})
    b = codeunits(tag_str)
    tag = (b[1], b[2], b[3], b[4])
    _write_u32_be(io, UInt32(length(data)))
    write(io, tag[1], tag[2], tag[3], tag[4])
    !isempty(data) && write(io, data)
    _write_u32_be(io, _crc32_png(tag, data))
end

"""Write straight-alpha 32-bit RGBA buffer (4, W, H) losslessly to PNG via zlib."""
function save_rgba_png(path::AbstractString, rgba::Array{UInt8, 3})
    _, W, H = size(rgba)
    row_bytes = 1 + 4 * W
    raw = Vector{UInt8}(undef, row_bytes * H)
    @inbounds for y in 1:H
        base = (y - 1) * row_bytes
        raw[base + 1] = 0x00   # PNG Filter Type 0 (None)
        p = base + 2
        for x in 1:W
            raw[p]     = rgba[1, x, y]
            raw[p + 1] = rgba[2, x, y]
            raw[p + 2] = rgba[3, x, y]
            raw[p + 3] = rgba[4, x, y]
            p += 4
        end
    end

    compressed = _CodecZlib.transcode(_CodecZlib.ZlibCompressor(level = 6), raw)
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        write(io, UInt8[0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a])
        ihdr = Vector{UInt8}(undef, 13)
        ihdr[1] = UInt8((W >> 24) & 0xff); ihdr[2] = UInt8((W >> 16) & 0xff)
        ihdr[3] = UInt8((W >> 8) & 0xff);  ihdr[4] = UInt8(W & 0xff)
        ihdr[5] = UInt8((H >> 24) & 0xff); ihdr[6] = UInt8((H >> 16) & 0xff)
        ihdr[7] = UInt8((H >> 8) & 0xff);  ihdr[8] = UInt8(H & 0xff)
        ihdr[9]  = 0x08   # 8 bits per channel
        ihdr[10] = 0x06   # Color type 6 = Truecolor with alpha (RGBA)
        ihdr[11] = 0x00; ihdr[12] = 0x00; ihdr[13] = 0x00
        _write_png_chunk(io, "IHDR", ihdr)
        _write_png_chunk(io, "IDAT", compressed)
        _write_png_chunk(io, "IEND", UInt8[])
    end
    return path
end

end # module Tissue3DRenderer
