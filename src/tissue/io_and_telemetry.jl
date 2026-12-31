# io_and_telemetry.jl — Synchronized VTK series export (`.vtp` agents + `.vti` PDE fields)
# and tissue-scale concentration telemetry (`timeseries.csv` + `kymographs.bin`).

# ============================================================================
# 1. VTK / ParaView collection export (`.vtp`, `.vti`, `.pvd`)
# ============================================================================

"""Exporter state for paired `.pvd` collections (agents and 3D PDE fields)."""
mutable struct VTKExportState
    dir::String
    pvd_agents::WriteVTK.CollectionFile
    pvd_fields::WriteVTK.CollectionFile
    frame::Int
    next_export_time::Float64
    export_every_hours::Float64
    v_idx::Int
    v_min_replication::Float64
end

"""
    init_vtk_export(dir; export_every_minutes = 30.0, params) -> VTKExportState

Initialize synchronized VTK export of spatial agents (`tissue.pvd`) and PDE fields (`fields.pvd`).
"""
function init_vtk_export(dir::String; export_every_minutes::Float64 = 30.0, params)
    mkpath(dir)
    pvd_agents = paraview_collection(joinpath(dir, "tissue"))
    pvd_fields = paraview_collection(joinpath(dir, "fields"))
    return VTKExportState(dir, pvd_agents, pvd_fields, 0, 0.0,
                          export_every_minutes / 60.0,
                          state_index(params, "virus.vRNA"),
                          Float64(params.rates.virus.K50_vrna_rep))
end

"""Categorical VTK state label (`Normal`, `Alerted`, `Infected`, `Apoptosis`, ...)."""
function cell_state_label(agent::TissueAgent, v_load::Float64, v_min::Float64)
    if agent.kind == Epithelium
        if agent.life == Alive
            v_load >= v_min && return "Infected"
            return agent.solve_ode ? "Alerted" : "Normal"
        elseif agent.life == Apoptosis
            return "Apoptosis"
        elseif agent.life == Perforated
            return "Perforated"
        elseif agent.life == Debris
            return "Debris"
        else
            return "Cleared"
        end
    else
        return agent.is_activated ? "Activated" : "Normal"
    end
end

"""Lineage label for the `cell_kind` attribute in `.vtp` output."""
function cell_kind_label(kind::CellKind)
    kind == Epithelium     && return "Epithelium"
    kind == MacrophageKind && return "Macrophage"
    kind == NKKind         && return "NK"
    return "Neutrophil"
end

"""Death pathway label for the `deathMode` and `commit_pathway` attributes in `.vtp` output."""
function death_mode_label(mode::DeathMode)
    mode == NoDeath         && return "NoDeath"
    mode == ApoptosisMode   && return "ApoptosisMode"
    mode == NecroptosisMode && return "NecroptosisMode"
    return "PyroptosisMode"
end

"""Write a single `.vtp` `PolyData` frame of all agent coordinates and state attributes."""
function export_agents_vtk!(state::VTKExportState, model::TissueModel)
    agents = collect(allagents(model.abm))
    n = length(agents)
    n > 0 || return nothing

    points             = Array{Float64}(undef, 3, n)
    radius             = Vector{Float32}(undef, n)
    cell_kind          = Vector{String}(undef, n)
    cell_state         = Vector{String}(undef, n)
    death_mode         = Vector{String}(undef, n)
    commit_level       = Vector{Float32}(undef, n)
    commit_pathway     = Vector{String}(undef, n)
    secondary_necrosis = Vector{UInt8}(undef, n)
    v_at_death         = Vector{Float32}(undef, n)
    v_load             = Vector{Float32}(undef, n)

    for (i, agent) in enumerate(agents)
        points[1, i] = agent.pos[1]
        points[2, i] = agent.pos[2]
        points[3, i] = agent.pos[3]
        radius[i] = agent.radius
        cell_kind[i] = cell_kind_label(agent.kind)
        vl = if agent.kind == Epithelium
            agent.life == Alive ?
                model.ode_matrix[state.v_idx, agent.ode_slot] :
                Float64(agent.V_at_death)
        else
            0.0
        end
        v_load[i] = Float32(vl)
        cell_state[i] = cell_state_label(agent, isnan(vl) ? 0.0 : vl, state.v_min_replication)
        death_mode[i] = death_mode_label(agent.deathMode)
        commit_level[i] = agent.commit_level
        commit_pathway[i] = death_mode_label(agent.commit_pathway)
        secondary_necrosis[i] = agent.secondary_necrosis ? 0x01 : 0x00
        v_at_death[i] = agent.V_at_death
    end

    cells = [MeshCell(PolyData.Verts(), (i,)) for i in 1:n]

    state.frame += 1
    fname = joinpath(state.dir, @sprintf("frame_%05d", state.frame))
    vtk_grid(fname, points, cells) do vtk
        vtk["radius"]             = radius
        vtk["cell_kind"]          = cell_kind
        vtk["state"]              = cell_state
        vtk["deathMode"]          = death_mode
        vtk["commit_level"]       = commit_level
        vtk["commit_pathway"]     = commit_pathway
        vtk["secondary_necrosis"] = secondary_necrosis
        vtk["V_at_death"]         = v_at_death
        vtk["V_load"]             = v_load
        state.pvd_agents[model.time] = vtk
    end
    return nothing
end

"""Write the paired `.vti` `ImageData` frame of all 11 PDE concentration fields (`origin = dx / 2`)."""
function export_fields_vtk!(state::VTKExportState, model::TissueModel)
    dx = Float64(model.pde_dx)
    fields = model.pde_fields
    nx, ny, nz = size(fields.V)
    half = dx / 2

    fname = joinpath(state.dir, @sprintf("field_%05d", state.frame))
    vtk_grid(fname, nx, ny, nz; origin = (half, half, half), spacing = (dx, dx, dx), compress = true) do vtk
        for (name, arr) in pairs(fields)
            vtk[String(name)] = arr
        end
        state.pvd_fields[model.time] = vtk
    end
    return nothing
end

"""Conditionally export a synchronized `.vtp` + `.vti` frame pair at intervals of `export_every_hours`."""
function maybe_export!(state::VTKExportState, model::TissueModel)
    model.time + 1e-9 >= state.next_export_time || return false
    export_agents_vtk!(state, model)
    export_fields_vtk!(state, model)
    state.next_export_time += state.export_every_hours
    return true
end

"""Save both `.pvd` collection manifests at the end of a simulation."""
function finalize_vtk_export!(state::VTKExportState)
    vtk_save(state.pvd_agents)
    vtk_save(state.pvd_fields)
    return nothing
end

# ============================================================================
# 2. Concentration telemetry (`timeseries.csv`) and radial-vertical kymographs (`kymographs.bin`)
# ============================================================================

# --- Canonical 47 intracellular ODE species tracked in summary telemetry ---
const TELEMETRY_ODE_SPECIES = (
    ("vRNA",           "virus.vRNA"),
    ("V_assembled",    "virus.V_assembled"),
    ("ACE2_free",      "virus.ACE2_free"),
    ("V_ACE2",         "virus.V_ACE2"),
    ("ROS",            "stress.ROS"),
    ("GZMB",           "stress.GZMB"),
    ("mem_damage",     "stress.membrane_damage"),
    ("cGAMP_int",      "signaling.cGAMP_int"),
    ("aSTING",         "signaling.aSTING"),
    ("aMDA5",          "signaling.aMDA5"),
    ("aIFNAR",         "signaling.aIFNAR"),
    ("aIFNAR_int",     "signaling.aIFNAR_int"),
    ("aIFNLR",         "signaling.aIFNLR"),
    ("aIFNGR",         "signaling.aIFNGR"),
    ("pSTAT1",         "signaling.pSTAT1"),
    ("pSTAT2",         "signaling.pSTAT2"),
    ("aISGF3",         "signaling.aISGF3"),
    ("IRF1",           "signaling.IRF1"),
    ("ADAR1",          "signaling.ADAR1"),
    ("AVP",            "signaling.AVP"),
    ("RIPK1",          "core.RIPK1"),
    ("RIPK3",          "core.RIPK3"),
    ("aCASP8_2",       "core.aCASP8_2"),
    ("aCASP3",         "core.aCASP3"),
    ("aTNFR1",         "tnf_nfkb.aTNFR1"),
    ("C1",             "tnf_nfkb.TNFR1_RIPK1"),
    ("C1_Ub",          "tnf_nfkb.TNFR1_RIPK1_Ub"),
    ("rRIPK1",         "tnf_nfkb.rRIPK1"),
    ("cIAP",           "tnf_nfkb.cIAP"),
    ("aIKK",           "tnf_nfkb.aIKK"),
    ("aNFkB",          "tnf_nfkb.aNFkB"),
    ("CASP8_plat",     "caspase_switch.CASP8_platform"),
    ("FLIPL",          "caspase_switch.FLIPL"),
    ("FLIPS",          "caspase_switch.FLIPS"),
    ("ZNA",            "necroptosis.ZNA"),
    ("ZBP1",           "necroptosis.ZBP1"),
    ("aZBP1",          "necroptosis.aZBP1"),
    ("aNecro_Z",       "necroptosis.aNecrosome_Z"),
    ("aNecro_R",       "necroptosis.aNecrosome_R"),
    ("pMLKL",          "necroptosis.pMLKL"),
    ("mpMLKL",         "necroptosis.mpMLKL"),
    ("proteolysis",    "apoptosis.proteolysis"),
    ("tBID",           "apoptosis.tBID"),
    ("aBAXBAK",        "apoptosis.aBAXBAK"),
    ("cPARP",          "apoptosis.cPARP"),
    ("GSDME",          "pyroptosis.GSDME"),
    ("mGSDME",         "pyroptosis.mGSDME"),
)

const KYMO_EPI_ODE_NAMES = (
    "virus.vRNA",
    "signaling.aISGF3",
    "signaling.IRF1",
    "signaling.ADAR1",
    "necroptosis.ZBP1",
    "necroptosis.ZNA",
    "tnf_nfkb.aNFkB",
    "core.aCASP8_2",
    "core.aCASP3",
    "necroptosis.mpMLKL",
    "pyroptosis.mGSDME",
    "apoptosis.proteolysis",
    "stress.ROS",
    "signaling.cGAMP_int",
)

const KYMO_EPI_CHANNELS = (
    "frac_alive",
    "frac_infected",
    "frac_necroptosis",
    "frac_apoptosis",
    "frac_pyroptosis",
    "vRNA",
    "aISGF3",
    "IRF1",
    "ADAR1",
    "ZBP1",
    "ZNA",
    "aNFkB",
    "aCASP8_2",
    "aCASP3",
    "mpMLKL",
    "mGSDME",
    "proteolysis",
    "ROS",
    "cGAMP_int",
)

mutable struct TelemetryState
    dir::String
    csv_path::String
    csv_io::IOStream
    kymo_bin_path::String
    kymo_meta_path::String
    kymo_io::IOStream

    csv_every_hours::Float64
    kymo_every_hours::Float64
    next_csv_time::Float64
    next_kymo_time::Float64
    n_csv_rows::Int
    kymo_times::Vector{Float64}

    center_xy::Tuple{Float64, Float64}
    dr_um::Float64
    n_r::Int
    iz_stroma::Int
    nz_pde::Int
    nz_epi::Int
    vox_r_bin::Matrix{Int16}
    vox_ring_xy_count::Vector{Int32}
    epi_r_bin::Vector{Int16}
    epi_layer::Vector{Int16}

    v_idx::Int
    v_min_replication::Float64
    ode_indices::Vector{Int}
    kymo_ode_indices::Vector{Int}
    pde_names::Vector{Symbol}

    scratch_vox_epi::Vector{Float32}
    scratch_vox_apical::Vector{Float32}
    scratch_vox_stroma::Vector{Float32}
    scratch_inf_slots::Vector{Int32}
    scratch_byst_slots::Vector{Int32}
    scratch_ode_vals::Vector{Float64}
    scratch_r_inf::Vector{Float64}
    scratch_r_dead::Vector{Float64}
    kymo_pde_buf::Array{Float32, 3}
    kymo_epi_buf::Array{Float32, 3}
    kymo_epi_tot::Matrix{Int32}
    kymo_epi_alive::Matrix{Int32}
end

@inline function _sorted_quantile(sorted_v::AbstractVector{T}, n::Int, q::Float64) where {T <: Real}
    n <= 0 && return 0.0
    n == 1 && return Float64(@inbounds sorted_v[1])
    pos = 1.0 + q * (n - 1)
    lo = clamp(floor(Int, pos), 1, n)
    hi = min(lo + 1, n)
    frac = pos - lo
    @inbounds return Float64(sorted_v[lo]) * (1.0 - frac) + Float64(sorted_v[hi]) * frac
end

function _stats_sorted!(buf::Vector{Float32}, n::Int)
    n <= 0 && return (0.0, 0.0, 0.0, 0.0)
    sub = view(buf, 1:n)
    s = 0.0
    @inbounds for i in 1:n
        s += Float64(sub[i])
    end
    sort!(sub)
    return (
        s / n,
        _sorted_quantile(sub, n, 0.50),
        _sorted_quantile(sub, n, 0.95),
        Float64(@inbounds sub[n]),
    )
end

function _stats_cohort!(buf::Vector{Float64}, ode_matrix::Matrix{Float64},
                        var_idx::Int, slots::Vector{Int32})
    n = length(slots)
    n <= 0 && return (0.0, 0.0, 0.0)
    s = 0.0
    @inbounds for i in 1:n
        v = ode_matrix[var_idx, slots[i]]
        buf[i] = v
        s += v
    end
    sub = view(buf, 1:n)
    sort!(sub)
    return (
        s / n,
        _sorted_quantile(sub, n, 0.50),
        _sorted_quantile(sub, n, 0.90),
    )
end

function _build_csv_header(pde_names::Vector{Symbol})
    cols = String[
        "time_h",
        "n_epi_total", "n_epi_alive", "n_epi_sleeping", "n_epi_alerted", "n_epi_infected",
        "n_epi_apoptosis_active", "n_epi_perforated", "n_epi_debris", "n_epi_cleared",
        "cum_necroptosis", "cum_apoptosis", "cum_pyroptosis", "cum_secondary_necrosis",
        "cum_necro_inf", "cum_necro_byst",
        "cum_apop_inf",  "cum_apop_byst",
        "cum_pyro_inf",  "cum_pyro_byst",
        "plaque_r90_infected_um", "plaque_r90_dead_um",
        "n_mac_total", "n_mac_recruited", "n_mac_activated", "n_mac_clearing",
        "mac_mean_activity", "mac_mean_cargo_um3",
        "n_nk_total", "n_nk_recruited", "n_nk_activated",
        "n_neu_alive", "n_neu_netosed",
    ]
    for nm in pde_names
        s = String(nm)
        push!(cols,
              "pde_$(s)_epi_mean", "pde_$(s)_epi_p50", "pde_$(s)_epi_p95", "pde_$(s)_epi_max",
              "pde_$(s)_apical_mean", "pde_$(s)_apical_p95",
              "pde_$(s)_stroma_mean", "pde_$(s)_stroma_p95",
              "pde_$(s)_total_molecules")
    end
    for (short_nm, _) in TELEMETRY_ODE_SPECIES
        push!(cols,
              "ode_inf_$(short_nm)_mean",  "ode_inf_$(short_nm)_p50",  "ode_inf_$(short_nm)_p90",
              "ode_byst_$(short_nm)_mean", "ode_byst_$(short_nm)_p50", "ode_byst_$(short_nm)_p90")
    end
    return join(cols, ',')
end

function _write_kymo_metadata(tel::TelemetryState, model::TissueModel)
    dx = Float64(model.pde_dx)
    r_centers = [(ir - 0.5) * tel.dr_um for ir in 1:tel.n_r]
    z_pde_centers = [(iz - 0.5) * dx for iz in 1:tel.nz_pde]
    z_epi_centers = [model.stroma_height + (iz - 0.5) * model.epi_spacing for iz in 1:tel.nz_epi]

    fmt_vec_f(v) = "[" * join((@sprintf("%.6g", x) for x in v), ", ") * "]"
    fmt_vec_s(v) = "[" * join(("\"" * String(x) * "\"" for x in v), ", ") * "]"

    open(tel.kymo_meta_path, "w") do io
        println(io, "{")
        println(io, "  \"format\": \"float32_le_column_major\",")
        println(io, "  \"domain_um\": [", @sprintf("%.6g, %.6g, %.6g", model.domain...), "],")
        println(io, "  \"stroma_height_um\": ", @sprintf("%.6g", model.stroma_height), ",")
        println(io, "  \"center_xy_um\": [", @sprintf("%.6g, %.6g", tel.center_xy[1], tel.center_xy[2]), "],")
        println(io, "  \"dr_um\": ", @sprintf("%.6g", tel.dr_um), ",")
        println(io, "  \"n_frames\": ", length(tel.kymo_times), ",")
        println(io, "  \"times_h\": ", fmt_vec_f(tel.kymo_times), ",")
        println(io, "  \"n_pde_fields\": ", length(tel.pde_names), ",")
        println(io, "  \"pde_fields\": ", fmt_vec_s(tel.pde_names), ",")
        println(io, "  \"n_epi_channels\": ", length(KYMO_EPI_CHANNELS), ",")
        println(io, "  \"epi_channels\": ", fmt_vec_s(KYMO_EPI_CHANNELS), ",")
        println(io, "  \"n_r\": ", tel.n_r, ",")
        println(io, "  \"r_centers_um\": ", fmt_vec_f(r_centers), ",")
        println(io, "  \"nz_pde\": ", tel.nz_pde, ",")
        println(io, "  \"iz_stroma\": ", tel.iz_stroma, ",")
        println(io, "  \"z_pde_centers_um\": ", fmt_vec_f(z_pde_centers), ",")
        println(io, "  \"nz_epi\": ", tel.nz_epi, ",")
        println(io, "  \"z_epi_centers_um\": ", fmt_vec_f(z_epi_centers), ",")
        println(io, "  \"frame_floats_pde\": ", length(tel.kymo_pde_buf), ",")
        println(io, "  \"frame_floats_epi\": ", length(tel.kymo_epi_buf))
        println(io, "}")
    end
    return nothing
end

"""
    init_telemetry(dir, model, params; csv_every_hours = 0.5, kymograph_every_hours = 1.0,
                   dr_um = 15.0, center_xy = (Lx/2, Ly/2)) -> TelemetryState

Initialize two-tier 3D tissue telemetry (`timeseries.csv` summary statistics across PDE fields,
47 ODE species, and cell cohorts plus binary `Float32` `C(r, z, t)` kymographs).
"""
function init_telemetry(dir::AbstractString, model::TissueModel, params;
                        csv_every_hours::Float64 = 0.5,
                        kymograph_every_hours::Float64 = 1.0,
                        dr_um::Float64 = 15.0,
                        center_xy::Tuple{Float64, Float64} = (model.domain[1] / 2.0, model.domain[2] / 2.0))
    mkpath(dir)
    csv_path   = joinpath(dir, "timeseries.csv")
    kbin_path  = joinpath(dir, "kymographs.bin")
    kmeta_path = joinpath(dir, "kymographs_meta.json")

    nx_pde, ny_pde, nz_pde = size(model.pde_fields.V)
    dx = Float64(model.pde_dx)
    iz_stroma = 0
    while (iz_stroma + 0.5) * dx < model.stroma_height && iz_stroma < nz_pde
        iz_stroma += 1
    end

    cx, cy = center_xy
    max_r = max(
        hypot(0.0 - cx, 0.0 - cy),
        hypot(model.domain[1] - cx, 0.0 - cy),
        hypot(0.0 - cx, model.domain[2] - cy),
        hypot(model.domain[1] - cx, model.domain[2] - cy),
    )
    n_r = max(1, ceil(Int, max_r / dr_um))

    vox_r_bin = Matrix{Int16}(undef, nx_pde, ny_pde)
    vox_ring_xy_count = zeros(Int32, n_r)
    @inbounds for iy in 1:ny_pde, ix in 1:nx_pde
        r = hypot((ix - 0.5) * dx - cx, (iy - 0.5) * dx - cy)
        ir = clamp(floor(Int, r / dr_um) + 1, 1, n_r)
        vox_r_bin[ix, iy] = Int16(ir)
        vox_ring_xy_count[ir] += Int32(1)
    end

    n_epi = model.n_epithelial
    nz_epi = max(1, model.epi_nz)
    epi_r_bin = Vector{Int16}(undef, n_epi)
    epi_layer = Vector{Int16}(undef, n_epi)
    nx_e, ny_e = max(1, model.epi_nx), max(1, model.epi_ny)
    n_per_layer = nx_e * ny_e
    @inbounds for slot in 1:n_epi
        a = model.epi_agents[slot]
        r = hypot(a.pos[1] - cx, a.pos[2] - cy)
        epi_r_bin[slot] = Int16(clamp(floor(Int, r / dr_um) + 1, 1, n_r))
        epi_layer[slot] = Int16(clamp(cld(slot, n_per_layer), 1, nz_epi))
    end

    pde_names = Symbol[nm for nm in keys(model.pde_fields)]
    ode_indices = Int[state_index(params, full_nm) for (_, full_nm) in TELEMETRY_ODE_SPECIES]
    kymo_ode_indices = Int[state_index(params, full_nm) for full_nm in KYMO_EPI_ODE_NAMES]
    v_idx = state_index(params, "virus.vRNA")
    v_min = Float64(params.rates.virus.K50_vrna_rep)

    n_xy = nx_pde * ny_pde
    n_vox_epi = n_xy * max(1, nz_pde - iz_stroma)
    n_vox_stroma = n_xy * max(1, iz_stroma)

    csv_io = open(csv_path, "w")
    println(csv_io, _build_csv_header(pde_names))
    flush(csv_io)

    kymo_io = open(kbin_path, "w")

    return TelemetryState(
        String(dir), csv_path, csv_io, kbin_path, kmeta_path, kymo_io,
        csv_every_hours, kymograph_every_hours, 0.0, 0.0, 0, Float64[],
        center_xy, dr_um, n_r, iz_stroma, nz_pde, nz_epi,
        vox_r_bin, vox_ring_xy_count, epi_r_bin, epi_layer,
        v_idx, v_min, ode_indices, kymo_ode_indices, pde_names,
        Vector{Float32}(undef, n_vox_epi),
        Vector{Float32}(undef, n_xy),
        Vector{Float32}(undef, n_vox_stroma),
        Int32[], Int32[],
        Vector{Float64}(undef, max(1, n_epi)),
        Float64[], Float64[],
        zeros(Float32, length(pde_names), n_r, nz_pde),
        zeros(Float32, length(KYMO_EPI_CHANNELS), n_r, nz_epi),
        zeros(Int32, n_r, nz_epi),
        zeros(Int32, n_r, nz_epi),
    )
end

function _record_csv_row!(tel::TelemetryState, model::TissueModel)
    epi = model.epi_agents
    n_epi = length(epi)
    inf_slots  = tel.scratch_inf_slots;  empty!(inf_slots)
    byst_slots = tel.scratch_byst_slots; empty!(byst_slots)
    r_inf      = tel.scratch_r_inf;      empty!(r_inf)
    r_dead     = tel.scratch_r_dead;     empty!(r_dead)

    v_idx = tel.v_idx
    v_min = tel.v_min_replication
    cx, cy = tel.center_xy

    n_alive = 0; n_sleep = 0; n_apop_act = 0; n_perf = 0; n_debris = 0; n_cleared = 0
    cum_necro = 0; cum_apop = 0; cum_pyro = 0; cum_sec_nec = 0
    necro_inf = 0; necro_byst = 0
    apop_inf  = 0; apop_byst  = 0
    pyro_inf  = 0; pyro_byst  = 0

    @inbounds for i in 1:n_epi
        a = epi[i]
        slot = a.ode_slot
        rad_xy = hypot(a.pos[1] - cx, a.pos[2] - cy)

        if a.life == Alive
            n_alive += 1
            v_cur = model.ode_matrix[v_idx, slot]
            if v_cur >= v_min
                push!(inf_slots, slot)
                push!(r_inf, rad_xy)
            elseif a.solve_ode
                push!(byst_slots, slot)
            else
                n_sleep += 1
            end
        elseif a.life == Apoptosis
            n_apop_act += 1
        elseif a.life == Perforated
            n_perf += 1
        elseif a.life == Debris
            n_debris += 1
        else
            n_cleared += 1
        end

        if a.deathMode != NoDeath
            push!(r_dead, rad_xy)
            was_inf = a.V_at_death >= v_min
            a.secondary_necrosis && (cum_sec_nec += 1)
            if a.deathMode == NecroptosisMode
                cum_necro += 1
                was_inf ? (necro_inf += 1) : (necro_byst += 1)
            elseif a.deathMode == ApoptosisMode
                cum_apop += 1
                was_inf ? (apop_inf += 1) : (apop_byst += 1)
            elseif a.deathMode == PyroptosisMode
                cum_pyro += 1
                was_inf ? (pyro_inf += 1) : (pyro_byst += 1)
            end
        end
    end

    sort!(r_inf)
    sort!(r_dead)
    r90_inf  = _sorted_quantile(r_inf, length(r_inf), 0.90)
    r90_dead = _sorted_quantile(r_dead, length(r_dead), 0.90)

    n_mac = 0; n_mac_rec = 0; n_mac_act = 0; n_mac_clr = 0
    mac_act_sum = 0.0; mac_cargo_sum = 0.0
    n_nk = 0; n_nk_rec = 0; n_nk_act = 0
    n_neu_alive = 0; n_neu_net = 0

    for a in allagents(model.abm)
        a.kind == Epithelium && continue
        if a.kind == MacrophageKind
            n_mac += 1
            a.is_recruited   && (n_mac_rec += 1)
            a.is_activated   && (n_mac_act += 1)
            a.clearing_corpse && (n_mac_clr += 1)
            mac_act_sum   += Float64(a.activity_timer)
            mac_cargo_sum += Float64(a.cargo)
        elseif a.kind == NKKind
            n_nk += 1
            a.is_recruited && (n_nk_rec += 1)
            a.is_activated && (n_nk_act += 1)
        elseif a.kind == NeutrophilKind
            if a.life == Alive
                n_neu_alive += 1
            else
                n_neu_net += 1
            end
        end
    end
    mac_mean_act   = n_mac > 0 ? mac_act_sum / n_mac : 0.0
    mac_mean_cargo = n_mac > 0 ? mac_cargo_sum / n_mac : 0.0

    io = tel.csv_io
    @printf(io, "%.4f,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.4f,%.4f,%d,%d,%d,%d,%.6g,%.6g,%d,%d,%d,%d,%d",
            model.time,
            n_epi, n_alive, n_sleep, length(byst_slots), length(inf_slots),
            n_apop_act, n_perf, n_debris, n_cleared,
            cum_necro, cum_apop, cum_pyro, cum_sec_nec,
            necro_inf, necro_byst, apop_inf, apop_byst, pyro_inf, pyro_byst,
            r90_inf, r90_dead,
            n_mac, n_mac_rec, n_mac_act, n_mac_clr, mac_mean_act, mac_mean_cargo,
            n_nk, n_nk_rec, n_nk_act, n_neu_alive, n_neu_net)

    vox_vol = Float64(model.pde_dx)^3
    phi = Float64(model.phi_porosity)
    nM_mol_per_vox = phi * vox_vol * COPIES_PER_UM3_PER_NM
    iz_str = tel.iz_stroma

    for nm in tel.pde_names
        arr = getfield(model.pde_fields, nm)
        nx, ny, nz = size(arr)
        n_xy = nx * ny

        n_s = 0
        sum_all = 0.0
        @inbounds for z in 1:iz_str
            base = (z - 1) * n_xy
            for i in 1:n_xy
                v = arr[base + i]
                n_s += 1
                tel.scratch_vox_stroma[n_s] = v
                sum_all += Float64(v)
            end
        end
        n_e = 0
        n_ap = 0
        @inbounds for z in (iz_str + 1):nz
            base = (z - 1) * n_xy
            is_ap = (z == nz)
            for i in 1:n_xy
                v = arr[base + i]
                n_e += 1
                tel.scratch_vox_epi[n_e] = v
                sum_all += Float64(v)
                if is_ap
                    n_ap += 1
                    tel.scratch_vox_apical[n_ap] = v
                end
            end
        end

        e_mean, e_p50, e_p95, e_max = _stats_sorted!(tel.scratch_vox_epi, n_e)
        ap_mean, _, ap_p95, _       = _stats_sorted!(tel.scratch_vox_apical, n_ap)
        s_mean, _, s_p95, _         = _stats_sorted!(tel.scratch_vox_stroma, n_s)
        tot_molecules = nm === :V ? (sum_all * vox_vol) : (sum_all * nM_mol_per_vox)

        @printf(io, ",%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g",
                e_mean, e_p50, e_p95, e_max, ap_mean, ap_p95, s_mean, s_p95, tot_molecules)
    end

    ode_mat = model.ode_matrix
    ode_buf = tel.scratch_ode_vals
    for var_idx in tel.ode_indices
        im, ip50, ip90 = _stats_cohort!(ode_buf, ode_mat, var_idx, inf_slots)
        bm, bp50, bp90 = _stats_cohort!(ode_buf, ode_mat, var_idx, byst_slots)
        @printf(io, ",%.6g,%.6g,%.6g,%.6g,%.6g,%.6g", im, ip50, ip90, bm, bp50, bp90)
    end
    println(io)
    flush(io)
    tel.n_csv_rows += 1
    return nothing
end

function _record_kymograph_frame!(tel::TelemetryState, model::TissueModel)
    pde_buf = tel.kymo_pde_buf
    fill!(pde_buf, 0.0f0)
    r_bin_xy = tel.vox_r_bin
    ring_cnt = tel.vox_ring_xy_count
    n_r = tel.n_r

    for (kf, nm) in enumerate(tel.pde_names)
        arr = getfield(model.pde_fields, nm)
        nx, ny, nz = size(arr)
        @inbounds for iz in 1:nz
            for iy in 1:ny, ix in 1:nx
                ir = r_bin_xy[ix, iy]
                pde_buf[kf, ir, iz] += arr[ix, iy, iz]
            end
            for ir in 1:n_r
                cnt = ring_cnt[ir]
                cnt > 0 && (pde_buf[kf, ir, iz] /= Float32(cnt))
            end
        end
    end

    epi_buf   = tel.kymo_epi_buf;   fill!(epi_buf, 0.0f0)
    epi_tot   = tel.kymo_epi_tot;   fill!(epi_tot, Int32(0))
    epi_alive = tel.kymo_epi_alive; fill!(epi_alive, Int32(0))

    epi = model.epi_agents
    v_idx = tel.v_idx
    v_min = tel.v_min_replication
    ode_mat = model.ode_matrix
    kode = tel.kymo_ode_indices
    n_kode = length(kode)

    @inbounds for slot in eachindex(epi)
        a  = epi[slot]
        ir = tel.epi_r_bin[slot]
        iz = tel.epi_layer[slot]
        epi_tot[ir, iz] += Int32(1)

        if a.life == Alive
            epi_alive[ir, iz] += Int32(1)
            epi_buf[1, ir, iz] += 1.0f0
            if ode_mat[v_idx, slot] >= v_min
                epi_buf[2, ir, iz] += 1.0f0
            end
            for m in 1:n_kode
                epi_buf[5 + m, ir, iz] += Float32(ode_mat[kode[m], slot])
            end
        end

        if a.deathMode == NecroptosisMode
            epi_buf[3, ir, iz] += 1.0f0
        elseif a.deathMode == ApoptosisMode
            epi_buf[4, ir, iz] += 1.0f0
        elseif a.deathMode == PyroptosisMode
            epi_buf[5, ir, iz] += 1.0f0
        end
    end

    @inbounds for iz in 1:tel.nz_epi, ir in 1:n_r
        nt = epi_tot[ir, iz]
        if nt > 0
            inv_nt = 1.0f0 / Float32(nt)
            for c in 1:5
                epi_buf[c, ir, iz] *= inv_nt
            end
        end
        na = epi_alive[ir, iz]
        if na > 0
            inv_na = 1.0f0 / Float32(na)
            for c in 6:(5 + n_kode)
                epi_buf[c, ir, iz] *= inv_na
            end
        end
    end

    write(tel.kymo_io, pde_buf)
    write(tel.kymo_io, epi_buf)
    flush(tel.kymo_io)
    push!(tel.kymo_times, model.time)
    _write_kymo_metadata(tel, model)
    return nothing
end

"""Unconditionally record both a CSV summary row and a kymograph frame at `model.time`."""
function record_telemetry_frame!(tel::TelemetryState, model::TissueModel)
    _record_csv_row!(tel, model)
    _record_kymograph_frame!(tel, model)
    return nothing
end

"""Conditionally record `timeseries.csv` and `kymographs.bin` frames according to configured intervals."""
function maybe_record_telemetry!(tel::TelemetryState, model::TissueModel)
    wrote_csv = false
    wrote_kymo = false
    if model.time + 1.0e-9 >= tel.next_csv_time
        _record_csv_row!(tel, model)
        tel.next_csv_time += tel.csv_every_hours
        wrote_csv = true
    end
    if model.time + 1.0e-9 >= tel.next_kymo_time
        _record_kymograph_frame!(tel, model)
        tel.next_kymo_time += tel.kymo_every_hours
        wrote_kymo = true
    end
    return (wrote_csv, wrote_kymo)
end

"""Write final kymograph metadata JSON and close open telemetry file streams."""
function finalize_telemetry!(tel::TelemetryState, model::TissueModel)
    _write_kymo_metadata(tel, model)
    isopen(tel.csv_io)  && close(tel.csv_io)
    isopen(tel.kymo_io) && close(tel.kymo_io)
    return nothing
end

"""Load `kymographs.bin` into 4D `(pde, epi)` arrays using `kymographs_meta.json`."""
function load_kymographs(dir::AbstractString)
    meta_str = read(joinpath(dir, "kymographs_meta.json"), String)
    get_int(key) = parse(Int, match(Regex("\"$key\"\\s*:\\s*(\\d+)"), meta_str).captures[1])
    n_frames = get_int("n_frames")
    n_pde    = get_int("n_pde_fields")
    n_ech    = get_int("n_epi_channels")
    n_r      = get_int("n_r")
    nz_pde   = get_int("nz_pde")
    nz_epi   = get_int("nz_epi")

    pde_all = Array{Float32, 4}(undef, n_pde, n_r, nz_pde, n_frames)
    epi_all = Array{Float32, 4}(undef, n_ech, n_r, nz_epi, n_frames)
    open(joinpath(dir, "kymographs.bin"), "r") do io
        for f in 1:n_frames
            read!(io, view(pde_all, :, :, :, f))
            read!(io, view(epi_all, :, :, :, f))
        end
    end
    return (pde = pde_all, epi = epi_all)
end
