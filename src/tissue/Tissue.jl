# Tissue.jl — 3D spatial tissue-scale module (`module Tissue`).

if !isdefined(@__MODULE__, :ModelParameters)
    include(joinpath(@__DIR__, "..", "ModelParameters.jl"))
end
if !isdefined(@__MODULE__, :Intracellular)
    include(joinpath(@__DIR__, "..", "intracellular", "Intracellular.jl"))
end

module Tissue

using StaticArrays
using Agents
using ComponentArrays
using SciMLBase
using WriteVTK
using Printf
using LinearAlgebra: norm, dot, cross
using Statistics: mean
using Random: Xoshiro

using ..ModelParameters
using ..Intracellular
using ..Intracellular: hill

include("types.jl")
include("pde_solver.jl")
include("field_coupling.jl")
include("equilibrium_and_init.jl")
include("ode_batch.jl")
include("mechanics.jl")
include("cell_fates.jl")
include("immune_agents.jl")
include("simulation_step.jl")
include("io_and_telemetry.jl")

# --- Core types, enumerations, per-agent RNG streams, and model queries ---
export CellKind, Epithelium, MacrophageKind, NKKind, NeutrophilKind,
       LifeState, Alive, Apoptosis, Debris, ClearedMatrix, Perforated,
       DeathMode, NoDeath, ApoptosisMode, NecroptosisMode, PyroptosisMode,
       is_immune, is_phagocyte, agent_radius,
       TissueAgent, TissueModel, EpitheliumModel,
       next_uniform!, next_exponential!, random_unit_vector_3d,
       ace2_layer_fraction, ace2_positive_draw, momp_scale_draw, agent_stream_seed,
       collect_footprint!, draw_gzmb_budget, spawn_immune!,
       epithelial_agents, macrophage_agents, immune_agents, agents_of_kind

# --- Homeostatic pre-equilibration, model assembly, and inoculation protocols ---
export initialize_model, infect_cell!, inoculate_aerosol_pellicle!, inoculate_apical_moi!

# --- 3D LOD reaction-diffusion solver, cell-field exchange, and epithelial secretion ---
export thomas_factors, sweep_x!, sweep_y!, sweep_z!, step_pde_diffusion!,
       trilinear_sample, trilinear_gradient,
       footprint_mean, footprint_mean_gradient, footprint_mean_csr,
       deposit_at!, deposit_rate!, deposit_rate_csr!,
       sample_cell_environment,
       consume_fields!, compact_uptake!, clear_uptake!,
       RECEPTOR_PAIRS, build_exchange_plan, receptor_substep!,
       receptor_substep_platform!, exchange_scales, cell_traces,
       collect_exchange_cells!, build_exchange_voxels!, exchange_operator!,
       EXCH_MAX_ITER, EXCH_TOL,
       secrete_epithelial_cytokines!

# --- Parallel ODE integration, cell mechanics, cell fates, and immune dynamics ---
export maybe_wake_epithelial_csr!, step_active_odes!,
       step_mechanics!, step_mechanics_once!, pairwise_velocity_contribution,
       boundary_velocity, chemotaxis_signal, motility_displacement!,
       process_cell_fates_and_releases!, transfer_juxtacrine_cgamp!,
       phagocyte_capacity_um3, nearest_corpse, step_phagocyte_cargo!,
       death_attribution, format_death_attribution,
       count_kind, sample_lifespan, draw_threshold_loglogistic, loglogistic_from_uniform,
       contact_activity, has_contact_with,
       step_endothelial_activation!, recruit_immune!, step_immune_lifecycle!,
       update_macrophage_activation!, secrete_macrophages!, consume_macrophages!, step_macrophages!,
       il15_presentation_in_contact, update_nk_licensing!, secrete_ifng!, cytotoxicity!, consume_nk!, step_nk!,
       neutrophil_death_trace!, secrete_neutrophils!, netosis!, consume_neutrophils!, step_neutrophils!,
       model_step!

# --- VTK export and kymograph / summary telemetry ---
export VTKExportState, init_vtk_export, maybe_export!, finalize_vtk_export!,
       TelemetryState, init_telemetry, maybe_record_telemetry!,
       record_telemetry_frame!, finalize_telemetry!, load_kymographs,
       TELEMETRY_ODE_SPECIES, KYMO_EPI_CHANNELS

end # module Tissue
