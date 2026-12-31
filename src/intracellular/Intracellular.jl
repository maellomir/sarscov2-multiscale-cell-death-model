# Intracellular.jl — Epithelial cell-fate ODE submodel (84 state variables).
#
# Combines the state-vector layout (`state.jl`), eight biochemical pathway modules
# (`pathways/*.jl`), stiff `Rodas5P` solver and resting steady-state assembly (`solver.jl`),
# and diagnostic observables / commitment thresholds (`observables.jl`).

if !isdefined(@__MODULE__, :ModelParameters)
    include(joinpath(@__DIR__, "..", "ModelParameters.jl"))
end

module Intracellular

using ..ModelParameters
using ComponentArrays
using SciMLBase
using SciMLBase: ODEProblem, SteadyStateProblem, solve
using OrdinaryDiffEqRosenbrock: Rodas5P
using SteadyStateDiffEq: DynamicSS
using ADTypes: AutoFiniteDiff

include("state.jl")
include("pathways/kinetics.jl")
include("pathways/receptor.jl")
include("pathways/virus.jl")
include("pathways/stress.jl")
include("pathways/signaling.jl")
include("pathways/tnf_nfkb.jl")
include("pathways/caspase_switch.jl")
include("pathways/necroptosis.jl")
include("pathways/apoptosis.jl")
include("pathways/pyroptosis.jl")
include("solver.jl")
include("observables.jl")

# --- Re-exported physical constants and parameter utilities -------------------
export COPIES_PER_UM3_PER_NM, HMGB1_MOLAR_MASS, TNF_MOLAR_MASS,
       cell_body_volume, sphere_radius, sphere_area, lattice_spacing,
       epithelial_layer_count, cytoplasm_to_interstitial, cell_to_interstitial,
       apical_clearance_velocity, kon_ace2_derived, virion_clearance_volume,
       tonic_ifn1_nM, tonic_ifn3_nM,
       param_bounds, default_rates, pde_field_properties,
       no_inputs, resting_inputs, merge_nt, validate_rates

# --- Public intracellular submodel API ----------------------------------------
export make_params, with_inputs, with_receptor, with_traces,
       ReceptorTrace, trace_at, PAIR_STATES,
       TRAJ_BOUND, TRAJ_INT, TRAJ_UPTAKE, TRAJ_RECRUIT, TRAJ_C1, TRAJ_C1UB,
       PAIR_TNF, PAIR_IFNG, PAIR_IFNI, PAIR_IFNL, PAIR_V, N_PAIRS, N_TRAJ,
       state_template, init_state, state_labels, state_index,
       resting_state, saturating_irf1, saturating_aisgf3,
       cell_death_model!, cell_ode_problem, solve_cell, advance_cell!,
       make_cell_integrator, advance_cell_cached!,
       nonnegative_domain, cell_solver,
       commitment_thresholds, commitment_ratios, leading_pathway, lytic_label,
       state_trace, peak_value, peak_time, value_at, crossing_time,
       disc_composition, necrosome_composition, time_to_pmlkl,
       perforated_fraction, pool_fractions

end # module Intracellular
