# Sarscov2CellDeathModel.jl — Top-level convenience entrypoint loading
# `ModelParameters`, `Intracellular`, and `Tissue` into the caller's module.

if !isdefined(@__MODULE__, :ModelParameters)
    include(joinpath(@__DIR__, "ModelParameters.jl"))
end
if !isdefined(@__MODULE__, :Intracellular)
    include(joinpath(@__DIR__, "intracellular", "Intracellular.jl"))
end
if !isdefined(@__MODULE__, :Tissue)
    include(joinpath(@__DIR__, "tissue", "Tissue.jl"))
end
