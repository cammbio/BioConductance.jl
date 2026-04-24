module GCATConductance

include("AminoAcids.jl")
include("PointMutations.jl")
include("GeneticCodes.jl")
include("MutationGraphs.jl")
include("Conductance.jl")
include("GeneticAlgorithms.jl")
include("Optimizer.jl")
include("Analysis.jl")
include("Visualization.jl")

export AminoAcids, Conductance, PointMutations, MutationGraphs
export GeneticCodes, Gcvis, GeneticAlgorithms, Optimizer

end # module
