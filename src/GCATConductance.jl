module GCATConductance

include("aminoacids.jl")
include("conductance.jl")
include("pointMutation.jl")
include("genetic_codes.jl")
include("mutation_graph.jl")
include("genetic_algorithm.jl")
include("gcvis.jl")
include("dataprep.jl")

export AminoAcids, Conductance, PointMutations, MutationGraphs
export GeneticCodes, Gcvis, GeneticAlgorithms

end # module
