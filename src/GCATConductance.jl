module GCATConductance

include("aminoacids.jl")
include("pointMutation.jl")
include("genetic_codes.jl")
include("mutation_graph.jl")
include("conductance.jl")
include("genetic_algorithm.jl")
include("gcvis.jl")
# include("dataprep.jl") # TODO duplicate code!

export AminoAcids, Conductance, PointMutations, MutationGraphs
export GeneticCodes, Gcvis, GeneticAlgorithms

end # module
