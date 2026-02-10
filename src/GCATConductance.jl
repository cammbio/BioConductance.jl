module GCATConductance

include("aminoacids.jl")
include("conductance.jl")
include("punctMutation.jl")
include("genetic_codes.jl")
include("mutation_graph.jl")
include("genetic_algorithm.jl")
include("gcvis.jl")
include("dataprep.jl")


export AminoAcidsForGCAT,
    ConductanceForGCAT,
    PunctMutationForGCAT,
    MutationGraphsForGCAT,
    GeneticCodesForGCAT,
    GcvisForGCAT,
    GeneticAlgorithmForGCAT

end #module GCATConductance
