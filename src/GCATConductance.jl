module GCATConductance

include("aminoacids.jl")
using .AminoAcidsForGCAT # TODO GUM check if this is necessary

include("conductance.jl")
using .ConductanceForGCAT

include("punctMutation.jl")
using .PunctMutationForGCAT

include("genetic_codes.jl")
using .GeneticCodesForGCAT

include("mutation_graph.jl")
using .MutationGraphsForGCAT


include("genetic_algorithm.jl")
using .GeneticAlgorithmForGCAT
#include("gcvis.jl")
#include("dataprep.jl")

include("gcvis.jl")
using .GcvisForGCAT

include("dataprep.jl")
#using .DataprepForGCAT


export AminoAcidsForGCAT,
    ConductanceForGCAT,
    PunctMutationForGCAT,
    MutationGraphsForGCAT,
    GeneticCodesForGCAT,
    GcvisForGCAT
GeneticAlgorithmForGCAT
#DataprepForGCAT

#using .GCVisForGCAT
#=using .ConductanceForGCAT
=#

end #module GCATConductance
