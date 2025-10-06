#include("aminoacids.jl")
#using .AminoAcidsForGCAT

#include("punctMutation.jl")
#using .PunctMutationForGCAT

#include("genetic_algorithm.jl")
#using .GeneticAlgorithmForGCAT


#include("genetic_codes.jl")
#using .GeneticCodesForGCAT

#include("src/gcvis.jl")

#include("GCATConductance.jl")
using GCATConductance,
    GCATConductance.AminoAcidsForGCAT, GCATConductance.GeneticAlgorithmForGCAT
using GCATConductance.PunctMutationForGCAT, GCATConductance.GcvisForGCAT

#using .GCATConductance.GeneticAlgorithmForGCAT
#using .GCATConductance.AminoAcidsForGCAT
#using .GCATConductance.PunctMutationForGCAT
#using .GCATConductance.MutationGraphsForGCAT


println("Start")
#evol_gc, nearest_sgc, gc_evolution, deg = full_genetic_code_evolution([[AA_G, AA_A], [AA_V, AA_D]], populationSize = 100, savepath="gnce_results2/", save_codes=false)
evol_gc, nearest_sgc, gc_evolution, deg =
#GCATConductance.GeneticAlgorithmForGCAT.full_genetic_code_evolution(
    full_genetic_code_evolution(
        #trifonov_order[1:2],
        #trifonov_order,
        GCATConductance.AminoAcidsForGCAT.random_aa_adding_order(seed = 1234)[1:2],
        populationSize = 100,
        iterations = 100,
        savepath = "gnce_results15/",
        save_codes = true,
        chemical_characteristics = [
            "polar",
            "hydropathy",
            "molecularvolume",
            "isoelectric",
        ],
        standardized_values = true,
        weighted_mutations = false,
        weight_table = opt_evolalg_weights,
        maxiter_with_no_progress = 50,
    )
#genetic_code_visualisation(evol_gc)

println("Done")
