using GCATConductance, GCATConductance.AminoAcids, GCATConductance.GeneticAlgorithms
using GCATConductance.PointMutations, GCATConductance.Gcvis, GCATConductance.GeneticCodes
using GCATConductance.MutationGraphs, GCATConductance.Conductance
using Serialization, Plots, BioSymbols

# Settings
# weights=opt_evolalg_weights
weights = OneWeights(GeneticCodes.sgc)
aa_diff_matrix = AminoacidDiffMatrix([
        "polar",
        "hydropathy",
        "molecularvolume",
        "isoelectric",
    ]; standardized_values=true)
# diffMatrix = AminoAcids.ZERO

println("Go!")
opt_gc, nearest_sgc, gc_evolution, deg =
    full_genetic_code_evolution(
        [[AA_A, AA_G, AA_V]];
        #trifonov_order[1:2],
        #trifonov_order,
        #GCATConductance.AminoAcids.random_aa_adding_order(seed = 1234)[1:2],
        populationSize=500,
        iterations=100,
        savepath="gnce_results15/",
        save_codes=false,
        weights,
        aa_diff_matrix,
        maxiter_with_no_progress=30,
    )
serialize("latest.jser", opt_gc)

Analysis.summary(opt_gc, weights, aa_diff_matrix)