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
evol_gc, nearest_sgc, gc_evolution, deg =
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
#display(plot(evol_gc))
println("Result code:")
display(evol_gc)

serialize("latest.jser", evol_gc)

println("Transformed result code(s):")
isos = isomorph_sgc_accordance(evol_gc)
for iso in isos
    id, mismatch = iso
    tr = reverse(isomorph_info[id])
    #display(plot(transform(evol_gc, tr), title=tr))
    display(transform(evol_gc, tr))
end

pmg = PointMutationGroundGraph(evol_gc; weights)
pm = PointMutationGraph(pmg, aa_diff_matrix)
Φ = partition_conductance(pm)
ρ = partition_robustness(pm)

println("Summary:")
println(" Base weights: ", weights.label)
println(" aa diff: ", join(aa_diff_matrix.chemical_characteristics, ", "), "; standardized: ?")
println(" Set conductance Φ(gc) = ", round(Φ, digits=2), "; Set robustness (fitness) ρ(gc) = ", round(ρ, digits=2))
println(" Distance to SGC d(gc, SGC) = ", sgc_accordance(evol_gc))
