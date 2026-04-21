using GCATConductance, GCATConductance.AminoAcids, GCATConductance.GeneticAlgorithms
using GCATConductance.PointMutations, GCATConductance.Gcvis, GCATConductance.GeneticCodes
using GCATConductance.MutationGraphs, GCATConductance.Conductance
using Serialization, Plots, BioSymbols

# Settings
standardized_values=true
weighted_mutations = false
weight_table=opt_evolalg_weights
chemical_characteristics = [
    "polar",
    "hydropathy",
    "molecularvolume",
    "isoelectric",
]

println("Go!")
evol_gc, nearest_sgc, gc_evolution, deg =
    full_genetic_code_evolution(
        [[AA_A]];
        #trifonov_order[1:2],
        #trifonov_order,
        #GCATConductance.AminoAcids.random_aa_adding_order(seed = 1234)[1:2],
        populationSize=500,
        iterations=100,
        savepath="gnce_results15/",
        save_codes=false,
        chemical_characteristics,
        standardized_values,
        weighted_mutations,
        weight_table,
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

pmg = PointMutationGroundGraph(evol_gc; weighted_mutations)
diffMatrix = AminoacidDiffMatrix(chemical_characteristics; standardized_values)
# or: diffMatrix = AminoAcids.ZERO
pm = PointMutationGraph(pmg, diffMatrix)
Φ = partition_conductance(pm)
ρ = partition_robustness(pm)

println("Distance to SGC d(gc, SGC) = ", sgc_accordance(evol_gc))
println("Set conductance Φ(gc) = ", round(Φ, digits=2), "; Set robustness ρ(gc) = ", round(ρ, digits=2))
