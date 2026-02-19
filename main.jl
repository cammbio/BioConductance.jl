using GCATConductance, GCATConductance.AminoAcids, GCATConductance.GeneticAlgorithms
using GCATConductance.PointMutations, GCATConductance.Gcvis, GCATConductance.GeneticCodes
using Serialization, Plots

println("Start")
#evol_gc, nearest_sgc, gc_evolution, deg = full_genetic_code_evolution([[AA_G, AA_A], [AA_V, AA_D]], populationSize = 100, savepath="gnce_results2/", save_codes=false)
evol_gc, nearest_sgc, gc_evolution, deg =
#GCATConductance.GeneticAlgorithms.full_genetic_code_evolution(
    full_genetic_code_evolution(
        #trifonov_order[1:2],
        trifonov_order,
        #GCATConductance.AminoAcids.random_aa_adding_order(seed = 1234)[1:2],
        populationSize=300,
        iterations=500,
        savepath="gnce_results15/",
        save_codes=false,
        chemical_characteristics=[
            "polar",
            "hydropathy",
            "molecularvolume",
            "isoelectric",
        ],
        standardized_values=true,
        weighted_mutations=false,
        weight_table=opt_evolalg_weights,
        maxiter_with_no_progress=50,
    )
display(plot(evol_gc))

println(sgc_accordance(evol_gc))
println(degeneration_accordance(evol_gc))

serialize("latest.jser", evol_gc)

isos = isomorph_sgc_accordance(evol_gc)
id, mismatch = isos[1]
tr = reverse(isomorph_info[id])
plot(transform(evol_gc, tr), title=tr)

println("Done")
