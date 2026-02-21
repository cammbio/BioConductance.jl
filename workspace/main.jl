using GCATConductance, GCATConductance.AminoAcids, GCATConductance.GeneticAlgorithms
using GCATConductance.PointMutations, GCATConductance.Gcvis, GCATConductance.GeneticCodes
using Serialization, Plots

println("Start")
evol_gc, nearest_sgc, gc_evolution, deg =
    full_genetic_code_evolution(
        #trifonov_order[1:2],
        trifonov_order,
        #GCATConductance.AminoAcids.random_aa_adding_order(seed = 1234)[1:2],
        populationSize=100,
        iterations=200,
        savepath="gnce_results15/",
        save_codes=false,
        chemical_characteristics=[
            "polar",
            "hydropathy",
            "molecularvolume",
            "isoelectric",
        ],
        standardized_values=true,
        weighted_mutations=true,
        weight_table=opt_evolalg_weights,
        maxiter_with_no_progress=30,
    )
display(plot(evol_gc))

println("d(gc, SGC)=", sgc_accordance(evol_gc))
# println(degeneration_accordance(evol_gc))

serialize("latest.jser", evol_gc)

isos = isomorph_sgc_accordance(evol_gc)
for iso in isos
    id, mismatch = iso
    tr = reverse(isomorph_info[id])
    display(plot(transform(evol_gc, tr), title=tr))
end

println("Done")
