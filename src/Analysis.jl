module Analysis

export summary

using ..GeneticCodes, ..Conductance, ..AminoAcids, ..PointMutations, ..MutationGraphs

function summary(gc::GeneticCode, weights::Weights, aa_diff_matrix::AminoacidDiffMatrix)
    isos = isomorph_sgc_accordance(gc)
    # for iso in isos
    #     id, _ = iso
    #     tr = reverse(isomorph_info[id])
    #     display(transform(gc, tr))
    # end

    pmg = PointMutationGroundGraph(gc; weights)
    pm = PointMutationGraph(pmg, aa_diff_matrix)
    Φ = partition_conductance(pm)
    ρ = partition_robustness(pm)

    println("Summary:")
    println(" Base weights: ", weights.label)
    println(" aa diff: ", join(aa_diff_matrix.chemical_characteristics, ", "), "; standardized: ?")
    println(" Set conductance Φ(gc) = ", round(Φ, digits=2), "; Set robustness (fitness) ρ(gc) = ", round(ρ, digits=2))
    println(" Distance to SGC       d(gc, SGC): ", sgc_accordance(gc))
    # println(" Degeneration to SGC deg(gc, SGC): ", degeneration_accordance(gc))
    println(" Number of isomorph genetic codes: ", length(isos))

    println("Genetic code (solution):")
    display(gc)

    id, _ = isos[1] # first isomorph code
    tr = reverse(isomorph_info[id])
    tgc = transform(gc, tr)
    tpmg = PointMutationGroundGraph(tgc; weights)
    tpm = PointMutationGraph(tpmg, aa_diff_matrix)
    Φt = partition_conductance(tpm)
    ρt = partition_robustness(tpm)
    println("Summary transformed:")
    println(" Set conductance Φ(gc) = ", round(Φt, digits=2), "; Set robustness (fitness) ρ(gc) = ", round(ρt, digits=2))
    println(" equal: ", ρt == ρ)
    println("First transformed genetic code (", tr, "):")
    display(tgc)
end

end # module