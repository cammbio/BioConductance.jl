module Analysis

export summary

using ..GeneticCodes, ..Conductance, ..AminoAcids, 
    ..PointMutations, ..MutationGraphs, ..Optimizer

function summary(gc::GeneticCode, weights::Weights, aa_diff_matrix::AminoacidDiffMatrix;
    optimize=false)
    isos = weights.label == "ones" ? isomorph_sgc_accordance(gc) : []

    pmg = PointMutationGroundGraph(gc; weights)
    pm = PointMutationGraph(pmg, aa_diff_matrix)
    Φ = partition_conductance(pm)
    ρ = partition_robustness(pm)
    directed = issymmetric(weights) ? "undirected" : "directed"

    println("Summary:")
    println(" Base weights: ", weights.label, "; ", directed)
    println(" aa diff: ", join(aa_diff_matrix.chemical_characteristics, ", "), "; standardized: ?")
    println(" Set conductance Φ(gc) = ", round(Φ, digits=3), "; Set robustness (fitness) ρ(gc) = ", round(ρ, digits=3))
    println(" Distance to SGC       d(gc, SGC): ", sgc_accordance(gc))
    # println(" Degeneration to SGC deg(gc, SGC): ", degeneration_accordance(gc))
    println(" Number of isomorph genetic codes: ", length(isos))

    println(" Solution:")
    display(gc)

    if optimize
        for iso in isos
            id, _ = iso
            tr = reverse(isomorph_info[id])
            tgc = transform(gc, tr)
            tpmg = PointMutationGroundGraph(tgc; weights)
            tpm = PointMutationGraph(tpmg, aa_diff_matrix)
            Φt = partition_conductance(tpm)
            ρt = partition_robustness(tpm)
            println("Summary transformed:")
            println(" Set conductance Φ(gc) = ", round(Φt, digits=3), "; Set robustness (fitness) ρ(gc) = ", round(ρt, digits=3))
            println(" equal: ", ρt == ρ)
            println(" Transformed genetic code (", tr, "):")
            display(tgc)
        end
    end

    if aa_diff_matrix == AminoAcids.ZERO && optimize
        re_gc = optimizeLabelAssignment(gc)[2]
        println(" Best permuted amino acids:")
        println(" Distance to SGC       d(gc, SGC): ", sgc_accordance(re_gc))
        println(re_gc)
    end
end

end # module