using BioConductance, BioConductance.GeneticCodes, BioConductance.AminoAcids
using BioConductance.Conductance, BioConductance.MutationGraphs, BioConductance.PointMutations
using Test, BioSequences, BioCodes

# Mirrors the overview example in docs/src/index.md (without the plotting).
@testset "Docs overview example" begin
    gc = GeneticCode(2, [RNA_A, RNA_U])
    gc[rna"AA"] = AA_A
    gc[rna"AU"] = AA_G
    gc[rna"UA"] = AA_G
    gc[rna"UU"] = AA_V

    @testset "Genetic code" begin
        @test gc.alphabet_order == [RNA_A, RNA_U]
        @test gc.label_order == [AA_A, AA_G, AA_G, AA_V]
        @test gc[rna"AA"] == AA_A
        @test gc[rna"AU"] == AA_G
        @test gc[rna"UA"] == AA_G
        @test gc[rna"UU"] == AA_V
    end

    pm = PointMutationGraph(gc, weights=OneWeights(gc))

    @testset "Point mutation graph" begin
        @test partition_labels(pm) == gc.label_order
        # 4 codons; each has exactly two single-point-mutation neighbours,
        # i.e. the graph is the cycle AA–AU–UU–UA–AA.
        @test size(pm.adjm) == (4, 4)
        @test count(>(0), pm.adjm) == 8
        @test pm.adjm == pm.adjm'
        @test all(iszero, [pm.adjm[i, i] for i in 1:4])
    end

    @testset "Conductance" begin
        # The two AA_G codons (AU, UA) are not adjacent, so every edge
        # crosses a partition boundary: worst possible robustness.
        labels = partition_labels(pm)
        for aa in (AA_A, AA_G, AA_V)
            @test set_conductance(pm.graph, labels, aa) ≈ 1.0
        end
        Φ = partition_conductance(pm)
        @test Φ ≈ 1.0
        @test partition_robustness(pm) ≈ 0.0
        @test Φ ≈ 1 - partition_robustness(pm)
    end
end
