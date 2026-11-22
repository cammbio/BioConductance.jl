using BioConductance, BioConductance.GeneticCodes, BioConductance.AminoAcids
using BioConductance.Conductance, BioConductance.MutationGraphs, BioConductance.PointMutations
using Test, BioSequences, NamedArrays

@testset "Conductance" begin

    @testset "Default genetic code (Pawel)" begin
        pm = PointMutationGraph(GeneticCodes.sgc, weights=OneWeights(GeneticCodes.sgc))
        Φ = partition_conductance(pm)
        ρ = partition_robustness(pm)
        @test Φ ≈ 0.81 atol = 0.01
        @test ρ ≈ 0.19 atol = 0.01
    end


    @testset "Weighted genetic code (our paper)" begin
        pm = PointMutationGraph(GeneticCodes.sgc)
        Φ = partition_conductance(pm)
        ρ = partition_robustness(pm)
        @test Φ ≈ 0.12 atol = 0.01
        @test ρ ≈ 0.88 atol = 0.01
    end

    @testset "PointMutationGraph (without amino acid differences)" begin
        pmg = PointMutationGraph(GeneticCodes.sgc)
        # With a zero difference matrix, the reweighting leaves all edges unchanged.
        pm = DistPointMutationGraph(pmg, AminoAcids.ZERO)
        @test partition_conductance(pmg) ≈ partition_conductance(pm)
        @test partition_robustness(pmg) ≈ partition_robustness(pm)
        @test weighted_partition_conductance(pmg) ≈ weighted_partition_conductance(pm)
        @test weighted_partition_robustness(pmg) ≈ weighted_partition_robustness(pm)
        @test partition_conductance(pmg) ≈ 1 - partition_robustness(pmg)
    end

    @testset "Weighted partition conductance" begin
        pmg = PointMutationGraph(GeneticCodes.sgc)
        pm = DistPointMutationGraph(pmg, AminoAcids.ZERO)
        labels = pm.label_order
        symbols = unique(labels)
        sizes = [count(==(s), labels) for s in symbols]
        Φs = [set_conductance(pm.graph, labels, s) for s in symbols]
        Φw = weighted_partition_conductance(pm)
        @test Φw ≈ sum(sizes .* Φs) / length(labels)
        @test Φw ≈ weighted_partition_conductance(pm.graph, labels)
        @test minimum(Φs) ≤ Φw ≤ maximum(Φs)

        # With equally sized sets the weighted mean equals the unweighted mean.
        g = pm.graph
        partition = repeat(1:4, inner=16)
        @test weighted_partition_conductance(g, partition) ≈ partition_conductance(g, partition)
    end

    @testset "Weighted partition robustness" begin
        pmg = PointMutationGraph(GeneticCodes.sgc)
        pm = DistPointMutationGraph(pmg, AminoAcids.ZERO)
        ρw = weighted_partition_robustness(pm)
        @test ρw ≈ 1 - weighted_partition_conductance(pm)
        @test ρw ≈ weighted_partition_robustness(pm.graph, pm.label_order)

        g = pm.graph
        partition = repeat(1:4, inner=16)
        @test weighted_partition_robustness(g, partition) ≈ partition_robustness(g, partition)
    end

end