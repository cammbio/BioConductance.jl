using BioConductance, BioConductance.GeneticCodes, BioConductance.AminoAcids
using BioConductance.Conductance, BioConductance.MutationGraphs, BioConductance.PointMutations
using Test, BioSequences, NamedArrays

@testset "Conductance" begin

    @testset "Default genetic code (Pawel)" begin
        pmg = PointMutationGroundGraph(GeneticCodes.sgc, weights=OneWeights(GeneticCodes.sgc))
        pm = PointMutationGraph(pmg, AminoAcids.ZERO)
        Φ = partition_conductance(pm)
        ρ = partition_robustness(pm)
        @test Φ ≈ 0.81 atol = 0.01
        @test ρ ≈ 0.19 atol = 0.01
    end


    @testset "Weighted genetic code (our paper)" begin
        pmg = PointMutationGroundGraph(GeneticCodes.sgc)
        pm = PointMutationGraph(pmg, AminoAcids.ZERO)
        Φ = partition_conductance(pm)
        ρ = partition_robustness(pm)
        @test Φ ≈ 0.12 atol = 0.01
        @test ρ ≈ 0.88 atol = 0.01
    end

end