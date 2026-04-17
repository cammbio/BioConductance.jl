using GCATConductance, GCATConductance.GeneticCodes, GCATConductance.AminoAcids
using GCATConductance.Conductance, GCATConductance.MutationGraphs
using Test, BioSequences, NamedArrays

@testset "Conductance" begin

    @testset "Default genetic code (Pawel)" begin
        pmg = PointMutationGroundGraph(weighted_mutations=false)
        pm = PointMutationGraph(GeneticCodes.sgc.label_order, pmg, AminoAcids.ZERO)
        Φ = partition_conductance(pm)
        ρ = partition_robustness(pm)
        @test Φ ≈ 0.81 atol = 0.01
        @test ρ ≈ 0.19 atol = 0.01
    end


    @testset "Weighted genetic code (our paper)" begin
        pmg = PointMutationGroundGraph(weighted_mutations=true)
        pm = PointMutationGraph(GeneticCodes.sgc.label_order, pmg, AminoAcids.ZERO)
        Φ = partition_conductance(pm)
        ρ = partition_robustness(pm)
        @test Φ ≈ 0.12 atol = 0.01
        @test ρ ≈ 0.88 atol = 0.01
    end

end