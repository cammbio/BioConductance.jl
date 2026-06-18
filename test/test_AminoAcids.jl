using GCATConductance, GCATConductance.GeneticCodes, GCATConductance.AminoAcids
using GCATConductance.PointMutations
using Test, BioSequences, NamedArrays

@testset "Amino Acids" begin

    @testset "Metric 1" begin
        @test AminoAcids.elenaDistance([0], [0]) == 0
        @test AminoAcids.elenaDistance([1], [0]) == 1
        @test AminoAcids.elenaDistance([0], [1]) == 1
        @test AminoAcids.elenaDistance([1], [1]) == 0
        @test AminoAcids.elenaDistance([0], [0.5]) == 1
        @test AminoAcids.elenaDistance([0.5], [1]) == 1 / 3
        @test AminoAcids.elenaDistance([1], [2]) == 1 / (1 + 2)
        @test AminoAcids.elenaDistance([2], [3]) == 1 / (2 + 3)
        @test AminoAcids.elenaDistance([0], [3]) == 1
    end

    @testset "Metric 2" begin
        @test AminoAcids.elenaDistance([0, 0], [0, 0]) == 0
        @test AminoAcids.elenaDistance([1, 0], [0, 0]) == 1
        @test AminoAcids.elenaDistance([1, 1], [0, 0]) == 1
    end

    @testset "Metric 1 cosdist" begin
        @test AminoAcids.cosdist([0], [0]) == 0
        @test AminoAcids.cosdist([1], [0]) == 0
        @test AminoAcids.cosdist([0], [1]) == 0
        @test AminoAcids.cosdist([1], [1]) == 0
        @test AminoAcids.cosdist([0], [0.5]) == 0
        @test AminoAcids.cosdist([0.5], [1]) == 0
    end    
end