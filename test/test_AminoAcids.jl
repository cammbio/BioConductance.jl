using BioConductance, BioConductance.GeneticCodes, BioConductance.AminoAcids
using BioConductance.PointMutations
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

    @testset "LabelDiff interface" begin
        chem = AminoacidDiffMatrix(["polar", "hydropathy"]; standardized_values=false)
        @test chem isa LabelDiff
        @test chem[AA_A, AA_R] == amino_acid_difference(AA_A, AA_R, ["polar", "hydropathy"],
            aa_chemical_characteristics)
        @test chem[AA_A, AA_A] == 0
        @test chem[AA_Term, AA_Term] == 0
        @test chem[AA_A, AA_Term] == AminoAcids.STOP_SIGNAL_DIST
        @test chem[AA_Term, AA_A] == AminoAcids.STOP_SIGNAL_DIST
        @test amino_acid_difference(AA_Term, AA_Term) == 0
        @test AminoAcids.description(chem) == "chemical: polar, hydropathy; standardized: false"

        @test AminoAcids.ZERO isa NamedDiffMatrix
        @test all(iszero, AminoAcids.matrix(AminoAcids.ZERO))
        @test AminoAcids.description(AminoAcids.ZERO) == "Zero label distance"

        B = AminoAcids.BLOSUM62
        @test B[AA_W, AA_W] == 0
        @test B[AA_A, AA_Term] == AminoAcids.STOP_SIGNAL_DIST
        @test B[AA_A, AA_R] ≈ (5 - (-1)) / 9

        m = NamedDiffMatrix("custom", AminoAcids.label_named_matrix(ones(21, 21)))
        @test m[AA_G, AA_V] == 1.0
        @test isconcretetype(typeof(m))
        @test isconcretetype(typeof(chem))
    end

    @testset "random_aa_adding_order" begin
        @test random_aa_adding_order(seed=1) == random_aa_adding_order(seed=1)
        @test length(random_aa_adding_order()) == 20
    end
end