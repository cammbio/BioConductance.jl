using GCATConductance, GCATConductance.GeneticCodes
using Test, BioSequences

@testset "Genetic Code" begin

    @testset "Default genetic code" begin
        gc1 = StandardGeneticCode(alphabet=RNAAlphabet)
        gc2 = GCATConductance.GeneticCodes.sgc
        @test gc1 == gc2
    end

    @testset "add one aa" begin
        gc = EmptyGeneticCode()
        b = [i == 1 for i in 1:64]
        gc = add_new_aa_to_gc(gc, AA_A, b)
        @test gc.label_order[1] == AA_A
        @test all(gc.label_order[2:end] .== AA_Term)

        gc = EmptyGeneticCode()
        b = [i == 1 for i in 1:64]
        add_new_aa_to_gc!(gc, AA_A, b)
        @test gc.label_order[1] == AA_A
        @test all(gc.label_order[2:end] .== AA_Term)
    end

    @testset "add many aa" begin
        gc = EmptyGeneticCode()
        p = zeros(Int, 64)
        p[30] = 1
        p[54] = 2
        gc = add_new_aa_to_gc(gc, [AA_A, AA_V], p)
        @test gc.label_order[30] == AA_A
        @test gc.label_order[54] == AA_V
        @test all(gc.label_order[[1:29..., 31:53..., 55:end...]] .== AA_Term)
    end

    @testset "add many aa 2" begin
        gc = EmptyGeneticCode()
        p = zeros(Int, 64)
        p[30] = 1
        p[54] = 2
        add_new_aa_to_gc!(gc, [AA_A, AA_V], p)
        @test_skip gc.label_order[30] == AA_A
        @test_skip gc.label_order[54] == AA_V
        @test all(gc.label_order[[1:29..., 31:53..., 55:end...]] .== AA_Term)
    end

    @testset "accordance sgc" begin
        gc = StandardGeneticCode(alphabet=RNAAlphabet)
        @test sgc_accordance(gc) == 0 # no differences
        # UUU: F -> A
        replace!(gc, rna"UUU" => AA_A)
        @test sgc_accordance(gc) == 1
    end

    @testset "accordance empty code" begin
        gc = EmptyGeneticCode()
        @test sgc_accordance(gc) == 0 # no differences
        # UUU: * -> F # correct assignment
        replace!(gc, rna"UUU" => AA_F)
        @test sgc_accordance(gc) == 1
        # UUC: * -> F # correct assignment
        replace!(gc, rna"UUC" => AA_F) # F has two codons, one is still wrong.
        @test sgc_accordance(gc) == 0 # All F codons are now correct.
        # UUA: * -> G # wrong assignment and new AA.
        replace!(gc, rna"UUA" => AA_G)
        @test sgc_accordance(gc) == 4 # G has four codons, all are wrong.
        # UUA: * -> G # wrong assignment
        replace!(gc, rna"CCC" => AA_G) # yet another wrong assignment
        @test sgc_accordance(gc) == 4 # error remains the same.
    end

    @testset "Transformation constructor" begin
        gc = transform(sgc, Transformation([RNA_A, RNA_C, RNA_G, RNA_U], [1, 2, 3]))
        @test sgc == gc

        gc2 = transform(sgc, Transformation(RNA_A, RNA_C, RNA_G, RNA_U, 1, 2, 3))
        @test sgc == gc2
    end

    @testset "Transformation reverse" begin
        tr = Transformation(RNA_C, RNA_A, RNA_G, RNA_U, 2, 1, 3)
        trr = reverse(tr)
        gc = transform(transform(sgc, tr), trr)

        @test sgc == gc
    end

    @testset "isomorph accordance" begin
        gc = StandardGeneticCode(alphabet=RNAAlphabet)
        hits = isomorph_sgc_accordance(gc)
        @test length(hits) == 1
        id, mismatch = hits[1]
        @test mismatch == 0
        # UUU: F -> A
        replace!(gc, rna"UUU" => AA_A)
        hits = isomorph_sgc_accordance(gc)
        @test length(hits) > 0
        id, mismatch = hits[1]
        @test mismatch == 1
    end

    @testset "isomorph accordance 2" begin
        gc = isomorph_sgc_list[42] # Take a variant.
        hits = isomorph_sgc_accordance(gc)
        @test length(hits) == 1
        id, mismatch = hits[1]
        @test mismatch == 0
    end

    @testset "info" begin
        gc = isomorph_sgc_list[85] # Take some variant.
        tr = isomorph_info[85]
        trr = reverse(tr) # reverse transformation
        gc0 = transform(gc, trr) # Should give the SGC.
        @test_broken sgc == gc0
    end

end