using GCATConductance, GCATConductance.GeneticCodes
using Test, BioSequences

@testset "Genetic Code" begin

    @testset "Default genetic code" begin
        gc1 = GeneticCode()
        gc2 = GCATConductance.GeneticCodes.sgc
        @test gc1 == gc2
    end

    @testset "add one aa" begin
        gc = GeneticCode(fill(AA_Term, 64))
        b = [i == 1 for i in 1:64]
        gc = add_new_aa_to_gc(gc, AA_A, b)
        @test gc.aa_order[1] == AA_A
        @test all(gc.aa_order[2:end] .== AA_Term)

        gc = GeneticCode(fill(AA_Term, 64))
        b = [i == 1 for i in 1:64]
        add_new_aa_to_gc!(gc, AA_A, b)
        @test gc.aa_order[1] == AA_A
        @test all(gc.aa_order[2:end] .== AA_Term)
    end

    @testset "add many aa" begin
        gc = GeneticCode(fill(AA_Term, 64))
        p = zeros(Int, 64)
        p[30] = 1
        p[54] = 2
        gc = add_new_aa_to_gc(gc, [AA_A, AA_V], p)
        @test gc.aa_order[30] == AA_A
        @test gc.aa_order[54] == AA_V
        @test all(gc.aa_order[[1:29..., 31:53..., 55:end...]] .== AA_Term)
    end

    @testset "add many aa 2" begin
        gc = GeneticCode(fill(AA_Term, 64))
        p = zeros(Int, 64)
        p[30] = 1
        p[54] = 2
        add_new_aa_to_gc!(gc, [AA_A, AA_V], p)
        @test_skip gc.aa_order[30] == AA_A
        @test_skip gc.aa_order[54] == AA_V
        @test all(gc.aa_order[[1:29..., 31:53..., 55:end...]] .== AA_Term)
    end

    @testset "accordance" begin
        gc = GeneticCode()
        @test sgc_accordance(gc) == 0 # no differences
        # UUU: F -> A
        replace!(gc, rna"UUU" => AA_A)
        @test sgc_accordance(gc) == 1
    end

    @testset "Transformation constructor" begin
        #nt = Dict(RNA_A => RNA_A, RNA_C => RNA_C, RNA_G => RNA_G, RNA_U => RNA_U)
        #pos = Dict(1 => 1, 1 => 1, 3 => 3)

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
        gc = GeneticCode()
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
        @test sgc == gc0
    end

end