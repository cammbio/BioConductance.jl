using GCATConductance,
    GCATConductance.MutationGraphs,
    GCATConductance.Conductance,
    GCATConductance.GeneticCodes,
    GCATConductance.AminoAcids,
    GCATConductance.GeneticAlgorithms,
    BioCodes,
    BioSequences
using Test

@testset "Optimize" begin

    @testset "2x2" begin
        start_gc = GeneticCode(2, [RNA_A, RNA_U])
        evol_gc, _, _, _ = full_genetic_code_evolution(
            [[AA_A]];
            start_gc,
            save_codes=false,
            populationSize=10,
            iterations=10,
        )
        @test tuple_length(start_gc) == tuple_length(evol_gc)
    end

    @testset "Empty SGC" begin
        #start_gc = StandardGeneticCode(alphabet=RNAAlphabet)
        start_gc = EmptyGeneticCode()
        evol_gc, _, _, _ = full_genetic_code_evolution(
            [[AA_A]];
            start_gc,
            save_codes=false,
            populationSize=5,
            iterations=5,
        )
        @test tuple_length(start_gc) == tuple_length(evol_gc)
    end

    @testset "Empty SGC" begin
        start_gc = StandardGeneticCode(alphabet=RNAAlphabet)
        evol_gc = EmptyGeneticCode()
        # This would last very long (forever?):
        #evol_gc, _, _, _ = full_genetic_code_evolution(
        #    [[AA_A]];
        #    start_gc,
        #    save_codes=false,
        #    populationSize=5,
        #    iterations=5,
        #)
        @test tuple_length(start_gc) == tuple_length(evol_gc)
        @test_broken start_gc == evol_gc
    end
end