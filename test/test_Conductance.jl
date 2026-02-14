using GCATConductance, GCATConductance.GeneticCodes, GCATConductance.AminoAcids
using GCATConductance.Conductance, GCATConductance.MutationGraphs
using Test, BioSequences, NamedArrays

const aa_zero_diff_matrix = NamedArray(
    zeros(Float64, 21, 21),
    (standard_amino_acids, standard_amino_acids),
    ("minuend", "subtrahend"),
)

@testset "Default genetic code (Pawel)" begin
    sgc = GeneticCodes.sgc
    pmg = get_PointMutationGroundGraph(weighted_mutations=false)

    partition = sgc.aa_order # why do I need this parameter?
    pm = GCATConductance.MutationGraphs.get_point_mutation_graph(partition, pmg.graph, aa_zero_diff_matrix)
    Φ = partition_conductance(pm, partition)
    ρ = partition_robustness(pm, partition)
    @test Φ ≈ 0.81 atol = 0.01
    @test ρ ≈ 0.19 atol = 0.01
end


@testset "Weighted genetic code" begin
    sgc = GeneticCodes.sgc
    pmg = get_PointMutationGroundGraph(weighted_mutations=true)

    partition = sgc.aa_order # why do I need this parameter?
    pm = GCATConductance.MutationGraphs.get_point_mutation_graph(partition, pmg.graph, aa_zero_diff_matrix)
    Φ = partition_conductance(pm, partition)
    ρ = partition_robustness(pm, partition)
    @test Φ ≈ 0.12 atol = 0.01
    @test ρ ≈ 0.88 atol = 0.01
end