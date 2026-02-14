using GCATConductance, GCATConductance.GeneticCodes, GCATConductance.AminoAcids
using GCATConductance.Conductance, GCATConductance.MutationGraphs
using Test, BioSequences

@testset "Default genetic code" begin
    sgc = GeneticCodes.sgc
    pmg = get_PointMutationGroundGraph(weighted_mutations=true)
    partition = sgc.aa_order
    diff_matrix = get_AminoacidDiffMatrix(["polar", "hydropathy"], standardized_values=true)
    pm = GCATConductance.MutationGraphs.get_point_mutation_graph(partition, pmg.graph, diff_matrix.diff_matrix)
    ρ = partition_conductance(pm, partition)
    @test_broken ρ == 0.12
end
