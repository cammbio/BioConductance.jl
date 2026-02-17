module MutationGraphs

export get_PointMutationGroundGraph, PointMutationGroundGraph, PointMutationGraph, PointMutationGraph

using BioSequences
using NamedArrays
using SimpleWeightedGraphs
using Graphs
using Plots
using ..AminoAcids
using ..PointMutations
using ..GeneticCodes

"""
    PointMutationGroundGraph

A struct representing the ground graph for codon point mutations, including the weighted adjacency matrix and associated parameters.

# Fields
- `graph::SimpleWeightedGraph`: The graph object representing point mutations between codons.
- `adjm::NamedArray`: The adjacency matrix of mutation weights between codons.
- `weighted_mutations::Bool`: Indicates whether the graph uses weighted mutation edges.
- `weight_table::NamedArray`: The table of mutation weights used for edge construction.

# Notes
- Used as the basis for constructing mutation graphs during genetic code analysis and optimization.
- It´s recommended to use the `get_PointMutationGroundGraph` function to create instances of this struct.
"""
struct PointMutationGroundGraph
    graph::SimpleWeightedGraph
    adjm::NamedArray
    weighted_mutations::Bool
    weight_table::NamedArray
end

"""
    PointMutationGroundGraph(; weighted_mutations::Bool=false, weight_table::NamedArray=opt_evolalg_weights) -> PointMutationGroundGraph

Constructs a `PointMutationGroundGraph` for all codons, with edges representing possible point mutations.

# Keyword Arguments
- `weighted_mutations::Bool=false`: If `true`, assigns weights to mutation edges using the provided weight table; otherwise, 
all edges have weight 1.
- `weight_table::NamedArray=opt_evolalg_weights`: The mutation weight table to use.

# Returns
- `PointMutationGroundGraph`: The constructed ground graph containing the mutation graph and adjacency matrix.

# Notes
- Each edge in the graph represents a single nucleotide substitution between codons.
- Used for mutation analysis and evolutionary simulations.
"""
function PointMutationGroundGraph(;
    weighted_mutations::Bool=false,
    weight_table::NamedArray=opt_evolalg_weights,
)
    point_mutation_ground_graph_adjm =
        NamedArray(zeros(64, 64), (GeneticCodes.rna_codon_list, GeneticCodes.rna_codon_list))

    for (i, codon_1) in enumerate(rna_codons)
        for (j, codon_2) in enumerate(rna_codons)
            #println(i, " ", codon_1, " ", j, " ", codon_2)
            point_mutation, mutation_position, from, to =
                PointMutations.is_point_mutation(codon_1, codon_2)
            if point_mutation
                #println(codon_1," -> ", codon_2)
                if weighted_mutations == true
                    point_mutation_ground_graph_adjm[i, j] = get_point_mutation_weight(
                        from=from,
                        to=to,
                        position=mutation_position,
                        weight_table=weight_table,
                    )
                else
                    point_mutation_ground_graph_adjm[i, j] = 1
                end
                #point_mutation_graph_adjm[j,i]=1
            end
        end

    end

    point_mutation_ground_graph = SimpleWeightedGraph(point_mutation_ground_graph_adjm)
    #point_mutation_ground_graph, point_mutation_ground_graph_adjm

    PointMutationGroundGraph(
        point_mutation_ground_graph,
        point_mutation_ground_graph_adjm,
        weighted_mutations,
        weight_table,
    )
end

"""
    PointMutationGraph

A struct representing the full mutation graph for codons, with amino acid assignments and mutation weights.

# Fields
- `graph::SimpleWeightedGraph`: The graph object representing mutations between codons.
- `adjm::Any`: The adjacency matrix of mutation weights.
- `aa_order::NamedArray`: The mapping from codons to amino acids.
- `point_mutation_ground_graph::PointMutationGroundGraph`: The underlying ground graph for point mutations.
- `aa_diff_matrix::AminoacidDiffMatrix`: The matrix of amino acid differences used to weight mutation edges.

# Notes
- Used for weighted mutation analysis and robustness calculations in genetic code studies.
- It´s recommended to use the `PointMutationGraph` function to create instances of this struct.
"""
struct PointMutationGraph
    graph::SimpleWeightedGraph
    adjm::Any
    aa_order::NamedArray
    point_mutation_ground_graph::PointMutationGroundGraph
    aa_diff_matrix::AminoacidDiffMatrix
end


"""
    PointMutationGraph(
        aa_order::NamedArray,
        point_mutation_ground_graph::PointMutationGroundGraph,
        aa_diff_matrix::AminoAcids.AminoacidDiffMatrix,
    ) -> PointMutationGraph

Constructs a full `PointMutationGraph` object for codons, using amino acid assignments and weighted mutation edges.

# Arguments
- `aa_order::NamedArray`: The mapping from codons to amino acids.
- `point_mutation_ground_graph::PointMutationGroundGraph`: The ground graph for point mutations.
- `aa_diff_matrix::AminoAcids.AminoacidDiffMatrix`: Matrix of differences between amino acids.

# Returns
- `PointMutationGraph`: The constructed mutation graph object.

# Notes
- Edge weights in the adjacency matrix are adjusted according to amino acid differences.
- Encapsulates all relevant information for mutation and conductance analyses.
"""
function PointMutationGraph(
    aa_order::NamedArray,
    point_mutation_ground_graph::PointMutationGroundGraph,
    aa_diff_matrix::AminoAcids.AminoacidDiffMatrix,
)
    edges = findall(x -> x > 0, point_mutation_ground_graph.adjm)
    point_mutation_graph_adjm = deepcopy(point_mutation_ground_graph.adjm) #adjacency_matrix(point_mutation_ground_graph) 
    for e in edges
        #println(e)
        #println(point_mutation_graph_adjm[e])
        #println(aa_hydropathy_diff_matrix[aa_order[e[1]], aa_order[e[2]]])
        #println(point_mutation_graph_adjm[e] * (aa_hydropathy_diff_matrix[aa_order[e[1]], aa_order[e[2]]] + 1))

        # TODO GUM experimental
        point_mutation_graph_adjm[e] =
            point_mutation_graph_adjm[e] *
            (aa_diff_matrix.diff_matrix[aa_order[e[1]], aa_order[e[2]]] + 1)

        #w = 0.01
        #point_mutation_graph_adjm[e] = if point_mutation_graph_adjm[e] > 0
        #    w * point_mutation_graph_adjm[e] + (1-w) * aa_diff_matrix.diff_matrix[aa_order[e[1]], aa_order[e[2]]]
        #else 
        #    0
        #end
    end
    #println(point_mutation_graph_adjm)
    point_mutation_graph = SimpleWeightedGraph(point_mutation_graph_adjm)
    #point_mutation_graph
    PointMutationGraph(
        point_mutation_graph,
        point_mutation_graph_adjm,
        aa_order,
        point_mutation_ground_graph,
        aa_diff_matrix
    )

end
end #module