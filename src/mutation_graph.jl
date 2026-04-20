module MutationGraphs

export PointMutationGroundGraph, PointMutationGraph

using BioSequences
using BioCodes
using NamedArrays
using SimpleWeightedGraphs
using Graphs
using DocStringExtensions
using ..AminoAcids
using ..PointMutations
using ..GeneticCodes

# TODO
# only use weight_table (special case: all 1)

"""
    $(TYPEDEF)

A struct representing the ground graph for codon point mutations, including the weighted adjacency matrix and associated parameters.

# Notes
- Used as the basis for constructing mutation graphs during genetic code analysis and optimization.
"""
struct PointMutationGroundGraph
    "The graph object representing point mutations between tuples."
    graph::SimpleWeightedGraph
    "The adjacency matrix of mutation weights between tuples."
    adjm::NamedArray
    "Indicates whether the graph uses weighted mutation edges."
    weighted_mutations::Bool
    "The table of mutation weights used for edge construction."
    weight_table::NamedArray
end

"""
    $(TYPEDSIGNATURES)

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
    weight_table::NamedArray=opt_evolalg_weights
)
    return PointMutationGroundGraph(rna_codon_list; weighted_mutations, weight_table)
end

"""
    $(TYPEDSIGNATURES)

Constructs a `PointMutationGroundGraph` for all tuples of the underling genetic code `gc`
with edges representing possible point mutations.

# Keyword Arguments
- `weighted_mutations::Bool=false`: If `true`, assigns weights to mutation edges using the provided weight table; otherwise, 
all edges have weight 1.
- `weight_table::NamedArray=opt_evolalg_weights`: The mutation weight table to use.

# Returns
- `PointMutationGroundGraph`: The constructed ground graph containing the mutation graph and adjacency matrix.

# Notes
- Each edge in the graph represents a single nucleotide substitution between tuples.
- Used for mutation analysis and evolutionary simulations.
"""
function PointMutationGroundGraph(gc::GeneticCode;
    weighted_mutations::Bool=false,
    weight_table::NamedArray=opt_evolalg_weights
)
    tuples_list = alltuples(alphabet(gc), tuple_length(gc))
    return PointMutationGroundGraph(tuples_list; weighted_mutations, weight_table)
end


"""
    $(TYPEDSIGNATURES)

Constructs a `PointMutationGroundGraph` for all tuples in `tuple_list`
with edges representing possible point mutations.

# Keyword Arguments
- `weighted_mutations::Bool=false`: If `true`, assigns weights to mutation edges using the provided weight table; otherwise, 
all edges have weight 1.
- `weight_table::NamedArray=opt_evolalg_weights`: The mutation weight table to use.

# Returns
- `PointMutationGroundGraph`: The constructed ground graph containing the mutation graph and adjacency matrix.

# Notes
- Each edge in the graph represents a single nucleotide substitution between tuples.
- Used for mutation analysis and evolutionary simulations.
"""
function PointMutationGroundGraph(tuple_list::Vector{LongSequence{RNAAlphabet{4}}};
    weighted_mutations::Bool=false,
    weight_table::NamedArray=opt_evolalg_weights
)
    n = length(tuple_list)
    point_mutation_ground_graph_adjm =
        NamedArray(zeros(n, n), (tuple_list, tuple_list))

    for (i, t1) in enumerate(tuple_list)
        for (j, t2) in enumerate(tuple_list)
            #println(i, " ", codon_1, " ", j, " ", codon_2)
            point_mutation, mutation_position, from, to =
                PointMutations.is_point_mutation(t1, t2)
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
        weight_table
    )
end

"""
    PointMutationGraph

A struct representing the full mutation graph for codons, with amino acid assignments and mutation weights.

# Fields
- `graph::SimpleWeightedGraph`: The graph object representing mutations between codons.
- `adjm::Any`: The adjacency matrix of mutation weights.
- `label_order::NamedArray`: The mapping from codons to amino acids.
- `point_mutation_ground_graph::PointMutationGroundGraph`: The underlying ground graph for point mutations.
- `aa_diff_matrix::AminoacidDiffMatrix`: The matrix of amino acid differences used to weight mutation edges.

# Notes
- Used for weighted mutation analysis and robustness calculations in genetic code studies.
- It´s recommended to use the `PointMutationGraph` function to create instances of this struct.
"""
struct PointMutationGraph
    graph::SimpleWeightedGraph
    adjm::Any
    label_order::NamedArray
    point_mutation_ground_graph::PointMutationGroundGraph
    aa_diff_matrix::AminoacidDiffMatrix
end

"""
    $(TYPEDSIGNATURES)

Multiplies edge weight `e` and amino acid difference `d`: mult(_e_,_d_) = _e_ ⋅ (_d_ + 1)
"""
mult(e, d) = e * (d + 1)

"""
    $(TYPEDSIGNATURES)

Divides edge weight `e` by amino acid difference `d`: div(_e_,_d_) = _e_ / (_d_ + 1)

# Note: 
 - Not recommended.
"""
div(e, d) = e / (d + 1)

"""
    $(TYPEDSIGNATURES)

Adds edge weight `e` and acid difference `d`: 
add(_e_,_d_) = 1/2 _e_ + 1/2 (_d_ + 1) if _e_>0 else 0
"""
function add(e, d) 
    w = 0.5
    e > 0 ? w * e + (1-w) * d : 0
end

"""
    PointMutationGraph(
        label_order::NamedArray,
        point_mutation_ground_graph::PointMutationGroundGraph,
        aa_diff_matrix::AminoAcids.AminoacidDiffMatrix,
    ) -> PointMutationGraph

Constructs a full `PointMutationGraph` object for codons, using amino acid assignments and weighted mutation edges.

# Arguments
- `label_order::NamedArray`: The mapping from codons to amino acids.
- `point_mutation_ground_graph::PointMutationGroundGraph`: The ground graph for point mutations.
- `aa_diff_matrix::AminoAcids.AminoacidDiffMatrix`: Matrix of differences between amino acids.

# Returns
- `PointMutationGraph`: The constructed mutation graph object.

# Notes
- Edge weights in the adjacency matrix are adjusted according to amino acid differences.
- Encapsulates all relevant information for mutation and conductance analyses.
"""
function PointMutationGraph(
    label_order::NamedArray,
    point_mutation_ground_graph::PointMutationGroundGraph,
    aa_diff_matrix::AminoAcids.AminoacidDiffMatrix
)
    return PointMutationGraph(label_order, point_mutation_ground_graph, aa_diff_matrix, MutationGraphs.mult)
end

function PointMutationGraph(
    label_order::NamedArray,
    point_mutation_ground_graph::PointMutationGroundGraph,
    aa_diff_matrix::AminoAcids.AminoacidDiffMatrix,
    f::Function
)
    # TODO GUM why not use edges(point_mutation_ground_graph) to get edges?
    edges = findall(x -> x > 0, point_mutation_ground_graph.adjm)
    adjm = deepcopy(point_mutation_ground_graph.adjm) #adjacency_matrix(point_mutation_ground_graph) 
    #adjm = zeros(size(point_mutation_ground_graph.adjm)) # maybe faster?
    for e ∈ edges
        #println(e)
        #println(point_mutation_graph_adjm[e])
        #println(aa_hydropathy_diff_matrix[label_order[e[1]], label_order[e[2]]])
        #println(point_mutation_graph_adjm[e] * (aa_hydropathy_diff_matrix[label_order[e[1]], label_order[e[2]]] + 1))

        diff = aa_diff_matrix.diff_matrix[label_order[e[1]], label_order[e[2]]]
        adjm[e] = f(adjm[e], diff)
        # was: adjm[e] = adjm[e] * (aa_diff_matrix.diff_matrix[label_order[e[1]], label_order[e[2]]] + 1)
    end
    #println(point_mutation_graph_adjm)
    point_mutation_graph = SimpleWeightedGraph(adjm)
    #point_mutation_graph
    PointMutationGraph(
        point_mutation_graph,
        adjm,
        label_order,
        point_mutation_ground_graph,
        aa_diff_matrix
    )
end

end #module