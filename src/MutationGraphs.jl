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

struct Settings
    weights::Weights
    aa_diff_matrix::AminoAcids.AminoacidDiffMatrix
end

"""
    $(TYPEDEF)

A struct representing the ground graph for codon point mutations, including the weighted adjacency matrix and associated parameters.
Parametric on `G<:AbstractSimpleWeightedGraph` so that both undirected (`SimpleWeightedGraph`) and directed (`SimpleWeightedDiGraph`) graphs are supported.

# Notes
- Used as the basis for constructing mutation graphs during genetic code analysis and optimization.
"""
struct PointMutationGroundGraph{G<:AbstractSimpleWeightedGraph}
    "The underlying code"
    gc::GeneticCode
    "The graph object representing point mutations between tuples."
    graph::G
    "The adjacency matrix of mutation weights between tuples."
    adjm::NamedArray
    "The table of mutation weights used for edge construction."
    weights::Weights
end


"""
    $(TYPEDSIGNATURES)

Constructs a `PointMutationGroundGraph` for all tuples of the underling genetic code `gc`
with edges representing possible point mutations.

# Keyword Arguments
- `weights::Weights=opt_evolalg_weights`: The mutation weight table to use.

# Returns
- `PointMutationGroundGraph`: The constructed ground graph containing the mutation graph and adjacency matrix.

# Notes
- Each edge in the graph represents a single nucleotide substitution between tuples.
- Used for mutation analysis and evolutionary simulations.
"""
function PointMutationGroundGraph(
    gc::GeneticCode;
    weights::Weights=opt_evolalg_weights
)
    tuple_list = alltuples(gc)
    n = length(tuple_list)
    point_mutation_ground_graph_adjm =
        NamedArray(zeros(n, n), (tuple_list, tuple_list))

    for (i, t1) in enumerate(tuple_list)
        for (j, t2) in enumerate(tuple_list)
            point_mutation, mutation_position, from, to =
                PointMutations.is_point_mutation(t1, t2)
            if point_mutation
                point_mutation_ground_graph_adjm[i, j] = point_mutation_weight(
                    from,
                    to,
                    mutation_position,
                    weights
                )
            end
        end
    end

    directed = !issymmetric(weights)
    point_mutation_ground_graph = if directed
        SimpleWeightedDiGraph(point_mutation_ground_graph_adjm)
    else
        SimpleWeightedGraph(point_mutation_ground_graph_adjm)
    end

    PointMutationGroundGraph(
        gc,
        point_mutation_ground_graph,
        point_mutation_ground_graph_adjm,
        weights
    )
end


"""
    PointMutationGraph{G,H}

A struct representing the full mutation graph for codons, with amino acid assignments and mutation weights.
Parametric on `G<:AbstractSimpleWeightedGraph` (this graph's type) and `H<:AbstractSimpleWeightedGraph` (the ground graph's type),
enabling fully type-stable dispatch for both undirected and directed variants.

# Fields
- `graph::G`: The graph object representing mutations between codons.
- `adjm::Any`: The adjacency matrix of mutation weights.
- `label_order::NamedArray`: The mapping from codons to amino acids.
- `point_mutation_ground_graph::PointMutationGroundGraph{H}`: The underlying ground graph for point mutations.
- `aa_diff_matrix::AminoacidDiffMatrix`: The matrix of amino acid differences used to weight mutation edges.

# Notes
- Used for weighted mutation analysis and robustness calculations in genetic code studies.
- It´s recommended to use the `PointMutationGraph` function to create instances of this struct.
"""
struct PointMutationGraph{G<:AbstractSimpleWeightedGraph, H<:AbstractSimpleWeightedGraph}
    graph::G
    adjm::Any
    label_order::NamedArray # deprecated
    point_mutation_ground_graph::PointMutationGroundGraph{H}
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
    e > 0 ? w * e + (1 - w) * d : 0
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
    point_mutation_ground_graph::PointMutationGroundGraph,
    aa_diff_matrix::AminoAcids.AminoacidDiffMatrix
)
    return PointMutationGraph(point_mutation_ground_graph, aa_diff_matrix, MutationGraphs.mult)
end

"""
    $(TYPEDSIGNATURES)

Constructs a full `PointMutationGraph` object for the genetic code 
defined in `point_mutation_ground_graph`, using amino acid assignments as defined in `aa_diff_matrix`.
The function `f` specifies the computation of the amino acid differences.

# Arguments
- `point_mutation_ground_graph::PointMutationGroundGraph`: The ground graph for point mutations.
- `aa_diff_matrix::AminoAcids.AminoacidDiffMatrix`: Matrix of differences between amino acids.

# Notes
- Edge weights in the adjacency matrix are adjusted according to amino acid differences.
- Encapsulates all relevant information for mutation and conductance analyses.
"""
function PointMutationGraph(
    point_mutation_ground_graph::PointMutationGroundGraph,
    aa_diff_matrix::AminoAcids.AminoacidDiffMatrix,
    f::Function
)
    label_order = point_mutation_ground_graph.gc.label_order
    OverwrittenPointMutationGraph(label_order, point_mutation_ground_graph, aa_diff_matrix, f)
end

"""
    $(TYPEDSIGNATURES)

Constructs a full `PointMutationGraph` object for the genetic code 
defined in `point_mutation_ground_graph` where the label order is redefined compared
to the label order in the underlying genetic code in `point_mutation_ground_graph`.
The function `f` specifies the computation of the amino acid differences.
    
# Arguments
- `label_order::NamedArray`: The (new) mapping from tuples to amino acids.
- `point_mutation_ground_graph::PointMutationGroundGraph`: The ground graph for point mutations.
- `aa_diff_matrix::AminoAcids.AminoacidDiffMatrix`: Matrix of differences between amino acids.

# Notes
- Edge weights in the adjacency matrix are adjusted according to amino acid differences.
- Encapsulates all relevant information for mutation and conductance analyses.
"""
function OverwrittenPointMutationGraph(
    label_order::NamedVector,
    point_mutation_ground_graph::PointMutationGroundGraph{G},
    aa_diff_matrix::AminoAcids.AminoacidDiffMatrix,
    f::Function
) where {G<:AbstractSimpleWeightedGraph}
    if length(label_order) ≠ length(point_mutation_ground_graph.gc)
        l1 = length(label_order)
        l2 = length(point_mutation_ground_graph.gc)
        throw("Cannot overwrite labels as the arrays have different lengths: $(l1) ≠ $(l2)")
    end

    g = point_mutation_ground_graph.graph
    n = nv(g)
    raw = zeros(n, n)  # fresh matrix avoids deepcopy of the ground graph's adjm
    undirected = !Graphs.is_directed(g)
    for e in Graphs.edges(g)  # iterate actual edges only, avoids findall over full matrix
        i, j, w = src(e), dst(e), weight(e)
        d = aa_diff_matrix.diff_matrix[label_order[i], label_order[j]]
        new_w = f(w, d)
        raw[i, j] = new_w
        if undirected
            raw[j, i] = new_w
        end
    end
    tuple_names = names(point_mutation_ground_graph.adjm, 1)  # reuse codon names from ground graph
    adjm = NamedArray(raw, (tuple_names, tuple_names))
    point_mutation_graph = G(adjm)  # propagate the graph kind (undirected or directed)
    PointMutationGraph(
        point_mutation_graph,
        adjm,
        label_order,
        point_mutation_ground_graph,
        aa_diff_matrix
    )
end

function OverwrittenPointMutationGraph(
    label_order::NamedVector,
    point_mutation_ground_graph::PointMutationGroundGraph,
    aa_diff_matrix::AminoAcids.AminoacidDiffMatrix,
)
    OverwrittenPointMutationGraph(label_order, point_mutation_ground_graph, aa_diff_matrix, mult)
end

end #module