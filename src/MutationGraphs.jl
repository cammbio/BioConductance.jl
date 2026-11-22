module MutationGraphs

export AbstractPointMutationGraph, PointMutationGraph, DistPointMutationGraph,
    partition_labels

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

"Point mutation graphs whose partition into amino acids can be evaluated."
abstract type AbstractPointMutationGraph end

"""
    $(TYPEDEF)

A struct representing the point mutation graph for codons, including the weighted adjacency matrix and associated parameters.
Parametric on `G<:AbstractSimpleWeightedGraph` so that both undirected (`SimpleWeightedGraph`) and directed (`SimpleWeightedDiGraph`) graphs are supported.

# Fields
$(TYPEDFIELDS)

# Notes
- Used as the basis for constructing mutation graphs during genetic code analysis and optimization.
"""
struct PointMutationGraph{G<:AbstractSimpleWeightedGraph} <: AbstractPointMutationGraph
    "The underlying code"
    gc::GeneticCode
    "The graph object representing point mutations between tuples."
    graph::G
    "The adjacency matrix of mutation weights between tuples."
    adjm::NamedArray
    "The table of mutation weights used for edge construction."
    weights::Weights
end

# TODO use function for label_order?
"Amino acid assigned to each tuple (node) of the graph, i.e. the partition of its nodes."
partition_labels(pmg::PointMutationGraph) = pmg.gc.label_order

BioCodes.GeneticCode(pmg::PointMutationGraph) = pmg.gc

"""
    $(TYPEDSIGNATURES)

Constructs a `PointMutationGraph` for all tuples of the underling genetic code `gc`
with edges representing possible point mutations.

# Keyword Arguments
- `weights::Weights=opt_evolalg_weights`: The mutation weight table to use.

# Returns
- `PointMutationGraph`: The constructed point mutation graph containing the mutation graph and adjacency matrix.

# Notes
- Each edge in the graph represents a single nucleotide substitution between tuples.
- Used for mutation analysis and evolutionary simulations.
"""
function PointMutationGraph(
    gc::GeneticCode;
    weights::Weights=opt_evolalg_weights
)
    tuple_list = alltuples(gc)
    n = length(tuple_list)
    point_mutation_graph_adjm =
        NamedArray(zeros(n, n), (tuple_list, tuple_list))

    for (i, t1) in enumerate(tuple_list)
        for (j, t2) in enumerate(tuple_list)
            point_mutation, mutation_position, from, to =
                PointMutations.is_point_mutation(t1, t2)
            if point_mutation
                point_mutation_graph_adjm[i, j] = point_mutation_weight(
                    from,
                    to,
                    mutation_position,
                    weights
                )
            end
        end
    end

    directed = !issymmetric(weights)
    point_mutation_graph = if directed
        SimpleWeightedDiGraph(point_mutation_graph_adjm)
    else
        SimpleWeightedGraph(point_mutation_graph_adjm)
    end

    PointMutationGraph(
        gc,
        point_mutation_graph,
        point_mutation_graph_adjm,
        weights
    )
end

"""
    $(TYPEDEF)

A struct representing the full mutation graph for codons, with amino acid assignments and mutation weights.
Parametric on `G<:AbstractSimpleWeightedGraph` (this graph's type) and `H<:AbstractSimpleWeightedGraph` (the underlying point mutation graph's type),
enabling fully type-stable dispatch for both undirected and directed variants.

# Fields
$(TYPEDFIELDS)

# Notes
- Used for weighted mutation analysis and robustness calculations in genetic code studies.
- It´s recommended to use the `DistPointMutationGraph` function to create instances of this struct.
"""
struct DistPointMutationGraph{G<:AbstractSimpleWeightedGraph,H<:AbstractSimpleWeightedGraph} <: AbstractPointMutationGraph
    "The graph object representing mutations between codons."
    graph::G
    "The adjacency matrix of mutation weights."
    adjm::Any
    "The mapping from codons to amino acids."
    label_order::NamedArray # deprecated
    "The underlying (unweighted by amino acid differences) point mutation graph."
    point_mutation_graph::PointMutationGraph{H}
    "The matrix of amino acid differences used to weight mutation edges."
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
    $(TYPEDSIGNATURES)

Constructs a full `DistPointMutationGraph` object for the genetic code 
defined in `point_mutation_graph`, using amino acid assignments as defined in `aa_diff_matrix`.
The function `f` specifies the computation of the amino acid differences.

# Arguments
- `point_mutation_graph::PointMutationGraph`: The underlying point mutation graph.
- `aa_diff_matrix::AminoAcids.AminoacidDiffMatrix`: Matrix of differences between amino acids.

# Notes
- Edge weights in the adjacency matrix are adjusted according to amino acid differences.
- Encapsulates all relevant information for mutation and conductance analyses.
"""
function DistPointMutationGraph(
    point_mutation_graph::PointMutationGraph,
    aa_diff_matrix::AminoAcids.AminoacidDiffMatrix;
    ef=MutationGraphs.mult
)
    label_order = point_mutation_graph.gc.label_order
    OverwrittenDistPointMutationGraph(label_order, point_mutation_graph, aa_diff_matrix; ef)
end

"""
    $(TYPEDSIGNATURES)

Constructs a full `DistPointMutationGraph` object for the genetic code 
defined in `point_mutation_graph` where the label order is redefined compared
to the label order in the underlying genetic code in `point_mutation_graph`.
The function `ef` specifies the computation of the amino acid differences.
    
# Arguments
- `label_order::NamedArray`: The (new) mapping from tuples to amino acids.
- `point_mutation_graph::PointMutationGraph`: The underlying point mutation graph.
- `aa_diff_matrix::AminoAcids.AminoacidDiffMatrix`: Matrix of differences between amino acids.

# Notes
- Edge weights in the adjacency matrix are adjusted according to amino acid differences.
- Encapsulates all relevant information for mutation and conductance analyses.
"""
function OverwrittenDistPointMutationGraph(
    label_order::NamedVector,
    point_mutation_graph::PointMutationGraph{G},
    aa_diff_matrix::AminoAcids.AminoacidDiffMatrix;
    ef=MutationGraphs.mult
) where {G<:AbstractSimpleWeightedGraph}
    if length(label_order) ≠ length(point_mutation_graph.gc)
        l1 = length(label_order)
        l2 = length(point_mutation_graph.gc)
        throw("Cannot overwrite labels as the arrays have different lengths: $(l1) ≠ $(l2)")
    end

    g = point_mutation_graph.graph
    n = nv(g)
    raw = zeros(n, n)  # fresh matrix avoids deepcopy of the point mutation graph's adjm
    undirected = !Graphs.is_directed(g)
    for e in Graphs.edges(g)  # iterate actual edges only, avoids findall over full matrix
        i, j, w = src(e), dst(e), weight(e)
        d = aa_diff_matrix.diff_matrix[label_order[i], label_order[j]]
        new_w = ef(w, d)
        raw[i, j] = new_w
        if undirected
            raw[j, i] = new_w
        end
    end
    tuple_names = names(point_mutation_graph.adjm, 1)  # reuse codon names from point mutation graph
    adjm = NamedArray(raw, (tuple_names, tuple_names))
    dist_point_mutation_graph = G(adjm)  # propagate the graph kind (undirected or directed)
    DistPointMutationGraph(
        dist_point_mutation_graph,
        adjm,
        label_order,
        point_mutation_graph,
        aa_diff_matrix
    )
end

partition_labels(pmg::DistPointMutationGraph) = pmg.label_order

function BioCodes.GeneticCode(dpmg::DistPointMutationGraph)
    gc = dpmg.point_mutation_graph.gc
    BioCodes.GeneticCode(tuple_length(gc), alphabet(gc), dpmg.label_order.array)
end

Base.show(io::IO, pmg::AbstractPointMutationGraph) = show(io, GeneticCode(pmg))

end #module