module Conductance

export set_conductance, set_robustness, partition_conductance, partition_robustness,
    weighted_partition_conductance, weighted_partition_robustness

using ..MutationGraphs
using BioSequences
using SimpleWeightedGraphs
using Statistics
using DocStringExtensions

"""
    $(TYPEDSIGNATURES)

Calculates the conductance of a subset of nodes within a weighted graph, given a partition and a set symbol.
Works for both undirected (`SimpleWeightedGraph`) and directed (`SimpleWeightedDiGraph`) graphs.
For directed graphs, edge weights in `g[v, :]` represent outgoing flow from the set.

# Arguments
- `g::AbstractSimpleWeightedGraph`: The weighted graph.
- `partition`: An array specifying the partition assignment for each node.
- `set_symbol`: The symbol or value identifying the subset of interest within the partition.

# Returns
- `Float64`: The conductance of the specified set, defined as the sum of weights of edges crossing the set boundary divided by the total sum of edge weights incident to the set.

# Notes
- Conductance measures how well the set is separated from the rest of the graph: lower values indicate better separation.
- Assumes the partition and set_symbol correctly define a valid subset of nodes in the graph.

# See also
[`set_robustness`](@ref), [`partition_conductance`](@ref)
"""
function set_conductance(g::AbstractSimpleWeightedGraph, partition, set_symbol)
    v = findall(x -> x == set_symbol, partition)
    sum_of_all_edges_in_set = sum(SimpleWeightedGraphs.adjacency_matrix(g)[v, :])
    sum_of_set_edges =
        sum_of_all_edges_in_set - sum(SimpleWeightedGraphs.adjacency_matrix(g)[v, v])
    sum_of_set_edges / sum_of_all_edges_in_set
end

"""
    $(TYPEDSIGNATURES)

Computes the robustness of a subset within a weighted graph, defined as 1 minus the conductance of that set.

# Arguments
- `g::AbstractSimpleWeightedGraph`: The weighted graph.
- `partition`: An array specifying the partition assignment for each node.
- `set_symbol`: The symbol or value identifying the subset within the partition.

# Returns
- `Float64`: The robustness of the specified set.

# Notes
- Robustness is interpreted as the fraction of edge weight retained within the set relative to all incident edges.
- This value ranges from 0 (no robustness) to 1 (maximum robustness, i.e., no outgoing edges).

# See also
[`set_conductance`](@ref), [`partition_robustness`](@ref)
"""
function set_robustness(g::AbstractSimpleWeightedGraph, partition, set_symbol)
    1 - set_conductance(g, partition, set_symbol)
end

"""
    $(TYPEDSIGNATURES)

Calculates the mean conductance across all unique sets in a partition of the graph.

# Arguments
- `g::AbstractSimpleWeightedGraph`: The weighted graph.
- `partition`: An array specifying the partition assignment for each node.

# Returns
- `Float64`: The average conductance of all sets in the partition.

# Notes
- Each unique value in `partition` is treated as a distinct set label.
- Conductance is computed individually for each set and then averaged.

# See also
[`set_conductance`](@ref), [`partition_robustness`](@ref)
"""
function partition_conductance(g::AbstractSimpleWeightedGraph, partition)
    mean([set_conductance(g, partition, symbol) for symbol in unique(partition)])
end

"""
    $(TYPEDSIGNATURES)

Mean conductance of the partition of `pmg` into amino acids.
For a `PointMutationGraph` only the point mutation weights are used; for a
`DistPointMutationGraph` the edges are additionally weighted by amino acid differences.
See [`partition_conductance(::AbstractSimpleWeightedGraph, ::Any)`](@ref).
"""
function partition_conductance(pmg::AbstractPointMutationGraph)
    partition_conductance(pmg.graph, partition_labels(pmg))
end

"""
    $(TYPEDSIGNATURES)

Calculates the weighted mean conductance across all unique sets in a partition of the graph,
where each set is weighted by its size, i.e. the number of nodes (symbols) assigned to it.

For sets ``S_1, \\dots, S_k`` with conductances ``Φ(S_i)`` this is
``\\sum_i |S_i| \\, Φ(S_i) / \\sum_i |S_i|``.

# Arguments
- `g`: The weighted graph.
- `partition`: An array specifying the partition assignment for each node.

# Notes
- Unlike [`partition_conductance`](@ref), larger sets (e.g. amino acids encoded by many codons)
  contribute more to the result than small ones.
- The weights sum to the number of nodes in the partition.

# See also
[`partition_conductance`](@ref), [`set_conductance`](@ref)
"""
function weighted_partition_conductance(g::AbstractSimpleWeightedGraph, partition)
    symbols = unique(partition)
    conductances = [set_conductance(g, partition, symbol) for symbol in symbols]
    sizes = [count(==(symbol), partition) for symbol in symbols]
    sum(sizes .* conductances) / sum(sizes)
end

"""
    $(TYPEDSIGNATURES)

Weighted mean conductance of the partition of `pmg` into amino acids, where each amino acid
is weighted by the number of codons assigned to it.
See [`weighted_partition_conductance(::AbstractSimpleWeightedGraph, ::Any)`](@ref).
"""
function weighted_partition_conductance(pmg::AbstractPointMutationGraph)
    weighted_partition_conductance(pmg.graph, partition_labels(pmg))
end

"""
    $(TYPEDSIGNATURES)

Calculates the mean robustness across all unique sets in a partition of the graph.

# Arguments
- `g::AbstractSimpleWeightedGraph`: The weighted graph.
- `partition`: An array specifying the partition assignment for each node.

# Returns
- `Float64`: The average robustness of all sets in the partition.

# Notes
- Each unique value in `partition` is treated as a distinct set label.
- Robustness is computed individually for each set and then averaged.

# See also
[`set_robustness`](@ref), [`partition_conductance`](@ref)
"""
function partition_robustness(g::AbstractSimpleWeightedGraph, partition)
    mean([set_robustness(g, partition, symbol) for symbol in unique(partition)])
end

"""
    $(TYPEDSIGNATURES)

Mean robustness of the partition of `pmg` into amino acids.
For a `PointMutationGraph` only the point mutation weights are used; for a
`DistPointMutationGraph` the edges are additionally weighted by amino acid differences.
See [`partition_robustness(::AbstractSimpleWeightedGraph, ::Any)`](@ref).
"""
function partition_robustness(pmg::AbstractPointMutationGraph)
    partition_robustness(pmg.graph, partition_labels(pmg))
end

"""
    $(TYPEDSIGNATURES)

Calculates the weighted mean robustness across all unique sets in a partition of the graph,
where each set is weighted by its size, i.e. the number of nodes (symbols) assigned to it.

# Arguments
- `g`: The weighted graph.
- `partition`: An array specifying the partition assignment for each node.

# Notes
- Since the weights sum to the number of nodes, this equals
  `1 - weighted_partition_conductance(g, partition)`.

# See also
[`weighted_partition_conductance`](@ref), [`partition_robustness`](@ref), [`set_robustness`](@ref)
"""
function weighted_partition_robustness(g::AbstractSimpleWeightedGraph, partition)
    symbols = unique(partition)
    robustnesses = [set_robustness(g, partition, symbol) for symbol in symbols]
    sizes = [count(==(symbol), partition) for symbol in symbols]
    sum(sizes .* robustnesses) / sum(sizes)
end

"""
    $(TYPEDSIGNATURES)

Weighted mean robustness of the partition of `pmg` into amino acids, where each amino acid
is weighted by the number of codons assigned to it.
See [`weighted_partition_robustness(::AbstractSimpleWeightedGraph, ::Any)`](@ref).
"""
function weighted_partition_robustness(pmg::AbstractPointMutationGraph)
    weighted_partition_robustness(pmg.graph, partition_labels(pmg))
end

end
