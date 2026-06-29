module Conductance

export set_conductance, set_robustness, partition_conductance, partition_robustness

using ..MutationGraphs
using BioSequences
using SimpleWeightedGraphs
using Statistics

#Performance-Optimierung?
"""
    set_conductance(g::AbstractSimpleWeightedGraph, partition, set_symbol) -> Float64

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
    #println("Index: ", v)
    sum_of_all_edges_in_set = sum(SimpleWeightedGraphs.adjacency_matrix(g)[v, :])
    #println("Summe von allen Kanten: ", sum_of_all_edges_in_set)
    sum_of_set_edges =
        sum_of_all_edges_in_set - sum(SimpleWeightedGraphs.adjacency_matrix(g)[v, v])
    #println("Summe der inneren Kanten: ", sum_of_set_edges)
    conductance = sum_of_set_edges / sum_of_all_edges_in_set
end

"""
    set_robustness(g::AbstractSimpleWeightedGraph, partition, set_symbol) -> Float64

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
    partition_conductance(g::AbstractSimpleWeightedGraph, partition) -> Float64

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

function partition_conductance(pmg::PointMutationGraph)
    mean([set_conductance(pmg.graph, pmg.label_order, symbol) for symbol in unique(pmg.label_order)])
end

"""
    partition_robustness(g::AbstractSimpleWeightedGraph, partition) -> Float64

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

function partition_robustness(pmg::PointMutationGraph)
    mean([set_robustness(pmg.graph, pmg.label_order, symbol) for symbol in unique(pmg.label_order)])
end

end
