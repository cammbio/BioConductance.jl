module ConductanceForGCAT

export set_conductance, set_robustness, partition_conductance, partition_robustness

using BioSequences
using SimpleWeightedGraphs
using Statistics

#Performance-Optimierung?
function set_conductance(g::SimpleWeightedGraph{Int64,Float64}, partition, set_symbol)
    v=findall(x->x == set_symbol, partition)
    #println("Index: ", v)
    sum_of_all_edges_in_set = sum(SimpleWeightedGraphs.adjacency_matrix(g)[v, :])
    #println("Summe von allen Kanten: ", sum_of_all_edges_in_set)
    sum_of_set_edges =
        sum_of_all_edges_in_set - sum(SimpleWeightedGraphs.adjacency_matrix(g)[v, v])
    #println("Summe der inneren Kanten: ", sum_of_set_edges)
    conductance = sum_of_set_edges / sum_of_all_edges_in_set
end


function set_robustness(g::SimpleWeightedGraph{Int64,Float64}, partition, set_symbol)
    1 - set_conductance(g, partition, set_symbol)
end


function partition_conductance(g::SimpleWeightedGraph{Int64,Float64}, partition)
    mean([set_conductance(g, partition, symbol) for symbol in unique(partition)])
end


function partition_robustness(g::SimpleWeightedGraph{Int64,Float64}, partition)
    mean([set_robustness(g, partition, symbol) for symbol in unique(partition)])
end

end
