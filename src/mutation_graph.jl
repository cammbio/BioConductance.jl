# TODO Notebooks (?)

module MutationGraphs

export get_PointMutationGroundGraph,
    PointMutationGroundGraph, get_PointMutationGraph, PointMutationGraph

using BioSequences
using NamedArrays
using SimpleWeightedGraphs
using Graphs
using Plots
using ..AminoAcids
using ..PointMutations
using ..GeneticCodes
using ..Conductance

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

# TODO this seems to be a constructor:
"""
    get_PointMutationGroundGraph(; weighted_mutations::Bool=false, weight_table::NamedArray=opt_evolalg_weights) -> PointMutationGroundGraph

Constructs a `PointMutationGroundGraph` for all codons, with edges representing possible point mutations.

# Keyword Arguments
- `weighted_mutations::Bool=false`: If `true`, assigns weights to mutation edges using the provided weight table; otherwise, all edges have weight 1.
- `weight_table::NamedArray=opt_evolalg_weights`: The mutation weight table to use.

# Returns
- `PointMutationGroundGraph`: The constructed ground graph containing the mutation graph and adjacency matrix.

# Notes
- Each edge in the graph represents a single nucleotide substitution between codons.
- Used for mutation analysis and evolutionary simulations.
"""
function get_PointMutationGroundGraph(;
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
- It´s recommended to use the `get_PointMutationGraph` function to create instances of this struct.
"""
struct PointMutationGraph
    graph::SimpleWeightedGraph
    adjm::Any
    aa_order::NamedArray
    point_mutation_ground_graph::PointMutationGroundGraph
    aa_diff_matrix::AminoacidDiffMatrix
end


#Frage ist es besser erst die Differenzen auszurechen und dann jeweils darauf zuzugreifen oder jedesmal neu auszurechenen?
#Vorallem wegen dem hintergedanken, dass man der Funktion ein Parameter verpassen können, der die Art und Weise der Gewichtsberechnung vorgeben könnte
#hätte dann mehr flexibilität
#UND Wie greife ich dann auf die Werte zu, muss ich die dann vorher auch übergeben?
"""
    get_point_mutation_graph(aa_order::NamedArray, point_mutation_ground_graph::SimpleWeightedGraph, aa_diff_matrix::NamedArray) -> SimpleWeightedGraph

Constructs a weighted mutation graph for codons, adjusting edge weights according to amino acid differences.

# Arguments
- `aa_order::NamedArray`: The mapping from codons to amino acids.
- `point_mutation_ground_graph::SimpleWeightedGraph`: The base mutation graph.
- `aa_diff_matrix::NamedArray`: Matrix of differences between amino acids.

# Returns
- `SimpleWeightedGraph`: The weighted mutation graph with edge weights reflecting amino acid differences.

# Notes
- Edge weights are multiplied by (difference + 1) for the corresponding amino acids.
- Used for robustness and conductance calculations in genetic code analysis.
- This function is necessary for `gc_conductance`_example_graph. For other purposes, use this function with the other one below.
"""
function get_point_mutation_graph(
    aa_order::NamedArray,
    point_mutation_ground_graph::SimpleWeightedGraph,
    aa_diff_matrix::NamedArray,
)
    edges = findall(x -> x > 0, adjacency_matrix(point_mutation_ground_graph))
    point_mutation_graph_adjm = deepcopy(adjacency_matrix(point_mutation_ground_graph)) #adjacency_matrix(point_mutation_ground_graph) 
    for e in edges
        #println(e)
        #println(point_mutation_graph_adjm[e])
        #println(aa_hydropathy_diff_matrix[aa_order[e[1]], aa_order[e[2]]])
        #println(point_mutation_graph_adjm[e] * (aa_hydropathy_diff_matrix[aa_order[e[1]], aa_order[e[2]]] + 1))

        #Problem mit Rundungen -> Nicht mehr runden -> erledigt
        point_mutation_graph_adjm[e] =
            point_mutation_graph_adjm[e] *
            (aa_diff_matrix[aa_order[e[1]], aa_order[e[2]]] + 1)
    end
    #println(point_mutation_graph_adjm)
    point_mutation_graph = SimpleWeightedGraph(point_mutation_graph_adjm)
    point_mutation_graph
    #PointMutationGraph(point_mutation_graph,point_mutation_graph_adjm, aa_order, point_mutation_ground_graph, aa_diff_matrix)

end


"""
    get_PointMutationGraph(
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
function get_PointMutationGraph(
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

        #Problem mit Rundungen -> Nicht mehr runden -> erledigt
        point_mutation_graph_adjm[e] =
            point_mutation_graph_adjm[e] *
            (aa_diff_matrix.diff_matrix[aa_order[e[1]], aa_order[e[2]]] + 1)
    end
    #println(point_mutation_graph_adjm)
    point_mutation_graph = SimpleWeightedGraph(point_mutation_graph_adjm)
    #point_mutation_graph
    PointMutationGraph(
        point_mutation_graph,
        point_mutation_graph_adjm,
        aa_order,
        point_mutation_ground_graph,
        aa_diff_matrix,
    )

end

# TODO move to a notebook:

#Abschnit für die ExampleGraphen
using SimpleWeightedGraphs
using Graphs
using Plots
using NamedArrays
using GraphPlot
using GraphRecipes
# include("conductance.jl")

"""
    gc_conductance_example_graph(
        aa_order,
        aa_diff_matrix=NamedArray([0 1 2; 1 0 3; 2 3 0], (["gelb", "grün", "rot"], ["gelb", "grün", "rot"])),
        edge_weight_calculation="mult"
    )

Generates and visualizes an example conductance graph for a small set of amino acids, using specified difference matrix and edge weighting method.

# Arguments
- `aa_order`: The order of amino acids assigned to nodes.
- `aa_diff_matrix`: Matrix of differences between amino acids (default: example matrix for "gelb", "grün", "rot").
- `edge_weight_calculation`: The method for calculating edge weights; `"mult"` for multiplication, `"div"` for division (default: `"mult"`).

# Description
- Builds a small weighted graph based on amino acid differences.
- Visualizes the graph with colored nodes and edge labels using `GraphRecipes.graphplot`.
- Computes and displays the conductance and total edge weight sum.

# Notes
- Intended as an illustrative example for conductance and partitioning analysis.
- Useful for demonstrating the effect of different edge weighting schemes.
"""
function gc_conductance_example_graph(
    aa_order,
    aa_diff_matrix=NamedArray([0 1 2; 1 0 3; 2 3 0], (["gelb", "grün", "rot"], ["gelb", "grün", "rot"])),
    edge_weight_calculation="mult")


    example_graph_aa_color_dict = Dict("gelb" => :yellow, "grün" => :green, "rot" => :red)

    example_graph_aa_order = aa_order


    example_graph_aa_diff_matrix = aa_diff_matrix
    #println(example_graph_aa_diff_matrix)
    #=
    example_graph_aa_diff_matrix = NamedArray(
        [0 1 2;
        1 0 3;
        2 3 0],
        (["gelb","grün","rot"],["gelb","grün","rot"])
    )=#

    example_pm_adjm = NamedArray(
        [0 1 1 0;
            1 0 0 1;
            1 0 0 1;
            0 1 1 0],
        (["AA", "AB", "BA", "BB"], ["AA", "AB", "BA", "BB"])
    )

    example_pm_graph = SimpleWeightedGraph(example_pm_adjm)



    example_graph_adjm = zeros(4, 4)
    for (index, aa) in enumerate(example_graph_aa_order)
        #println(index, aa)
        if edge_weight_calculation == "mult"
            for n in neighbors(example_pm_graph, Graphs.vertices(example_pm_graph)[index])
                example_graph_adjm[index, n] = example_graph_aa_diff_matrix[aa, example_graph_aa_order[n]] + 1

                #example_graph_adjm[n, index] = example_graph_aa_diff_matrix[aa, example_graph_aa_order[n]] + 1
            end
        elseif edge_weight_calculation == "div"
            for n in neighbors(example_pm_graph, Graphs.vertices(example_pm_graph)[index])
                example_graph_adjm[index, n] = 1 / (example_graph_aa_diff_matrix[aa, example_graph_aa_order[n]] + 1)

                #example_graph_adjm[n, index] = example_graph_aa_diff_matrix[aa, example_graph_aa_order[n]] + 1
            end

        end
    end

    #example_graph_adjm
    println(example_graph_adjm)
    example_graph = SimpleWeightedGraph(example_graph_adjm)



    #example_graph_aa_order
    #set_conductance(example_graph, example_graph_aa_order, "X")

    pc = round(partition_conductance(example_graph, example_graph_aa_order), digits=3)
    sw = round(sum(adjacency_matrix(example_graph) / 2), digits=3)

    GraphRecipes.graphplot(example_graph,
        method=:sfdp,
        names=[" AA ", " AB ", " BA ", " BB "],
        markercolor=[example_graph_aa_color_dict[aa] for aa in example_graph_aa_order],
        edgelabel=adjacency_matrix(example_graph),
        title="Conductance $pc, WeightSum: $sw weight_calc: $edge_weight_calculation",
        axisbuffer=1
    )

end

end #module