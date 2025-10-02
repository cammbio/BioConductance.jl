#TODO Notebooks

module MutationGraphsForGCAT
export get_PunctMutationGroundGraph,
    PunctMutationGroundGraph, get_PunctMutationGraph, PunctMutationGraph

#=
include("punctMutation.jl")
include("aminoacids.jl")
include("conductance.jl")
include("genetic_codes.jl")

using .PunctMutationForGCAT
using .AminoAcidsForGCAT
using .ConductanceForGCAT
using .GeneticCodesForGCAT
=#

#include("aminoacids.jl")
using BioSequences
using NamedArrays
using SimpleWeightedGraphs
using Graphs
using Plots
using ..AminoAcidsForGCAT
using ..PunctMutationForGCAT
using ..GeneticCodesForGCAT
using ..ConductanceForGCAT
#=

punct_mutation_ground_graph_adjm = NamedArray(
    zeros(64,64),
    (rna_codon_list, rna_codon_list)
)


punct_mutation_prob_ground_graph_adjm = NamedArray(
    zeros(64,64),
    (rna_codon_list, rna_codon_list)
)

for (i, codon_1) in enumerate(rna_codons)
    for (j, codon_2) in enumerate(rna_codons)
        #println(i, " ", codon_1, " ", j, " ", codon_2)
        punct_mutation, mutation_position, from, to = is_punct_mutation(codon_1, codon_2)
        if punct_mutation
            #println(codon_1," -> ", codon_2)
            punct_mutation_ground_graph_adjm[i,j] = 1
            punct_mutation_prob_ground_graph_adjm[i,j]= get_punct_mutation_weight(from = from, to = to, position = mutation_position, weight_table = opt_evolalg_weights)
            #punct_mutation_graph_adjm[j,i]=1
        end
    end

end



punct_mutation_ground_graph_adjm
punct_mutation_ground_graph = SimpleWeightedGraph(punct_mutation_ground_graph_adjm)
punct_mutation_prob_ground_graph_adjm
punct_mutation_prob_ground_graph = SimpleWeightedGraph(punct_mutation_prob_ground_graph_adjm)
=#

struct PunctMutationGroundGraph
    graph::SimpleWeightedGraph
    adjm::NamedArray
    weighted_mutations::Bool
    weight_table::NamedArray
end


function get_PunctMutationGroundGraph(;
    weighted_mutations::Bool=false,
    weight_table::NamedArray=opt_evolalg_weights,
)
    punct_mutation_ground_graph_adjm =
        NamedArray(zeros(64, 64), (GeneticCodesForGCAT.rna_codon_list, GeneticCodesForGCAT.rna_codon_list))

    for (i, codon_1) in enumerate(rna_codons)
        for (j, codon_2) in enumerate(rna_codons)
            #println(i, " ", codon_1, " ", j, " ", codon_2)
            punct_mutation, mutation_position, from, to =
                PunctMutationForGCAT.is_punct_mutation(codon_1, codon_2)
            if punct_mutation
                #println(codon_1," -> ", codon_2)
                if weighted_mutations == true
                    punct_mutation_ground_graph_adjm[i, j] = get_punct_mutation_weight(
                        from=from,
                        to=to,
                        position=mutation_position,
                        weight_table=weight_table,
                    )
                else
                    punct_mutation_ground_graph_adjm[i, j] = 1
                end
                #punct_mutation_graph_adjm[j,i]=1
            end
        end

    end

    punct_mutation_ground_graph = SimpleWeightedGraph(punct_mutation_ground_graph_adjm)
    #punct_mutation_ground_graph, punct_mutation_ground_graph_adjm

    PunctMutationGroundGraph(
        punct_mutation_ground_graph,
        punct_mutation_ground_graph_adjm,
        weighted_mutations,
        weight_table,
    )


end

#=
punct_mutation_ground_graph, punct_mutation_ground_graph_adjm = get_punct_mutation_ground_graph()
punct_mutation_ground_graph_adjm

punct_mutation_prob_ground_graph, punct_mutation_prob_ground_graph_adjm = get_punct_mutation_ground_graph(weighted_mutations = true, weight_table = normalized_weights)
punct_mutation_prob_ground_graph_adjm

Graphs.weights(punct_mutation_prob_ground_graph)[1,2]
adjacency_matrix(punct_mutation_ground_graph)[1,2]
=#


struct PunctMutationGraph
    graph::SimpleWeightedGraph
    adjm::Any
    aa_order::NamedArray
    punct_mutation_ground_graph::PunctMutationGroundGraph
    aa_diff_matrix::AminoacidDiffMatrix

end


#Frage ist es besser erst die Differenzen auszurechen und dann jeweils darauf zuzugreifen oder jedesmal neu auszurechenen?
#Vorallem wegen dem hintergedanken, dass man der Funktion ein Parameter verpassen können, der die Art und Weise der Gewichtsberechnung vorgeben könnte
#hätte dann mehr flexibilität
#UND Wie greife ich dann auf die Werte zu, muss ich die dann vorher auch übergeben?
function get_punct_mutation_graph(
    aa_order::NamedArray,
    punct_mutation_ground_graph::SimpleWeightedGraph,
    aa_diff_matrix::NamedArray,
)
    edges = findall(x -> x > 0, adjacency_matrix(punct_mutation_ground_graph))
    punct_mutation_graph_adjm = deepcopy(adjacency_matrix(punct_mutation_ground_graph)) #adjacency_matrix(punct_mutation_ground_graph) 
    for e in edges
        #println(e)
        #println(punct_mutation_graph_adjm[e])
        #println(aa_hydropathy_diff_matrix[aa_order[e[1]], aa_order[e[2]]])
        #println(punct_mutation_graph_adjm[e] * (aa_hydropathy_diff_matrix[aa_order[e[1]], aa_order[e[2]]] + 1))

        #Problem mit Rundungen -> Nicht mehr runden -> erledigt
        punct_mutation_graph_adjm[e] =
            punct_mutation_graph_adjm[e] *
            (aa_diff_matrix[aa_order[e[1]], aa_order[e[2]]] + 1)
    end
    #println(punct_mutation_graph_adjm)
    punct_mutation_graph = SimpleWeightedGraph(punct_mutation_graph_adjm)
    punct_mutation_graph
    #PunctMutationGraph(punct_mutation_graph,punct_mutation_graph_adjm, aa_order, punct_mutation_ground_graph, aa_diff_matrix)

end



function get_PunctMutationGraph(
    aa_order::NamedArray,
    punct_mutation_ground_graph::PunctMutationGroundGraph,
    aa_diff_matrix::AminoAcidsForGCAT.AminoacidDiffMatrix,
)
    edges = findall(x -> x > 0, punct_mutation_ground_graph.adjm)
    punct_mutation_graph_adjm = deepcopy(punct_mutation_ground_graph.adjm) #adjacency_matrix(punct_mutation_ground_graph) 
    for e in edges
        #println(e)
        #println(punct_mutation_graph_adjm[e])
        #println(aa_hydropathy_diff_matrix[aa_order[e[1]], aa_order[e[2]]])
        #println(punct_mutation_graph_adjm[e] * (aa_hydropathy_diff_matrix[aa_order[e[1]], aa_order[e[2]]] + 1))

        #Problem mit Rundungen -> Nicht mehr runden -> erledigt
        punct_mutation_graph_adjm[e] =
            punct_mutation_graph_adjm[e] *
            (aa_diff_matrix.diff_matrix[aa_order[e[1]], aa_order[e[2]]] + 1)
    end
    #println(punct_mutation_graph_adjm)
    punct_mutation_graph = SimpleWeightedGraph(punct_mutation_graph_adjm)
    #punct_mutation_graph
    PunctMutationGraph(
        punct_mutation_graph,
        punct_mutation_graph_adjm,
        aa_order,
        punct_mutation_ground_graph,
        aa_diff_matrix,
    )

end

#punct_mutation_graph=get_punct_mutation_graph(sgc.aa_order, punct_mutation_ground_graph)
#partion_conductance(punct_mutation_graph, sgc)
#example_aa_order = [fill(AA_Term,32); fill(AA_M,32)]
#partion_conductance(punct_mutation_graph, example_aa_order)
#Graphs.weights(punct_mutation_graph)[1:8,1:8]
#punct_mutation_ground_graph_adjm[1:8,1:8]
#sgc[1:8]

#names(punct_mutation_ground_graph_adjm)
#punct_mutation_ground_graph_adjm[LongRNA{2}("AAA"), LongRNA{2}("AAU")]


#punct_mutation_graph_adjm[LongRNA{2}("AAA"), [LongRNA{2}("AAC"), LongRNA{2}("AAG")]]

#using Graphs
#using GraphPlot
#G = Graph(punct_mutation_ground_graph_adjm)
#gplot(G)
#[edges(G)...]
#nv(G)
#ne(G)
#vertices(G)
#Graphs.edges(G)
#adjacency_matrix(G)[1,3]
#names(punct_mutation_ground_graph_adjm,2)


#=
using GraphRecipes
using Plots

amino_acids = [unique(sgc)...]
amino_acid_colors = palette(:tab10, 21)

aa_color_dict = Dict(amino_acids .=> amino_acid_colors)
aa_color_dict[sgc[1]]
[aa_color_dict[aa] for aa in sgc]
G = Graph(punct_mutation_ground_graph_adjm)
graphplot(G,
        #method = :stress,
        #ethdo = :sfdp,
        #method = :arcdiagram,
        #method = :chorddiagram,

        names = rna_codons,
        #names = sgc,
        nodeshape = :circle,
        #markercolor = range(palette(:lightrainbow)[1], stop = palette(:lightrainbow)[5], length = 64))
        #markercolor = [palette(:tab10, 20)[mod(i,20) + 1] for i in 1:64],
        markercolor = [aa_color_dict[aa] for aa in sgc],
        #fillcolor = [aa_color_dict[aa] for aa in sgc],
        #node_weights = fill(1,64),
        #markersize = 10,  
        nodesize = 0.2,
        #title= "FIckenFotzenEierkuchen",
        #fontrotation = 90,
        #fontsize = 2
)

palette(:default)[1]
palette(:default)[10]
=#

#Testabschnitt für Visualisierung und erstellen eines Graphen für den SGC
#=
using SimpleWeightedGraphs

wg = SimpleWeightedGraph(punct_mutation_ground_graph_adjm)
gplot(wg)

Graphs.weights(wg)[1,3]

for (i, codon_1) in enumerate(rna_codons)
    for (j, codon_2) in enumerate(rna_codons)
        #println(i, " ", codon_1, " ", j, " ", codon_2)
        flag, mutation_position, from, to = is_punct_mutation(codon_1, codon_2)
        if flag
            #println(codon_1," -> ", codon_2)
            punct_mutation_ground_graph_adjm[i,j]= get_punct_mutation_weight(from = from, to = to, position = mutation_position, weight_table = opt_evolalg_weights)
            #punct_mutation_graph_adjm[j,i]=1
        end
    end

end

punct_mutation_ground_graph_adjm
wg = SimpleWeightedGraph(punct_mutation_ground_graph_adjm)
gplot(wg)
Graphs.weights(wg)[1,2]
Graphs.adjacency_matrix(wg)[1,2]
[Graphs.edges(wg)...]
#opt_evolalg_weights

#println(weights(wg))

using NetworkLayout

graphplot(wg,
        dim = 2,
        method = :chorddiagram,
        names = rna_codons,
        nlabels = rna_codons,
        #markercolor = range(palette(:tab10,64))
        #markercolor = [palette(:tab10, 21)[mod(i,21) + 1] for i in 1:64],
        markercolor = [aa_color_dict[aa] for aa in sgc],
        #node_weights = fill(1,64),
        markersize = 10,  
        nodesize = 0.1,
        nodeshape = :rect,
        #method = SFDP(Ptype=Float32, tol=0.01, C=0.2, K=1),
        #edgelabel = adjacency_matrix(wg),
        #method = :chorddiagram,
        #fontsize = 0.01,
        axisbuffer = 0.1
)

adjacency_matrix(wg)
#punct_mutation_graph_adjm
=#

#Abschnit für die ExampleGraphen
using SimpleWeightedGraphs
using Graphs
using Plots
using NamedArrays
using GraphPlot
using GraphRecipes
# include("conductance.jl")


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