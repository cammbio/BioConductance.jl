
using DataFrames
using BioSymbols
using GCATConductance,
    GCATConductance.AminoAcidsForGCAT, GCATConductance.GeneticAlgorithmForGCAT
using NamedArrays
using Evolutionary
using SimpleWeightedGraphs
#using .GeneticCodesForGCAT
#using .GeneticAlgorithmForGCAT
#include("genetic_algorithm.jl")

mutable struct GeneticCode
    aa_order::NamedArray

    function GeneticCode(aa_order::Vector{AminoAcid})
        if length(aa_order) != 64
            error("aa_order needs length of 64")
        else

            new(NamedArray(aa_order, (rna_codon_list,), ("aminoacid",)))
        end
    end
end

mutable struct GCEvolAlgorithm <: Evolutionary.AbstractOptimizer
    populationSize::Int
    mutationProbability::Float64
    crossoverProbability::Float64
    selection::Function
    crossover::Function
    mutation::Function
    obj_func::Function
    iterations::Int

    gc::GeneticCode

    aa_new::Vector{AminoAcid}
    #aa_diff_matrix::NamedArray #NamedMatrix{Float64, Matrix{Float64}, Tuple{OrderedDict{AminoAcid, Int64}, OrderedDict{AminoAcid, Int64}}}
    aa_diff_matrix::AminoAcidsForGCAT.AminoacidDiffMatrix


    #punct_mutation_ground_graph::SimpleWeightedGraph
    punct_mutation_ground_graph::MutationGraphsForGCAT.PunctMutationGroundGraph

end
struct simulated_gc_with_deg
    step_of_evolution::Int
    aa_adding_order::Vector{Vector{AminoAcid}}

    genetic_code::GeneticCode
    starting_code::GeneticCode

    algo::GCEvolAlgorithm

    fitness::Float64
    gap_to_sgc::Int

    aa_with_same_degeneration::Vector{AminoAcid}
    count_aa_with_same_degeneration::Int
    aa_with_different_degeneration::Vector{AminoAcid}
    count_aa_with_different_degeneration::Int

    correct_fields_degeneration::Int
    wrong_fields_degeneration::Int


end








function rangeflip(individual::Vector{Int})
    mutationposition = rand(1:length(individual))
    #println("Mutationsposition:", mutationposition)
    latest_value = individual[mutationposition]
    possible_new_values = filter(x -> x ≠ latest_value, unique(individual))
    #println("Alter Wert: ", latest_value, " Mögliche neue Werte:", possible_new_values)
    if length(possible_new_values) > 0
        new_value = rand(possible_new_values)
    else
        new_value = latest_value
    end
    individual[mutationposition] = new_value
    individual
end


struct PunctMutationGroundGraph
    graph::SimpleWeightedGraph
    adjm::NamedArray
    weighted_mutations::Bool
    weight_table::NamedArray
end

function gc_evol_alg_fitness_func(
    genetic_codes::Vector{GeneticCode},
    punct_mutation_ground_graph::PunctMutationGroundGraph,
    aa_diff_matrix::AminoAcidsForGCAT.AminoacidDiffMatrix,
)
    fitness::Vector{Float64} = []
    for individual in genetic_codes
        new_gc_pm_graph = MutationGraphsForGCAT.get_punct_mutation_graph(
            individual.aa_order,
            punct_mutation_ground_graph.graph,
            aa_diff_matrix.diff_matrix,
        )
        fit_score =
            ConductanceForGCAT.partition_robustness(new_gc_pm_graph, individual.aa_order)
        push!(fitness, fit_score)
    end

    fitness
end


function convert(genetic_code::GeneticCode)

    converted_gc =
        GCATConductance.GeneticCodesForGCAT.GeneticCode(collect(genetic_code.aa_order))
    #println(typeof(converted_gc))
    converted_gc

end


function convert(algo::GCEvolAlgorithm)
    #println("Converting GCEvolAlgorithm")

    converted_algo = GCATConductance.GeneticAlgorithmForGCAT.GCEvolAlgorithm(
        algo.populationSize,
        algo.mutationProbability,
        algo.crossoverProbability,
        algo.selection,
        algo.crossover,
        GCATConductance.GeneticAlgorithmForGCAT.rangeflip,
        GCATConductance.GeneticAlgorithmForGCAT.gc_evol_alg_fitness_func,
        algo.iterations,
        convert(algo.gc),
        algo.aa_new,
        GCATConductance.AminoAcidsForGCAT.AminoacidDiffMatrix(
            algo.aa_diff_matrix.chemical_characteristics,
            algo.aa_diff_matrix.chemical_values,
            algo.aa_diff_matrix.diff_matrix,
        ),
        GCATConductance.MutationGraphsForGCAT.PunctMutationGroundGraph(
            algo.punct_mutation_ground_graph.graph,
            algo.punct_mutation_ground_graph.adjm,
            algo.punct_mutation_ground_graph.weighted_mutations,
            algo.punct_mutation_ground_graph.weight_table,
        ),
    )
    #println(typeof(converted_gc))
    converted_algo

end


function prepare_gc_dataframe(folderpath::String; include_subfolders::Bool = true)

    if include_subfolders == true
        subfoldernames = readdir(folderpath)
    else
        subfoldernames = [""]
    end





    df_genetic_codes = DataFrame(
        step_of_evolution = Int[],
        aa_adding_order = Vector{Vector{AminoAcid}}[],
        genetic_code = GCATConductance.GeneticCodesForGCAT.GeneticCode[],
        starting_code = GCATConductance.GeneticCodesForGCAT.GeneticCode[],
        algo = GCATConductance.GeneticAlgorithmForGCAT.GCEvolAlgorithm[],
        fitness = Float64[],
        gap_to_sgc = Int[],
        aa_with_same_degeneration = Vector{AminoAcid}[],
        count_aa_with_same_degeneration = Int[],
        aa_with_different_degeneration = Vector{AminoAcid}[],
        count_aa_with_different_degeneration = Int[],
        correct_fields_degeneration = Int[],
        wrong_fields_degeneration = Int[],
    )

    for subfolder in subfoldernames
        filenames = readdir(folderpath * "/" * subfolder)
        for file in filenames
            if include_subfolders == false
                filepath = folderpath * "/" * file
            else
                filepath = folderpath * "/" * subfolder * "/" * file
            end
            if include_subfolders == false
                filepath = folderpath * "/" * file
            else
                filepath = folderpath * "/" * subfolder * "/" * file
            end
            #println(filepath)
            #gc::GCATConductance.GeneticAlgorithmForGCAT.simulated_gc_with_deg = GCATConductance.GeneticAlgorithmForGCAT.load_simulated_gc_with_deg(filepath)
            gc =
                GCATConductance.GeneticAlgorithmForGCAT.load_simulated_gc_with_deg(filepath)

            #println("Genetic Code")
            #println(typeof(gc.genetic_code))

            if typeof(gc.genetic_code) == GeneticCode
                converted_gc = convert(gc.genetic_code)
            elseif typeof(gc.genetic_code) ==
                   GCATConductance.GeneticCodesForGCAT.GeneticCode
                converted_gc = gc.genetic_code
            else
                error("Unknown type for genetic_code")

            end

            #println(typeof(converted_gc))

            #println("Starting Code")
            #println(typeof(gc.starting_code))
            if typeof(gc.starting_code) == GeneticCode
                converted_starting_code = convert(gc.starting_code)
            elseif typeof(gc.starting_code) ==
                   GCATConductance.GeneticCodesForGCAT.GeneticCode
                converted_starting_code = gc.starting_code
            else
                error("Unknown type for starting_code")
            end
            #converted_starting_code = convert(gc.starting_code)
            #println(typeof(converted_starting_code))

            #println(typeof(gc.algo))
            if typeof(gc.algo) == GCEvolAlgorithm
                converted_algo = convert(gc.algo)
            elseif typeof(gc.algo) ==
                   GCATConductance.GeneticAlgorithmForGCAT.GCEvolAlgorithm
                converted_algo = gc.algo
            else
                error("Unknown type for algo")
            end
            #converted_algo = convert(gc.algo)
            #println(typeof(converted_algo))



            #println(gc)
            push!(
                df_genetic_codes,
                (
                    gc.step_of_evolution,
                    gc.aa_adding_order,
                    #gc.genetic_code,
                    converted_gc,
                    #gc.starting_code,
                    converted_starting_code,
                    #gc.algo,
                    converted_algo,
                    gc.fitness,
                    gc.gap_to_sgc,
                    gc.aa_with_same_degeneration,
                    gc.count_aa_with_same_degeneration,
                    gc.aa_with_different_degeneration,
                    gc.count_aa_with_different_degeneration,
                    gc.correct_fields_degeneration,
                    gc.wrong_fields_degeneration,
                ),
            )
        end
    end

    df_genetic_codes
end

#codes = prepare_gc_dataframe("updeg/opmg/aao_all/")
#codes = prepare_gc_dataframe("gnce_results12/")
#codes[:,:fitness]

