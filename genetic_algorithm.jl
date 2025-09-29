#Bin im modelingbranch
# Genetic Algorithm zur Simulation der Evolution des genetischen Codes

#=
using Evolutionary
using BioSequences
using Random
#using JLD2
#using HDF5
using Serialization
using BioSymbols
using Dates
using Statistics
using NamedArrays
include("aminoacids.jl")
using .AminoAcidsForGCAT

include("genetic_codes.jl")
using .GeneticCodesForGCAT

include("punctMutation.jl")
using .PunctMutationForGCAT

include("mutation_graph.jl")
using .MutationGraphsForGCAT
include("conductance.jl")
using .ConductanceForGCAT
include("gcvis.jl")
#println("da")
#include("gcsave.jl")
#include("punctMutation.jl")
=#


module GeneticAlgorithmForGCAT
using Evolutionary
using BioSequences
using Random
using Serialization
using Dates
using Statistics
using NamedArrays
#println("Aminoacids")
#include("aminoacids.jl")
using ..AminoAcidsForGCAT
#println("Genetic Codes")
#include("genetic_codes.jl")
using ..GeneticCodesForGCAT
#println("Punct Mutation")
#include("punctMutation.jl")
#using .PunctMutationForGCAT
#println("Mutation Graphs")
#include("mutation_graph.jl")
using ..MutationGraphsForGCAT
println("Conductance")
include("conductance.jl")
#using .ConductanceForGCAT
#println("GC Vis")
#include("gcvis.jl")



# Definiere den genetischen Algorithmus-Typ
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

mutable struct GCEvolAlgorithmState <: Evolutionary.AbstractOptimizerState
    population::Vector{Vector{Int}}
    genetic_codes::Vector{GeneticCode}
    fitness::Vector{Float64}
    global_best_code::GeneticCode
    global_best_fitness::Float64

    global_best_fitness_mean::Float64

    iteration_with_no_progress::Int

    #=
    accordance_to_sgc::Vector{Int}
    global_smallest_sgc_gap::Int
    global_nearest_sgc_code::GeneticCode
    global_nearest_sgc_code_fitness::Float64
    =#

end

# Konstruktor mit Standardwerten
GCEvolAlgorithm(;
    populationSize = 100,
    mutationProbability = 0.05,
    crossoverProbability = 0.6,
    selection = Evolutionary.roulette,
    crossover = Evolutionary.SPX,
    mutation = rangeflip,
    obj_func = gc_evol_alg_fitness_func,
    iterations = 100,
    gc = GeneticCode(fill(AA_Term, 64)),
    aa_new = [AA_G],
    aa_diff_matrix = get_aa_diff_matrix(),
    punct_mutation_ground_graph = get_punct_mutation_ground_graph()[1],
) = GCEvolAlgorithm(
    populationSize,
    mutationProbability,
    crossoverProbability,
    selection,
    crossover,
    mutation,
    obj_func,
    iterations,
    gc,
    aa_new,
    aa_diff_matrix,
    punct_mutation_ground_graph,
)





function initial_state(algo::GCEvolAlgorithm)

    population::Vector{Vector{Int}} = []
    genetic_codes::Vector{GeneticCode} = []
    fitness::Vector{Float64} = []

    #population = initial_population(algo, rand(vcat(0:length(algo.aa_new)), 64))
    population, genetic_codes = initial_population(algo)

    #=
    count_aa_start_gc = length(unique(algo.gc.aa_order))
    count_aa_new = length(unique(algo.aa_new))
    expected_aa_count_in_new_gc = count_aa_start_gc + count_aa_new

    for individual in population
        new_gc = add_new_aa_to_gc(algo.gc, algo.aa_new, individual)
        if length(unique(new_gc.aa_order)) == expected_aa_count_in_new_gc
            push!(genetic_codes, new_gc)
        else
            println("Nicht genug Aminosäuren beim Initialisieren der Genetischen Codes")
        end



    end
    =#

    fitness =
        algo.obj_func(genetic_codes, algo.punct_mutation_ground_graph, algo.aa_diff_matrix)

    #fitness, genetic_codes  = algo.obj_func(population, algo.gc, algo.aa_new)
    global_best_code = genetic_codes[argmax(fitness)]
    global_best_fitness = maximum(fitness)

    global_best_fitness_mean = Statistics.mean(fitness)
    iteration_with_no_progress = 0

    #=
    #Für alle
    accordance_to_sgc = map(x -> isomorph_sgc_accordance(x), genetic_codes)
    global_nearest_sgc_code = genetic_codes[argmin(accordance_to_sgc)]
    global_nearest_sgc_code_fitness = fitness[argmin(accordance_to_sgc)]
    global_smallest_sgc_gap = minimum(accordance_to_sgc)
    =#
    #GCEvolAlgorithmState(population, genetic_codes, fitness, global_best_code, global_best_fitness, accordance_to_sgc, global_smallest_sgc_gap, global_nearest_sgc_code, global_nearest_sgc_code_fitness)
    GCEvolAlgorithmState(
        population,
        genetic_codes,
        fitness,
        global_best_code,
        global_best_fitness,
        global_best_fitness_mean,
        iteration_with_no_progress,
    )
end

function initial_population(algo::GCEvolAlgorithm, individual::Vector{Int})
    [rand(vcat(0:length(algo.aa_new)), length(individual)) for i = 1:algo.populationSize]
end

function initial_population(algo::GCEvolAlgorithm)
    #println("Bin in neuer Popinitialisierung")
    population::Vector{Vector{Int}} = []
    genetic_codes::Vector{GeneticCode} = []

    count_aa_start_gc = length(unique(algo.gc.aa_order))
    count_aa_new = length(unique(algo.aa_new))
    expected_aa_count_in_new_gc = count_aa_start_gc + count_aa_new


    while length(population) < algo.populationSize
        individual = rand(vcat(0:length(algo.aa_new)), 64)
        new_gc = add_new_aa_to_gc(algo.gc, algo.aa_new, individual)

        if length(unique(new_gc.aa_order)) == expected_aa_count_in_new_gc
            push!(population, individual)
            push!(genetic_codes, new_gc)
        else
            #println("Initialisierter Code hat nicht genug Aminosäuren")
        end


    end

    population[1:algo.populationSize], genetic_codes[1:algo.populationSize]

end


#Nach minimum optimieren oder Maximum - einheitlich mit function minimizer
function value(state::GCEvolAlgorithmState)
    minimum(state.fitness)
end

#Nach minimum optimieren oder Maximum - einheitlich mit function value
function minimizer(state::GCEvolAlgorithmState)
    state.population[argmin(state.fitness)]
end

function maxvalue(state::GCEvolAlgorithmState)
    maximum(state.fitness)
end

function maximizer(state::GCEvolAlgorithmState)
    state.population[argmax(state.fitness)]
end

function meanvalue(state::GCEvolAlgorithmState)
    Statistics.mean(state.fitness)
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


#rangeflip([0,1,2])




function update_state!(algo::GCEvolAlgorithm, state::GCEvolAlgorithmState)
    # Selektions- und Crossover-Logik
    new_population::Vector{Vector{Int}} = []
    genetic_codes::Vector{GeneticCode} = []

    count_aa_start_gc = length(unique(algo.gc.aa_order))
    count_aa_new = length(unique(algo.aa_new))
    expected_aa_count_in_new_gc = count_aa_start_gc + count_aa_new

    #println("Anzahl Aminosäure Startcode: $count_aa_start_gc")
    #println("Anzahl hinzuzufügender Aminosäuren: $count_aa_new")
    #println("Erwartete Anzahl in neuen Genetischen Codes: $expected_aa_count_in_new_gc")

    while length(new_population) < algo.populationSize
        #println("Ficke")
        parent1_idx, parent2_idx = algo.selection(state.fitness, 2)
        parent1 = state.population[parent1_idx]
        parent2 = state.population[parent2_idx]


        #println("Fitness: ",state.fitness[parent1_idx], "und ", state.fitness[parent2_idx])


        if rand() < algo.crossoverProbability
            child1, child2 = algo.crossover(parent1, parent2)
        else
            child1, child2 = parent1, parent2
        end

        if rand() < algo.mutationProbability
            child1 = algo.mutation(child1)
            child2 = algo.mutation(child2)
            #push!(new_population, algo.mutation(child1))
            #push!(new_population, algo.mutation(child2))
            #println("mache mutation")
        end




        child1_gc = add_new_aa_to_gc(algo.gc, algo.aa_new, child1)
        child2_gc = add_new_aa_to_gc(algo.gc, algo.aa_new, child2)


        #println("Anzahl Aminosäuren bisher: ", length(unique(algo.gc.aa_order)))
        #println("Neue Aminosäuren: ",length(algo.aa_new))
        #println("Erwartete Anzahl an Aminosäuren: ", length(unique(algo.gc.aa_order)) + length(algo.aa_new))
        #println("Anzahl Aminosäuren Kind1: ", length(unique(child1_gc.aa_order)))
        #println("Anzahl Aminosäuren Kind2: ", length(unique(child2_gc.aa_order)))
        #println("Anzahl Aminosäuren im GC bisher: ",length(unique(algo.gc.aa_order)))



        #if length(unique(child1_gc.aa_order)) == length(unique(algo.gc.aa_order)) + length(unique(algo.aa_new))
        if length(unique(child1_gc.aa_order)) == expected_aa_count_in_new_gc
            push!(new_population, child1)
            push!(genetic_codes, child1_gc)
        else
            #println("Nicht genug Aminosäuren")
        end


        #if length(unique(child2_gc.aa_order)) == length(unique(algo.gc.aa_order)) + length(unique(algo.aa_new))
        if length(unique(child2_gc.aa_order)) == expected_aa_count_in_new_gc
            push!(new_population, child2)
            push!(genetic_codes, child2_gc)
        else
            #println("nicht genug Aminosäuren")
        end

        #=
        if (length(unique(child1))-1) + length(unique(algo.gc.aa_order))  == length(unique(algo.aa_new)) + length(unique(algo.gc.aa_order))
            #println("Kind1 passt")
            push!(new_population, child1)
        end

        if (length(unique(child2))-1) + length(unique(algo.gc.aa_order)) == length(unique(algo.aa_new)) + length(unique(algo.gc.aa_order))
            #println("Kind2 passt")
            #push!(new_population, child1)
            push!(new_population, child2)
        end
        =#

        #push!(new_population, child1)
        #push!(new_population, child2)

    end

    state.genetic_codes = genetic_codes[1:algo.populationSize]

    #population_old = state.population
    state.population = new_population[1:algo.populationSize]

    #println(state.population == population_old)
    #state.fitness = algo.obj_func.(state.population)

    #state.fitness, state.genetic_codes = algo.obj_func(state.population, algo.gc, algo.aa_new)
    #fitness_old = state.fitness 
    state.fitness = algo.obj_func(
        state.genetic_codes,
        algo.punct_mutation_ground_graph,
        algo.aa_diff_matrix,
    )
    #println(state.fitness == fitness_old)


    progress_flag = false

    if maximum(state.fitness) > state.global_best_fitness
        state.global_best_code = state.genetic_codes[argmax(state.fitness)]
        state.global_best_fitness = maximum(state.fitness)
        progress_flag = true
    end


    if mean(state.fitness) > state.global_best_fitness_mean
        state.global_best_fitness_mean = mean(state.fitness)
        progress_flag = true
    end

    if progress_flag == true
        state.iteration_with_no_progress = 0
    else
        state.iteration_with_no_progress = state.iteration_with_no_progress + 1
    end

    #=
    count_aa_of_gc=[]

    for i in state.genetic_codes
        push!(count_aa_of_gc, length(unique(i.aa_order)))
    end

    #println("Kleinste Anzahl an Aminosäuren in gefundenen Codes: ",minimum(count_aa_of_gc))
    =#
    #TODO Folgender Bereich muss angeschaltet werden -> Folge alle bisherigen sgc Ergebnisse müssen überprüft werden!

    #=
    state.accordance_to_sgc = map(x->isomorph_sgc_accordance(x), state.genetic_codes)
    #println(minimum(state.accordance_to_sgc))

    if (minimum(state.accordance_to_sgc) <= state.global_smallest_sgc_gap) && (state.fitness[argmin(state.accordance_to_sgc)] < state.global_nearest_sgc_code_fitness)
        state.global_nearest_sgc_code = state.genetic_codes[argmin(state.accordance_to_sgc)]
        state.global_nearest_sgc_code_fitness = state.fitness[argmin(state.accordance_to_sgc)]
        state.global_smallest_sgc_gap = minimum(state.accordance_to_sgc)
    end
    =#

    false  # Rückgabe von false, wenn erfolgreich
end


#=
function gc_evol_alg_fitness_func(genetic_codes::Vector{GeneticCode}, punct_mutation_ground_graph::SimpleWeightedGraph, aa_diff_matrix::NamedArray)
    fitness::Vector{Float64} = []
    for individual in genetic_codes
        new_gc_pm_graph = get_punct_mutation_graph(individual.aa_order, punct_mutation_ground_graph, aa_diff_matrix)
        fit_score = partition_robustness(new_gc_pm_graph, individual.aa_order)
        push!(fitness, fit_score)
    end

    fitness
end
=#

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




#=
function gc_evol_alg_fitness_func(population::Vector{Vector{Int}}, gc::GeneticCode, aa_new::Vector{AminoAcid})
    #println("bin in gc_evol_alg_fitness")
    fitness::Vector{Float64} = []
    genetic_codes::Vector{GeneticCode} = []
    count_of_irregular_individuals = 0
    for individual in population
        new_gc = add_new_aa_to_gc(gc, aa_new, individual)
        push!(genetic_codes,new_gc)
        new_gc_pm_graph = get_punct_mutation_graph(new_gc.aa_order, punct_mutation_ground_graph)
        #println(Graphs.weights(new_gc_pm_graph))
        #println(adjacency_matrix(new_gc_pm_graph))
        pc =partition_robustness(new_gc_pm_graph, new_gc.aa_order)
        #println(pc)



        if length(unique(new_gc.aa_order)) < length(unique(gc.aa_order)) + length(unique(aa_new))
            #println("Verwende nicht alle Aminosäuren")
            #println("Anzahl Aminosäuren neuer GC: ",length(unique(new_gc.aa_order)))
            #println("Erwartete Anzahl Aminosäuren neuer GC: ",length(unique(gc.aa_order)) + length(unique(aa_new)))
            #pc = pc - 50
            pc = 0
            count_of_irregular_individuals = count_of_irregular_individuals +1
        end

        push!(fitness,pc)
    end

    println("Individuen mit zu wenig Aminosäuren: $count_of_irregular_individuals")
    fitness, genetic_codes
end
=#


function get_GCEvolAlgorithm(
    aa_new::Vector{AminoAcid},
    start_gc::GeneticCode = GeneticCode(fill(AA_Term, 64));
    populationSize::Int = 100,
    mutationProbability::Float64 = 0.05,
    crossoverProbability::Float64 = 0.6,
    selection::Function = Evolutionary.roulette,
    crossover::Function = Evolutionary.UX,
    mutation::Function = rangeflip,
    obj_func::Function = gc_evol_alg_fitness_func,
    iterations::Int = 100,
    chemical_characteristics::Vector{String} = [
        "polar",
        "hydropathy",
        "molecularvolume",
        "isoelectric",
    ],
    standardized_values::Bool = true,
    weighted_mutations::Bool = false,
    weight_table::NamedArray = opt_evolalg_weights,
)


    aa_diff_matrix = AminoAcidsForGCAT.get_AminoacidDiffMatrix(
        chemical_characteristics,
        standardized_values = standardized_values,
    )
    punct_mutation_ground_graph = get_PunctMutationGroundGraph(
        weighted_mutations = weighted_mutations,
        weight_table = weight_table,
    )


    GCEvolAlgorithm(
        populationSize,
        mutationProbability,
        crossoverProbability,
        selection,
        crossover,
        mutation,
        obj_func,
        iterations,
        start_gc,
        aa_new,
        aa_diff_matrix,
        punct_mutation_ground_graph,
    )

end


#algo=get_GCEvolAlgorithm([AA_A])
#algo.populationSize



function optimize(algo::GCEvolAlgorithm; maxiter_with_no_progress = 50)
    state = initial_state(algo)
    for iter = 1:algo.iterations
        #println(iter)
        update_state!(algo, state)
        println(
            "Iteration $iter: Best value = ",
            maxvalue(state),
            ", mean = ",
            meanvalue(state),
            ", iteration with no progress = ",
            state.iteration_with_no_progress,
        )
        #println(" Smallest sgc gap: ", state.global_smallest_sgc_gap, " Nearest gc to sgc fitness: ", state.global_nearest_sgc_code_fitness)
        #println("Populationsgröße: ", length(state.population))
        #println(mean(state.fitness))
        #println(minimizer(state))

        if state.iteration_with_no_progress == maxiter_with_no_progress
            println("Kein Fortschritt mehr")
            break
        end

    end

    algo, state
end

#algo, state = optimize(algo, 10)
#minimizer(state)

#TODO Optimize überladen für GeneticAlgortihm
#result = Evolutionary.optimize(sum, rand(Bool,64), algo)


#println(minimizer(state))
#println(maximizer(state))
#println(maxvalue(state))
#best_aa_order = state.genetic_codes[argmax(state.fitness)].aa_order
#println(state.global_best_code.aa_order)
#println(state.global_best_fitness)

#include("testbereich.jl")
#genetic_code_visualisation(state.global_best_code)

#best_aa_order[best_aa_order .== AA_Term]
#best_aa_order[best_aa_order .== AA_M]


#println(algo)

#partion_robustness

struct simulated_gc

    step_of_evolution::Int
    aa_adding_order::Vector{Vector{AminoAcid}}

    genetic_code::GeneticCode
    starting_code::GeneticCode

    algo::GCEvolAlgorithm

    fitness::Float64
    gap_to_sgc::Int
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





function save_simulated_gc(
    step_of_evolution::Int,
    aa_adding_order::Vector{Vector{AminoAcid}},
    algo::GCEvolAlgorithm,
    gc::GeneticCode,
    fitness::Float64,
    gap_to_sgc::Int,
    savepath::String,
)
    sim_gc = simulated_gc(
        step_of_evolution,
        aa_adding_order,
        gc,
        algo.gc,
        algo,
        fitness,
        gap_to_sgc,
    )

    #println(sim_gc)

    foldername = "$step_of_evolution-$(algo.aa_new)"
    folderpath = "$savepath/$foldername"
    println(folderpath)

    mkpath(folderpath)

    time = Dates.format(Dates.now(), "yyyymmdd-HHMMSSsss")

    filename = string(
        "gc_",
        "f_",
        round(fitness, digits = 8),
        "_sgcgap_",
        gap_to_sgc,
        "_time_",
        time,
        ".dat",
    )
    #println(length(filename))
    while isfile(string(folderpath, "/", filename))
        time = Dates.format(Dates.now(), "yyyymmdd-HHMMSSsss")
        filename = string(
            "gc_",
            "f_",
            round(fitness, digits = 8),
            "_sgcgap_",
            gap_to_sgc,
            "_time_",
            time,
            ".dat",
        )
    end

    filepath = string(folderpath * "/" * filename)
    println(filepath)
    #println(typeof(filepath))
    #JLD2.save(filepath, "simg_gc", sim_gc)
    #h5write(filepath, "sim_gc", sim_gc)
    serialize(filepath, sim_gc)
    #serialize("results/test.dat", sim_gc)



end

function save_simulated_gc_with_deg(
    step_of_evolution::Int,
    aa_adding_order::Vector{Vector{AminoAcid}},
    algo::GCEvolAlgorithm,
    gc::GeneticCode,
    fitness::Float64,
    gap_to_sgc::Int,
    aa_with_same_degeneration::Vector{AminoAcid},
    count_aa_with_same_degeneration::Int,
    aa_with_different_degeneration::Vector{AminoAcid},
    count_aa_with_different_degeneration::Int,
    correct_fields_degeneration::Int,
    wrong_fields_degeneration::Int,
    savepath::String,
)
    sim_gc = simulated_gc_with_deg(
        step_of_evolution,
        aa_adding_order,
        gc,
        algo.gc,
        algo,
        fitness,
        gap_to_sgc,
        aa_with_same_degeneration,
        count_aa_with_same_degeneration,
        aa_with_different_degeneration,
        count_aa_with_different_degeneration,
        correct_fields_degeneration,
        wrong_fields_degeneration,
    )

    #println(sim_gc)

    foldername = "$step_of_evolution-$(algo.aa_new)"
    folderpath = "$savepath/$foldername"
    #println(folderpath)

    mkpath(folderpath)

    time = Dates.format(Dates.now(), "yyyymmdd-HHMMSSsss")

    filename = string(
        "gc_",
        "f_",
        round(fitness, digits = 8),
        "_sgcgap_",
        gap_to_sgc,
        "_dg_",
        count_aa_with_same_degeneration,
        "_df_",
        correct_fields_degeneration,
        "_time_",
        time,
        ".dat",
    )
    #println(length(filename))
    while isfile(string(folderpath, "/", filename))
        time = Dates.format(Dates.now(), "yyyymmdd-HHMMSSsss")
        filename = string(
            "gc_",
            "f_",
            round(fitness, digits = 8),
            "_sgcgap_",
            gap_to_sgc,
            "_dg_",
            count_aa_with_same_degeneration,
            "_df_",
            correct_fields_degeneration,
            "_time_",
            time,
            ".dat",
        )
    end

    filepath = string(folderpath * "/" * filename)
    #println(filepath)
    #println(typeof(filepath))
    #JLD2.save(filepath, "simg_gc", sim_gc)
    #h5write(filepath, "sim_gc", sim_gc)
    serialize(filepath, sim_gc)
    #serialize("results/test.dat", sim_gc)



end




function load_simulated_gc(filepath::String)
    #println(filepath)
    sim_gc = deserialize(filepath)
    #println(sim_gc)
    sim_gc
end


function load_simulated_gc_with_deg(filepath::String)
    #println(filepath)
    sim_gc_with_deg = deserialize(filepath)
    #println(sim_gc)
    sim_gc_with_deg
end


function full_genetic_code_evolution(
    amino_acid_adding_order::Vector{Vector{AminoAcid}},
    start_gc::GeneticCode = GeneticCode(fill(AA_Term, 64));
    savepath::String = "gnce_results/",
    save_codes::Bool = true,
    populationSize::Int = 100,
    mutationProbability::Float64 = 0.05,
    crossoverProbability::Float64 = 0.8,
    selection::Function = Evolutionary.roulette,
    crossover::Function = Evolutionary.UX,
    mutation::Function = rangeflip,
    obj_func::Function = gc_evol_alg_fitness_func,
    iterations::Int = 100,
    chemical_characteristics::Vector{String} = [
        "polar",
        "hydropathy",
        "molecularvolume",
        "isoelectric",
    ],
    standardized_values::Bool = true,
    weighted_mutations::Bool = false,
    weight_table::NamedArray = opt_evolalg_weights,
    maxiter_with_no_progress = 50,
)

    #start_gc = GeneticCode(fill(AA_Term, 64))
    #nearest_sgc_gc = GeneticCode(fill(AA_Term, 64))
    nearest_sgc_gc = deepcopy(start_gc)

    #save_codes = true
    step_of_evolution = 0
    gc_evolution::Vector{Vector{GeneticCode}} = []
    deg = []

    for aa_new in amino_acid_adding_order
        step_of_evolution = step_of_evolution + 1
        println("Ausgangscode: $start_gc")
        println("Bisherige Aminosäuren: ", unique(start_gc.aa_order))
        println("Neue Aminosäure:$aa_new")
        #println(start_gc)
        #algo = GCEvolAlgorithm(populationSize=1000, mutationProbability=0.1, crossoverProbability=0.8, selection=Evolutionary.roulette, crossover=Evolutionary.UX, obj_func=gc_evol_alg_fitness_func, gc=start_gc, aa_new=aa_new, punct_mutation_ground_graph=get_punct_mutation_ground_graph(weighted_mutations=true, weight_table=normalized_weights)[1], aa_diff_matrix=get_aa_diff_matrix(["polar", "isoelectric"], standardized_values=false))

        algo = get_GCEvolAlgorithm(
            aa_new,
            start_gc,
            populationSize = populationSize,
            mutationProbability = mutationProbability,
            crossoverProbability = crossoverProbability,
            selection = selection,
            crossover = crossover,
            mutation = mutation,
            obj_func = obj_func,
            iterations = iterations,
            chemical_characteristics = chemical_characteristics,
            standardized_values = standardized_values,
            weighted_mutations = weighted_mutations,
            weight_table = weight_table,
        )
        algo, state = optimize(algo, maxiter_with_no_progress = maxiter_with_no_progress)
        println("Neuer bester Code")
        println(state.global_best_code.aa_order)
        println(state.global_best_fitness)


        start_gc = state.global_best_code
        #nearest_sgc_gc = state.global_nearest_sgc_code
        #display(genetic_code_visualisation(start_gc))
        push!(gc_evolution, state.genetic_codes)


        #aa_with_same_degeneration_lists::Vector{Vector{AminoAcid}}
        #count_aa_with_same_degeneration_list::Vector{Int}

        #aa_with_different_degeneration_lists::Vector{Vector{AminoAcid}}
        #count_aa_with_different_degeneration_list::Vector{Int}

        #correct_fields_degeneration_list::Vector{Int}
        #wrong_fields_degeneration_list::Vector{Int}

        deg = map(x -> degeneration_accordance(x), state.genetic_codes)
        #println(deg)

        accordance_to_sgc = map(x -> sgc_accordance(x), state.genetic_codes)
        #println(accordance_to_sgc)

        if save_codes
            for i = 1:algo.populationSize
                #println(i)

                #save_simulated_gc(step_of_evolution, amino_acid_adding_order, algo, state.genetic_codes[i], state.fitness[i],state.accordance_to_sgc[i], savepath)
                #save_simulated_gc_with_deg(step_of_evolution, amino_acid_adding_order, algo, state.genetic_codes[i], state.fitness[i],state.accordance_to_sgc[i],
                #deg[i][1], deg[i][2], deg[i][3], deg[i][4], deg[i][5], deg[i][6], savepath)
                save_simulated_gc_with_deg(
                    step_of_evolution,
                    amino_acid_adding_order,
                    algo,
                    state.genetic_codes[i],
                    state.fitness[i],
                    accordance_to_sgc[i],
                    deg[i][1],
                    deg[i][2],
                    deg[i][3],
                    deg[i][4],
                    deg[i][5],
                    deg[i][6],
                    savepath,
                )

            end
        end

    end




    start_gc, nearest_sgc_gc, gc_evolution, deg

end

end # Ende des Moduls



#=
println("Start")
#evol_gc, nearest_sgc, gc_evolution, deg = full_genetic_code_evolution([[AA_G, AA_A], [AA_V, AA_D]], populationSize = 100, savepath="gnce_results2/", save_codes=false)
evol_gc, nearest_sgc, gc_evolution, deg = GeneticAlogrithmForGCAT.full_genetic_code_evolution(AminoAcidsForGCAT.trifonov_order[1:3], populationSize=100, iterations=100, savepath="gnce_results9/", save_codes=true,
    chemical_characteristics=["isoelectric"], standardized_values=true, weighted_mutations=true, weight_table=PunctMutationForGCAT.opt_evolalg_weights, maxiter_with_no_progress=50)
genetic_code_visualisation(evol_gc)
=#
#deg[1][7]

#evol_gc, nearest_sgc, gc_evolution = full_genetic_code_evolution([[AA_G, AA_A]])
#gc_evolution[1]

#evol_gc,nearest_sgc,gc_evolution = full_genetic_code_evolution([[AA_G,AA_A,AA_V,AA_D,AA_P,AA_S,AA_E,AA_L,AA_T,AA_R,AA_N,AA_K,AA_Q,AA_I,AA_C,AA_H,AA_F,AA_M,AA_Y,AA_W]], populationSize = 10000, iterations = 10000,chemical_characteristics=["isoelectric"],weighted_mutations=true)

#genetic_code_visualisation(evol_gc)


#string([AA_D,AA_A])
#using Dates
#time = Dates.format(Dates.now(), "yyyymmdd-HHMMSSsss")


#gc=deserialize("results/1-AminoAcid[AA_G, AA_A]/gc_f_0.157132_sgcgap_4_time_20250805-113838815.dat")
#gc.genetic_code


#=
#filepath = "up/pmg/aao_all_pmg/1-AminoAcid[AA_G, AA_A, AA_V, AA_D, AA_P, AA_S, AA_E, AA_L, AA_T, AA_R, AA_N, AA_K, AA_Q, AA_I, AA_C, AA_H, AA_F, AA_M, AA_Y, AA_W]/gc_f_0.95979482_sgcgap_58_time_20250828-095037180.dat"
#filepath = "gnce_results/17-AminoAcid[AA_W]/gc_f_0.10504835_sgcgap_22_dg_1_df_22_time_20250911-103529570.dat"
filepath = "gnce_results2/6-AminoAcid[AA_T]/gc_f_0.11285712_sgcgap_33_dg_1_df_29_time_20250911-130806887.dat"
#filepath = "gnce_results2/4-AminoAcid[AA_S]/gc_f_0.19396464_sgcgap_23_dg_0_df_22_time_20250911-110519170.dat"
#filepath = "gnce_results2/5-AminoAcid[AA_E, AA_L]/gc_f_0.13987599_sgcgap_26_dg_1_df_30_time_20250911-110556724.dat"
loaded_gc = load_simulated_gc_with_deg(filepath)
loaded_gc.step_of_evolution
#loaded_gc.aa_adding_order
#loaded_gc.genetic_code.aa_order
unique(loaded_gc.genetic_code.aa_order)
loaded_gc.starting_code
unique(loaded_gc.starting_code.aa_order)
genetic_code_visualisation(loaded_gc.genetic_code)

filepath2 = "gnce_results2/4-AminoAcid[AA_S]/gc_f_0.22026252_sgcgap_15_dg_0_df_18_time_20250911-120458328.dat"
loaded_gc2= load_simulated_gc_with_deg(filepath2)
loaded_gc2.step_of_evolution
unique(loaded_gc2.genetic_code.aa_order)
unique(loaded_gc2.starting_code.aa_order)



genetic_code_visualisation(loaded_gc2.genetic_code)
=#
#=
typeof(loaded_gc)

sgc.aa_order

for aa in unique(sgc.aa_order)
    println("Aminoasäure ",aa,": ",sum(sgc.aa_order.==aa))
    println("Aminoasäure ",aa,": ",sum(loaded_gc.genetic_code.aa_order.==aa))
end

degeneration_accordance(loaded_gc.genetic_code)
=#


#nohup julia --project=. genetic_algorithm.jl > putüut.txt &
