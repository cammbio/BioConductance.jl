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

# TODO GUM
export full_genetic_code_evolution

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
# TOOD GUM bad idea, better "using" it.
#include("conductance.jl")
using ..ConductanceForGCAT
#println("GC Vis")
#include("gcvis.jl")



# Definiere den genetischen Algorithmus-Typ

"""
    GCEvolAlgorithm <: Evolutionary.AbstractOptimizer

A mutable struct representing the configuration and state of a genetic code evolutionary optimization algorithm.

# Fields
- `populationSize::Int`: The number of individuals in the population.
- `mutationProbability::Float64`: Probability of mutation per individual.
- `crossoverProbability::Float64`: Probability of crossover between individuals.
- `selection::Function`: The selection function used during evolution.
- `crossover::Function`: The crossover function used to combine individuals.
- `mutation::Function`: The mutation function for generating diversity.
- `obj_func::Function`: The objective function used for evaluation.
- `iterations::Int`: Number of iterations (generations) to run the algorithm.
- `gc::GeneticCode`: The current genetic code being optimized.
- `aa_new::Vector{AminoAcid}`: Vector of new amino acids introduced during optimization.
- `aa_diff_matrix::AminoAcidsForGCAT.AminoacidDiffMatrix`: Matrix of amino acid differences used in optimization.
- `punct_mutation_ground_graph::MutationGraphsForGCAT.PunctMutationGroundGraph`: Graph representing possible point mutations for codons.

# Notes
- Inherits from `Evolutionary.AbstractOptimizer` for compatibility with evolutionary optimization frameworks.
- Designed for customizable evolutionary algorithms targeting genetic code optimization.
- All function fields must be appropriately defined for selection, crossover, mutation, and objective evaluation.

# See also
[`GeneticCode`](@ref), [`AminoAcidsForGCAT.AminoacidDiffMatrix`](@ref)
"""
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

"""
    GCEvolAlgorithmState <: Evolutionary.AbstractOptimizerState

A mutable struct representing the state of a genetic code evolutionary optimization algorithm at a given iteration.

# Fields
- `population::Vector{Vector{Int}}`: The current population of individuals, each represented by a vector of integers.
- `genetic_codes::Vector{GeneticCode}`: The corresponding genetic codes for the current population.
- `fitness::Vector{Float64}`: Fitness values for each individual in the population.
- `global_best_code::GeneticCode`: The best genetic code found so far.
- `global_best_fitness::Float64`: Fitness value of the best genetic code.
- `global_best_fitness_mean::Float64`: Mean fitness value of the best genetic code across evaluations.
- `iteration_with_no_progress::Int`: Number of consecutive iterations without improvement in the global best fitness.

# Notes
- Inherits from `Evolutionary.AbstractOptimizerState` for integration with evolutionary optimization frameworks.
- Designed to track both population-level and global-best statistics during optimization.

# See also
[`GCEvolAlgorithm`](@ref), [`GeneticCode`](@ref)
"""
mutable struct GCEvolAlgorithmState <: Evolutionary.AbstractOptimizerState
    population::Vector{Vector{Int}}
    #genetic_codes::Vector{GeneticCode}
    genetic_codes::Vector{GeneticCodesForGCAT.GeneticCode}
    fitness::Vector{Float64}
    #global_best_code::GeneticCode
    global_best_code::GeneticCodesForGCAT.GeneticCode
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




"""
    initial_state(algo::GCEvolAlgorithm) -> GCEvolAlgorithmState

Initializes the state for a genetic code evolutionary algorithm, generating the initial population, genetic codes, and fitness values.

# Arguments
- `algo::GCEvolAlgorithm`: The evolutionary algorithm configuration containing parameters and methods for initialization.

# Returns
- `GCEvolAlgorithmState`: The initial state of the evolutionary algorithm, including the population, corresponding genetic codes, fitness values, the global best code and fitness, the mean best fitness, and the iteration counter for progress tracking.

# Description
- Generates the initial population and corresponding genetic codes using the algorithm's configuration.
- Computes the fitness of each genetic code using the algorithm's objective function.
- Determines the global best code, its fitness, and the mean fitness.
- Initializes the iteration-with-no-progress counter to zero.

# Notes
- Relies on the `initial_population` and the objective function specified in `algo`.
- Ensures compatibility with the `GCEvolAlgorithmState` struct for further optimization steps.
- It's not recommended to call this function directly; use the `full_genetic_code_evolution` function instead.

# See also
[`GCEvolAlgorithm`](@ref), [`GCEvolAlgorithmState`](@ref)
"""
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

#=
function initial_population(algo::GCEvolAlgorithm, individual::Vector{Int})
    [rand(vcat(0:length(algo.aa_new)), length(individual)) for i = 1:algo.populationSize]
end
=#

"""
    initial_population(algo::GCEvolAlgorithm) -> (Vector{Vector{Int}}, Vector{GeneticCode})

Generates an initial population and corresponding genetic codes for a genetic code evolutionary algorithm.

# Arguments
- `algo::GCEvolAlgorithm`: The evolutionary algorithm configuration containing genetic code information, new amino acids, and population size.

# Returns
- `population::Vector{Vector{Int}}`: A vector of individuals, each represented by a vector of integers encoding amino acid assignments for codons.
- `genetic_codes::Vector{GeneticCode}`: A vector of genetic code objects corresponding to the individuals in the population.

# Description
- Randomly initializes individuals by assigning new amino acids to codons.
- Only individuals resulting in the expected number of unique amino acids in the genetic code are accepted.
- Continues until the desired population size is reached.

# Notes
- Ensures that each genetic code in the initial population has the required diversity (unique amino acids).
- Compatible with evolutionary optimization algorithms for genetic code evolution.
- It's not recommended to call this function directly; use the `full_genetic_code_evolution` function instead.

# See also
[`GCEvolAlgorithm`](@ref), [`GeneticCode`](@ref)
"""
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
"""
    value(state::GCEvolAlgorithmState) -> Float64

Returns the minimum fitness value among all individuals in the current evolutionary algorithm state.

# Arguments
- `state::GCEvolAlgorithmState`: The state of the genetic code evolutionary algorithm.

# Returns
- `Float64`: The minimum fitness value in the population.

# Notes
- Typically used as an evaluation metric or stopping criterion in evolutionary optimization.

# See also
[`GCEvolAlgorithmState`](@ref)
"""
function value(state::GCEvolAlgorithmState)
    minimum(state.fitness)
end

#Nach minimum optimieren oder Maximum - einheitlich mit function value

"""
    minimizer(state::GCEvolAlgorithmState) -> Vector{Int}

Returns the individual (genotype) in the population with the lowest fitness value from the current evolutionary algorithm state.

# Arguments
- `state::GCEvolAlgorithmState`: The state of the genetic code evolutionary algorithm.

# Returns
- `Vector{Int}`: The genotype (individual) corresponding to the minimal fitness value in the population.

# Notes
- Useful for retrieving the best-performing solution (in terms of minimal fitness) at a given optimization step.

# See also
[`GCEvolAlgorithmState`](@ref)
"""
function minimizer(state::GCEvolAlgorithmState)
    state.population[argmin(state.fitness)]
end


"""
    maxvalue(state::GCEvolAlgorithmState) -> Float64

Returns the maximum fitness value among all individuals in the current evolutionary algorithm state.

# Arguments
- `state::GCEvolAlgorithmState`: The state of the genetic code evolutionary algorithm.

# Returns
- `Float64`: The maximum fitness value in the population.

# Notes
- Useful for tracking the highest-performing solution (in terms of fitness) during optimization.

# See also
[`GCEvolAlgorithmState`](@ref)
"""
function maxvalue(state::GCEvolAlgorithmState)
    maximum(state.fitness)
end

"""
    maximizer(state::GCEvolAlgorithmState) -> Vector{Int}

Returns the individual (genotype) in the population with the highest fitness value from the current evolutionary algorithm state.

# Arguments
- `state::GCEvolAlgorithmState`: The state of the genetic code evolutionary algorithm.

# Returns
- `Vector{Int}`: The genotype (individual) corresponding to the maximal fitness value in the population.

# Notes
- Useful for retrieving the best-performing solution (in terms of maximal fitness) at a given optimization step.

# See also
[`GCEvolAlgorithmState`](@ref)
"""
function maximizer(state::GCEvolAlgorithmState)
    state.population[argmax(state.fitness)]
end

"""
    meanvalue(state::GCEvolAlgorithmState) -> Float64

Returns the mean fitness value of all individuals in the current evolutionary algorithm state.

# Arguments
- `state::GCEvolAlgorithmState`: The state of the genetic code evolutionary algorithm.

# Returns
- `Float64`: The mean fitness value of the population.

# Notes
- Useful for monitoring the average performance of the population over the course of the optimization.

# See also
[`GCEvolAlgorithmState`](@ref)
"""
function meanvalue(state::GCEvolAlgorithmState)
    Statistics.mean(state.fitness)
end

"""
    rangeflip(individual::Vector{Int}) -> Vector{Int}

Performs a mutation on a genotype by randomly changing one position to a different unique value present in the individual.

# Arguments
- `individual::Vector{Int}`: The genotype (individual) to mutate.

# Returns
- `Vector{Int}`: The mutated individual with one entry possibly changed.

# Description
- Selects a random position in the individual.
- Replaces the value at that position with a different value chosen randomly from the set of unique values present in the individual (excluding the original value).
- If there are no alternative values, the original value is retained.

# Notes
- Useful as a mutation operator in evolutionary algorithms, particularly for genetic code optimization.
- The mutation is performed in-place and the same vector is returned.

# Example
```julia
mutated = rangeflip(my_individual)
"""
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



"""
    update_state!(algo::GCEvolAlgorithm, state::GCEvolAlgorithmState) -> Bool

Performs one generation step of the evolutionary algorithm, updating the population, genetic codes, fitness values, and tracking progress.

# Arguments
- `algo::GCEvolAlgorithm`: The evolutionary algorithm configuration and operators.
- `state::GCEvolAlgorithmState`: The current state of the evolutionary algorithm (modified in place).

# Returns
- `Bool`: Returns `false` upon successful update.

# Description
- Selects parents, applies crossover and mutation according to algorithm probabilities, and generates a new population.
- Updates the genetic codes for the new population and computes their fitness.
- Tracks the global best genetic code, best fitness, and mean fitness.
- Updates the counter for iterations without progress.

# Notes
- Ensures that each new genetic code meets the expected amino acid diversity.
- The function is intended to be called iteratively as part of the evolutionary optimization process.
- The state object is modified in place.
- It's not recommended to call this function directly; use the `full_genetic_code_evolution` function instead.

# See also
[`GCEvolAlgorithm`](@ref), [`GCEvolAlgorithmState`](@ref)
"""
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

"""
    gc_evol_alg_fitness_func(
        genetic_codes::Vector{GeneticCode},
        punct_mutation_ground_graph::PunctMutationGroundGraph,
        aa_diff_matrix::AminoAcidsForGCAT.AminoacidDiffMatrix,
    ) -> Vector{Float64}

Evaluates the fitness of a population of genetic codes for use in the evolutionary algorithm.

# Arguments
- `genetic_codes::Vector{GeneticCode}`: The population of genetic codes to evaluate.
- `punct_mutation_ground_graph::PunctMutationGroundGraph`: The underlying mutation graph for codon point mutations.
- `aa_diff_matrix::AminoAcidsForGCAT.AminoacidDiffMatrix`: Matrix of amino acid differences used to weight mutation edges.

# Returns
- `Vector{Float64}`: The computed fitness values for each genetic code in the population.

# Description
- For each genetic code, constructs a point mutation graph based on its amino acid assignments.
- Computes the fitness as the partition robustness of the mutation graph, reflecting the code's resilience to mutations.

# Notes
- The function is designed for use as the objective function in genetic code evolutionary algorithms.
- The fitness value typically reflects the robustness or quality of the genetic code's structure.

# See also
[`GeneticCode`](@ref),  [`AminoAcidsForGCAT.AminoacidDiffMatrix`](@ref)
"""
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

"""
    get_GCEvolAlgorithm(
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
        chemical_characteristics::Vector{String} = ["polar", "hydropathy", "molecularvolume", "isoelectric"],
        standardized_values::Bool = true,
        weighted_mutations::Bool = false,
        weight_table::NamedArray = opt_evolalg_weights,
    ) -> GCEvolAlgorithm

Constructs and returns a configured `GCEvolAlgorithm` object for genetic code evolution.

# Arguments
- `aa_new::Vector{AminoAcid}`: Vector of new amino acids to be introduced during evolution.
- `start_gc::GeneticCode`: Starting genetic code (default: all codons assigned to `AA_Term`).
- `populationSize::Int`: Size of the population (default: 100).
- `mutationProbability::Float64`: Probability of mutation per individual (default: 0.05).
- `crossoverProbability::Float64`: Probability of crossover (default: 0.6).
- `selection::Function`: Selection function to use (default: `Evolutionary.roulette`).
- `crossover::Function`: Crossover function to use (default: `Evolutionary.UX`).
- `mutation::Function`: Mutation function to use (default: `rangeflip`).
- `obj_func::Function`: Objective/fitness function (default: `gc_evol_alg_fitness_func`).
- `iterations::Int`: Number of generations to run the algorithm (default: 100).
- `chemical_characteristics::Vector{String}`: List of amino acid properties to use (default: ["polar", "hydropathy", "molecularvolume", "isoelectric"]).
- `standardized_values::Bool`: Whether to use standardized property values (default: `true`).
- `weighted_mutations::Bool`: Whether to use weighted mutation graph edges (default: `false`).
- `weight_table::NamedArray`: Table of weights for mutations (default: `opt_evolalg_weights`).

# Returns
- `GCEvolAlgorithm`: A configured evolutionary algorithm object ready for optimization.

# Description
- Initializes the amino acid difference matrix and mutation ground graph according to the specified settings.
- Assembles and returns a `GCEvolAlgorithm` struct containing all relevant configuration and data.

# Notes
- Designed for flexible customization of genetic code evolutionary optimization runs.
- All major evolutionary algorithm parameters can be set via keyword arguments.

# See also
[`GCEvolAlgorithm`](@ref), [`AminoAcidsForGCAT.get_AminoacidDiffMatrix`](@ref)
"""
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



"""
    optimize(algo::GCEvolAlgorithm; maxiter_with_no_progress = 50) -> (GCEvolAlgorithm, GCEvolAlgorithmState)

Runs the evolutionary optimization process for a genetic code algorithm, tracking progress and stopping when no improvement is observed for a specified number of iterations.

# Arguments
- `algo::GCEvolAlgorithm`: The evolutionary algorithm configuration and operators.
- `maxiter_with_no_progress::Int = 50`: Maximum number of consecutive iterations without improvement before terminating the optimization.

# Returns
- `(GCEvolAlgorithm, GCEvolAlgorithmState)`: The algorithm object and its final state after optimization.

# Description
- Initializes the evolutionary algorithm state.
- Iteratively updates the population, fitness, and other state information.
- Prints progress at each iteration, including best and mean fitness, and the number of iterations without progress.
- Terminates early if no improvement is observed for `maxiter_with_no_progress` iterations.

# Notes
- The main optimization loop for genetic code evolution experiments.
- Designed for interactive or batch optimization runs.

# Example
```julia
algo, final_state = optimize(my_algo; maxiter_with_no_progress=100)
```

# See also
[`GCEvolAlgorithm`](@ref), [`GCEvolAlgorithmState`](@ref), [`update_state!`](@ref), [`initial_state`](@ref)
"""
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

#=
struct simulated_gc

    step_of_evolution::Int
    aa_adding_order::Vector{Vector{AminoAcid}}

    genetic_code::GeneticCode
    starting_code::GeneticCode

    algo::GCEvolAlgorithm

    fitness::Float64
    gap_to_sgc::Int
end
=#

"""
    simulated_gc_with_deg

A struct representing the results of a genetic code simulation, including evolutionary step, code state, algorithm, fitness, and codon degeneracy statistics.

# Fields
- `step_of_evolution::Int`: The step or generation index at which the simulation result was recorded.
- `aa_adding_order::Vector{Vector{AminoAcid}}`: The order in which amino acids were added during the simulation.
- `genetic_code::GeneticCode`: The resulting genetic code at this simulation step.
- `starting_code::GeneticCode`: The starting genetic code used for this simulation.
- `algo::GCEvolAlgorithm`: The evolutionary algorithm configuration and state used.
- `fitness::Float64`: The fitness value of the resulting genetic code.
- `gap_to_sgc::Int`: The gap (number of differences) to the standard genetic code (SGC).
- `aa_with_same_degeneration::Vector{AminoAcid}`: Amino acids with the same codon degeneracy as in the SGC.
- `count_aa_with_same_degeneration::Int`: Number of amino acids with unchanged degeneracy.
- `aa_with_different_degeneration::Vector{AminoAcid}`: Amino acids with a different degeneracy than in the SGC.
- `count_aa_with_different_degeneration::Int`: Number of amino acids with changed degeneracy.
- `correct_fields_degeneration::Int`: Number of codon assignments with matching degeneracy to the SGC.
- `wrong_fields_degeneration::Int`: Number of codon assignments with mismatched degeneracy.

# Notes
- Used for storing and analyzing detailed results from genetic code evolution simulations, including both code structure and evolutionary metadata.

# See also
[`GeneticCode`](@ref), [`GCEvolAlgorithm`](@ref)
"""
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




#=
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
=#
"""
    save_simulated_gc_with_deg(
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

Saves a simulation result of a genetic code evolution run, including all relevant data and statistics, to disk.

# Arguments
- `step_of_evolution::Int`: The current evolutionary step or generation.
- `aa_adding_order::Vector{Vector{AminoAcid}}`: The order in which amino acids were added.
- `algo::GCEvolAlgorithm`: The evolutionary algorithm configuration and state.
- `gc::GeneticCode`: The resulting genetic code at this step.
- `fitness::Float64`: The fitness value of the genetic code.
- `gap_to_sgc::Int`: Number of differences (gap) to the standard genetic code.
- `aa_with_same_degeneration::Vector{AminoAcid}`: Amino acids with the same codon degeneracy as in the SGC.
- `count_aa_with_same_degeneration::Int`: Number of amino acids with unchanged degeneracy.
- `aa_with_different_degeneration::Vector{AminoAcid}`: Amino acids with different codon degeneracy.
- `count_aa_with_different_degeneration::Int`: Number of amino acids with changed degeneracy.
- `correct_fields_degeneration::Int`: Number of codon assignments matching SGC degeneracy.
- `wrong_fields_degeneration::Int`: Number of codon assignments with mismatched degeneracy.
- `savepath::String`: The folder where the simulation result should be saved.

# Description
- Creates a `simulated_gc_with_deg` object containing all relevant simulation data.
- Saves this object to disk as a serialized file (`.dat`) in a uniquely named subfolder based on the evolutionary step and amino acids added.

# Notes
- Ensures that files are not overwritten by including a timestamp in the filename.
- Uses Julia's `serialize` function for saving the data structure.
- It is recommended to use this function directly

# See also
[`simulated_gc_with_deg`](@ref)
"""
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



#=
function load_simulated_gc(filepath::String)
    #println(filepath)
    sim_gc = deserialize(filepath)
    #println(sim_gc)
    sim_gc
end
=#


"""
    load_simulated_gc_with_deg(filepath::String) -> simulated_gc_with_deg

Loads a previously saved genetic code simulation result, including all evolutionary statistics and metadata, from disk.

# Arguments
- `filepath::String`: The path to the serialized `.dat` file containing a `simulated_gc_with_deg` object.

# Returns
- `simulated_gc_with_deg`: The deserialized simulation result object.

# Notes
- The function uses Julia's `deserialize` to load the data structure from disk.
- The returned object contains all information relevant for analysis or further processing.


# See also
[`simulated_gc_with_deg`](@ref), [`save_simulated_gc_with_deg`](@ref)
"""
function load_simulated_gc_with_deg(filepath::String)
    #println(filepath)
    sim_gc_with_deg = deserialize(filepath)
    #println(sim_gc)
    sim_gc_with_deg
end

"""
    full_genetic_code_evolution(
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
        chemical_characteristics::Vector{String} = ["polar", "hydropathy", "molecularvolume", "isoelectric"],
        standardized_values::Bool = true,
        weighted_mutations::Bool = false,
        weight_table::NamedArray = opt_evolalg_weights,
        maxiter_with_no_progress = 50,
    ) -> (GeneticCode, GeneticCode, Vector{Vector{GeneticCode}}, Any)

Performs the full stepwise evolution of a genetic code by sequentially introducing new amino acids, optimizing with an evolutionary algorithm, and (optionally) saving all intermediate and final results.

# Arguments
- `amino_acid_adding_order::Vector{Vector{AminoAcid}}`: The sequence of amino acids to be added at each evolutionary step.
- `start_gc::GeneticCode`: The starting genetic code (default: all codons assigned to `AA_Term`).
- `savepath::String`: Directory where simulation results are saved (default: `"gnce_results/"`).
- `save_codes::Bool`: If `true`, saves all simulation results to disk (default: `true`).
- `populationSize::Int`: Size of the evolutionary population at each step (default: 100).
- `mutationProbability::Float64`: Probability of mutation per individual (default: 0.05).
- `crossoverProbability::Float64`: Probability of crossover (default: 0.8).
- `selection::Function`: Selection function (default: `Evolutionary.roulette`).
- `crossover::Function`: Crossover function (default: `Evolutionary.UX`).
- `mutation::Function`: Mutation function (default: `rangeflip`).
- `obj_func::Function`: Objective/fitness function (default: `gc_evol_alg_fitness_func`).
- `iterations::Int`: Number of generations per evolutionary step (default: 100).
- `chemical_characteristics::Vector{String}`: Amino acid properties to use (default: `["polar", "hydropathy", "molecularvolume", "isoelectric"]`).
- `standardized_values::Bool`: Whether to use standardized property values (default: `true`).
- `weighted_mutations::Bool`: Whether to use weighted mutation graph edges (default: `false`).
- `weight_table::NamedArray`: Table of weights for mutations (default: `opt_evolalg_weights`).
- `maxiter_with_no_progress`: Maximum consecutive iterations without improvement before stopping (default: 50).

# Returns
A tuple containing:
- `final_gc::GeneticCode`: The final evolved genetic code.
- `nearest_sgc_gc::GeneticCode`: (Deprecated/optional) The nearest code to the standard genetic code found during evolution.
- `gc_evolution::Vector{Vector{GeneticCode}}`: All populations of genetic codes at each evolutionary step.
- `deg`: Codon degeneracy statistics for each code in the evolutionary process.

# Description
- Iteratively adds new amino acids to the genetic code following the given order.
- At each step, runs an evolutionary optimization to maximize code robustness or other objectives.
- Optionally saves detailed simulation results, including codes, fitness, and degeneracy statistics.
- Returns the full evolutionary trajectory for further analysis.

# Notes
- Designed for simulating and analyzing stepwise expansion of the genetic code.
- Can be used for large-scale evolutionary studies of genetic code dynamics.

# See also
[`get_GCEvolAlgorithm`](@ref), [`optimize`](@ref), [`save_simulated_gc_with_deg`](@ref)
"""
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
