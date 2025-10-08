# GeneticAlgorithmForGCAT Documentation

This module provides a genetic algorithm to optimize genetic codes based on their conductance properties. It includes functions to initialize a population of genetic codes, evaluate their fitness, perform selection, crossover, and mutation operations, and evolve the population over multiple generations. It is designed to work mainly with the GCATConductance package. The most usecases are accessible via the `full_genetic_code_evolution` function.

## full_genetic_code_evolution

```@docs
GCATConductance.GeneticAlgorithmForGCAT.full_genetic_code_evolution
```


## Structs
```@docs
GCATConductance.GeneticAlgorithmForGCAT.GCEvolAlgorithm
GCATConductance.GeneticAlgorithmForGCAT.GCEvolAlgorithmState
GCATConductance.GeneticAlgorithmForGCAT.simulated_gc_with_deg
```
## Functions
```@docs
GCATConductance.GeneticAlgorithmForGCAT.initial_state
GCATConductance.GeneticAlgorithmForGCAT.initial_population
GCATConductance.GeneticAlgorithmForGCAT.value
GCATConductance.GeneticAlgorithmForGCAT.minimizer
GCATConductance.GeneticAlgorithmForGCAT.maxvalue
GCATConductance.GeneticAlgorithmForGCAT.maximizer
GCATConductance.GeneticAlgorithmForGCAT.meanvalue
GCATConductance.GeneticAlgorithmForGCAT.rangeflip
GCATConductance.GeneticAlgorithmForGCAT.update_state!
GCATConductance.GeneticAlgorithmForGCAT.gc_evol_alg_fitness_func
GCATConductance.GeneticAlgorithmForGCAT.optimize
GCATConductance.GeneticAlgorithmForGCAT.get_GCEvolAlgorithm
GCATConductance.GeneticAlgorithmForGCAT.save_simulated_gc_with_deg
GCATConductance.GeneticAlgorithmForGCAT.load_simulated_gc_with_deg

```