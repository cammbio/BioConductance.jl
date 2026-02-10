# GeneticAlgorithm Documentation

This module provides a genetic algorithm to optimize genetic codes based on their conductance properties. It includes functions to initialize a population of genetic codes, evaluate their fitness, perform selection, crossover, and mutation operations, and evolve the population over multiple generations. It is designed to work mainly with the GCATConductance package. The most usecases are accessible via the `full_genetic_code_evolution` function.

## full_genetic_code_evolution

```@docs
GCATConductance.GeneticAlgorithm.full_genetic_code_evolution
```


## Structs
```@docs
GCATConductance.GeneticAlgorithm.GCEvolAlgorithm
GCATConductance.GeneticAlgorithm.GCEvolAlgorithmState
GCATConductance.GeneticAlgorithm.simulated_gc_with_deg
```
## Functions
```@docs
GCATConductance.GeneticAlgorithm.initial_state
GCATConductance.GeneticAlgorithm.initial_population
GCATConductance.GeneticAlgorithm.value
GCATConductance.GeneticAlgorithm.minimizer
GCATConductance.GeneticAlgorithm.maxvalue
GCATConductance.GeneticAlgorithm.maximizer
GCATConductance.GeneticAlgorithm.meanvalue
GCATConductance.GeneticAlgorithm.rangeflip
GCATConductance.GeneticAlgorithm.update_state!
GCATConductance.GeneticAlgorithm.gc_evol_alg_fitness_func
GCATConductance.GeneticAlgorithm.optimize
GCATConductance.GeneticAlgorithm.get_GCEvolAlgorithm
GCATConductance.GeneticAlgorithm.save_simulated_gc_with_deg
GCATConductance.GeneticAlgorithm.load_simulated_gc_with_deg

```