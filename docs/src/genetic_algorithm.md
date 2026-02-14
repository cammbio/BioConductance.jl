# GeneticAlgorithm Documentation

This module provides a genetic algorithm to optimize genetic codes based on their conductance properties. It includes functions to initialize a population of genetic codes, evaluate their fitness, perform selection, crossover, and mutation operations, and evolve the population over multiple generations. It is designed to work mainly with the GCATConductance package. The most usecases are accessible via the `full_genetic_code_evolution` function.

## full_genetic_code_evolution

```@docs
GCATConductance.GeneticAlgorithms.full_genetic_code_evolution
```


## Structs
```@docs
GCATConductance.GeneticAlgorithms.GCEvolAlgorithm
GCATConductance.GeneticAlgorithms.GCEvolAlgorithmState
GCATConductance.GeneticAlgorithms.simulated_gc_with_deg
```
## Functions
```@docs
GCATConductance.GeneticAlgorithms.initial_state
GCATConductance.GeneticAlgorithms.initial_population
GCATConductance.GeneticAlgorithms.value
GCATConductance.GeneticAlgorithms.minimizer
GCATConductance.GeneticAlgorithms.maxvalue
GCATConductance.GeneticAlgorithms.maximizer
GCATConductance.GeneticAlgorithms.meanvalue
GCATConductance.GeneticAlgorithms.rangeflip
GCATConductance.GeneticAlgorithms.update_state!
GCATConductance.GeneticAlgorithms.gc_evol_alg_fitness_func
GCATConductance.GeneticAlgorithms.optimize
GCATConductance.GeneticAlgorithms.get_GCEvolAlgorithm
GCATConductance.GeneticAlgorithms.save_simulated_gc_with_deg
GCATConductance.GeneticAlgorithms.load_simulated_gc_with_deg
GCATConductance.GeneticAlgorithms.pFmt
```