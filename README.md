# `BioConductance.jl`

[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://cammbio.github.io/BioConductance.jl/dev)
[![Documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://cammbio.github.io/BioConductance.jl/stable/)

`BioConductance.jl` studies the **robustness of genetic codes** against point mutations. A genetic code assigns a label (usually an amino acid) to every codon, i.e. to every tuple of nucleotides. The codons become the nodes of a graph, and two codons are connected if they differ by a single point mutation. The amino acids split the nodes into sets: all codons coding for the same amino acid form one set.

This package uses and is compatible to [`BioSequences.jl`](https://github.com/BioJulia/BioSequences.jl) and [`BioCodes.jl`](https://github.com/cammbio/BioCodes.jl).

## Installation

`BioConductance.jl` is not yet a registered Julia package and requires Julia 1.12 or later. You may install it either via the package manager (press `]` in the Julia REPL)

```
pkg> add https://github.com/cammbio/BioConductance.jl
```

or from Julia itself:

```julia
using Pkg
Pkg.add(url="https://github.com/cammbio/BioConductance.jl")
```

All dependencies, including `BioCodes.jl` and `BioSequences.jl`, are installed automatically from the General registry. To run the examples from the documentation, also add the packages used there:

```
pkg> add BioSequences BioCodes Plots
```

## Quick start

Compute the partition conductance of the standard genetic code, where every point mutation has the weight 1:

```julia
using BioConductance,
    BioConductance.GeneticCodes,
    BioConductance.PointMutations,
    BioConductance.MutationGraphs,
    BioConductance.Conductance

gc = GeneticCodes.sgc
pm = PointMutationGraph(gc, weights=OneWeights(gc))
partition_conductance(pm)  # ≈ 0.81
```