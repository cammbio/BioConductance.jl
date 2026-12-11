# BioConductance.jl

Welcome to the documentation for the `BioConductance.jl` package!

## Overview

`BioConductance.jl` studies the **robustness of genetic codes** against point
mutations. A genetic code assigns a label (usually an amino acid) to every codon,
i.e. to every tuple of nucleotides. The codons become the nodes of a graph, and two codons
are connected if they differ by a single point mutation. The amino acids split
the nodes into sets: all codons coding for the same amino acid form one set.

For a set ``S`` of codons, the *conductance* ``Φ(S)`` is the fraction of
edge weight incident to ``S`` that leaves ``S``:

```math
Φ(S) = \frac{\sum_{u \in S,\, v \notin S} w(u, v)}{\sum_{u \in S} \sum_{v} w(u, v)}
```

The *partition conductance* ``Φ`` is the mean of ``Φ(S)`` over all amino-acid
sets. A low value means that most point mutations do not change the amino acid,
so the code is robust. The *robustness* is ``1 - Φ``.

### Example for conductance 
The following example walks through these steps with a small toy code.
First, load the package, its submodules and the plotting dependencies:

```@example rt
using BioConductance,
    BioConductance.MutationGraphs,
    BioConductance.Conductance,
    BioConductance.GeneticCodes,
    BioConductance.AminoAcids,
    BioConductance.PointMutations,
    BioConductance.Gcvis
using Plots, BioSequences, BioCodes, Metaheuristics
```

We build a genetic code with codons of length 2 over the reduced alphabet
``\{A, U\}``. This gives ``2^2 = 4`` codons, and we assign an amino acid to each
of them. Glycine (`AA_G`) is encoded by two codons, alanine (`AA_A`) and valine
(`AA_V`) by one each. Plotting the code shows the assignment as a codon table:

```@example rt
gc = GeneticCode(2, [RNA_A, RNA_U])
gc[rna"AA"] = AA_A
gc[rna"AU"] = AA_G
gc[rna"UA"] = AA_G
gc[rna"UU"] = AA_V

plot(gc)
```

Next, we turn the code into a `PointMutationGraph`. Its nodes are the four
codons, and an edge joins two codons that differ in exactly one position. The
`weights` argument sets the weight of each type of point mutation. `OneWeights`
gives every substitution the weight 1, so all mutations are equally likely.
`partition_conductance` then computes ``Φ`` for the partition of the codons
into amino acids:

```@example rt
pm = PointMutationGraph(gc, weights=OneWeights(gc))
Φ = partition_conductance(pm)
```

The graph here is the cycle AA–AU–UU–UA–AA. The two glycine codons AU and UA
differ in both positions, so they are not adjacent. As a result, every edge
connects codons of different amino acids. Each set has conductance 1, and so
does the whole partition: ``Φ = 1``, the least robust value possible. Swapping
the assignments so that the two glycine codons were neighbours (e.g. AU and UU)
would keep one edge inside the glycine set and lower ``Φ``.

The graph can be drawn directly; nodes are coloured by their amino acid:

```@example rt
plot(pm; title="Φ=$(round(Φ, digits=2))", layout=:sfdp, axisbuffer=0.15, nodesize=0.04)
```

### Conductance for standard genetic code

The same steps work for the real thing. `GeneticCodes.sgc` is the standard
genetic code: 64 codons of length 3 over ``\{A, C, G, U\}``, encoding the 20
amino acids and the stop signal. Its codon table:

```@example rt
gc = GeneticCodes.sgc
plot(gc)
```

Again, every point mutation gets the weight 1. Each codon now has
``3 \cdot 3 = 9`` neighbours (three positions, three alternative bases each),
and ``Φ`` is the mean conductance over the 21 sets (20 amino acids plus stop):

```@example rt
pm = PointMutationGraph(gc, weights=OneWeights(gc))
Φ = partition_conductance(pm)
```

With ``Φ \approx 0.81``, on average about 81 % of the point mutations of an
amino acid's codons lead to a different amino acid (or stop). Whether this is good or bad can only be
judged by comparison with other codes, which is the topic of the next section.

## Minimal conductance

How robust can a genetic code be at all? `Optimizer.optimize` searches for a
code that encodes all amino acids in `aas` (each at least once, plus at least
one stop codon) and minimizes a `fitness` function, here the partition
conductance. The arguments used below are:

- `weights = OneWeights(GeneticCodes.sgc)`: the same uniform point-mutation
  weights as above, so the result is comparable to the standard code.
- `aa_diff_matrix = AminoAcids.ZERO`: all amino acids are treated as equally
  different, i.e. only *whether* a mutation changes the amino acid matters,
  not *how much*.
- `algorithm = Metaheuristics.GA`: a genetic algorithm from Metaheuristics.jl,
  running for `iterations` generations with a population of size `population`.
- `parallel = true`: fitness evaluations are spread over the available threads.

The search is stochastic, so the resulting code may differ between runs:

```@example rt
aas = [stripped_alphabet(AminoAcid)...] # All 20 amino acids

opt_gc = Optimizer.optimize(
        aas; 
        weights = OneWeights(GeneticCodes.sgc), 
        aa_diff_matrix = AminoAcids.ZERO,
        iterations = 400,
        population = 2000,
        algorithm = Metaheuristics.GA,
        fitness = Conductance.partition_conductance,
        verbose=false,
        parallel=true
    )
plot(opt_gc)
```

In the optimized code, the codons of an amino acid tend to form blocks of
neighbouring codons, so that more point mutations stay within the same set.
Computing its conductance with the same weights as before shows how much lower
``Φ`` gets compared with the standard genetic code:

```@example rt
pm = PointMutationGraph(opt_gc, weights=OneWeights(gc))
Φ = partition_conductance(pm)
```

## API

```@autodocs
Modules = [BioConductance]
Order   = [:const, :type, :function]
```