# BioConductance.jl

Welcome to the documentation for the `BioConductance.jl` package!

# Overview

`BioConductance.jl` studies the **robustness of genetic codes** against point mutations. A genetic code assigns a label (usually an amino acid) to every codon, i.e. to every tuple of nucleotides. The codons become the nodes of a graph, and two codons are connected if they differ by a single point mutation. The amino acids split the nodes into sets: all codons coding for the same amino acid form one set.

For a set ``S`` of codons, the *conductance* ``Φ(S)`` is the fraction of edge weight incident to ``S`` that leaves ``S``:

```math
Φ(S) = \frac{\sum_{u \in S,\, v \notin S} w(u, v)}{\sum_{u \in S} \sum_{v} w(u, v)}
```

The *partition conductance* ``Φ`` is the mean of ``Φ(S)`` over all amino-acid sets. A low value means that most point mutations do not change the amino acid, so the code is robust. The *robustness* is ``1 - Φ``.

## Example for conductance 
The following example walks through these steps with a small toy code.
First, load the package, its submodules and the plotting dependencies:

```@example rt
using BioConductance,
    BioConductance.MutationGraphs,
    BioConductance.Conductance,
    BioConductance.GeneticCodes,
    BioConductance.AminoAcids,
    BioConductance.PointMutations,
    BioConductance.Visualization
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

## Conductance for standard genetic code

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

## Distances

So far every point mutation counted the same, and so did every change of
amino acid. Neither is true in biology. Some substitutions are much more
frequent than others, and replacing an amino acid by a similar one does less
harm than replacing it by a very different one. `BioConductance.jl` models the
two effects separately:

1. **Point-mutation weights** (`Weights`, module `PointMutations`) give the
   weight of an edge between two codons, i.e. how likely the mutation is.
2. **Label differences** (`LabelDiff`, module `AminoAcids`) give how
   different the two labels at the ends of an edge are, i.e. how harmful the
   mutation is.

### Point-mutation weights

A `Weights` object holds a three-dimensional array indexed by
`(from, to, position)` and a short description (`label`). If two codons ``u``
and ``v`` differ only at position ``k``, where ``u`` has base ``x`` and ``v``
has base ``y``, the edge from ``u`` to ``v`` gets the weight

```math
w(u, v) = W[x, y, k].
```

Codons that differ in more than one position are not connected. The diagonal
entries ``W[x, x, k]`` are never used. A larger weight means that the mutation
is more frequent and so counts more in the conductance. If the array is
symmetric in every position slice (`issymmetric(w)`), the
`PointMutationGraph` is undirected; otherwise it is a directed graph and
``x \to y`` can have a different weight from ``y \to x``.

`OneWeights(gc)`, used above, creates a table for the alphabet and codon length
of `gc` with the weight 1 for every substitution:

```@example rt
OneWeights(GeneticCodes.sgc)
```

The package ships several other tables for the standard alphabet
``\{A, C, G, U\}`` and codons of length 3:

| Weights | Description |
|---|---|
| `OneWeights(gc)` | Every substitution has the weight 1. |
| `wobble_weights` | Wobble effect: mutations at the third position are more frequent than at the first two (0.6). At position 3, transitions (A↔G, C↔U) get 2.6, transversions 1.3. |
| `wobble_opt_weights` | Weights found by optimization so that the standard code comes out as robust as possible. They are dominated by C↔U (≈ 15.9) and A↔G (≈ 2.0) at the third position; all other weights are close to 0. |
| `PointMutations.transivers_weights` | Transitions (U↔C, A↔G) get 3, transversions 1, at every position (work in progress). |
| `PointMutations.transivers_wobble_weights` | As above, with doubled weights at the third position (work in progress). |
| `PointMutations.alphamissense_weights`, `PointMutations.alphamissense_weights_o1` | Weights derived from AlphaMissense data. These tables are **not symmetric**, so they lead to directed graphs (work in progress). |

The wobble weights, for example, look like this:

```@example rt
PointMutations.wobble_weights
```

The choice of weights changes the conductance of the same code considerably.
The standard genetic code is largely degenerate in the third position, so
weights that emphasize the third position make it look more robust:

```@example rt
gc = GeneticCodes.sgc
for w in [OneWeights(gc), wobble_weights, wobble_opt_weights]
    Φ = partition_conductance(PointMutationGraph(gc, weights=w))
    println(rpad(w.label, 60), "Φ = ", round(Φ, digits=3))
end
```

With `wobble_opt_weights` nearly all of the weight is on C↔U and A↔G
mutations at the third position, and in the standard code these almost never
change the amino acid. This explains the very low ``Φ``. Values of ``Φ`` can
therefore only be compared if they were computed with the same weights.

### Label differences

The partition conductance only asks *whether* an edge leaves an amino-acid set.
A mutation from leucine to isoleucine (both hydrophobic and of similar size)
counts the same as one from leucine to aspartic acid (charged and hydrophilic).
A *label difference* ``d(a, b)`` measures how different two labels ``a`` and
``b`` are; labels are the 20 amino acids and the stop signal `AA_Term`
(printed as `*`).

All label differences are subtypes of the abstract type `LabelDiff`. A value
`d` is indexed as `d[a, b]`, and `AminoAcids.matrix(d)` returns the full
``21 \times 21`` matrix. The package offers:

- `AminoAcids.ZERO`: ``d(a, b) = 0`` for all labels. This is the neutral
  choice; it is the default of `Optimizer.optimize` and was used in the
  optimization below.
- `AminoAcids.BLOSUM62`: derived from the BLOSUM62 substitution matrix, which
  scores how often an amino acid is replaced by another one in related
  proteins:
  ```math
  d(a, b) = \frac{5 - \mathrm{BLOSUM62}(a, b)}{9} \quad (a \ne b),
  \qquad d(a, a) = 0.
  ```
  Frequent (conservative) substitutions get small differences.
- `AminoacidDiffMatrix(characteristics; standardized_values=true)`: computed
  from physico-chemical properties of the amino acids. The available
  characteristics are `"polar"` (polarity), `"hydropathy"` (Kyte–Doolittle
  scale), `"molecularvolume"` and `"isoelectric"` (isoelectric point); by
  default all four are used. With `standardized_values=true` each property is
  z-score standardized over all labels first. For the property vectors
  ``p_a`` and ``p_b`` of two amino acids the difference is
  ```math
  d(a, b) = \frac{\lVert p_a - p_b \rVert}{\lVert p_a \rVert + \lVert p_b \rVert},
  ```
  which lies between 0 and 1.
- `NamedDiffMatrix(name, M)`: any user-defined ``21 \times 21`` matrix `M`
  indexed by amino acids, with a description `name`.

In `BLOSUM62` and `AminoacidDiffMatrix`, the difference between the stop
signal and any amino acid is the constant `AminoAcids.STOP_SIGNAL_DIST`
``= 1.1`` (and ``d(\ast, \ast) = 0``). A change
to or from a stop codon is thus worse than any change between two amino acids.

A small excerpt of both matrices shows the difference between the hydrophobic
amino acids I, L, V and the acidic ones D, E:

```@example rt
labels = [AA_I, AA_L, AA_V, AA_D, AA_E, AA_Term]
AminoAcids.matrix(AminoAcids.BLOSUM62)[labels, labels]
```

```@example rt
chem = AminoacidDiffMatrix()
round.(AminoAcids.matrix(chem)[labels, labels], digits=2)
```

A `DistPointMutationGraph` combines both kinds of distance. It takes a
`PointMutationGraph` and replaces the weight ``e`` of every edge between
codons with labels ``a`` and ``b`` by ``ef(e, d(a, b))``. By default,
`ef` is `MutationGraphs.mult`:

```math
ef(e, d) = e \cdot (d + 1).
```

Edges inside an amino-acid set keep their weight (``d = 0``), whereas edges
between dissimilar labels become heavier. As a consequence, a code in which
mutations tend to lead to *similar* amino acids has a lower conductance than a
code with the same sets but harmful neighbours. Alternatives to `mult` are
`MutationGraphs.add` and `MutationGraphs.div` (the latter is not recommended);
they are selected with the keyword argument `ef`. With `AminoAcids.ZERO`,
`mult` leaves all weights unchanged.

For the standard genetic code with uniform point-mutation weights:

```@example rt
pm = PointMutationGraph(gc, weights=OneWeights(gc))
for d in [AminoAcids.ZERO, AminoAcids.BLOSUM62, AminoacidDiffMatrix()]
    Φ = partition_conductance(DistPointMutationGraph(pm, d))
    println(AminoAcids.description(d), ":  Φ = ", round(Φ, digits=3))
end
```

The first value is the plain conductance from above. The other two are higher
because each edge that leaves a set now weighs more than 1. Again, only values
computed with the same label difference can be compared with each other.

To optimize with a label difference, pass it as `aa_diff_matrix` to
`Optimizer.optimize`.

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

The search is stochastic, so the resulting code may differ between runs. Also, the number of iterations and population size is quite small though we do not expect to find the global minimum:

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