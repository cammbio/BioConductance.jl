module Optimizer

export optimize, optimizeSA, optimizeMetaheuristics, optimizeLabelAssignment

using ..GeneticCodes, ..Conductance, ..AminoAcids, ..PointMutations,
    ..MutationGraphs, ..GeneticAlgorithms
using Metaheuristics, Optim, BioSymbols, BioCodes
using DocStringExtensions, Random, ProgressMeter
import Graphs, SimpleWeightedGraphs

"""
    $(TYPEDSIGNATURES)

Find a genetic code that minimizes the partition conductance for the given amino acid
assignment by searching over genetic codes that encode exactly the amino acids in `aas`
(plus those already in `ref_gc`).

`ref_gc` is the starting point of the search. Its codons may be taken over by the *new*
amino acids from `aas` (those not yet in `ref_gc`), but never by another existing amino
acid, and every amino acid (and stop signal) of `ref_gc` keeps at least one codon. For the
empty code (all codons `AA_Term`) this is the unconstrained search over codes encoding
`aas` and at least one stop codon.

# Arguments
- `aas::Vector{AminoAcid}`: The set of amino acids that must each appear at least once in
  the optimized genetic code. Amino acids already present in `ref_gc` are allowed and
  change nothing.

# Keyword Arguments
- `ref_gc`: Reference genetic code: defines the codon table structure (alphabet and tuple
  length) and the existing codon assignment to be extended. Defaults to
  `EmptyGeneticCode()`.
- `iterations=1000`: Iteration budget. For Metaheuristics algorithms this is the number of
  generations (≈ `iterations * population` evaluations); for SA it is the number of steps.
- `algorithm=GA`: Optimization algorithm. Use `GA`, `ECA`, `DE`, or `PSO` from Metaheuristics,
  `Optim.SimulatedAnnealing` from `Optim`, 
  or `GeneticAlgorithms.GCEvolAlgorithm` for the built-in evolutionary algorithm.
- `weights::Weights=OneWeights(EmptyGeneticCode())`: Edge weights for the point-mutation
  graph used when computing conductance.
- `aa_diff_matrix=AminoAcids.ZERO`: Matrix of pairwise amino acid differences used to
  weight mutation costs. Defaults to the zero matrix (all differences equal).
- `fitness=Conductance.partition_conductance`: fitness function to be used. 
- `kwargs...`: Additional keyword arguments forwarded to the chosen algorithm.

# Returns
The optimized `GeneticCode` with minimal partition conductance as specified by `fitness`.
"""
function optimize(
    aas::Vector{AminoAcid};
    ref_gc=EmptyGeneticCode(),
    iterations::Int=1000,
    algorithm::Type=GA, # GA, ECA, DE, PSO, Optim.SimulatedAnnealing or GCEvolAlgorithm
    weights::Weights=OneWeights(EmptyGeneticCode()),
    aa_diff_matrix=AminoAcids.ZERO,
    fitness::Function=Conductance.partition_conductance,
    verbose=true,
    kwargs...)

    if algorithm == GeneticAlgorithms.GCEvolAlgorithm # own implementation
        # Only amino acids missing from ref_gc are new (GCEvolAlgorithm expects
        # #existing + #new distinct labels and would never reach that otherwise).
        new_aas = setdiff(unique(aas), unique(ref_gc.label_order.array))
        isempty(new_aas) && return ref_gc
        opt_gc, _nearest_sgc, _gc_evolution, deg = full_genetic_code_evolution(
            [new_aas];
            start_gc=deepcopy(ref_gc),
            save_codes=false,
            iterations,
            weights,
            aa_diff_matrix,
            kwargs...
        )
        return opt_gc
    elseif algorithm == Optim.SimulatedAnnealing # Optim package
        return optimizeSA(
            aas;
            ref_gc,
            iterations,
            weights,
            aa_diff_matrix,
            fitness,
            kwargs...)[2] # only code (no training data)
    else # Metaheuristics package
        return optimizeMetaheuristics(
            aas;
            ref_gc,
            iterations,
            weights,
            aa_diff_matrix,
            algorithm,
            fitness,
            verbose,
            kwargs...)[2] # only code (no training data)
    end
end

# TODO somewhat redundant in GeneticAlgorithms, please analyse.
"""
Search space for extending a reference genetic code by new amino acids.

Every codon carries a *gene* `g ∈ 1:ngenes(s)`:
- `g == 1`: the codon keeps its label from the reference code (`base[c]`),
- `g == 1 + j`: the codon is overwritten by the `j`-th new label (`fresh[j]`).

Codons can therefore only be taken over by new amino acids; one existing label is never
replaced by another existing label. A gene vector is *feasible* if every label in
`labels` occurs at least once, i.e. no existing amino acid (or stop signal) disappears and
every new amino acid is placed.

For the empty reference code (all codons `AA_Term`) we have `base == ones(m)` and
`fresh == 2:n`, so the gene is just the label index (the original encoding).

# Fields
- `labels::Vector{AminoAcid}`: all labels; existing ones first (in order of appearance in
  the reference code), then the new ones.
- `base::Vector{Int}`: label index of every codon in the reference code.
- `fresh::Vector{Int}`: label indices of the new amino acids.
"""
struct AssignmentSpace
    labels::Vector{AminoAcid}
    base::Vector{Int}
    fresh::Vector{Int}
end

"""
    $(TYPEDSIGNATURES)

Search space for extending `ref_gc` by the amino acids `aas`. Amino acids already present in
`ref_gc` are not new. `AA_Term` is always required: if `ref_gc` has no stop codon, it is
added as a new label.
"""
function AssignmentSpace(ref_gc::GeneticCode, aas::Vector{AminoAcid})
    ref = collect(ref_gc.label_order.array)
    existing = unique(ref)
    new = setdiff(unique([AA_Term; aas]), existing) # keeps the order of `aas`
    labels = [existing; new]
    base = Int[findfirst(==(aa), labels) for aa in ref]
    return AssignmentSpace(labels, base, collect(length(existing)+1:length(labels)))
end

"""
    $(TYPEDSIGNATURES)

Assignment space of the empty reference code: `m` codons, labels `1:n`, label 1 is
`AA_Term` (gene == label index).
"""
AssignmentSpace(n::Int, m::Int) =
    AssignmentSpace(fill(AA_Term, n), ones(Int, m), collect(2:n))

nlabels(s::AssignmentSpace) = length(s.labels)
ngenes(s::AssignmentSpace) = length(s.fresh) + 1
ncodons(s::AssignmentSpace) = length(s.base)

"Label index of codon `c` carrying gene `g`."
@inline genelabel(s::AssignmentSpace, c::Integer, g::Integer) =
    g == 1 ? s.base[c] : s.fresh[g-1]

"""
    $(TYPEDSIGNATURES)

Label indices (into `s.labels`) for the gene vector `genes`.
"""
decode_labels(s::AssignmentSpace, genes::AbstractVector{<:Integer}) =
    Int[genelabel(s, c, g) for (c, g) in zip(eachindex(s.base), genes)]

function label_counts(s::AssignmentSpace, genes::AbstractVector{<:Integer})
    counts = zeros(Int, nlabels(s))
    @inbounds for (c, g) in zip(eachindex(s.base), genes)
        counts[genelabel(s, c, g)] += 1
    end
    return counts
end

"`true` if every label of `s` occurs at least once in `genes`."
isfeasible(s::AssignmentSpace, genes::AbstractVector{<:Integer}) =
    all(>(0), label_counts(s, genes))

"""
    $(TYPEDSIGNATURES)

Repair a gene vector in place so that every label of `s` occurs at least once.

1. A missing existing label `L` is restored by resetting one codon with `base[c] == L` to
   gene 1 (preferring codons whose current label occurs more than once).
2. A missing new label is placed on a codon whose current label occurs more than once
   (chosen uniformly at random among all such codons, using `rng`). Such a donor always
   exists as long as `length(genes) ≥ nlabels(s)`.

For the empty reference code this is identical to the original repair of plain label
indices. Returns `genes`.
"""
function repair_assignment!(
    genes::AbstractVector{<:Integer}, s::AssignmentSpace,
    rng::AbstractRNG=Random.default_rng()
)
    n = nlabels(s)
    length(genes) ≥ n || throw(ArgumentError("cannot place $n labels on $(length(genes)) codons"))
    cs = eachindex(s.base)
    counts = label_counts(s, genes)
    setgene!(c, g) = (counts[genelabel(s, c, genes[c])] -= 1;
                      genes[c] = g; counts[genelabel(s, c, g)] += 1)
    # 1. existing labels: only their own codons can bring them back.
    for L in 1:n
        (counts[L] > 0 || L in s.fresh) && continue
        own = [c for c in cs if s.base[c] == L]
        donors = filter(c -> counts[genelabel(s, c, genes[c])] > 1, own)
        setgene!(rand(rng, isempty(donors) ? own : donors), 1)
    end
    # 2. new labels: any codon whose label occurs more than once can donate.
    for (j, L) in enumerate(s.fresh)
        counts[L] > 0 && continue
        donors = [c for c in cs if counts[genelabel(s, c, genes[c])] > 1]
        setgene!(rand(rng, donors), j + 1)
    end
    return genes
end

"""
    $(TYPEDSIGNATURES)

Repair plain label indices `1:n` (empty reference code), see
[`repair_assignment!`](@ref).
"""
repair_assignment!(idx::AbstractVector{<:Integer}, n::Int, rng::AbstractRNG=Random.default_rng()) =
    repair_assignment!(idx, AssignmentSpace(n, length(idx)), rng)

"""
    $(TYPEDSIGNATURES)

Random feasible gene vector: uniform random draw followed by
[`repair_assignment!`](@ref). Count distributions therefore vary between samples
(unlike a shuffled round-robin assignment).
"""
random_feasible_assignment(s::AssignmentSpace) =
    repair_assignment!(rand(1:ngenes(s), ncodons(s)), s)
random_feasible_assignment(n::Int, m::Int) = random_feasible_assignment(AssignmentSpace(n, m))

"""
Random-reset mutation for categorical integer encodings: each gene is replaced by a
uniformly drawn gene from `1:ngenes(space)` with probability `p`. Unlike polynomial
mutation, the new gene does not depend on the numeric distance between gene values, which
carries no meaning for amino acids. Each mutated individual is repaired afterwards
(Lamarckian repair), so the population stays feasible.
"""
struct CategoricalMutation
    p::Float64
    space::AssignmentSpace
end

function Metaheuristics.mutation!(Q::AbstractMatrix{<:Integer}, m::CategoricalMutation)
    k = ngenes(m.space)
    @inbounds for i in axes(Q, 1)
        for j in axes(Q, 2)
            rand() < m.p && (Q[i, j] = rand(1:k))
        end
        repair_assignment!(view(Q, i, :), m.space)
    end
    return Q
end


"""
    $(TYPEDSIGNATURES)

Build a function `idx -> fitness` that scores a codon-to-label assignment `idx` (label
index per node of `pmg`, labels taken from `labels`). The result equals
`fitness(OverwrittenDistPointMutationGraph(label_order, pmg, aa_diff_matrix; ef))`.

For the built-in metrics `partition_conductance`, `weighted_partition_conductance`,
`partition_robustness` and `weighted_partition_robustness`, the graph is not rebuilt.
The edge list of `pmg` and a label-indexed copy of the difference matrix are precomputed
once. Each call then makes one pass over the edges to accumulate the volume and internal
weight of every label class, and allocates only three length-`n` buffers. This replaces the
`GeneticCode`, the dense `NamedArray` and the `SimpleWeightedGraph` built per call
(≈1.4 MiB for the 64-codon code).

Any other `fitness` falls back to building the graph, so custom metrics keep working.
"""
function label_evaluator end

"""
    $(TYPEDSIGNATURES)

`(weighted, robustness)` flags if [`label_evaluator`](@ref) has an allocation-light path
for `fitness`, otherwise `nothing`.
"""
fast_fitness_mode(fitness::Function) =
    fitness === Conductance.partition_conductance ? (false, false) :
    fitness === Conductance.weighted_partition_conductance ? (true, false) :
    fitness === Conductance.partition_robustness ? (false, true) :
    fitness === Conductance.weighted_partition_robustness ? (true, true) :
    nothing

function label_evaluator(
    pmg::PointMutationGraph,
    labels::Vector{AminoAcid},
    aa_diff_matrix::AminoAcids.AminoacidDiffMatrix,
    fitness::Function;
    ef=MutationGraphs.mult
)
    mode = fast_fitness_mode(fitness)

    if isnothing(mode) # generic fallback: full graph construction
        ref_l = BioCodes.tuple_length(pmg.gc)
        ref_Σ = BioCodes.alphabet(pmg.gc)
        return function (idx::AbstractVector{<:Integer})
            gc = BioCodes.GeneticCode(ref_l, ref_Σ, labels[idx])
            pm = MutationGraphs.OverwrittenDistPointMutationGraph(
                gc.label_order, pmg, aa_diff_matrix; ef)
            return Float64(fitness(pm))
        end
    end

    weighted, robustness = mode
    g = pmg.graph
    undirected = !Graphs.is_directed(g)
    es = collect(Graphs.edges(g))
    src = Int[Graphs.src(e) for e in es]
    dst = Int[Graphs.dst(e) for e in es]
    w = Float64[SimpleWeightedGraphs.weight(e) for e in es]
    # Undirected edges appear once but occupy two adjacency entries (i,j) and (j,i):
    # the weight counts towards both endpoint rows. Self-loops occupy a single entry.
    mirror = Bool[undirected && s ≠ d for (s, d) in zip(src, dst)]
    n = length(labels)
    D = [Float64(aa_diff_matrix.diff_matrix[labels[a], labels[b]]) for a in 1:n, b in 1:n]

    return function (idx::AbstractVector{<:Integer})
        vol = zeros(n)    # Σ adjacency rows of the class  (sum(A[v, :]))
        inner = zeros(n)  # Σ adjacency within the class   (sum(A[v, v]))
        sz = zeros(Int, n)
        @inbounds for c in idx
            sz[c] += 1
        end
        @inbounds for k in eachindex(src)
            a, b = idx[src[k]], idx[dst[k]]
            x = ef(w[k], D[a, b])
            vol[a] += x
            mirror[k] && (vol[b] += x)
            a == b && (inner[a] += mirror[k] ? 2x : x)
        end
        num = 0.0
        den = 0.0
        @inbounds for a in 1:n
            sz[a] == 0 && continue # class absent: not part of the partition
            φ = (vol[a] - inner[a]) / vol[a]
            ω = weighted ? sz[a] : 1
            num += ω * (robustness ? 1 - φ : φ)
            den += ω
        end
        return num / den
    end
end


"""
    $(TYPEDSIGNATURES)

Low-level optimizer that uses the Metaheuristics.jl framework to minimize partition
conductance over genetic codes encoding exactly the amino acids in `aas` (plus those of
`ref_gc`).

# Encoding
Each codon carries a gene (see [`AssignmentSpace`](@ref)): gene 1 keeps the codon's
amino acid from `ref_gc`, gene `1+j` overwrites it with the `j`-th new amino acid. For the
empty reference code the gene is the label index.
- `GA`: integer encoding (one gene per codon) with categorical operators:
  `UniformCrossover` and random-reset [`CategoricalMutation`](@ref). Offspring are
  repaired after mutation, so every individual in the population is feasible.
- `ECA`, `DE`, `PSO`, …: continuous box `[1, k+1)` per codon (`k` genes), floored to
  genes. Every gene has a cell of width 1. Decoded codes are repaired before evaluation
  (Baldwinian repair: the stored vector is not changed).

In both cases the initial population consists of random feasible assignments, and every
evaluated code contains each amino acid in `aas` and in `ref_gc` (plus `AA_Term`) at least
once. No penalty or constraint handling is needed.

# Arguments
- `aas::Vector{AminoAcid}`: Amino acids that must each be assigned to at least one codon.
  `AA_Term` is always added, so every code has at least one stop codon.

# Keyword Arguments
- `ref_gc`: Reference genetic code defining alphabet, tuple length and the existing codon
  assignment, which may only be overwritten by new amino acids. Defaults to
  `EmptyGeneticCode()`.
- `iterations::Int=10000`: Number of generations (not evaluations); the GA evaluates
  `population` codes per generation.
- `population::Int=200`: Population size `N` (passed to every algorithm).
- `p_mutation`: Per-codon mutation probability of the GA. Defaults to `1/m` (≈ one codon
  per offspring), where `m` is the number of codons.
- `p_crossover=0.5`: Gene swap probability of the GA's uniform crossover.
- `algorithm=GA`: Metaheuristics algorithm constructor (e.g. `GA`, `ECA`, `DE`, `PSO`).
- `weights::Weights=OneWeights(EmptyGeneticCode())`: Edge weights for the point-mutation
  graph.
- `aa_diff_matrix=AminoAcids.ZERO`: Pairwise amino acid difference matrix used to weight
  mutation costs.
- `fitness=Conductance.partition_conductance`: fitness function to be used.
- `verbose=false`: Show a progress bar.
- `parallel=nothing`: Evaluate each generation as a batch on all Julia threads (start
  Julia with `-t auto` or `JULIA_NUM_THREADS`). `nothing` chooses automatically: threads
  are used only if `Threads.nthreads() > 1` *and* `fitness` has no fast path in
  [`label_evaluator`](@ref). The built-in metrics take ≈0.5 µs per code, so thread
  scheduling would cost more than it saves. A custom `fitness` must be thread-safe.
- `kwargs...`: Additional keyword arguments forwarded to the algorithm constructor.

# Returns
A tuple `(result, opt_gc)` where `result` is the raw `Metaheuristics.OptimizationResult`
and `opt_gc` is the optimized `GeneticCode`. If `aas` contains no new amino acid, returns
`(nothing, ref_gc)`.
"""
function optimizeMetaheuristics(
    aas::Vector{AminoAcid};
    ref_gc=EmptyGeneticCode(),
    iterations::Int=10000,
    population::Int=200,
    p_mutation::Union{Nothing,Real}=nothing,
    p_crossover::Real=0.5,
    algorithm::Type{<:Metaheuristics.AbstractParameters}=Metaheuristics.GA,
    weights::Weights=OneWeights(EmptyGeneticCode()),
    aa_diff_matrix=AminoAcids.ZERO,
    fitness::Function=Conductance.partition_conductance,
    verbose=false,
    parallel::Union{Nothing,Bool}=nothing,
    kwargs...
)
    use_threads = something(parallel,
        Threads.nthreads() > 1 && isnothing(fast_fitness_mode(fitness)))
    # Labels: amino acids of `ref_gc` (kept unless overwritten by a new one) plus the new
    # ones from `aas`; AA_Term is always included (it enforces stop codons). For the empty
    # code, labels == unique([AA_Term; aas]) and genes == label indices.
    # A new name is used instead of reassigning `aas`, which would box the captured
    # variable in the closures below.
    space = AssignmentSpace(ref_gc, aas)
    labels = space.labels
    ref_l = BioCodes.tuple_length(ref_gc)
    ref_Σ = BioCodes.alphabet(ref_gc)
    n = length(labels)
    k = ngenes(space)
    m = length(ref_gc)
    m ≥ n || throw(ArgumentError("$n amino acids (incl. stop) do not fit on $m codons"))
    isempty(space.fresh) && return nothing, ref_gc # nothing new to place
    pmg = PointMutationGraph(ref_gc; weights)
    is_ga = algorithm == Metaheuristics.GA

    # Decision vector → feasible label indices. Integer vectors (GA) pass through floor
    # unchanged; continuous vectors map each cell [g, g+1) to gene g.
    # The repair RNG is seeded from the vector itself, so decoding is a pure function: the
    # same x always gives the same code (needed to rebuild the scored best code at the end).
    function decode(x::AbstractVector)
        genes = clamp.(floor.(Int, x), 1, k)
        repair_assignment!(genes, space, Xoshiro(hash(genes)))
        return decode_labels(space, genes)
    end
    make_gc(idx::AbstractVector{Int}) = BioCodes.GeneticCode(ref_l, ref_Σ, labels[idx])
    evaluate = label_evaluator(pmg, labels, aa_diff_matrix, fitness)

    f(x::AbstractVector) = evaluate(decode(x))

    # Batch method used by Metaheuristics when `parallel_evaluation=true` (one row per
    # individual). Rows are evaluated on separate threads; this is safe because `pmg`,
    # `labels` and `aa_diff_matrix` are only read and every call builds its own graph.
    # Algorithms without batch support keep calling the vector method above.
    function f(X::AbstractMatrix)
        fX = Vector{Float64}(undef, size(X, 1))
        if use_threads
            Threads.@threads for i in axes(X, 1)
                fX[i] = f(view(X, i, :))
            end
        else
            for i in axes(X, 1)
                fX[i] = f(view(X, i, :))
            end
        end
        return fX
    end

    bounds = if is_ga
        boxconstraints(lb=ones(Int, m), ub=fill(k, m))
    else
        boxconstraints(lb=ones(m), ub=fill(prevfloat(k + 1.0), m))
    end

    information = Information()
    # f_tol: stop once the best value changes by less than this (can stop ECA/DE/PSO early
    # on conductance plateaus; set f_tol=-1.0 via a custom Options to disable it).
    options = Options(; iterations, f_tol=1E-10, parallel_evaluation=use_threads, verbose=false)

    alg = if is_ga
        GA(;
            N=population,
            crossover=UniformCrossover(p=p_crossover),
            mutation=CategoricalMutation(something(p_mutation, 1 / m), space),
            environmental_selection=GenerationalReplacement(),
            information,
            options,
            kwargs...
        )
    else
        algorithm(; N=population, information, options, kwargs...)
    end

    # Feasible initial population (replaces the default RandomInBounds sampling).
    X0 = if is_ga
        reduce(vcat, (random_feasible_assignment(space)' for _ in 1:population))
    else
        reduce(vcat, ((random_feasible_assignment(space) .+ 0.999 .* rand(m))' for _ in 1:population))
    end
    set_user_solutions!(alg, X0, f(X0)) # batch method → threaded when `use_threads`

    res = if verbose
        progress = Progress(iterations; desc="Optimizing: ", showspeed=true)
        hidden_res = Metaheuristics.optimize(f, bounds, alg;
            logger=status -> next!(progress;
                showvalues=[(:iteration, status.iteration),
                    (:best, round(status.best_sol.f; digits=4))])
        )
        finish!(progress)
        hidden_res
    else
        Metaheuristics.optimize(f, bounds, alg)
    end

    opt_gc = make_gc(decode(res.best_sol.x))
    return res, opt_gc
end


"""
    $(TYPEDSIGNATURES)

Find a genetic code that minimizes the partition conductance using simulated annealing
(via Optim.jl). Unlike `optimizeMetaheuristics`, the search operates directly on discrete
codon-to-amino-acid index assignments, avoiding a continuous relaxation.

Each SA step either reassigns a randomly chosen codon (to a new amino acid or back to its
amino acid in `ref_gc`), or — if that would remove an amino acid entirely — swaps two
codons to preserve feasibility. Every amino acid in `aas` and in `ref_gc` is therefore
guaranteed to appear at least once throughout the search; existing amino acids are only
overwritten by new ones.

Note: Does not work with Int64 as Optimizer.jl only supports Float.

# Arguments
- `aas::Vector{AminoAcid}`: Amino acids that must each be assigned to at least one codon.

# Keyword Arguments
- `ref_gc`: Reference genetic code defining alphabet, tuple length and the existing codon
  assignment. Defaults to `EmptyGeneticCode()`.
- `iterations::Int=10000`: Maximum number of SA steps.
- `weights::Weights=OneWeights(EmptyGeneticCode())`: Edge weights for the point-mutation
  graph.
- `aa_diff_matrix=AminoAcids.ZERO`: Pairwise amino acid difference matrix used to weight
  mutation costs.
- `temperature=Optim.log_temperature`: Temperature schedule `T(t)` controlling acceptance
  of worse solutions. Defaults to `1/log(t)`.
- `fitness=Conductance.partition_conductance`: fitness function to be used.   

# Returns
A tuple `(result, opt_gc)` where `result` is the raw `Optim.OptimizationResults` and
`opt_gc` is the optimized `GeneticCode`.
"""
function optimizeSA(
    aas::Vector{AminoAcid};
    ref_gc=EmptyGeneticCode(),
    iterations::Int=10000,
    weights::Weights=OneWeights(EmptyGeneticCode()),
    aa_diff_matrix=AminoAcids.ZERO,
    temperature=Optim.log_temperature,
    fitness::Function=Conductance.partition_conductance,
    kwargs...
)
    # Labels and gene encoding as in optimizeMetaheuristics: gene 1 keeps the codon's label
    # from `ref_gc`, gene 1+j places the j-th new amino acid. For the empty code
    # genes == label indices. New names avoid boxing captured variables in the closures.
    space = AssignmentSpace(ref_gc, aas)
    labels = space.labels

    ref_l = BioCodes.tuple_length(ref_gc)
    ref_Σ = BioCodes.alphabet(ref_gc)
    n = length(labels)
    k = ngenes(space)
    m = length(ref_gc)
    m ≥ n || throw(ArgumentError("$n amino acids (incl. stop) do not fit on $m codons"))
    pmg = PointMutationGraph(ref_gc; weights)
    genes(x) = round.(Int, x)

    # Round-robin initial genes, repaired so that every label appears at least once (for
    # the empty code the round-robin assignment is already feasible).
    # Float64 state is required: Optim infers the objective-value type T from eltype(x0),
    # so Vector{Int} would cause InexactError when storing Float64 conductance into T=Int64.
    x0 = Float64.(repair_assignment!([mod1(i, k) for i in 1:m], space))

    evaluate = label_evaluator(pmg, labels, aa_diff_matrix, fitness)
    f(x::Vector{Float64}) = evaluate(decode_labels(space, genes(x)))

    # Neighbor: reassign a random codon; fall back to a swap if the reassignment would
    # remove the last occurrence of a label (which would break feasibility). With a
    # non-empty reference code a swap can also be infeasible (gene 1 means a different
    # label on each codon); then the proposal equals the current state.
    function neighbor!(x_current::Vector{Float64}, x_proposal::Vector{Float64})
        copyto!(x_proposal, x_current) # Copy current to proposal.
        i = rand(1:m) # Select a codon.
        old_g = round(Int, x_proposal[i]) # old gene of this codon
        new_g = rand(1:k) # new gene
        old_label = genelabel(space, i, old_g)
        if new_g != old_g && label_counts(space, genes(x_proposal))[old_label] ≤ 1
            # old label is the last one or even gone. No replacement.
            # Just swap two genes:
            j = rand(1:m)
            x_proposal[i], x_proposal[j] = x_proposal[j], x_proposal[i]
            isfeasible(space, genes(x_proposal)) || copyto!(x_proposal, x_current)
        else
            # Reassign the codon:
            x_proposal[i] = Float64(new_g)
        end
    end

    result = Optim.optimize(
        f, x0,
        Optim.SimulatedAnnealing(neighbor=neighbor!, temperature=temperature),
        Optim.Options(; iterations)
    )

    opt_x = decode_labels(space, genes(Optim.minimizer(result)))
    opt_gc = BioCodes.GeneticCode(ref_l, ref_Σ, labels[opt_x])
    print(result)
    return result, opt_gc
end


"""
    $(TYPEDSIGNATURES)

Find a relabelling of the amino acid assignments in `gc` that minimises `fitness`.
The codon structure (topology and point-mutation weights) is kept fixed; only which
amino acid is assigned to which group of codons changes.  Every amino acid present in
`gc` appears the same number of times in the returned code.

The search space is all `k!` permutations of the `k` distinct amino acids in `gc`,
represented directly as integer permutation vectors.  A GA with `OrderCrossover` and
`SlightMutation` (both permutation-preserving) is used via `PermutationSpace(k)`.

# Arguments
- `gc::GeneticCode`: Genetic code whose amino acid labels will be permuted.

# Keyword Arguments
- `fitness::Function`: Scalar-returning objective to minimise. Receives a `GeneticCode`
  and must return a `Number`. Defaults to `sgc_accordance`, which counts codon
  mismatches against the standard genetic code.
- `iterations::Int=1000`: Maximum number of objective function evaluations.
- `population::Int=100`: GA population size.
- `kwargs...`: Forwarded to the `GA` constructor.

# Returns
A tuple `(result, opt_gc)` where `result` is the raw `Metaheuristics.OptimizationResult`
and `opt_gc` is the optimised `GeneticCode`.
If `fitness(gc) == 0` before the search starts, returns `(nothing, gc)` immediately.
"""
function optimizeLabelAssignment(
    gc::GeneticCode;
    fitness::Function=sgc_accordance,
    iterations::Int=1000,
    population::Int=100,
    kwargs...
)
    ref_l = BioCodes.tuple_length(gc)
    ref_Σ = BioCodes.alphabet(gc)

    iszero(fitness(gc)) && return nothing, gc

    distinct_aas = unique(gc.label_order.array)
    k = length(distinct_aas)
    aa_to_idx = Dict(aa => i for (i, aa) in enumerate(distinct_aas))
    base_indices = [aa_to_idx[aa] for aa in gc.label_order.array]

    # π is a valid permutation of 1:k delivered directly by PermutationSpace.
    function decode(π::Vector{Int})
        new_aas = [distinct_aas[π[base_indices[c]]] for c in eachindex(base_indices)]
        BioCodes.GeneticCode(ref_l, ref_Σ, new_aas)
    end

    function f(π::Vector{Int})
        return Float64(fitness(decode(π))), [-1.0], [0.0]
    end

    space = PermutationSpace(k)
    information = Information()
    options = Options(; iterations, f_tol=1e-10, verbose=false)

    alg = GA(;
        N=population,
        crossover=OrderCrossover(),
        mutation=SlightMutation(),
        environmental_selection=GenerationalReplacement(),
        information,
        options,
        kwargs...
    )

    res = Metaheuristics.optimize(f, space, alg)
    opt_gc = decode(res.best_sol.x)
    # print(res)
    return res, opt_gc
end

end # module