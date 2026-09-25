module Optimizer

export optimize, optimizeSA, optimizeGA, optimizeLabelAssignment

using ..GeneticCodes, ..Conductance, ..AminoAcids, ..PointMutations, ..MutationGraphs,
    ..GeneticAlgorithms
using Metaheuristics, Optim, BioSymbols, BioCodes, ProgressMeter
using DocStringExtensions

"""
    $(TYPEDSIGNATURES)

Find a genetic code that minimizes the partition conductance for the given amino acid
assignment by searching over genetic codes that encode exactly the amino acids in `aas`.

# Arguments
- `aas::Vector{AminoAcid}`: The set of amino acids that must each appear at least once in
  the optimized genetic code.

# Keyword Arguments
- `ref_gc`: Reference genetic code defining the codon table structure (alphabet and tuple
  length). Defaults to `EmptyGeneticCode()`.
- `iterations=1000`: Maximum number of objective function evaluations.
- `algorithm=GA`: Optimization algorithm. Use `GA`, ECA`, `DE`, or `PSO` from Metaheuristics, 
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
        opt_gc, _nearest_sgc, _gc_evolution, deg = full_genetic_code_evolution(
            [aas];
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


"""
    $(TYPEDSIGNATURES)

Low-level optimizer that uses the Metaheuristics.jl framework to minimize partition
conductance over genetic codes encoding exactly the amino acids in `aas`.

The search space is a continuous box over codon-to-amino-acid index assignments, floored
to integers at evaluation time. A feasibility constraint enforces that every amino acid in
`aas` appears at least once in the resulting code.

`GA` does not suffer from premature stopping due to
population variance collapse, so no objective noise is needed.

# Arguments
- `aas::Vector{AminoAcid}`: Amino acids that must each be assigned to at least one codon.

# Keyword Arguments
- `ref_gc`: Reference genetic code defining alphabet and tuple length. Defaults to
  `EmptyGeneticCode()`.
- `iterations::Int=10000`: Maximum number of objective function evaluations.
- `population::Int=200`: Population size (only GA).
- `algorithm=GA`: Metaheuristics algorithm constructor (e.g. `GA`, `ECA`, `DE`, `PSO`).
- `weights::Weights=OneWeights(EmptyGeneticCode())`: Edge weights for the point-mutation
  graph.
- `aa_diff_matrix=AminoAcids.ZERO`: Pairwise amino acid difference matrix used to weight
  mutation costs.
- `fitness=Conductance.partition_conductance`: fitness function to be used.   
- `kwargs...`: Additional keyword arguments forwarded to the algorithm constructor.

# Returns
A tuple `(result, opt_gc)` where `result` is the raw `Metaheuristics.OptimizationResult`
and `opt_gc` is the optimized `GeneticCode`.
"""
function optimizeMetaheuristics(
    aas::Vector{AminoAcid};
    ref_gc=EmptyGeneticCode(),
    iterations::Int=10000,
    population::Int=200,
    algorithm::Type{<:Metaheuristics.AbstractParameters}=Metaheuristics.GA,
    weights::Weights=OneWeights(EmptyGeneticCode()),
    aa_diff_matrix=AminoAcids.ZERO,
    fitness::Function=Conductance.partition_conductance,
    verbose=false,
    kwargs...
)

    aas = [AA_Term, aas...] # somehow needed... ?!

    function TmpGeneticCode(x::Vector, aas::Vector{AminoAcid})
        idx = trunc.(Int, x) # Get indices.
        BioCodes.GeneticCode(ref_l, ref_Σ, aas[idx])
    end

    ref_l = BioCodes.tuple_length(ref_gc)
    ref_Σ = BioCodes.alphabet(ref_gc)
    n = length(aas)
    m = length(ref_gc)
    pmg = PointMutationGroundGraph(ref_gc; weights)

    gx_feasible = [-1]
    hx = [0.0]

    function f(x::Vector)
        gc = TmpGeneticCode(x, aas)

        pm = MutationGraphs.OverwrittenPointMutationGraph(gc.label_order, pmg, aa_diff_matrix)
        ρ = fitness(pm) # is the actual value.
        # ρ = weighted_partition_conductance(pm) # is the actual value.
        # Noise is added to prevent Metaheuristics to early stop.
        # ρ = partition_conductance(pm) + 1e-8 * rand()

        # inequality constraints: number of missing amino acids as graded violation signal;
        # lets Deb's feasibility rules rank infeasible solutions by proximity to feasibility.
        missing = count(aa -> !any(==(aa), gc.label_order), aas)
        gx = missing == 0 ? gx_feasible : [missing]

        return ρ, gx, hx # Order is important.
    end

    bounds = if algorithm == Metaheuristics.GA
        boxconstraints(lb=ones(Int, m), ub=n * ones(Int, m))
    else
        boxconstraints(lb=ones(m), ub=(n + 0.999999) * ones(m))
    end

    information = Information()
    # f_tol=-1.0 disables convergence stopping (abs(Δf) < -1 is always false).
    options = Options(; iterations, f_tol=1E-10, parallel_evaluation=false, verbose=false)

    # Detailed settings for algorithm:
    alg = if algorithm == Metaheuristics.GA
        # GA requires some more parameters:
        GA(;
            N=population,
            crossover=SBX(; bounds),
            mutation=PolynomialMutation(; bounds),
            environmental_selection=GenerationalReplacement(),
            information,
            options,
            kwargs...
        )
    else
        algorithm(; information, options, kwargs...)
    end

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

    opt_gc = TmpGeneticCode(res.best_sol.x, aas)

    # print(res)
    return res, opt_gc
end


"""
    $(TYPEDSIGNATURES)

Find a genetic code that minimizes the partition conductance using simulated annealing
(via Optim.jl). Unlike `optimizeMetaheuristics`, the search operates directly on discrete
codon-to-amino-acid index assignments, avoiding a continuous relaxation.

Each SA step either reassigns a randomly chosen codon to a new amino acid, or — if that
would remove an amino acid entirely — swaps two codons to preserve feasibility. Every
amino acid in `aas` is therefore guaranteed to appear at least once throughout the search.

Note: Does not work with Int64 as Optimizer.jl only supports Float.

# Arguments
- `aas::Vector{AminoAcid}`: Amino acids that must each be assigned to at least one codon.

# Keyword Arguments
- `ref_gc`: Reference genetic code defining alphabet and tuple length. Defaults to
  `EmptyGeneticCode()`.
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
    aas = [AA_Term, aas...] # somehow needed... ?!

    ref_l = BioCodes.tuple_length(ref_gc)
    ref_Σ = BioCodes.alphabet(ref_gc)
    n = length(aas)
    m = length(ref_gc)
    pmg = PointMutationGroundGraph(ref_gc; weights)

    # Round-robin initial assignment guarantees every amino acid appears at least once.
    # Float64 state is required: Optim infers the objective-value type T from eltype(x0),
    # so Vector{Int} would cause InexactError when storing Float64 conductance into T=Int64.
    x0 = Float64[mod1(i, n) for i in 1:m]

    function f(x::Vector{Float64})
        idx = round.(Int, x)
        gc = BioCodes.GeneticCode(ref_l, ref_Σ, aas[idx])
        pm = MutationGraphs.OverwrittenPointMutationGraph(gc.label_order, pmg, aa_diff_matrix)
        fitness(pm)
    end

    # Neighbor: reassign a random codon; fall back to a swap if the reassignment would
    # remove the last occurrence of an amino acid (which would break feasibility).
    function neighbor!(x_current::Vector{Float64}, x_proposal::Vector{Float64})
        copyto!(x_proposal, x_current) # Copy current to proposal.
        i = rand(1:m) # Select a codon.
        old_aa = round(Int, x_proposal[i]) # old amino acid of this codon
        new_aa = rand(1:n) # new amino acid
        if new_aa != old_aa && count(j -> round(Int, j) == old_aa, x_proposal) ≤ 1
            # old_aa is the last amino acid or even gone. No replacement.
            # Just swap two amino acids:
            j = rand(1:m)
            x_proposal[i], x_proposal[j] = x_proposal[j], x_proposal[i]
        else
            # Reassign an amino acid to codon:
            x_proposal[i] = Float64(new_aa)
        end
    end

    result = Optim.optimize(
        f, x0,
        Optim.SimulatedAnnealing(neighbor=neighbor!, temperature=temperature),
        Optim.Options(; iterations)
    )

    opt_x = round.(Int, Optim.minimizer(result))
    opt_gc = BioCodes.GeneticCode(ref_l, ref_Σ, aas[opt_x])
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