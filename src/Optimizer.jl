module Optimizer

export optimize, optimizeSA, optimizeGA

using ..GeneticCodes, ..Conductance, ..AminoAcids, ..PointMutations, ..MutationGraphs,
    ..GeneticAlgorithms
using Metaheuristics, Optim, BioSymbols, BioCodes

"""
    optimize(aas; ref_gc, iterations, algorithm, weights, aa_diff_matrix, kwargs...)

Find a genetic code that minimizes the partition conductance for the given amino acid
assignment by searching over genetic codes that encode exactly the amino acids in `aas`.

# Arguments
- `aas::Vector{AminoAcid}`: The set of amino acids that must each appear at least once in
  the optimized genetic code.

# Keyword Arguments
- `ref_gc`: Reference genetic code defining the codon table structure (alphabet and tuple
  length). Defaults to `EmptyGeneticCode()`.
- `iterations::Int=1000`: Maximum number of objective function evaluations.
- `algorithm=ECA`: Optimization algorithm. Use `ECA`, `DE`, or `PSO` from Metaheuristics,
  or `GeneticAlgorithms.GCEvolAlgorithm` for the built-in evolutionary algorithm.
- `weights::Weights=OneWeights(EmptyGeneticCode())`: Edge weights for the point-mutation
  graph used when computing conductance.
- `aa_diff_matrix=AminoAcids.ZERO`: Matrix of pairwise amino acid differences used to
  weight mutation costs. Defaults to the zero matrix (all differences equal).
- `kwargs...`: Additional keyword arguments forwarded to the chosen algorithm.

# Returns
The optimized `GeneticCode` with minimal partition conductance.
"""
function optimize(
    aas::Vector{AminoAcid};
    ref_gc=EmptyGeneticCode(),
    iterations::Int=1000,
    algorithm::Type=ECA, # ECA, DE, PSO or GCEvolAlgorithm
    weights::Weights=OneWeights(EmptyGeneticCode()),
    aa_diff_matrix=AminoAcids.ZERO,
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
    elseif algorithm == Optim.SimulatedAnnealing
        return optimizeSA(
            aas;
            ref_gc,
            iterations,
            weights,
            aa_diff_matrix,
            algorithm,
            kwargs...)[2] # only code (no training data)
    elseif algorithm == Metaheuristics.GA
        return optimizeGA(
            aas;
            ref_gc,
            iterations,
            weights,
            aa_diff_matrix,
            kwargs...)[2] # only code (no training data)
    else # Metaheuristics
        return optimizeMetaheuristics(
            aas;
            ref_gc,
            iterations,
            weights,
            aa_diff_matrix,
            algorithm,
            kwargs...)[2] # only code (no training data)
    end
end


"""
    optimizeMetaheuristics(aas; ref_gc, iterations, algorithm, weights, aa_diff_matrix, kwargs...)

Low-level optimizer that uses the Metaheuristics.jl framework to minimize partition
conductance over genetic codes encoding exactly the amino acids in `aas`.

The search space is a continuous box over codon-to-amino-acid index assignments, floored
to integers at evaluation time. A feasibility constraint enforces that every amino acid in
`aas` appears at least once in the resulting code.

# Arguments
- `aas::Vector{AminoAcid}`: Amino acids that must each be assigned to at least one codon.

# Keyword Arguments
- `ref_gc`: Reference genetic code defining alphabet and tuple length. Defaults to
  `EmptyGeneticCode()`.
- `iterations::Int=10000`: Maximum number of objective function evaluations.
- `algorithm=ECA`: Metaheuristics algorithm constructor (e.g. `ECA`, `DE`, `PSO`).
- `weights::Weights=OneWeights(EmptyGeneticCode())`: Edge weights for the point-mutation
  graph.
- `aa_diff_matrix=AminoAcids.ZERO`: Pairwise amino acid difference matrix used to weight
  mutation costs.
- `kwargs...`: Additional keyword arguments forwarded to the algorithm constructor.

# Returns
A tuple `(result, opt_gc)` where `result` is the raw `Metaheuristics.OptimizationResult`
and `opt_gc` is the optimized `GeneticCode`.
"""
function optimizeMetaheuristics(
    aas::Vector{AminoAcid};
    ref_gc=EmptyGeneticCode(),
    iterations::Int=10000,
    algorithm::Type{<:Metaheuristics.AbstractParameters}=ECA,
    weights::Weights=OneWeights(EmptyGeneticCode()),
    aa_diff_matrix=AminoAcids.ZERO,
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
        # ρ = partition_conductance(pm) # is the actual value.
        # Noise is added to prevent Metaheuristics to early stop.
        ρ = partition_conductance(pm) + 1e-8 * rand()

        # inequality constraints: number of missing amino acids as graded violation signal;
        # lets Deb's feasibility rules rank infeasible solutions by proximity to feasibility.
        missing = count(aa -> !any(==(aa), gc.label_order), aas)
        gx = missing == 0 ? gx_feasible : [missing]

        return ρ, gx, hx # Order is important.
    end

    bounds = boxconstraints(lb=ones(m), ub=(n + 0.999999) * ones(m))

    information = Information()
    # f_tol=-1.0 disables convergence stopping (abs(Δf) < -1 is always false).
    options = Options(; iterations, f_tol=-1.0, parallel_evaluation = false, verbose = true)
    alg = algorithm(; information, options, kwargs...)
    #algorithm = DE(information=information, options=options)

    res = Metaheuristics.optimize(f, bounds, alg)
    opt_gc = TmpGeneticCode(res.best_sol.x, aas)

    print(res)
    return res, opt_gc
end

"""
    optimizeGA(aas; ref_gc, iterations, weights, aa_diff_matrix, N, kwargs...)

Find a genetic code that minimizes the partition conductance using the Metaheuristics.jl
`GA` algorithm. The search space is a continuous box over codon-to-amino-acid index
assignments, truncated to integers at evaluation time. A feasibility constraint enforces
that every amino acid in `aas` appears at least once.

Unlike `optimizeMetaheuristics`, `GA` does not suffer from premature stopping due to
population variance collapse, so no objective noise is needed.

# Arguments
- `aas::Vector{AminoAcid}`: Amino acids that must each be assigned to at least one codon.

# Keyword Arguments
- `ref_gc`: Reference genetic code defining alphabet and tuple length. Defaults to
  `EmptyGeneticCode()`.
- `iterations::Int=500`: Number of GA generations.
- `weights::Weights=OneWeights(EmptyGeneticCode())`: Edge weights for the point-mutation
  graph.
- `aa_diff_matrix=AminoAcids.ZERO`: Pairwise amino acid difference matrix used to weight
  mutation costs.
- `N::Int=100`: Population size.
- `kwargs...`: Additional keyword arguments forwarded to the `GA` constructor.

# Returns
A tuple `(result, opt_gc)` where `result` is the raw `Metaheuristics.OptimizationResult`
and `opt_gc` is the optimized `GeneticCode`.
"""
function optimizeGA(
    aas::Vector{AminoAcid};
    ref_gc=EmptyGeneticCode(),
    iterations::Int=500,
    weights::Weights=OneWeights(EmptyGeneticCode()),
    aa_diff_matrix=AminoAcids.ZERO,
    N::Int=100,
    kwargs...
)
    aas = [AA_Term, aas...]

    ref_l = BioCodes.tuple_length(ref_gc)
    ref_Σ = BioCodes.alphabet(ref_gc)
    n = length(aas)
    m = length(ref_gc)
    pmg = PointMutationGroundGraph(ref_gc; weights)

    gx_feasible = [-1]
    hx = [0.0]

    function TmpGeneticCode(x::Vector, aas::Vector{AminoAcid})
        idx = trunc.(Int, x)
        BioCodes.GeneticCode(ref_l, ref_Σ, aas[idx])
    end

    # TODO redundant
    function f(x::Vector)
        gc = TmpGeneticCode(x, aas)
        pm = MutationGraphs.OverwrittenPointMutationGraph(gc.label_order, pmg, aa_diff_matrix)
        ρ = partition_conductance(pm)
        missing = count(aa -> !any(==(aa), gc.label_order), aas)
        gx = missing == 0 ? gx_feasible : [missing]
        return ρ, gx, hx
    end

    bounds = boxconstraints(lb=ones(m), ub=(n + 0.999999) * ones(m))

    information = Information()
    options = Options(; iterations, f_tol=1E-8, parallel_evaluation=false, verbose=true)

    alg = GA(;
        N,
        crossover=SBX(; bounds),
        mutation=PolynomialMutation(; bounds),
        environmental_selection=GenerationalReplacement(),
        information,
        options,
        kwargs...
    )

    res = Metaheuristics.optimize(f, bounds, alg)
    opt_gc = TmpGeneticCode(res.best_sol.x, aas)
    print(res)
    return res, opt_gc
end

"""
    optimizeSA(aas; ref_gc, iterations, weights, aa_diff_matrix, temperature, kwargs...)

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
        partition_conductance(pm)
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
        Optim.Options(;iterations)
    )

    opt_x = round.(Int, Optim.minimizer(result))
    opt_gc = BioCodes.GeneticCode(ref_l, ref_Σ, aas[opt_x])
    print(result)
    return result, opt_gc
end

end # module