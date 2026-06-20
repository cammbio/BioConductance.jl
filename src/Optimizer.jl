module Optimizer

export optimize

using ..GeneticCodes, ..Conductance, ..AminoAcids, ..PointMutations, ..MutationGraphs,
    ..GeneticAlgorithms
using Metaheuristics, BioSymbols, BioCodes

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
        ρ = partition_conductance(pm)

        # inequality constraints: number of missing amino acids as graded violation signal;
        # lets Deb's feasibility rules rank infeasible solutions by proximity to feasibility.
        missing = count(aa -> !any(==(aa), gc.label_order), aas)
        gx = missing == 0 ? gx_feasible : [missing]

        return ρ, gx, hx # Order is important.
    end

    bounds = boxconstraints(lb=ones(m), ub=(n + 0.999999) * ones(m))

    information = Information(f_optimum=0.0)
    options = Options(f_calls_limit=iterations, f_tol=1e-5)
    alg = algorithm(; information, options, kwargs...)
    #algorithm = DE(information=information, options=options)

    res = Metaheuristics.optimize(f, bounds, alg)
    opt_gc = TmpGeneticCode(res.best_sol.x, aas)

    return res, opt_gc
end

end # module