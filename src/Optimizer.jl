module Optimizer

export optimize

using ..GeneticCodes, ..Conductance, ..AminoAcids, ..PointMutations, ..MutationGraphs
using Metaheuristics, BioSymbols, BioCodes

# Experimental
# call: GCATConductance.GeneticAlgorithms.optimize2([AA_A])
function optimize(
    aas::Vector{AminoAcid};
    ref_gc=EmptyGeneticCode(),
    iterations::Int=10000,
    algorithm=ECA, # ECA, DE, PSO
    weights::Weights=OneWeights(EmptyGeneticCode()),
    # aa_diff = AminoAcids.ZERO
    aa_diff_matrix::AminoacidDiffMatrix=AminoacidDiffMatrix([
            "polar",
            "hydropathy",
            "molecularvolume",
            "isoelectric",
        ]; standardized_values=true),
    kwargs...        
)

    aas = [AA_Term, aas...] # somehow needed... ?!

    function TmpGeneticCode(x::Vector, aas::Vector{AminoAcid})
        idx = @.Int(floor(x)) # Get indices.
        BioCodes.GeneticCode(ref_l, ref_Σ, aas[idx])
    end

    ref_l = BioCodes.tuple_length(ref_gc)
    ref_Σ = BioCodes.alphabet(ref_gc)
    n = length(aas)
    m = length(ref_gc)
    pmg = PointMutationGroundGraph(ref_gc; weights)

    function f(x::Vector)
        gc = TmpGeneticCode(x, aas)

        pm = MutationGraphs.OverwrittenPointMutationGraph(gc.label_order, pmg, aa_diff_matrix)
        ρ = partition_conductance(pm)

        # inequality constraints:
        dist = [length(findall(a -> a == aa, gc.label_order)) for aa ∈ aas]
        gx = all(d -> d > 0, dist) ? [-1] : [+1]
        hx = [0.0] # equality constraints

        return ρ, gx, hx # Order is important.
    end

    bounds = boxconstraints(lb=ones(m), ub=(n + 0.999999) * ones(m))

    information = Information(f_optimum=0.0)
    options = Options(f_calls_limit=iterations, f_tol=1e-5)
    alg = algorithm(;information, options, kwargs...)
    #algorithm = DE(information=information, options=options)

    res = Metaheuristics.optimize(f, bounds, alg)
    opt_gc = TmpGeneticCode(res.best_sol.x, aas)

    return res, opt_gc
end

end # module