using BioConductance,
    BioConductance.PointMutations,
    BioConductance.AminoAcids,
    BioConductance.Optimizer,
    BioConductance.Analysis,
    BioConductance.GeneticCodes,
    BioSequences,
    BioCodes,
    Metaheuristics,
    Optim,
    Serialization

# Run in function for performance reasons.
function run()
    # Settings:
    weights = OneWeights(GeneticCodes.sgc)
    # weights = wobble_weights
    # weights = wobble_opt_weights
    # weights = PointMutations.transivers_wobble_weights
    # weights = PointMutations.transivers_weights
    # weights = PointMutations.alphamissense_weights


    aa_diff_matrix = AminoacidDiffMatrix([
        "polar",
        "hydropathy",
        "molecularvolume",
        "isoelectric",
    ]; standardized_values=true)
    # aa_diff_matrix = AminoAcids.ZERO
    # aa_diff_matrix = AminoAcids.BLOSUM62

    fitness = Conductance.partition_conductance
    #fitness = Conductance.weighted_partition_conductance

    algorithm = Metaheuristics.GA
    # algorithm = Metaheuristics.ECA
    # algorithm = Metaheuristics.SA
    # algorithm = Optim.SimulatedAnnealing
    # algorithm = GeneticAlgorithms.GCEvolAlgorithm
    iterations = 300 # 300 to 1000
    population = 10000 # 5000 to 20000


    # aas = [AA_A, AA_G] # Trifonov 1
    # aas = [stripped_alphabet(AminoAcid)...]

    global gc0 = EmptyGeneticCode()

    evolution = AminoAcids.trifonov_order
    # evolution = reverse(AminoAcids.trifonov_order)

    #evolution = [
    #    [AA_A],
    #    [AA_G],
    #    [AA_V]
    #]

    for aas in evolution
        println("Add ", join(aas, ", "))
        global opt_gc = Optimizer.optimize(
            aas; ref_gc=gc0, weights, aa_diff_matrix,
            iterations, population,
            algorithm, fitness,
            verbose=true,
            parallel=true
            # N_init=300, K=5, η_max=2.5 # ECA only
        )
        display(opt_gc)
        gc0 = opt_gc
    end

    Analysis.summary(opt_gc, weights, aa_diff_matrix; optimize=true)
end

run()
