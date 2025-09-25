
using DataFrames
#include("genetic_algorithm.jl")

function prepare_gc_dataframe(folderpath::String)
    subfoldernames = readdir(folderpath)

    df_genetic_codes = DataFrame(
        step_of_evolution = Int[],
        aa_adding_order = Vector{Vector{AminoAcid}}[],
        genetic_code = GeneticCode[],
        starting_code = GeneticCode[],
        algo = GCEvolAlgorithm[],
        fitness = Float64[],
        gap_to_sgc = Int[],
        aa_with_same_degeneration = Vector{AminoAcid}[],
        count_aa_with_same_degeneration = Int[],
        aa_with_different_degeneration = Vector{AminoAcid}[],
        count_aa_with_different_degeneration = Int[],
        correct_fields_degeneration = Int[],
        wrong_fields_degeneration = Int[],
    )

    for subfolder in subfoldernames
        filenames = readdir(folderpath * subfolder)
        for file in filenames
            filepath = folderpath * subfolder * "/" * file
            #println(filepath)
            gc::simulated_gc_with_deg = load_simulated_gc_with_deg(filepath)
            #println(gc)
            push!(
                df_genetic_codes,
                (
                    gc.step_of_evolution,
                    gc.aa_adding_order,
                    gc.genetic_code,
                    gc.starting_code,
                    gc.algo,
                    gc.fitness,
                    gc.gap_to_sgc,
                    gc.aa_with_same_degeneration,
                    gc.count_aa_with_same_degeneration,
                    gc.aa_with_different_degeneration,
                    gc.count_aa_with_different_degeneration,
                    gc.correct_fields_degeneration,
                    gc.wrong_fields_degeneration,
                ),
            )
        end
    end

    df_genetic_codes
end

#codes = prepare_gc_dataframe("updeg/opmg/aao_all/")

#codes[:,:fitness]
