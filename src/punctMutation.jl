#=
using DataFrames
using BioSequences
using BioSymbols
using NamedArrays
using Statistics
#include("genetic_codes.jl")
=#

module PunctMutationForGCAT
using BioSequences
using BioSymbols
using NamedArrays
export is_punct_mutation,
    get_punct_mutation_weight,
    get_distance_of_codons,
    get_distance_of_amino_acids,
    get_codons_of_amino_acid,
    normalized_weights,
    opt_evolalg_weights

"""
    is_punct_mutation(rna_seq_1::LongRNA{2}, rna_seq_2::LongRNA{2}) -> (Bool, Int, RNA, RNA)

Determines whether two RNA codons differ by exactly one nucleotide (i.e., a single point mutation).

# Arguments
- `rna_seq_1::LongRNA{2}`: The first RNA codon.
- `rna_seq_2::LongRNA{2}`: The second RNA codon.

# Returns
- `(Bool, Int, RNA, RNA)`: A tuple where:
    - The first element is `true` if the codons differ by exactly one nucleotide, otherwise `false`.
    - The second element is the position (1-based) of the mutation (or 0 if none).
    - The third and fourth elements are the nucleotide in `rna_seq_1` and the corresponding nucleotide in `rna_seq_2` at the mutation position.

# Notes
- Useful for identifying point mutations between codons and analyzing mutational relationships.
"""
function is_punct_mutation(rna_seq_1::LongRNA{2}, rna_seq_2::LongRNA{2})
    #length(rna_seq_1) == length(rna_seq_2) && rna_seq_1 ≠ rna_seq_2 && occursin(ApproximateSearchQuery(rna_seq_1), 1, rna_seq_2)
    mutations = 0
    mutation_position = 0
    from = RNA
    to = RNA

    for (position, rna_nucleotid) in enumerate(rna_seq_1)
        if rna_nucleotid ≠ rna_seq_2[position]
            mutations = mutations + 1
            mutation_position = position
            from = rna_nucleotid
            to = rna_seq_2[position]
        end
    end
    #println(mutation_position)
    if mutations == 1
        return true, mutation_position, from, to
    else
        return false, mutation_position, from, to
    end
end

"""
    normalized_weights

A `NamedArray` of normalized mutation weights between RNA bases at each codon position.

# Structure
- Dimensions: (from base, to base, codon position)
- Each entry represents the weight/cost of mutating from one base to another at a given codon position.

# Notes
- Used for weighted mutation graph construction and mutation analyses.
- The array is indexed by the RNA bases (`RNA_A`, `RNA_C`, `RNA_G`, `RNA_U`) and codon positions (1, 2, 3).
"""
normalized_weights = NamedArray(
    [
        0 0.6 0.6 0.6; 0.6 0 0.6 0.6; 0.6 0.6 0 0.6; 0.6 0.6 0.6 0;;;
        0 0.6 0.6 0.6; 0.6 0 0.6 0.6; 0.6 0.6 0 0.6; 0.6 0.6 0.6 0;;;
        0 1.3 2.6 1.3; 1.3 0 1.3 2.6; 2.6 1.3 0 1.3; 1.3 2.6 1.3 0
    ],
    ([RNA_A, RNA_C, RNA_G, RNA_U], [RNA_A, RNA_C, RNA_G, RNA_U], [1, 2, 3]),
    ("from", "to", "position"),
)

"""
    opt_evolalg_weights

A `NamedArray` containing optimized mutation weights between RNA bases for use in evolutionary algorithms.

# Structure
- Dimensions: (from base, to base, codon position)
- Each entry represents the optimized cost or penalty for mutating from one base to another at a given codon position.

# Notes
- Typically used as the weight table in genetic code evolution simulations.
- The array is indexed by the RNA bases (`RNA_A`, `RNA_C`, `RNA_G`, `RNA_U`) and codon positions (1, 2, 3).
"""
opt_evolalg_weights = NamedArray(
    [
        0 0.003 0.005 0.002; 0.003 0 0.003 0.006; 0.005 0.003 0 0.003; 0.002 0.006 0.003 0;;;
        0 0.003 0.005 0.002; 0.003 0 0.004 0.002; 0.005 0.004 0 0.003; 0.002 0.002 0.003 0;;;
        0 0.021 1.977 0.018; 0.021 0 0.012 15.925; 1.977 0.012 0 0.007; 0.018 15.925 0.007 0
    ],
    ([RNA_A, RNA_C, RNA_G, RNA_U], [RNA_A, RNA_C, RNA_G, RNA_U], [1, 2, 3]),
    ("from", "to", "position"),
)

#TODO for all following functions
# Change all parameter to position-arguments
"""
    get_punct_mutation_weight(; from::RNA, to::RNA, position::Int, weight_table::NamedArray) -> Float64

Returns the mutation weight for a point mutation from one RNA base to another at a specified codon position.

# Keyword Arguments
- `from::RNA`: The source RNA base.
- `to::RNA`: The target RNA base.
- `position::Int`: The codon position (1-based).
- `weight_table::NamedArray`: The weight table to use for mutation costs.

# Returns
- `Float64`: The mutation weight between the specified bases at the given position.

# Notes
- Typically used in mutation graph construction and distance calculations.
"""
function get_punct_mutation_weight(;
    from::RNA,
    to::RNA,
    position::Int,
    weight_table::NamedArray,
)

    #println(weight_table[from, to, position])
    weight_table[from, to, position]
end

#=
get_punct_mutation_weight(
    from = RNA_A,
    to = RNA_C,
    position = 3,
    weight_table = opt_evolalg_weights,
)
=#

"""
    get_codons_of_amino_acid(; amino_acid::AminoAcid, aa_order::NamedArray = sgc.aa_order) -> Vector{String}

Returns all codons (by string name) encoding a given amino acid in a genetic code.

# Keyword Arguments
- `amino_acid::AminoAcid`: The amino acid to search for.
- `aa_order::NamedArray = sgc.aa_order`: The codon-to-amino acid mapping (default: SGC).

# Returns
- `Vector{String}`: All codon names that code for the specified amino acid.

# Notes
- Useful for analyzing codon usage and degeneracy in genetic codes.
"""
function get_codons_of_amino_acid(;
    amino_acid::AminoAcid,
    aa_order::NamedArray = sgc.aa_order,
)
    names(aa_order, 1)[aa_order .== amino_acid]

end

"""
    get_distance_of_codons(; codon_1::LongRNA{2}, codon_2::LongRNA{2}, weight_table::NamedArray = opt_evolalg_weights) -> Float64

Calculates the total mutation distance between two codons, summing the weights of all nucleotide differences across positions.

# Keyword Arguments
- `codon_1::LongRNA{2}`: The first codon.
- `codon_2::LongRNA{2}`: The second codon.
- `weight_table::NamedArray = opt_evolalg_weights`: The weight table to use for mutation costs.

# Returns
- `Float64`: The total weighted distance between the two codons.

# Notes
- Each position is compared independently; the weight for each nucleotide substitution is looked up in the weight table.
"""
function get_distance_of_codons(;
    codon_1::LongRNA{2},
    codon_2::LongRNA{2},
    weight_table::NamedArray = opt_evolalg_weights,
)

    #TODO Exception handling falls Codons verschieden lang
    codon_distance = 0
    for position in eachindex(codon_1)
        codon_distance =
            codon_distance + get_punct_mutation_weight(
                from = codon_1[position],
                to = codon_2[position],
                position = position,
                weight_table = weight_table,
            )
    end
    codon_distance

end

"""
    get_distance_of_amino_acids(
        ; aa_1::AminoAcid,
        aa_2::AminoAcid,
        weight_table::NamedArray = opt_evolalg_weights,
        aa_order::NamedArray = sgc.aa_order,
        dist_art = minimum,
        diff_between_same_aa_0 = true,
    ) -> Float64

Computes the distance between two amino acids as the minimum (or other aggregate) codon-to-codon mutation distance.

# Keyword Arguments
- `aa_1::AminoAcid`: The first amino acid.
- `aa_2::AminoAcid`: The second amino acid.
- `weight_table::NamedArray = opt_evolalg_weights`: The weight table for point mutations.
- `aa_order::NamedArray = sgc.aa_order`: The codon-to-amino acid mapping.
- `dist_art`: Aggregation function for distances (default: `minimum`).
- `diff_between_same_aa_0`: If `true`, returns 0 if `aa_1 == aa_2`.

# Returns
- `Float64`: The aggregated distance (e.g., minimum) between all codons coding for `aa_1` and `aa_2`.

# Notes
- Useful for quantifying the mutational separation or similarity between amino acids in a genetic code.
- Can be customized to use other aggregation functions (e.g., `mean`, `maximum`).
"""
function get_distance_of_amino_acids(;
    aa_1::AminoAcid,
    aa_2::AminoAcid,
    weight_table::NamedArray = opt_evolalg_weights,
    aa_order::NamedArray = sgc.aa_order,
    dist_art = minimum,
    diff_between_same_aa_0 = true,
)

    aa_1_codons = get_codons_of_amino_acid(amino_acid = aa_1, aa_order = aa_order)
    aa_2_codons = get_codons_of_amino_acid(amino_acid = aa_2, aa_order = aa_order)

    distances = Float64[]

    for i in aa_1_codons
        for j in aa_2_codons
            #println("Distance between ",i, " and ", j," is: ", get_distance_of_codons(codon_1 = i, codon_2 = j, weight_table = weight_table))
            if aa_1 == aa_2 && diff_between_same_aa_0
                push!(distances, 0)
            else
                push!(
                    distances,
                    get_distance_of_codons(
                        codon_1 = i,
                        codon_2 = j,
                        weight_table = weight_table,
                    ),
                )
            end
        end
    end
    #println(distances)
    dist_art(distances)

end

end #module
