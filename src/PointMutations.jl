module PointMutations

using BioSequences
using BioSymbols
using NamedArrays
using BioCodes
using LinearAlgebra

export is_point_mutation,
    point_mutation_weight,
    distance_of_codons,
    distance_of_amino_acids,
    codons_of_amino_acid,
    normalized_weights,
    opt_evolalg_weights,
    Weights,
    OneWeights,
    issymmetric

"""
    is_point_mutation(rna_seq_1::LongRNA{4}, rna_seq_2::LongRNA{4}) -> (Bool, Int, RNA, RNA)

Determines whether two RNA codons differ by exactly one nucleotide (i.e., a single point mutation).

# Arguments
- `rna_seq_1::LongRNA{4}`: The first RNA codon.
- `rna_seq_2::LongRNA{4}`: The second RNA codon.

# Returns
- `(Bool, Int, RNA, RNA)`: A tuple where:
    - The first element is `true` if the codons differ by exactly one nucleotide, otherwise `false`.
    - The second element is the position (1-based) of the mutation (or 0 if none).
    - The third and fourth elements are the nucleotide in `rna_seq_1` and the corresponding nucleotide in `rna_seq_2` at the mutation position.

# Notes
- Useful for identifying point mutations between codons and analyzing mutational relationships.
"""
function is_point_mutation(rna_seq_1::LongRNA{4}, rna_seq_2::LongRNA{4})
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
    return mutations == 1, mutation_position, from, to
end

struct Weights
    weights::NamedArray
    label::String
end

function issymmetric(w::Weights)
    _, _, d = size(w.weights.array)
    for p ∈ d
        if !LinearAlgebra.issymmetric(w.weights.array[:,:,p])
            return false
        end
    end
    return true
end

function OneWeights(gc::GeneticCode)
    Σ = alphabet(gc)
    l = tuple_length(gc)
    w = [c1 == c2 ? 0 : 1 for c1 in Σ, c2 in Σ, k in 1:l]
    Weights(NamedArray(w, (Σ, Σ, 1:l)), "ones")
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
normalized_weights = Weights(
    NamedArray(
        [
            0 0.6 0.6 0.6; 0.6 0 0.6 0.6; 0.6 0.6 0 0.6; 0.6 0.6 0.6 0;;;
            0 0.6 0.6 0.6; 0.6 0 0.6 0.6; 0.6 0.6 0 0.6; 0.6 0.6 0.6 0;;;
            0 1.3 2.6 1.3; 1.3 0 1.3 2.6; 2.6 1.3 0 1.3; 1.3 2.6 1.3 0
        ],
        ([RNA_A, RNA_C, RNA_G, RNA_U], [RNA_A, RNA_C, RNA_G, RNA_U], [1, 2, 3]),
        ("from", "to", "position")
    ),
    "normalized"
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
opt_evolalg_weights = Weights(
    NamedArray(
        [
            0 0.003 0.005 0.002; 0.003 0 0.003 0.006; 0.005 0.003 0 0.003; 0.002 0.006 0.003 0;;;
            0 0.003 0.005 0.002; 0.003 0 0.004 0.002; 0.005 0.004 0 0.003; 0.002 0.002 0.003 0;;;
            0 0.021 1.977 0.018; 0.021 0 0.012 15.925; 1.977 0.012 0 0.007; 0.018 15.925 0.007 0
        ],
        ([RNA_A, RNA_C, RNA_G, RNA_U], [RNA_A, RNA_C, RNA_G, RNA_U], [1, 2, 3]),
        ("from", "to", "position")
    ),
    "optimized"
)

alphamissense_weights = Weights(
    NamedArray(
        cat(
    # slice k=1
    [0.0  0.92  0.14  0.127;
     0.113  0.0  0.11  0.101;
     0.117  0.123  0.0  0.1;
     0.132  0.161  0.109  0.0
    ],
    # slice k=2
    [0.0  0.882  0.879  0.864;
     0.121  0.0  0.148  0.114;
     0.158  0.144  0.0  0.102;
     0.18  0.139  0.136  0.0
    ],
    # slice k=3
    [0.0  0.094  0.154  0.156;
     0.848  0.0  0.168  0.171;
     0.151  0.151  0.0  0.093;
     0.18  0.18  0.843  0.0
    ]; dims=3),
        ([RNA_U, RNA_C, RNA_A, RNA_G], [RNA_U, RNA_C, RNA_A, RNA_G], [1, 2, 3]),
        ("from", "to", "position")
    ),
    "alphamissense"
)

"""
    point_mutation_weight(; from::RNA, to::RNA, position::Int, weights::Weights) -> Float64

Returns the mutation weight for a point mutation from one RNA base to another at a specified codon position.

# Keyword Arguments
- `from::RNA`: The source RNA base.
- `to::RNA`: The target RNA base.
- `position::Int`: The codon position (1-based).
- `weights::Weights`: The weight table to use for mutation costs.

# Returns
- `Float64`: The mutation weight between the specified bases at the given position.

# Notes
- Typically used in mutation graph construction and distance calculations.
"""
function point_mutation_weight(from::RNA, to::RNA, position::Int, weights::Weights)
    weights.weights[from, to, position]
end

"""
    codons_of_amino_acid(; amino_acid::AminoAcid, label_order::NamedArray = sgc.label_order) -> Vector{String}

Returns all codons (by string name) encoding a given amino acid in a genetic code.

# Keyword Arguments
- `amino_acid::AminoAcid`: The amino acid to search for.
- `label_order::NamedArray = sgc.label_order`: The codon-to-amino acid mapping (default: SGC).

# Returns
- `Vector{String}`: All codon names that code for the specified amino acid.

# Notes
- Useful for analyzing codon usage and degeneracy in genetic codes.
"""
function codons_of_amino_acid(;
    amino_acid::AminoAcid,
    label_order::NamedArray=sgc.label_order,
)
    names(label_order, 1)[label_order .== amino_acid]

end

"""
    distance_of_codons(; codon_1::LongRNA{4}, codon_2::LongRNA{4}, weights::Weights = opt_evolalg_weights) -> Float64

Calculates the total mutation distance between two codons, summing the weights of all nucleotide differences across positions.

# Keyword Arguments
- `codon_1::LongRNA{4}`: The first codon.
- `codon_2::LongRNA{4}`: The second codon.
- `weights::Weights = opt_evolalg_weights`: The weight table to use for mutation costs.

# Returns
- `Float64`: The total weighted distance between the two codons.

# Notes
- Each position is compared independently; the weight for each nucleotide substitution is looked up in the weight table.
"""
function distance_of_codons(;
    codon_1::LongRNA{4},
    codon_2::LongRNA{4},
    weights::Weights=opt_evolalg_weights,
)

    #TODO Exception handling falls Codons verschieden lang
    codon_distance = 0
    for position in eachindex(codon_1)
        codon_distance =
            codon_distance +
            point_mutation_weight(codon_1[position], codon_2[position], position, weights)
    end
    codon_distance

end

"""
    distance_of_amino_acids(
        ; aa_1::AminoAcid,
        aa_2::AminoAcid,
        weights::Weights = opt_evolalg_weights,
        label_order::NamedArray = sgc.label_order,
        dist_art = minimum,
        diff_between_same_aa_0 = true,
    ) -> Float64

Computes the distance between two amino acids as the minimum (or other aggregate) codon-to-codon mutation distance.

# Keyword Arguments
- `aa_1::AminoAcid`: The first amino acid.
- `aa_2::AminoAcid`: The second amino acid.
- `weights::Weights = opt_evolalg_weights`: The weight table for point mutations.
- `label_order::NamedArray = sgc.label_order`: The codon-to-amino acid mapping.
- `dist_art`: Aggregation function for distances (default: `minimum`).
- `diff_between_same_aa_0`: If `true`, returns 0 if `aa_1 == aa_2`.

# Returns
- `Float64`: The aggregated distance (e.g., minimum) between all codons coding for `aa_1` and `aa_2`.

# Notes
- Useful for quantifying the mutational separation or similarity between amino acids in a genetic code.
- Can be customized to use other aggregation functions (e.g., `mean`, `maximum`).
"""
function distance_of_amino_acids(;
    aa_1::AminoAcid,
    aa_2::AminoAcid,
    weights::Weights=opt_evolalg_weights,
    label_order::NamedArray=sgc.label_order,
    dist_art=minimum,
    diff_between_same_aa_0=true,
)

    aa_1_codons = codons_of_amino_acid(amino_acid=aa_1, label_order=label_order)
    aa_2_codons = codons_of_amino_acid(amino_acid=aa_2, label_order=label_order)

    distances = Float64[]

    for i in aa_1_codons
        for j in aa_2_codons
            #println("Distance between ",i, " and ", j," is: ", distance_of_codons(codon_1 = i, codon_2 = j, weights = weights))
            if aa_1 == aa_2 && diff_between_same_aa_0
                push!(distances, 0)
            else
                push!(
                    distances,
                    distance_of_codons(
                        codon_1=i,
                        codon_2=j,
                        weights=weights,
                    ),
                )
            end
        end
    end
    #println(distances)
    dist_art(distances)

end

end #module
