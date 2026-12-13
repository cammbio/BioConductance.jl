module PointMutations

using BioSequences
using BioSymbols
using NamedArrays
using BioCodes
using LinearAlgebra
using DocStringExtensions

export is_point_mutation,
    point_mutation_weight,
    distance_of_codons,
    distance_of_amino_acids,
    codons_of_amino_acid,
    wobble_weights,
    wobble_opt_weights,
    Weights,
    OneWeights,
    issymmetric

"""
    $(TYPEDSIGNATURES)

Determines whether two codons (RNA or DNA) differ by exactly one nucleotide (i.e., a single point mutation).

# Arguments
- `seq_1::S`: The first codon, any `S<:LongSequence{<:NucleicAcidAlphabet}` (e.g. `LongRNA{4}` or `LongDNA{4}`).
- `seq_2::S`: The second codon, of the same type as `seq_1`.

# Returns
- `(Bool, Int, T, T)`: A tuple where:
    - The first element is `true` if the codons differ by exactly one nucleotide, otherwise `false`.
    - The second element is the position (1-based) of the mutation (or 0 if none).
    - The third and fourth elements are the nucleotide in `seq_1` and the corresponding nucleotide in `seq_2` at the mutation position.

# Notes
- Useful for identifying point mutations between codons and analyzing mutational relationships.
- Works for both RNA (`RNA_A`, `RNA_C`, `RNA_G`, `RNA_U`) and DNA (`DNA_A`, `DNA_C`, `DNA_G`, `DNA_T`) codons; both arguments must be of the same sequence type.
"""
function is_point_mutation(seq_1::S, seq_2::S) where {S<:LongSequence{<:NucleicAcidAlphabet}}
    mutations = 0
    mutation_position = 0
    T = eltype(S)
    from = T
    to = T

    for (position, nucleotid) in enumerate(seq_1)
        if nucleotid ≠ seq_2[position]
            mutations = mutations + 1
            mutation_position = position
            from = nucleotid
            to = seq_2[position]
        end
    end
    return mutations == 1, mutation_position, from, to
end

struct Weights
    weights::NamedArray
    label::String
end

function Base.show(io::IO, w::Weights)
    println(io, w.label)
    show(io, MIME"text/plain"(), w.weights)
end

function issymmetric(w::Weights)
    _, _, d = size(w.weights.array)
    for p ∈ 1:d # check every position slice, not just the last one
        if !LinearAlgebra.issymmetric(w.weights.array[:, :, p])
            return false
        end
    end
    return true
end

function OneWeights(gc::GeneticCode)
    Σ = alphabet(gc)
    l = tuple_length(gc)
    w = [c1 == c2 ? 0 : 1 for c1 in Σ, c2 in Σ, k in 1:l]
    Weights(NamedArray(w, (Σ, Σ, 1:l), ("from", "to", "position")), "1 for point mutations, 0 else")
end


"""    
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
    "Wobble effect (normalized to sum up to 36)"
)

"""
A `NamedArray` containing optimized mutation weights between RNA bases for use in evolutionary algorithms.

# Structure
- Dimensions: (from base, to base, codon position)
- Each entry represents the optimized cost or penalty for mutating from one base to another at a given codon position.

# Notes
- Typically used as the weight table in genetic code evolution simulations.
- The array is indexed by the RNA bases (`RNA_A`, `RNA_C`, `RNA_G`, `RNA_U`) and codon positions (1, 2, 3).
"""
wobble_opt_weights = Weights(
    NamedArray(
        [
            0 0.003 0.005 0.002; 0.003 0 0.003 0.006; 0.005 0.003 0 0.003; 0.002 0.006 0.003 0;;;
            0 0.003 0.005 0.002; 0.003 0 0.004 0.002; 0.005 0.004 0 0.003; 0.002 0.002 0.003 0;;;
            0 0.021 1.977 0.018; 0.021 0 0.012 15.925; 1.977 0.012 0 0.007; 0.018 15.925 0.007 0
        ],
        ([RNA_A, RNA_C, RNA_G, RNA_U], [RNA_A, RNA_C, RNA_G, RNA_U], [1, 2, 3]),
        ("from", "to", "position")
    ),
    "Wobble effect (optimized and normalized to sum up to 36)"
)

const transivers_weights = begin
    A = [
        0 3 1 1;
        3 0 1 1;
        1 1 0 3;
        1 1 3 0
    ]

    Weights(
        NamedArray(
            cat(A, A, A; dims=3),
            ([RNA_U, RNA_C, RNA_A, RNA_G], [RNA_U, RNA_C, RNA_A, RNA_G], [1, 2, 3]),
            ("from", "to", "position")
        ),
        "Transitions and transversions (work in progress)"
    )
end

const transivers_wobble_weights = begin
    A = [
        0 3 1 1;
        3 0 1 1;
        1 1 0 3;
        1 1 3 0
    ]

    Weights(
        NamedArray(
            cat(A, A, 2 .* A; dims=3),
            ([RNA_U, RNA_C, RNA_A, RNA_G], [RNA_U, RNA_C, RNA_A, RNA_G], [1, 2, 3]),
            ("from", "to", "position")
        ),
        "Transitions and transversions with wobble effect (work in progress)"
    )
end

alphamissense_weights = Weights(
    NamedArray(
        cat(
            # slice k=1
            [
                0.0 0.015 0.003 0.002;
                0.002 0.0 0.003 0.003;
                0.002 0.003 0.0 0.003;
                0.003 0.005 0.004 0.0
            ],
            # slice k=2
            [
                0.0 0.023 0.02 0.02;
                0.003 0.0 0.003 0.003;
                0.004 0.004 0.0 0.004;
                0.003 0.003 0.003 0.0
            ],
            # slice k=3
            [
                0.0 0.0 0.007 0.002;
                0.0 0.0 0.008 0.01;
                0.001 0.001 0.0 0.0;
                0.003 0.003 0.001 0.0
            ]
            ; dims=3),
        ([RNA_U, RNA_C, RNA_A, RNA_G], [RNA_U, RNA_C, RNA_A, RNA_G], [1, 2, 3]),
        ("from", "to", "position")
    ),
    "Alpha-missense (work in progress)"
)

alphamissense_weights_o1 = Weights(
    NamedArray(
        cat(
            # slice k=1
            [0.0 0.92 0.14 0.127;
                0.113 0.0 0.11 0.101;
                0.117 0.123 0.0 0.1;
                0.132 0.161 0.109 0.0
            ],
            # slice k=2
            [0.0 0.882 0.879 0.864;
                0.121 0.0 0.148 0.114;
                0.158 0.144 0.0 0.102;
                0.18 0.139 0.136 0.0
            ],
            # slice k=3
            [0.0 0.094 0.154 0.156;
                0.848 0.0 0.168 0.171;
                0.151 0.151 0.0 0.093;
                0.18 0.18 0.843 0.0
            ]; dims=3),
        ([RNA_U, RNA_C, RNA_A, RNA_G], [RNA_U, RNA_C, RNA_A, RNA_G], [1, 2, 3]),
        ("from", "to", "position")
    ),
    "alphamissense"
)

"""
    $(TYPEDSIGNATURES)

Returns the mutation weight for a point mutation from one base to another at a specified codon position.

# Keyword Arguments
- `from::NucleicAcid`: The source base, either RNA (e.g. `RNA_A`) or DNA (e.g. `DNA_A`).
- `to::NucleicAcid`: The target base, of the same kind (RNA or DNA) as `from`.
- `position::Int`: The codon position (1-based).
- `weights::Weights`: The weight table to use for mutation costs.

# Returns
- `Float64`: The mutation weight between the specified bases at the given position.

# Notes
- Typically used in mutation graph construction and distance calculations.
- The weight tables are keyed by RNA bases; DNA bases are converted to their RNA equivalent (`T` → `U`) before lookup.
"""
function point_mutation_weight(from::RNA, to::RNA, position::Int, weights::Weights)
    weights.weights[from, to, position]
end

"""
    $(TYPEDSIGNATURES)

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
    $(TYPEDSIGNATURES)

Calculates the total mutation distance between two codons, summing the weights of all nucleotide differences across positions.

# Keyword Arguments
- `codon_1::S`: The first codon, any `S<:LongSequence{<:NucleicAcidAlphabet}` (e.g. `LongRNA{4}` or `LongDNA{4}`).
- `codon_2::S`: The second codon, of the same type as `codon_1`.
- `weights::Weights = wobble_opt_weights`: The weight table to use for mutation costs.

# Returns
- `Float64`: The total weighted distance between the two codons.

# Notes
- Each position is compared independently; the weight for each nucleotide substitution is looked up in the weight table.
"""
function distance_of_codons(;
    codon_1::S,
    codon_2::S,
    weights::Weights=wobble_opt_weights,
) where {S<:LongSequence{<:NucleicAcidAlphabet}}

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
    $(TYPEDSIGNATURES)

Computes the distance between two amino acids as the minimum (or other aggregate) codon-to-codon mutation distance.

# Keyword Arguments
- `aa_1::AminoAcid`: The first amino acid.
- `aa_2::AminoAcid`: The second amino acid.
- `weights::Weights = wobble_opt_weights`: The weight table for point mutations.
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
    weights::Weights=wobble_opt_weights,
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
