module AminoAcids

using ..BioConductance
using BioSequences
using BioSymbols
using BioAlignments
using NamedArrays
using StatsBase
using Random
using DocStringExtensions

export standard_amino_acids,
    amino_acid_names,
    aa_chemical_characteristics,
    aa_chemical_characteristics_standardized,
    trifonov_order,
    LabelDiff,
    AminoacidDiffMatrix,
    NamedDiffMatrix,
    random_aa_adding_order,
    amino_acid_difference

const STOP_SIGNAL_DIST = 1.1

"""
A vector containing the 20 standard amino acids, followed by the stop codon.

# Contents
The entries are, in order:
- `AA_A`  — Alanine
- `AA_R`  — Arginine
- `AA_N`  — Asparagine
- `AA_D`  — Aspartic Acid
- `AA_C`  — Cysteine
- `AA_Q`  — Glutamine
- `AA_E`  — Glutamic Acid
- `AA_G`  — Glycine
- `AA_H`  — Histidine
- `AA_I`  — Isoleucine
- `AA_L`  — Leucine
- `AA_K`  — Lysine
- `AA_M`  — Methionine
- `AA_F`  — Phenylalanine
- `AA_P`  — Proline
- `AA_S`  — Serine
- `AA_T`  — Threonine
- `AA_W`  — Tryptophan
- `AA_Y`  — Tyrosine
- `AA_V`  — Valine
- `AA_Term` — Stop codon

# Returns
- `Vector{AminoAcid}`: The list of standard amino acid objects, followed by the stop codon.

# Notes
- The first 20 entries are the standard amino acids, and the last entry is the stop codon (`AA_Term`).
- The specific type of each entry should be `AminoAcid` or a subtype thereof.
"""
const standard_amino_acids = [
    AA_A,  # Alanine
    AA_R,  # Arginine
    AA_N,  # Asparagine
    AA_D,  # Aspartic Acid
    AA_C,  # Cysteine
    AA_Q,  # Glutamine
    AA_E,  # Glutamic acid
    AA_G,  # Glycine
    AA_H,  # Histidine
    AA_I,  # Isoleucine
    AA_L,  # Leucine
    AA_K,  # Lysine
    AA_M,  # Methionine
    AA_F,  # Phenylalanine
    AA_P,  # Proline
    AA_S,  # Serine
    AA_T,  # Threonine
    AA_W,  # Tryptophan
    AA_Y,  # Tyrosine
    AA_V,  # Valine
    AA_Term, # Stop
]

"""
    amino_acid_names

A vector of strings containing the full names of the 20 standard amino acids, followed by the stop codon.

# Contents
The entries are, in order:
- "Alanine"
- "Arginine"
- "Asparagine"
- "Aspartic Acid"
- "Cysteine"
- "Glutamine"
- "Glutamic Acid"
- "Glycine"
- "Histidine"
- "Isoleucine"
- "Leucine"
- "Lysine"
- "Methionine"
- "Phenylalanine"
- "Proline"
- "Serine"
- "Threonine"
- "Tryptophan"
- "Tyrosine"
- "Valine"
- "Stop"

# Returns
- `Vector{String}`: The names of the 20 standard amino acids, followed by the stop codon.

# Notes
- The order of names corresponds to the order of entries in [`standard_amino_acids`](@ref).
- The last entry, "Stop", represents the stop codon.
"""
const amino_acid_names = [
    "Alanine",
    "Arginine",
    "Asparagine",
    "Aspartic Acid",
    "Cysteine",
    "Glutamine",
    "Glutamic Acid",
    "Glycine",
    "Histidine",
    "Isoleucine",
    "Leucine",
    "Lysine",
    "Methionine",
    "Phenylalanine",
    "Proline",
    "Serine",
    "Threonine",
    "Tryptophan",
    "Tyrosine",
    "Valine",
    "Stop",
]


"""
    polar_values

A vector containing the polarity values for the 20 standard amino acids, followed by the stop codon.

# Contents
Each entry corresponds to the respective amino acid in [`standard_amino_acids`](@ref):
- The values represent the polarity of each amino acid, as commonly used in biochemical analyses.
- The last entry (0) corresponds to the stop codon.

# Returns
- `Vector{Float64}`: Polarity values for the 20 standard amino acids and the stop codon.

# Notes
- The order of values matches that of [`standard_amino_acids`](@ref) and [`amino_acid_names`](@ref).
- The polarity values are unitless and their scale is based on referenced biochemical data.

# See also
[`standard_amino_acids`](@ref), [`amino_acid_names`](@ref)
"""
const polar_values = [
    7.0,   # Alanine
    9.1,   # Arginine
    10.0,   # Asparagine
    13.0,   # Aspartic Acid
    4.8,   # Cysteine
    8.6,   # Glutamine
    12.5,   # Glutamic Acid
    7.9,   # Glycine
    8.4,   # Histidine
    4.9,   # Isoleucine
    4.9,   # Leucine
    10.1,   # Lysine
    5.3,   # Methionine
    5.0,   # Phenylalanine
    6.6,   # Proline
    7.5,   # Serine
    6.6,   # Threonine
    5.2,   # Tryptophan
    5.4,   # Tyrosine
    5.6,   # Valine
    0,      # Stop
]


"""
    hydropathy_values

A vector containing the hydropathy index values for the 20 standard amino acids, followed by the stop codon.

# Contents
Each entry corresponds to the respective amino acid in [`standard_amino_acids`](@ref):
- The values represent the hydropathy (Kyte-Doolittle scale) of each amino acid.
- The last entry (0) corresponds to the stop codon.

# Returns
- `Vector{Float64}`: Hydropathy index values for the 20 standard amino acids and the stop codon.

# Notes
- Positive values indicate hydrophobic amino acids; negative values indicate hydrophilic amino acids.
- The order of values matches that of [`standard_amino_acids`](@ref) and [`amino_acid_names`](@ref).
- The Kyte-Doolittle hydropathy scale is commonly used in protein chemistry.

# See also
[`standard_amino_acids`](@ref), [`amino_acid_names`](@ref)
"""
const hydropathy_values = [
    1.8,   # Alanine
    -4.5,   # Arginine
    -3.5,   # Asparagine
    -3.5,   # Aspartic Acid
    2.5,   # Cysteine
    -3.5,   # Glutamine
    -3.5,   # Glutamic Acid
    -0.4,   # Glycine
    -3.2,   # Histidine
    4.5,   # Isoleucine
    3.8,   # Leucine
    -3.9,   # Lysine
    1.9,   # Methionine
    2.8,   # Phenylalanine
    -1.6,   # Proline
    -0.8,   # Serine
    -0.7,   # Threonine
    -0.9,   # Tryptophan
    -1.3,   # Tyrosine
    4.2,   # Valine
    0,      # Stop
]

"""
    molecularvolume_values

A vector containing the molecular volume values for the 20 standard amino acids, followed by the stop codon.

# Contents
Each entry corresponds to the respective amino acid in [`standard_amino_acids`](@ref):
- The values represent the molecular volume of each amino acid (in cubic angstroms, Å³).
- The last entry (0) corresponds to the stop codon.

# Returns
- `Vector{Float64}`: Molecular volumes for the 20 standard amino acids and the stop codon.

# Notes
- The order of values matches that of [`standard_amino_acids`](@ref) and [`amino_acid_names`](@ref).
- Molecular volumes are typically measured in Å³ (cubic angstroms).

# See also
[`standard_amino_acids`](@ref), [`amino_acid_names`](@ref)
"""
const molecularvolume_values = [
    31,   # Alanine
    124,   # Arginine
    56,   # Asparagine
    54,   # Aspartic Acid
    55,   # Cysteine
    85,   # Glutamine
    83,   # Glutamic Acid
    3,   # Glycine
    96,   # Histidine
    111,   # Isoleucine
    111,   # Leucine
    119,   # Lysine
    105,   # Methionine
    132,   # Phenylalanine
    32.5, # Proline
    32,   # Serine
    61,   # Threonine
    170,   # Tryptophan
    136,   # Tyrosine
    84,   # Valine
    0,    # Stop
]




"""
    isoelectric_values

A vector containing the isoelectric point (pI) values for the 20 standard amino acids, followed by the stop codon.

# Contents
Each entry corresponds to the respective amino acid in [`standard_amino_acids`](@ref):
- The values represent the isoelectric point (pI) of each amino acid.
- The last entry (0) corresponds to the stop codon.

# Returns
- `Vector{Float64}`: Isoelectric point (pI) values for the 20 standard amino acids and the stop codon.

# Notes
- The order of values matches that of [`standard_amino_acids`](@ref) and [`amino_acid_names`](@ref).
- The isoelectric point is the pH at which the amino acid carries no net electric charge.

# See also
[`standard_amino_acids`](@ref), [`amino_acid_names`](@ref)
"""
const isoelectric_values = [
    6.00,  # Alanine
    10.76,  # Arginine
    5.41,  # Asparagine
    2.77,  # Aspartic Acid 
    5.07,  # Cysteine
    5.65,  # Glutamine
    3.22,  # Glutamic Acid
    5.97,  # Glycine
    7.59,  # Histidine
    6.02,  # Isoleucine
    5.98,  # Leucine
    9.74,  # Lysine
    5.74,  # Methionine
    5.48,  # Phenylalanine
    6.30,  # Proline
    5.68,  # Serine
    6.16,  # Threonine
    5.89,  # Tryptophan
    5.66,  # Tyrosine
    5.96,  # Valine
    0,      # Stop
]


"""
    aa_chemical_characteristics

A `NamedArray` containing key chemical and physical properties for each standard amino acid and the stop codon.

# Structure
- **Rows:** Standard amino acids and the stop codon (see [`standard_amino_acids`](@ref)).
- **Columns:** 
    - `"longname"`: Full name of the amino acid (`amino_acid_names`)
    - `"polar"`: Polarity value (`polar_values`)
    - `"hydropathy"`: Hydropathy index (`hydropathy_values`)
    - `"molecularvolume"`: Molecular volume (`molecularvolume_values`)
    - `"isoelectric"`: Isoelectric point (pI) (`isoelectric_values`)

# Returns
- `NamedArray`: An array with each row representing an amino acid and each column representing a property.

# Notes
- The order of amino acids in the rows matches that of [`standard_amino_acids`](@ref).
- All property vectors used as columns must have the same length and order as `standard_amino_acids`.
- The stop codon is included as the last row.

# See also
[`standard_amino_acids`](@ref), [`amino_acid_names`](@ref), [`polar_values`](@ref), [`hydropathy_values`](@ref), [`molecularvolume_values`](@ref), [`isoelectric_values`](@ref)
"""
const aa_chemical_characteristics = NamedArray(
    [
        amino_acid_names;;
        polar_values;;
        hydropathy_values;;
        molecularvolume_values;;
        isoelectric_values
    ],
    (
        standard_amino_acids,
        ["longname", "polar", "hydropathy", "molecularvolume", "isoelectric"],
    ),
    ("aminoacid", "characteristics"),
)


"""
    aa_chemical_characteristics_standardized

A `NamedArray` containing the standardized (z-score transformed) chemical and physical properties for each standard amino acid and the stop codon.

# Structure
- **Rows:** Standard amino acids and the stop codon (see [`standard_amino_acids`](@ref)).
- **Columns:** 
    - `"longname"`: Full name of the amino acid (`amino_acid_names`)
    - `"polar"`: Z-score standardized polarity value (`polar_values`)
    - `"hydropathy"`: Z-score standardized hydropathy index (`hydropathy_values`)
    - `"molecularvolume"`: Z-score standardized molecular volume (`molecularvolume_values`)
    - `"isoelectric"`: Z-score standardized isoelectric point (pI) (`isoelectric_values`)

# Returns
- `NamedArray`: An array with each row representing an amino acid and each column representing a standardized property.

# Notes
- Standardization is performed using the Z-score transformation, centering and scaling each property across all amino acids and the stop codon (mean = 0, std = 1).
- The order of amino acids in the rows matches that of [`standard_amino_acids`](@ref).
- The stop codon is included as the last row.

# See also
[`aa_chemical_characteristics`](@ref), [`standard_amino_acids`](@ref), [`amino_acid_names`](@ref)
"""
const aa_chemical_characteristics_standardized = NamedArray(
    [
        amino_acid_names;;
        standardize(
            ZScoreTransform,
            [
                polar_values;;
                hydropathy_values;;
                molecularvolume_values;;
                isoelectric_values
            ],
            dims=1,
        )
    ],
    (
        standard_amino_acids,
        ["longname", "polar", "hydropathy", "molecularvolume", "isoelectric"],
    ),
    ("aminoacid", "characteristics"),
)

# This does not work:
#function elenaDistance(a::Vector{T}, b::Vector{U}) where {T<:Number,U<:Number}
function elenaDistance(a::Vector{<:Number}, b::Vector{<:Number})
    de = sqrt(sum(a .^ 2)) + sqrt(sum(b .^ 2))
    if de == 0
        0
    else
        sqrt(sum((a .- b) .^ 2)) / de
    end
end

function cosdist(a::Vector{<:Number}, b::Vector{<:Number})
    if a == zero(a) || b == zero(b)
        0
    else
        1 - sum(a .* b) / (sqrt(sum(a .^ 2)) * sqrt(sum(b .^ 2)))
    end
end

"""
    $(TYPEDSIGNATURES)

Calculates the total absolute difference between two amino acids based on selected chemical and physical characteristics.

# Arguments
- `aa_1::AminoAcid`: The first amino acid.
- `aa_2::AminoAcid`: The second amino acid.
- `characteristics::Vector{String}`: The names of the characteristics to compare (default: `["polar", "hydropathy", "molecularvolume", "isoelectric"]`).
- `amino_acid_characteristic_values::NamedArray`: The `NamedArray` containing characteristic values for all amino acids (default: [`aa_chemical_characteristics_standardized`](@ref)).

# Returns
- `Float64`: The sum of absolute differences between the selected characteristics of `aa_1` and `aa_2`.

# Example
```julia
diff = amino_acid_difference(AA_A, AA_R)
println(diff)
```

# Notes
- All compared characteristics must be present as columns in `amino_acid_characteristic_values`.
- The default characteristic values are standardized (z-scores).

# See also
[`aa_chemical_characteristics_standardized`](@ref)
"""
function amino_acid_difference(
    aa_1::AminoAcid,
    aa_2::AminoAcid,
    characteristics::Vector{String}=[
        "polar",
        "hydropathy",
        "molecularvolume",
        "isoelectric",
    ],
    amino_acid_characteristic_values::NamedArray=aa_chemical_characteristics_standardized,
)
    if aa_1 == aa_2
        0.0
    elseif aa_1 == AA_Term || aa_2 == AA_Term
        STOP_SIGNAL_DIST
    else
        ac = amino_acid_characteristic_values # short version
        a1 = [ac[aa_1, characteristics]...] # Make vector.
        a2 = [ac[aa_2, characteristics]...]
        elenaDistance(a1, a2) # Calculate distance.
    end
end

"""
    LabelDiff

Abstract supertype of all pairwise difference measures between labels
(the 20 standard amino acids and the stop signal `AA_Term`).

# Interface
A subtype `T <: LabelDiff` must implement
- [`matrix`](@ref)`(d::T)`: the pairwise differences as a matrix indexable by
  `AminoAcid` pairs, e.g. a `NamedArray` with [`standard_amino_acids`](@ref) as names.

It may override
- `Base.getindex(d::T, a, b)`: the difference between labels `a` and `b`
  (default: `matrix(d)[a, b]`),
- [`description`](@ref)`(d::T)`: a short human-readable description
  (default: the type name).

# See also
[`AminoacidDiffMatrix`](@ref), [`NamedDiffMatrix`](@ref)
"""
abstract type LabelDiff end

"""
    matrix(d::LabelDiff)

Returns the pairwise label differences of `d` as a matrix indexable by `AminoAcid` pairs.
"""
function matrix end

"""
    $(TYPEDSIGNATURES)

Difference between labels `a` and `b` (minuend and subtrahend).
"""
Base.getindex(d::LabelDiff, a, b) = matrix(d)[a, b]

"""
    $(TYPEDSIGNATURES)

A short human-readable description of the difference measure `d`.
"""
description(d::LabelDiff) = string(nameof(typeof(d)))

function Base.show(io::IO, d::LabelDiff)
    println(io, description(d))
    show(io, MIME"text/plain"(), format.(matrix(d); digits=2))
end


"""
    $(TYPEDEF)

A difference matrix for amino acids, computed from selected chemical and physical characteristics.

# Fields
$(TYPEDFIELDS)

# Notes
- The order of amino acids in `diff_matrix` matches [`standard_amino_acids`](@ref).

# See also
[`LabelDiff`](@ref), [`amino_acid_difference`](@ref), [`aa_chemical_characteristics_standardized`](@ref)
"""
struct AminoacidDiffMatrix{M<:AbstractMatrix} <: LabelDiff
    "The names of the characteristics used to compute the differences (e.g., `\"polar\"`, `\"hydropathy\"`, etc.)."
    chemical_characteristics::Vector{String}
    "Whether standardized (z-score) characteristic values were used."
    standardized::Bool
    "A matrix containing the pairwise differences between amino acids, computed using the specified characteristics."
    diff_matrix::M
end

matrix(d::AminoacidDiffMatrix) = d.diff_matrix

description(d::AminoacidDiffMatrix) =
    "chemical: " * join(d.chemical_characteristics, ", ") * "; standardized: $(d.standardized)"

"""
    $(TYPEDSIGNATURES)

Constructs an `AminoacidDiffMatrix` object containing the pairwise difference matrix for all standard amino acids and the stop codon, based on selected chemical and physical characteristics.

# Arguments
- `characteristics::Vector{String}`: The names of the characteristics to use for computing differences (default: `["polar", "hydropathy", "molecularvolume", "isoelectric"]`).
- `standardized_values::Bool`: If `true`, use standardized (z-score transformed) characteristic values; if `false`, use raw values (default: `true`).

# Returns
- `AminoacidDiffMatrix`: A struct containing the selected characteristics, the standardization flag, and the resulting pairwise difference matrix.

# Example
```julia
diff_matrix = AminoacidDiffMatrix(["polar", "hydropathy"], standardized_values=false)
```

# See also
[`AminoacidDiffMatrix`](@ref), [`amino_acid_difference`](@ref), [`aa_chemical_characteristics`](@ref), [`aa_chemical_characteristics_standardized`](@ref)
"""
function AminoacidDiffMatrix(
    characteristics::Vector{String}=[
        "polar",
        "hydropathy",
        "molecularvolume",
        "isoelectric",
    ];
    standardized_values::Bool=true,
)
    amino_acid_characteristic_values = standardized_values ?
        aa_chemical_characteristics_standardized : aa_chemical_characteristics

    M = [
        Float64(amino_acid_difference(minuend, subtrahend, characteristics,
            amino_acid_characteristic_values))
        for minuend in standard_amino_acids, subtrahend in standard_amino_acids
    ]
    AminoacidDiffMatrix(characteristics, standardized_values, label_named_matrix(M))
end

"""
    $(TYPEDEF)

A difference measure that is given directly as a named matrix, without further properties.

# Fields
$(TYPEDFIELDS)

# Example
```julia
d = NamedDiffMatrix("my distances", M)  # M: 21×21 NamedArray over standard_amino_acids
```

# See also
[`LabelDiff`](@ref), [`ZERO`](@ref), [`BLOSUM62`](@ref)
"""
struct NamedDiffMatrix{M<:AbstractMatrix} <: LabelDiff
    "A short name describing the difference measure."
    name::String
    "A matrix containing the pairwise differences, indexable by `AminoAcid` pairs."
    diff_matrix::M
end

matrix(d::NamedDiffMatrix) = d.diff_matrix

description(d::NamedDiffMatrix) = d.name

"Wraps a 21×21 matrix as a `NamedArray` over [`standard_amino_acids`](@ref)."
label_named_matrix(M::AbstractMatrix) =
    NamedArray(M, (standard_amino_acids, standard_amino_acids), ("minuend", "subtrahend"))

"""
Zero element (neutral element for addition) of [`LabelDiff`](@ref):
all pairwise differences are 0.
"""
const ZERO = NamedDiffMatrix("Zero label distance", label_named_matrix(zeros(Float64, 21, 21)))

"""
Differences derived from the BLOSUM62 substitution matrix:
_d_(a, b) = (5 - BLOSUM62(a, b)) / 9 for a ≠ b, 0 for a = b and
`STOP_SIGNAL_DIST` if exactly one of a, b is the stop signal.
"""
const BLOSUM62 = let
    function calc(aa1, aa2)
        if aa1 == aa2
            0.0
        elseif aa1 == AA_Term || aa2 == AA_Term
            STOP_SIGNAL_DIST
        else
            (5 - BioAlignments.BLOSUM62[aa1, aa2]) / 9
        end
    end
    M = [calc(aa1, aa2) for aa1 ∈ standard_amino_acids, aa2 ∈ standard_amino_acids]
    NamedDiffMatrix("BLOSUM62 distance", label_named_matrix(M))
end


"""
    trifonov_order::Vector{Vector{AminoAcid}}

A vector of vectors representing the proposed order of amino acid recruitment according to Trifonov (2000).

# Contents
- Each inner vector groups amino acids that are thought to have been recruited at the same evolutionary stage, based on Trifonov's analysis.
- The outer vector defines the sequential recruitment order.

# Returns
- `Vector{Vector{AminoAcid}}`: The Trifonov recruitment order of amino acids, where each subvector contains one or more amino acids.

# Notes
- This order is based on evolutionary, biochemical, and historical criteria as proposed by Edward Trifonov.
- The order can be used for evolutionary studies and comparative analyses involving amino acid properties.

# References
- Trifonov, E.N. (2000). "Consensus temporal order of amino acids and evolution of the triplet code." Gene, 261(1), 139–151.

# See also
[`standard_amino_acids`](@ref)
"""
const trifonov_order::Vector{Vector{AminoAcid}} = [
    [AA_G, AA_A],
    [AA_V, AA_D],
    [AA_P],
    [AA_S],
    [AA_E, AA_L],
    [AA_T],
    [AA_R],
    [AA_N],
    [AA_K],
    [AA_Q],
    [AA_I],
    [AA_C],
    [AA_H],
    [AA_F],
    [AA_M],
    [AA_Y],
    [AA_W],
]


"""
    $(TYPEDSIGNATURES)

Returns a random order for the addition of amino acids.  
Generates a list of 20 vectors, each containing a single standard amino acid (`AminoAcid`), arranged in a shuffled order. If a seed is provided, the shuffle is reproducible.

# Arguments
- `seed::Union{Int,Nothing} = nothing`: *(optional)* Seed for the random number generator. If specified, the output order will be reproducible.

# Returns
- `Vector{Vector{AminoAcid}}`: A vector of length 20, where each element is a single-element vector containing a standard amino acid in random order.

# Example
```julia
order = random_aa_adding_order(seed=42)
println(order)
```
# Output: Vector of 20 single-element vectors, e.g. [[A], [G], [L], ...]

# Notes
- The global random number generator state is reset after the function call to ensure that subsequent random operations are not affected by the seed used in this function.
- standard_amino_acids is used as the source list for shuffling.
"""
function random_aa_adding_order(; seed::Union{Int,Nothing}=nothing)
    if seed !== nothing
        Random.seed!(seed)
    end
    aa_list = copy(standard_amino_acids[1:20])
    shuffle!(aa_list)
    aa_adding_order = Vector{Vector{AminoAcid}}()
    for i = 1:20
        push!(aa_adding_order, [aa_list[i]])
    end
    Random.seed!() #reset seed to random after use of specific seed
    return aa_adding_order
end

"""
    $(TYPEDSIGNATURES)

Makes a single `AminoAcid` behave as a one-element iterable, mirroring
`Base`'s `iterate` methods for `Number`. This allows a scalar `AminoAcid`
to be used wherever an iterable is expected, e.g. `for x in aa`,
`collect(aa)`, or splatting.

# Returns
- `(aa, nothing)` on the first call.
- `nothing` on the second call, ending the iteration.
"""
Base.iterate(aa::AminoAcid) = (aa, nothing)

"""
    $(TYPEDSIGNATURES)

Second step of iterating a single `AminoAcid`; always returns `nothing`,
ending the iteration. See the one-argument method above.
"""
Base.iterate(::AminoAcid, ::Nothing) = nothing

end #module AminoAcids
