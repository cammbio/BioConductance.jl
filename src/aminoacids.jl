#=
using BioSequences
using BioSymbols
using NamedArrays
using Plots
using StatsBase
=#

module AminoAcids
using BioSequences
using BioSymbols
using NamedArrays
using Plots
using StatsBase
using Random
export standard_amino_acids,
    amino_acid_names,
    aa_chemical_characteristics,
    aa_chemical_characteristics_standardized,
    amino_acid_colors,
    amino_acid_color_dict,
    trifonov_order,
    get_AminoacidDiffMatrix,
    AminoacidDiffMatrix,
    random_aa_adding_order,
    amino_acid_difference


"""
    standard_amino_acids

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

# See also
?
"""
standard_amino_acids = [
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
amino_acid_names = [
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
polar_values = [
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
hydropathy_values = [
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
molecularvolume_values = [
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
isoelectric_values = [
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


#[amino_acid_names;;hydropathy_values] 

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
aa_chemical_characteristics = NamedArray(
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


#Da die verschiedenen Eigenschaften unterschiedliche Wertebereich abdecken, werden sie nun jeweils standardisiert auf den Mittelwert 0 mit einer Standardabweichung von 1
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
aa_chemical_characteristics_standardized = NamedArray(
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
            dims = 1,
        )
    ],
    (
        standard_amino_acids,
        ["longname", "polar", "hydropathy", "molecularvolume", "isoelectric"],
    ),
    ("aminoacid", "characteristics"),
)
#display(aa_chemical_characteristics_standardized)


#Funktion zum Berechnen des Unterschieds zwischen zwei Aminosäuren anhand von Eigenschaften

"""
    amino_acid_difference(
        aa_1::AminoAcid,
        aa_2::AminoAcid,
        characteristics::Vector{String} = ["polar", "hydropathy", "molecularvolume", "isoelectric"],
        amino_acid_characteristic_values::NamedArray = aa_chemical_characteristics_standardized,
    ) -> Float64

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
    characteristics::Vector{String} = [
        "polar",
        "hydropathy",
        "molecularvolume",
        "isoelectric",
    ],
    amino_acid_characteristic_values::NamedArray = aa_chemical_characteristics_standardized,
)
    # TODO GUM 
    ac = amino_acid_characteristic_values # short version
    n = length(characteristics)    
    difference = sum([(ac[aa_1, c] - ac[aa_2, c])^2 for c in characteristics]) / n

    # difference = 0

    # for c in characteristics
    #     difference =
    #         difference + abs(
    #             amino_acid_characteristic_values[aa_1, c] -
    #             amino_acid_characteristic_values[aa_2, c],
    #         )
    # end
    # #println(difference)
    difference

end

"""
    AminoacidDiffMatrix

A structure representing a difference matrix for amino acids, based on selected chemical and physical characteristics.

# Fields
- `chemical_characteristics::Vector{String}`: The names of the characteristics used to compute the differences (e.g., `"polar"`, `"hydropathy"`, etc.).
- `chemical_values::NamedArray`: The characteristic values for all amino acids, typically standardized (e.g., [`aa_chemical_characteristics_standardized`](@ref)).
- `diff_matrix::NamedArray`: A matrix containing the pairwise differences between amino acids, computed using the specified characteristics.

# Notes
- The `diff_matrix` typically stores the sum of absolute differences for each amino acid pair based on the selected characteristics.
- The order of amino acids in `chemical_values` and `diff_matrix` should match [`standard_amino_acids`](@ref).

# See also
[`amino_acid_difference`](@ref), [`aa_chemical_characteristics_standardized`](@ref)
"""
struct AminoacidDiffMatrix
    chemical_characteristics::Vector{String}
    chemical_values::NamedArray
    diff_matrix::NamedArray

end


"""
    get_AminoacidDiffMatrix(
        characteristics::Vector{String} = ["polar", "hydropathy", "molecularvolume", "isoelectric"];
        standardized_values::Bool = true,
    ) -> AminoacidDiffMatrix

Constructs an `AminoacidDiffMatrix` object containing the pairwise difference matrix for all standard amino acids and the stop codon, based on selected chemical and physical characteristics.

# Arguments
- `characteristics::Vector{String}`: The names of the characteristics to use for computing differences (default: `["polar", "hydropathy", "molecularvolume", "isoelectric"]`).
- `standardized_values::Bool`: If `true`, use standardized (z-score transformed) characteristic values; if `false`, use raw values (default: `true`).

# Returns
- `AminoacidDiffMatrix`: A struct containing the selected characteristics, the values matrix, and the resulting pairwise difference matrix.

# Example
```julia
diff_matrix = get_AminoacidDiffMatrix(["polar", "hydropathy"], standardized_values=false)
```

# Notes
- The resulting `diff_matrix` field contains the sum of absolute differences for each amino acid pair with respect to the chosen characteristics.
- Both raw and standardized property values are supported via the `standardized_values` flag.

# See also
[`AminoacidDiffMatrix`](@ref), [`amino_acid_difference`](@ref), [`aa_chemical_characteristics`](@ref), [`aa_chemical_characteristics_standardized`](@ref)
"""
function get_AminoacidDiffMatrix(
    characteristics::Vector{String} = [
        "polar",
        "hydropathy",
        "molecularvolume",
        "isoelectric",
    ];
    standardized_values::Bool = true,
)
    aa_diff_matrix = NamedArray(
        zeros(Float64, 21, 21),
        (standard_amino_acids, standard_amino_acids),
        ("minuend", "subtrahend"),
    )

    if standardized_values
        amino_acid_characteristic_values = aa_chemical_characteristics_standardized
    else
        amino_acid_characteristic_values = aa_chemical_characteristics
    end

    for minuend in standard_amino_acids
        for subtrahend in standard_amino_acids
            aa_diff_matrix[minuend, subtrahend] = amino_acid_difference(
                minuend,
                subtrahend,
                characteristics,
                amino_acid_characteristic_values,
            )
        end
    end


    #aa_diff_matrix
    AminoacidDiffMatrix(characteristics, amino_acid_characteristic_values, aa_diff_matrix)

end

#aa_diff_matrix = get_aa_diff_matrix()
#display(aa_diff_matrix2)


#=
#Unterschiedsmatrix unter Rücksichtsnahme aller Eigenschaften
aa_diff_matrix = NamedArray(
    zeros(Float64,21,21),
    (standard_amino_acids, standard_amino_acids),
    ("minuend","subtrahend")
)
for minuend in standard_amino_acids
    for subtrahend in standard_amino_acids
        aa_diff_matrix[minuend, subtrahend] = amino_acid_difference(minuend,subtrahend)
    end
end

aa_diff_matrix==aa_diff_matrix2
#display(aa_diff_matrix)


#Unterschiedsmatrix für unter Rücksichtsnahme der Polarität
aa_polar_diff_matrix = NamedArray(
    zeros(Float64,21,21),
    (standard_amino_acids, standard_amino_acids),
    ("minuend","subtrahend")
)
for minuend in standard_amino_acids
    for subtrahend in standard_amino_acids
        aa_polar_diff_matrix[minuend, subtrahend] = amino_acid_difference(minuend,subtrahend,["polar"])
    end
end

#Unterschiedsmatrix unter Rückstichtsnahme der Hydropathy
aa_hydropathy_diff_matrix = NamedArray(
    zeros(Float64,21,21),
    (standard_amino_acids, standard_amino_acids),
    ("minuend","subtrahend")
)
for minuend in standard_amino_acids
    for subtrahend in standard_amino_acids
        aa_hydropathy_diff_matrix[minuend, subtrahend] = amino_acid_difference(minuend,subtrahend,["hydropathy"])
    end
end

#Unterschiedsmatrix unter Rücksichtsnahme des Molecularvolumens
aa_molecularvolume_diff_matrix = NamedArray(
    zeros(Float64,21,21),
    (standard_amino_acids, standard_amino_acids),
    ("minuend","subtrahend")
)
for minuend in standard_amino_acids
    for subtrahend in standard_amino_acids
        aa_molecularvolume_diff_matrix[minuend, subtrahend] = amino_acid_difference(minuend,subtrahend,["molecularvolume"])
    end
end

#Unterschiedsmatrix unter Rücksichtsnahme der Isoelecttric
aa_isoelectric_diff_matrix = NamedArray(
    zeros(Float64,21,21),
    (standard_amino_acids, standard_amino_acids),
    ("minuend","subtrahend")
)
for minuend in standard_amino_acids
    for subtrahend in standard_amino_acids
        aa_isoelectric_diff_matrix[minuend, subtrahend] = amino_acid_difference(minuend,subtrahend,["isoelectric"])
    end
end

aa_diff_matrix
=#

#using Plots
#Zuordnen von Farben zu den Aminosäuren.
#Wichtig für spätere Visualisierungen
#TODO Prüfen ob das in anderes Skript/Datei gehört
"""
    amino_acid_colors

A vector of 21 distinct colors assigned to the 20 standard amino acids and the stop codon.

# Contents
- Each color is selected from the `:tab10` color palette.
- The order of colors corresponds to the order in [`standard_amino_acids`](@ref), with the last color assigned to the stop codon.

# Returns
- `Vector{Color}`: A vector of colors, one for each amino acid and the stop codon.

# Notes
- The colors are typically used for consistent visualization of amino acids in plots and figures.
- The color palette can be changed by modifying the palette argument.

# See also
[`standard_amino_acids`](@ref)
"""
amino_acid_colors = palette(:tab10, 21)

"""
    amino_acid_color_dict

A dictionary mapping each standard amino acid and the stop codon to a distinct color.

# Contents
- Keys: Amino acid objects from [`standard_amino_acids`](@ref)
- Values: Corresponding colors from [`amino_acid_colors`](@ref)

# Returns
- `Dict{AminoAcid, Color}`: A dictionary assigning a unique color to each amino acid and the stop codon.

# Notes
- Useful for consistent coloring of amino acids in visualizations and plots.
- The mapping order corresponds to the order in [`standard_amino_acids`](@ref).

# See also
[`standard_amino_acids`](@ref), [`amino_acid_colors`](@ref)
"""
amino_acid_color_dict = Dict(standard_amino_acids .=> amino_acid_colors)

#amino_acid_color_dict[AA_Term]
#values(amino_acid_color_dict)



#Trifonov-Reihenfolge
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
trifonov_order::Vector{Vector{AminoAcid}} = [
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
    random_aa_adding_order(; seed::Int = Nothing)

Returns a random order for the addition of amino acids.  
Generates a list of 20 vectors, each containing a single standard amino acid (`AminoAcid`), arranged in a shuffled order. If a seed is provided, the shuffle is reproducible.

# Arguments
- `seed::Int = Nothing`: *(optional)* Seed for the random number generator. If specified, the output order will be reproducible.

# Returns
- `Vector{Vector{AminoAcid}}`: A vector of length 20, where each element is a single-element vector containing a standard amino acid in random order.

# Example
```julia
order = random_aa_adding_order(seed=42)
println(order)
# Output: Vector of 20 single-element vectors, e.g. [[A], [G], [L], ...]

# Notes
- The global random number generator state is reset after the function call to ensure that subsequent random operations are not affected by the seed used in this function.
- standard_amino_acids is used as the source list for shuffling.

"""
function random_aa_adding_order(; seed::Int = Nothing)
    if seed !== Nothing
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

end #module AminoAcids
