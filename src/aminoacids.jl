#=
using BioSequences
using BioSymbols
using NamedArrays
using Plots
using StatsBase
=#

module AminoAcidsForGCAT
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
    difference = 0

    for c in characteristics
        difference =
            difference + abs(
                amino_acid_characteristic_values[aa_1, c] -
                amino_acid_characteristic_values[aa_2, c],
            )
    end
    #println(difference)
    difference

end

struct AminoacidDiffMatrix
    chemical_characteristics::Vector{String}
    chemical_values::NamedArray
    diff_matrix::NamedArray

end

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
amino_acid_colors = palette(:tab10, 21)
amino_acid_color_dict = Dict(standard_amino_acids .=> amino_acid_colors)

#amino_acid_color_dict[AA_Term]
#values(amino_acid_color_dict)



#Trifonov-Reihenfolge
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

end #module AminoAcidsForGCAT
