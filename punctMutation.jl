using DataFrames
using BioSequences
using BioSymbols
using NamedArrays
using Statistics
include("genetic_codes.jl")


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



rna_seq_1 = LongRNA{2}("GAA")
rna_seq_2 = LongRNA{2}("AAA")

#flag, mutation_position, from, to  = is_punct_mutation(rna_seq_1,rna_seq_2)

#flag
#mutation_position
#from
#to

normalized_weights = NamedArray(
    [
        0 0.6 0.6 0.6;
        0.6 0 0.6 0.6;
        0.6 0.6 0 0.6
        ; 0.6 0.6 0.6 0;;;
        0 0.6 0.6 0.6;
        0.6 0 0.6 0.6;
        0.6 0.6 0 0.6
        ; 0.6 0.6 0.6 0;;;
        0 1.3 2.6 1.3;
        1.3 0 1.3 2.6;
        2.6 1.3 0 1.3;
        1.3 2.6 1.3 0
    ],
    ([RNA_A, RNA_C, RNA_G, RNA_U], [RNA_A, RNA_C, RNA_G, RNA_U], [1, 2, 3]),
    ("from", "to", "position")
)


opt_evolalg_weights = NamedArray(
    [
    0 0.003 0.005 0.002
    0.003 0 0.003 0.006
    0.005 0.003 0 0.003
    0.002 0.006 0.003 0;;;
    0 0.003 0.005 0.002
    0.003 0 0.004 0.002
    0.005 0.004 0 0.003
    0.002 0.002 0.003 0;;;
    0 0.021 1.977 0.018
    0.021 0 0.012 15.925
    1.977 0.012 0 0.007
    0.018 15.925 0.007 0
    ],
    ([RNA_A, RNA_C, RNA_G, RNA_U], [RNA_A, RNA_C, RNA_G, RNA_U], [1, 2, 3]),
    ("from", "to", "position")
)


#


function get_punct_mutation_weight(;from::RNA, to::RNA, position::Int, weight_table::NamedArray)

    #println(weight_table[from, to, position])
    weight_table[from,to, position]
end

get_punct_mutation_weight(from=RNA_A, to= RNA_C, position=3, weight_table=opt_evolalg_weights)

#Warum funktioniert das nicht mit dem multiple dispatch? Könnte daran liegen weil, KEyword-Arguments
#function get_punct_mutation_weight(; from::Vector{RNA}, to::Vector{RNA}, position::Int, weight_table::NamedArray)

    #println(weight_table[from, to, position])
#    weight_table[from,to, position]
#end

#get_punct_mutation_weight.(from=[RNA_A, RNA_C, RNA_G], to = [RNA_A, RNA_C, RNA_G], position=3, weight_table= opt_evolalg_weights)
#get_punct_mutation_weight(from = RNA_A, to= RNA_A, position=3, weight_table = opt_evolalg_weights)


#=
Σ = [RNA_A, RNA_C, RNA_G, RNA_U]

rna_codon_list = [LongRNA{2}([a, b, c]) for a ∈ Σ for b ∈ Σ for c ∈ Σ]
#rna_codons = NamedArray(rna_codon_list, (rna_codon_list),)
rna_codons = NamedArray(rna_codon_list, (String.(rna_codon_list),))# ergibt das wirklich Sinn? ja weil sonst die berechnung vom sgc nicht funktioniert
                                                                    # benennung von zugriff über String oder andere berechnung vom sgc   
rna_codons["AAA"]

sgc = NamedArray(
    map(codon -> translate(codon, code=ncbi_trans_table[1], allow_ambiguous_codons=true, alternative_start=false)[1], rna_codon_list),
    (rna_codon_list,)
)
=#


function get_codons_of_amino_acid(;amino_acid::AminoAcid, aa_order::NamedArray=sgc.aa_order)
    names(aa_order,1)[aa_order .== amino_acid]

end

#get_codons_of_amino_acid(amino_acid=AA_Term)
#names(sgc,1)

#=
function get_codons_of_amino_acid(;amino_acid::AminoAcid, genetic_code::GeneticCode=sgc2)
    names(sgc2.gc,1)[genetic_code.gc .== amino_acid]

end
=#
#get_codons_of_amino_acid(amino_acid=AA_N)


function get_distance_of_codons(;codon_1::LongRNA{2}, codon_2::LongRNA{2}, weight_table::NamedArray=opt_evolalg_weights)

        #TODO Exception handling falls Codons verschieden lang
        codon_distance = 0
        for position in eachindex(codon_1)
            codon_distance = codon_distance + get_punct_mutation_weight(from = codon_1[position], to= codon_2[position], position = position, weight_table = weight_table)
        end
        codon_distance

end

#get_distance_of_codons(codon_1=LongRNA{2}("UUU"), codon_2 = LongRNA{2}("UAC"))

function get_distance_of_amino_acids(; aa_1::AminoAcid, aa_2::AminoAcid, weight_table::NamedArray=opt_evolalg_weights, aa_order::NamedArray=sgc.aa_order, dist_art = minimum, diff_between_same_aa_0 = true)

    aa_1_codons = get_codons_of_amino_acid(amino_acid = aa_1, aa_order = aa_order)
    aa_2_codons = get_codons_of_amino_acid(amino_acid = aa_2, aa_order = aa_order)

    distances = Float64[]

    for i in aa_1_codons
        for j in aa_2_codons
            #println("Distance between ",i, " and ", j," is: ", get_distance_of_codons(codon_1 = i, codon_2 = j, weight_table = weight_table))
            if aa_1 == aa_2 && diff_between_same_aa_0
                push!(distances,0)
            else
                push!(distances, get_distance_of_codons(codon_1 = i, codon_2 = j, weight_table = weight_table))
            end
        end
    end
    #println(distances)
    dist_art(distances)

end



#get_distance_of_amino_acids(aa_1 = AA_A, aa_2 = AA_W, weight_table = opt_evolalg_weights, dist_art = mean)


#=
aa_dist_matrix_cmax = NamedArray(
    zeros(20,20),
    ([alphabet(AminoAcid)...][1:20], [alphabet(AminoAcid)...][1:20]),
    ("from", "to"),
)


for aa_1 in names(aa_dist_matrix_cmax, 1)
    for aa_2 in names(aa_dist_matrix_cmax, 2)
        aa_dist_matrix_cmax[aa_1, aa_2] = get_distance_of_amino_acids(aa_1 = aa_1, aa_2 = aa_2, weight_table = opt_evolalg_weights, dist_art = maximum)
    end
end

aa_dist_matrix_cmax
#maximum(aa_dist_matrix_cmax)
#minimum(aa_dist_matrix_cmax)
#maximum(aa_dist_matrix_cmax) - minimum(aa_dist_matrix_cmax)

aa_dist_matrix_cmax = round.(((maximum(aa_dist_matrix_cmax) .- aa_dist_matrix_cmax)./(maximum(aa_dist_matrix_cmax) - minimum(aa_dist_matrix_cmax))), digits = 3)

aa_dist_matrix_cmin = NamedArray(
    zeros(20,20),
    ([alphabet(AminoAcid)...][1:20], [alphabet(AminoAcid)...][1:20]),
    ("from", "to"),
)


for aa_1 in names(aa_dist_matrix_cmin, 1)
    for aa_2 in names(aa_dist_matrix_cmin, 2)
        aa_dist_matrix_cmin[aa_1, aa_2] = get_distance_of_amino_acids(aa_1 = aa_1, aa_2 = aa_2, weight_table = opt_evolalg_weights, dist_art = minimum)
    end
end

aa_dist_matrix_cmin
aa_dist_matrix_cmin = round.(((maximum(aa_dist_matrix_cmin) .- aa_dist_matrix_cmin)./(maximum(aa_dist_matrix_cmin) - minimum(aa_dist_matrix_cmin))), digits = 3)


aa_dist_matrix_cavg = NamedArray(
    zeros(20,20),
    ([alphabet(AminoAcid)...][1:20], [alphabet(AminoAcid)...][1:20]),
    ("from", "to"),
)


for aa_1 in names(aa_dist_matrix_cavg, 1)
    for aa_2 in names(aa_dist_matrix_cavg, 2)
        aa_dist_matrix_cavg[aa_1, aa_2] = get_distance_of_amino_acids(aa_1 = aa_1, aa_2 = aa_2, weight_table = opt_evolalg_weights, dist_art = mean)
    end
end

aa_dist_matrix_cavg
aa_dist_matrix_cavg = round.(((maximum(aa_dist_matrix_cavg) .- aa_dist_matrix_cavg)./(maximum(aa_dist_matrix_cavg) - minimum(aa_dist_matrix_cavg))), digits = 3)
=#

#println("aa_dist_matrix_cmax")
#println(aa_dist_matrix_cmax)

#println("aa_dist_matrix_cavg")
#println(aa_dist_matrix_cavg)

#println("aa_dist_matrix_cmin")
#println(aa_dist_matrix_cmin)


#Das ist halt die Frage, wie geht man mit dem Unterschied zwischen gleichen Codons um? Rechnen wir die mit rein?
#aa_dist_matrix_cmax
#aa_dist_matrix_cavg
#aa_dist_matrix_cmin




