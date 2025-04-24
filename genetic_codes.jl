using BioSequences
using BioSymbols
using NamedArrays


Σ = [RNA_A, RNA_C, RNA_G, RNA_U]

rna_codon_list = [LongRNA{2}([a, b, c]) for a ∈ Σ for b ∈ Σ for c ∈ Σ]
#rna_codons = NamedArray(rna_codon_list, (rna_codon_list),)
rna_codons = NamedArray(rna_codon_list, (String.(rna_codon_list),))# ergibt das wirklich Sinn? ja weil sonst die berechnung vom sgc nicht funktioniert
                                                                    # benennung von zugriff über String oder andere berechnung vom sgc   
#rna_codons["AAA"]
#=
sgc = NamedArray(
    map(codon -> translate(codon, code=ncbi_trans_table[1], allow_ambiguous_codons=true, alternative_start=false)[1], rna_codon_list),
    (rna_codon_list,),
    ("aminoacid",)
)
=#


mutable struct GeneticCode
    aa_order::NamedArray

    function GeneticCode(aa_order::Vector{AminoAcid})
        if length(aa_order) != 64
            error("aa_order needs length of 64")
        else 
            
            new(NamedArray(
                aa_order,
                (rna_codon_list,),
                ("aminoacid",)
                )
            )
        end
    end
end


gc_example=GeneticCode(fill(AA_A,64))

gc_example.aa_order

typeof(gc_example)

sgc = GeneticCode(map(codon -> translate(codon, code=ncbi_trans_table[1], allow_ambiguous_codons=true, alternative_start=false)[1], rna_codon_list))
#sgc2.gc


function add_new_aa_to_gc(genetic_code::GeneticCode, new_aa::AminoAcid, new_places::Vector{Bool})
    if length(new_places) != length(genetic_code.aa_order)
        error("new_places needs the same length like genetic_code.aa_order")
    end

    new_genetic_code = deepcopy(genetic_code)
    new_genetic_code.aa_order[new_places].=new_aa
    new_genetic_code

end


function add_new_aa_to_gc!(genetic_code::GeneticCode, aa_new::AminoAcid, aa_new_places::Vector{Bool})
    if length(aa_new_places) != length(genetic_code.aa_order)
        error("new_places needs the same length like genetic_code.aa_order")
    end

    genetic_code.aa_order[aa_new_places].=aa_new
    genetic_code.aa_order

end



#example_gc = GeneticCode(fill(AA_Term,64))
#example_gc.aa_order
#new_places=rand(Bool,64)
#new_places = [fill(true, 3); fill(false,60);fill(true,1)]
#add_new_aa_to_gc!(example_gc, AA_M,new_places)
#example_gc.aa_order


#example_gc.aa_order[new_places].=AA_M
#example_gc.aa_order
#new_places