using BioSequences
using BioSymbols
using NamedArrays
using Combinatorics



#TODO Maybe change to a constant
##Change to UCAG-Format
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

#Struct für einen Genetischen Code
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

#Globale Variable für den standard genetischen Code
sgc = GeneticCode(map(codon -> BioSequences.translate(codon, code=ncbi_trans_table[1], allow_ambiguous_codons=true, alternative_start=false)[1], rna_codon_list))

#=
#Funktion, welche eine Aminosäure zu einem genetischen Code hinzufügt
function add_new_aa_to_gc(genetic_code::GeneticCode, new_aa::AminoAcid, new_places::Vector{Bool})
    if length(new_places) != length(genetic_code.aa_order)
        error("new_places needs the same length like genetic_code.aa_order")
    end

    new_genetic_code = deepcopy(genetic_code)
    new_genetic_code.aa_order[new_places].=new_aa
    new_genetic_code

end

#Funktion, welche eine Aminosäure zu einem genetischen Code hinzufügt
function add_new_aa_to_gc!(genetic_code::GeneticCode, aa_new::AminoAcid, aa_new_places::Vector{Bool})
    if length(aa_new_places) != length(genetic_code.aa_order)
        error("new_places needs the same length like genetic_code.aa_order")
    end

    genetic_code.aa_order[aa_new_places].=aa_new
    genetic_code.aa_order

end
=#

#Funktion, welche eine Aminosäure zu einem genetischen Code hinzufügt
function add_new_aa_to_gc(genetic_code::GeneticCode, new_aa::Vector{AminoAcid}, new_places::Vector{Int})
    if length(new_places) != length(genetic_code.aa_order)
        error("new_places needs the same length like genetic_code.aa_order")
    end

    new_genetic_code = deepcopy(genetic_code)

    for i in 1:length(unique(new_places))-1
        new_genetic_code.aa_order[new_places.==i].=new_aa[i]
    end
    new_genetic_code

end

#Funktion, welche eine Aminosäure zu einem genetischen Code hinzufügt
function add_new_aa_to_gc!(genetic_code::GeneticCode, aa_new::Vector{AminoAcid}, aa_new_places::Vector{Int})
    if length(aa_new_places) != length(genetic_code.aa_order)
        error("new_places needs the same length like genetic_code.aa_order")
    end

    for i in 1:length(unique(aa_new))-1
        genetic_code.aa_order[aa_new_places.==i].=aa_new[i]
    end

    genetic_code.aa_order

end


#Folgender Abschnitt berechnet die Isomorphien des Standgardgenetischen Codes unter berücksichtigung von Basensymboltauschen und Positionstauschen

Σ_permutations = permutations(Σ)

isomorph_info = []

isomorph_rna_codon_list = []
for perm in Σ_permutations
    base_isomorphie = [LongRNA{2}([a, b, c]) for a ∈ perm for b ∈ perm for c ∈ perm]
    #println(perm)
    for pos_perm in permutations([1,2,3])
        #println(pos_perm)
        pos_isomorphie = map(x->x[pos_perm], base_isomorphie)
        #println(pos_isomorphie)
        push!(isomorph_rna_codon_list, pos_isomorphie)
        push!(isomorph_info, (perm, pos_perm))
    end

    #println(typeof(base_isomorphie))
    #push!(isomorph_rna_codon_list, base_isomorphie)
    #println(isomorphie)

   

end

isomorph_info


isomorph_rna_codon_list
#typeof(isomorph_rna_codon_list)
unique!(isomorph_rna_codon_list)

isomorph_rna_codon_list_idx = sortperm.(isomorph_rna_codon_list)
unique!(isomorph_rna_codon_list_idx)


isomorph_sgc_list::Vector{GeneticCode} = [] 

for i in isomorph_rna_codon_list_idx
    #println(i)
    isomorph_sgc = GeneticCode(map(codon -> BioSequences.translate(codon, code=ncbi_trans_table[1], allow_ambiguous_codons=true, alternative_start=false)[1], rna_codon_list)[i])
    push!(isomorph_sgc_list, isomorph_sgc)
    #println(isomorph_sgc)

end
#=
for i in eachindex(isomorph_rna_codon_list)
    isomorph_sgc = GeneticCode(map(codon -> BioSequences.translate(codon, code=ncbi_trans_table[1], allow_ambiguous_codons=true, alternative_start=false)[1], isomorph_rna_codon_list[i]))
    #println(isomorph_sgc)
    push!(isomorph_sgc_list, isomorph_sgc)
end
=#

#isomorph_sgc_list
#unique([isomorph_sgc_list[1], isomorph_sgc_list[1], isomorph_sgc_list[3]])
unique!(isomorph_sgc_list)





#map(codon -> BioSequences.translate(codon, code=ncbi_trans_table[1], allow_ambiguous_codons=true, alternative_start=false)[1], isomorph_rna_codon_list[1])
#sgc
#length(intersect([RNA_A,RNA_B],[RNA_A, RNA_D, RNA_A]))
#findall(x->x==AA_Term,sgc.aa_order)


#Methode, welche die Abweichung eines Genetischen Codes zu einem sgc berechnet
function sgc_accordance(gc::GeneticCode, sgc::GeneticCode=sgc)

    used_aa = unique(gc.aa_order)
    #println("Used aa: $used_aa")
    errors_overall = 0
    for aa in used_aa
        gc_idx = findall(x->x==aa, gc.aa_order)
        #println("gc_idx: $gc_idx")
        sgc_idx = findall(x->x==aa, sgc.aa_order) 
        #println("sgc_idx: $sgc_idx")   
        matches = length(intersect(gc_idx,sgc_idx))
        #println("matches: $matches")
        errors = (abs(length(sgc_idx) - matches))
        #println("Errors: $errors")
        errors_overall = errors_overall+errors
    end

    #println("Errors overall: $errors_overall")
    errors_overall
end

#gc_test = GeneticCode(pushfirst!(fill(AA_Term,63),AA_Term))
#sgc_accordance(gc_test, sgc)

#Methode, welche den minimalen Abstand, zu isomorphen Standard genetischen Codes zurückgibt
function isomorph_sgc_accordance(gc::GeneticCode, isomorph_list::Vector{GeneticCode}=isomorph_sgc_list)

    minimum(map(sgc->sgc_accordance(gc,sgc),isomorph_sgc_list))

end


#maximum(map(i->isomorph_sgc_accordance(isomorph_sgc_list[i]), 1:144))

#sgc.aa_order


#Methode welche die Degeneration eines genetischen Codes zum einem Standard-Genetischen Code ausrechnet
#Folgende Sachen werden zurückgegeben. Anzahl der Felder des gesamten genetischen Codes, die unterberücksichtigung der degeneration korrekt sind, 
#anzahl der Felder des gesamten genetischen Codes, die unter berücksichtigung der degeneartion falsch sind.
#Anzahl Aminosäuren, die genauso häufig vorkommen, wie im SGC
#Aminosäuren, die die genauso häufig im genetischen Code vorkommen wie im SGC
#Anzahl Aminosäuren, die nicht genauso häufig vorkommen, wie im SGC
#Aminosäuren, die nicht genauso häufig vorkommen, wie im SGC
function degeneration_accordance(gc::GeneticCode, sgc::GeneticCode=sgc)
    
    aa_with_same_degeneration::Vector{AminoAcid} = []
    aa_with_different_degeneration::Vector{AminoAcid} = []
    
    correct_fields_degeneration = 0
    


    for aa in unique(sgc.aa_order)
        deg_aa_sgc = sum(sgc.aa_order.==aa)
        deg_aa_gc = sum(gc.aa_order.==aa)

        correct_fields_degeneration = correct_fields_degeneration + min(deg_aa_gc, deg_aa_sgc)        

        diff_deg_aa = abs(deg_aa_sgc - deg_aa_gc)
        #diff_deg_aa = deg_aa_sgc - deg_aa_gc
        
        

        if diff_deg_aa == 0
            push!(aa_with_same_degeneration, aa)
            #correct_fields_degeneration = correct_fields_degeneration + deg_aa_gc
        else
            push!(aa_with_different_degeneration, aa)
        end
        #println("SGC Aminoasäure  ",aa,": ", deg_aa_sgc)
        #println("GC Aminoasäure ",aa,": ", deg_aa_gc)
        #println("Differenz: ", diff_deg_aa)


    end

    wrong_fields_degeneration = 64 -correct_fields_degeneration

    #println(aa_with_same_degeneration)
    #println(aa_with_different_degeneration)
    #println("Korrekte Felder nach Degeneartion:" ,correct_fields_degeneration)
    #println("Falsche Felder nach Degeneration:", wrong_fields_degeneration)

    aa_with_same_degeneration, length(aa_with_same_degeneration), aa_with_different_degeneration, length(aa_with_different_degeneration),correct_fields_degeneration, wrong_fields_degeneration

end