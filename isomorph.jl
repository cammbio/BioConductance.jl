
using Combinatorics
using BioSymbols
using BioSequences
include("genetic_codes.jl")

Σ = [RNA_A, RNA_C, RNA_G, RNA_U]
rna_codon_list = [LongRNA{2}([a, b, c]) for a ∈ Σ for b ∈ Σ for c ∈ Σ]
#sort(rna_codon_list)
#sortperm(rna_codon_list)

Σ_permutations = permutations(Σ)

isomorph_rna_codon_list = []
for perm in Σ_permutations
    base_isomorphie = [LongRNA{2}([a, b, c]) for a ∈ perm for b ∈ perm for c ∈ perm]

    for pos_perm in permutations([1,2,3])
        #println(pos_perm)
        pos_isomorphie = map(x->x[pos_perm], base_isomorphie)
        #println(pos_isomorphie)
        push!(isomorph_rna_codon_list, pos_isomorphie)
    end

    #println(typeof(base_isomorphie))
    #push!(isomorph_rna_codon_list, base_isomorphie)
    #println(isomorphie)

end


isomorph_rna_codon_list
#typeof(isomorph_rna_codon_list)
unique!(isomorph_rna_codon_list)

#Ich glaube ich brauch das nicht?!
#Doch ich brauch das
isomorph_rna_codon_list_idx = sortperm.(isomorph_rna_codon_list)
unique!(isomorph_rna_codon_list_idx)


isomorph_sgc_list::Vector{GeneticCode} = []
for i in isomorph_rna_codon_list_idx
    #println(i)

    isomorph_sgc = GeneticCode(map(codon -> BioSequences.translate(codon, code=ncbi_trans_table[1], allow_ambiguous_codons=true, alternative_start=false)[1], rna_codon_list)[i])
    push!(isomorph_sgc_list, isomorph_sgc)
    #println(isomorph_sgc)

end

#isomorph_sgc = map(codon -> BioSequences.translate(codon, code=ncbi_trans_table[1], allow_ambiguous_codons=true, alternative_start=false)[1], rna_codon_list)


#=
for i in eachindex(isomorph_rna_codon_list)
    isomorph_sgc = GeneticCode(map(codon -> BioSequences.translate(codon, code=ncbi_trans_table[1], allow_ambiguous_codons=true, alternative_start=false)[1], isomorph_rna_codon_list[i]))
    #println(isomorph_sgc)
    push!(isomorph_sgc_list, isomorph_sgc)
end
=#


#isomorph_rna_codon_list_idx[1:3]
#isomorph_sgc_list
#isomorph_sgc_list[2].aa_order[LongRNA{2}([RNA_U,RNA_U,RNA_G])]
#unique([isomorph_sgc_list[1], isomorph_sgc_list[1], isomorph_sgc_list[3]])
unique!(isomorph_sgc_list)


#map(codon -> BioSequences.translate(codon, code=ncbi_trans_table[1], allow_ambiguous_codons=true, alternative_start=false)[1], isomorph_rna_codon_list[1])
#sgc
#length(intersect([RNA_A,RNA_B],[RNA_A, RNA_D, RNA_A]))
#findall(x->x==AA_Term,sgc.aa_order)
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


function isomorph_sgc_accordance(gc::GeneticCode, isomorph_list::Vector{GeneticCode}=isomorph_sgc_list)

    minimum(map(sgc->sgc_accordance(gc,sgc),isomorph_sgc_list))
end

isomorph_sgc_accordance(isomorph_sgc_list[12])


isomorph_sgc_list

