using Documenter
using GCATConductance,
    GCATConductance,
    GCATConductance.AminoAcids,
    GCATConductance.PointMutations,
    GCATConductance.GeneticCodes,
    GCATConductance.MutationGraphs,
    GCATConductance.Conductance,
    GCATConductance.GeneticAlgorithms,
    GCATConductance.Gcvis

# DocMeta.setdocmeta!(GCATConductance, :DocTestSetup, :(using GCATConductance); recursive=true)

makedocs(
    sitename="GCATConductance.jl",
    authors="Jean-Luc Busch, Markus Gumbel",
    modules=[
        GCATConductance,
        GCATConductance.AminoAcids,
        GCATConductance.PointMutations,
        GCATConductance.GeneticCodes,
        GCATConductance.MutationGraphs,
        GCATConductance.Conductance,
        GCATConductance.GeneticAlgorithms,
        GCATConductance.Gcvis
    ],
    format=Documenter.HTML(),
    pages=[
        "Overview" => "index.md",
        "GCATConductance.AminoAcids" => "aminoacids.md",
        "GCATConductance.GeneticCodes" => "genetic_codes.md",
        "GCATConductance.Conductance" => "conductance.md",
        "GCATConductance.Gcvis" => "gcvis.md",
        "GCATConductance.GeneticAlgorithms" => "genetic_algorithm.md",
        "GCATConductance.PointMutations" => "pointMutation.md",
        "GCATConductance.MutationGraphs" => "mutation_graphs.md",
    ]
)