using Documenter
using BioConductance,
    BioConductance,
    BioConductance.AminoAcids,
    BioConductance.PointMutations,
    BioConductance.GeneticCodes,
    BioConductance.MutationGraphs,
    BioConductance.Conductance,
    BioConductance.GeneticAlgorithms,
    BioConductance.Gcvis

# DocMeta.setdocmeta!(BioConductance, :DocTestSetup, :(using BioConductance); recursive=true)

makedocs(
    sitename="BioConductance.jl",
    authors="Jean-Luc Busch, Markus Gumbel",
    modules=[
        BioConductance,
        BioConductance.AminoAcids,
        BioConductance.PointMutations,
        BioConductance.GeneticCodes,
        BioConductance.MutationGraphs,
        BioConductance.Conductance,
        BioConductance.GeneticAlgorithms,
        BioConductance.Optimizer,
        BioConductance.Gcvis
    ],
    format=Documenter.HTML(),
    pages=[
        "Overview" => "index.md",
        "BioConductance.AminoAcids" => "aminoacids.md",
        "BioConductance.GeneticCodes" => "genetic_codes.md",
        "BioConductance.Conductance" => "conductance.md",
        "BioConductance.Gcvis" => "gcvis.md",
        "BioConductance.GeneticAlgorithms" => "genetic_algorithm.md",
        "BioConductance.Optimizer" => "optimizer.md",
        "BioConductance.PointMutations" => "pointMutation.md",
        "BioConductance.MutationGraphs" => "mutation_graphs.md",
    ]
)