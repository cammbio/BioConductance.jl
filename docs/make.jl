using Documenter
using BioConductance,
    BioConductance,
    BioConductance.AminoAcids,
    BioConductance.PointMutations,
    BioConductance.GeneticCodes,
    BioConductance.MutationGraphs,
    BioConductance.Conductance,
    BioConductance.GeneticAlgorithms,
    BioConductance.Visualization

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
        BioConductance.Visualization
    ],
    # Pretty URLs (aminoacids/ instead of aminoacids.html) only work when served
    # by a web server; disable them for local builds opened via file://.
    format=Documenter.HTML(prettyurls=get(ENV, "CI", nothing) == "true"),
    pages=[
        "Overview" => "index.md",
        "BioConductance" => "BioConductance.md",
        "BioConductance.AminoAcids" => "aminoacids.md",
        "BioConductance.GeneticCodes" => "genetic_codes.md",
        "BioConductance.Conductance" => "conductance.md",
        "BioConductance.Visualization" => "gcvis.md",
        "BioConductance.GeneticAlgorithms" => "genetic_algorithm.md",
        "BioConductance.Optimizer" => "optimizer.md",
        "BioConductance.PointMutations" => "pointMutation.md",
        "BioConductance.MutationGraphs" => "mutation_graphs.md",
    ]
)

deploydocs(
    repo="github.com/cammbio/BioConductance.jl.git",
    # devbranch="main",
    push_preview=true, # false
)
