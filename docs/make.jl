using Documenter
using GCATConductance   # ← Passe das ggf. an, falls dein Package anders heißt


makedocs(
    sitename="GCATConductance Dokumentation",  # ← Hier kannst du den Titel ändern
    modules=[GCATConductance, 
        GCATConductance.AminoAcids,
        GCATConductance.Conductance,
        GCATConductance.Gcvis,
        GCATConductance.GeneticCodes,
        GCATConductance.GeneticAlgorithms,
        GCATConductance.PointMutations,
        GCATConductance.MutationGraphs
        ],  # ← Passe das ggf. an, falls dein Package anders heißt
    format=Documenter.HTML(),
    pages=[
        "Startseite" => "index.md",          # ← Das ist die docs/src/index.md
        "AminoAcids" => "aminoacids.md", # ← Hier kannst du weitere Seiten hinzufügen
        "Conductance" => "conductance.md",
        #"Dataprep" => "dataprep.md",
        "Gcvis" => "gcvis.md",
        "GeneticCodes" => "genetic_codes.md",
        "GeneticAlgorithms" => "genetic_algorithm.md",
        "PointMutations" => "punctMutation.md",
        "MutationGraphs" => "mutation_graphs.md",
    ],
)