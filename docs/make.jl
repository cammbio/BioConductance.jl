using Documenter
using GCATConductance   # ← Passe das ggf. an, falls dein Package anders heißt


makedocs(
    sitename="GCATConductance Dokumentation",  # ← Hier kannst du den Titel ändern
    modules=[GCATConductance, 
        GCATConductance.AminoAcidsForGCAT,
        GCATConductance.ConductanceForGCAT,
        GCATConductance.GcvisForGCAT,
        GCATConductance.GeneticCodesForGCAT,
        GCATConductance.GeneticAlgorithmForGCAT,
        GCATConductance.PunctMutationForGCAT,
        GCATConductance.MutationGraphsForGCAT
        ],  # ← Passe das ggf. an, falls dein Package anders heißt
    format=Documenter.HTML(),
    pages=[
        "Startseite" => "index.md",          # ← Das ist die docs/src/index.md
        "AminoAcidsForGCAT" => "aminoacids.md", # ← Hier kannst du weitere Seiten hinzufügen
        "ConductanceForGCAT" => "conductance.md",
        #"Dataprep" => "dataprep.md",
        "GcvisForGCAT" => "gcvis.md",
        "GeneticCodesForGCAT" => "genetic_codes.md",
        "GeneticAlgorithmForGCAT" => "genetic_algorithm.md",
        "PunctMutationForGCAT" => "punctMutation.md",
        "MutationGraphsForGCAT" => "mutation_graphs.md",
    ],
)