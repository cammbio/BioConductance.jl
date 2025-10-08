#using GeometryBasics
#using Graphs
#using GraphMakie
#using GLMakie
#using Plots
#using GraphRecipes
#using PlotlyJS
#include("genetic_codes.jl")
#include("aminoacids.jl")
#include("mutation_graph.jl")

# Erstelle einen Graphen mit 4 Knoten
#g = SimpleGraph(64)

# Füge einige Kanten hinzu
#add_edge!(g, 1, 2)
#add_edge!(g, 2, 3)
#add_edge!(g, 3, 4)
#add_edge!(g, 4, 1)

# Definiere ein benutzerdefiniertes Layout
#custom_layout = [Point(0.0, 0.5),  # Position von Knoten 1
#Point(1.0, 0.0),  # Position von Knoten 2
#Point(1.0, 1.0),  # Position von Knoten 3
#Point(0.5, 1.0)]  # Position von Knoten 4

# Plotten des Graphen mit dem benutzerdefinierten Layout
#GraphMakie.graphplot(g, layout=custom_layout)

# Zeige den Plot
#current_figure()

#=
function genetic_code_visualisation(gc::GeneticCode = sgc)

    gc_layout = [Point(col, row) for row in 16:-1:1 for col in 1:4]

    node_sizes = Observable(fill(40, 64))

    f, ax, p = GraphMakie.graphplot(punct_mutation_ground_graph,
        layout=gc_layout,
        ilabels=rna_codon_list,
        markerstrokecolor=fill(:red, 64),
        #markerstrokewidth = 15,
        ilabels_color=fill(:black, 64),
        node_color=[amino_acid_color_dict[aa] for aa in gc.aa_order],
        edge_color=fill(:white, ne(punct_mutation_ground_graph)),
        #nodestrokecolor = fill(:red, ne(punct_mutation_ground_graph)),
        #elabels = ["$i" for i in 1 :ne(punct_mutation_ground_graph)],
        markersize=node_sizes,
        markerstrokestyle=:dot,)

    #adjacency_matrix(punct_mutation_ground_graph)



    #[amino_acid_color_dict[aa] for aa in sgc.aa_order]
    hidespines!(ax)
    hidedecorations!(ax)
    #ax.aspect = DataAspect()
    ax.title = "Genetic Code"
    ax.xzoomlock = true
    ax.yzoomlock = true

    #current_figure()
    legend_elements = [PolyElement(color=aa_color) for aa_color in amino_acid_colors]

    #amino_acid_colors


    Legend(f[1, 2],
        legend_elements,
        amino_acid_names,
        patchsize=(35, 35), rowgap=10
    )

    #current_figure()





    function node_click_action(idx, args...)
        #println(idx)
        #println(args)
        #p.node_color[][idx] = rand(RGB)
        #println(p.node_color[])
        #println("Change color")
        #p.node_color[] = p.node_color[] 
        #sizes = copy(p.node_sizes[])
        sizes = copy(node_sizes[])
        sizes = fill(30, 64)

        #println(sizes[idx])
        #=
        if sizes[idx] != 40
            sizes[idx] = 40
        elseif sizes[idx] == 40
            sizes[idx] = 50
        end
        =#

        amino_acid_set_nodes = findall(v -> v == p.node_color[][idx], p.node_color[])


        ilabels_color = fill(:black, 64)
        ilabels_color[amino_acid_set_nodes] .= :red
        p.ilabels_color[] = ilabels_color


        #sizes[idx] = 50    
        #nachbarn = neighbors(p[1][], idx)
        #println(nachbarn)
        #sizes[nachbarn] .= 50

        #println(amino_acid_set_nodes)

        sizes[idx] = 50
        amino_acid_set_nodes_neighbors = [neighbors(p[1][], node) for node in amino_acid_set_nodes]
        #println(amino_acid_set_nodes_neighbors)
        for neighbors in amino_acid_set_nodes_neighbors
            for node in neighbors
                sizes[node] = 50
            end
        end

        #sizes[amino_acid_set_nodes_neighbors] .= 50

        #sizes[idx] = sizes[idx] == 10.0 ? 20.0 : 10.0  # Toggle size
        p.node_size[] = sizes
        node_sizes[] = sizes
        #println(node_sizes)
        #println("change sizes")

    end
    nclick = NodeClickHandler(node_click_action)
    register_interaction!(ax, :nodeclick, nclick)

    current_figure()


end
=#

#=
using PlotlyJS
using BioSymbols
using BioSequences
include("aminoacids.jl")
include("genetic_codes.jl")


function genetic_code_visualisation(gc::GeneticCode=sgc)


    # X- und Y-Werte definieren
    x = 1:4  # Werte für die X-Achse
    y = 1:16 # Werte für die Y-Achse

    # Datenmatrix (16 Zeilen, 4 Spalten) mit Kategorien von 1 bis 4
    #data = rand(1:4, 16, 4)  # Zufällige ganzzahlige Daten von 1 bis 4 (Kategorien)
    #data = reverse(data, dims=1)

    #sgc/gc-Daten präperieren

    amino_acid_to_number_for_vis_dict = Dict(zip(standard_amino_acids, collect(1:21)))
    Σ_UCAG = [RNA_U, RNA_C, RNA_A, RNA_G]

    rna_codon_list_UCAG = [LongRNA{2}([a, b, c]) for a ∈ Σ_UCAG for b ∈ Σ_UCAG for c ∈ Σ_UCAG]
    rna_codon_UCAG_matrix = reshape(rna_codon_list_UCAG, 4, 16)

    rna_codon_U_block = rna_codon_UCAG_matrix[1:4, 1:4]
    rna_codon_C_block = rna_codon_UCAG_matrix[1:4, 5:8]
    rna_codon_A_block = rna_codon_UCAG_matrix[1:4, 9:12]
    rna_codon_G_block = rna_codon_UCAG_matrix[1:4, 13:16]

    rna_codon_UCAG_matrix = cat(dims=1, rna_codon_U_block, rna_codon_C_block, rna_codon_A_block, rna_codon_G_block)


    #rna_codon_UCAG_matrix

    reverse!(rna_codon_UCAG_matrix, dims=1)

    #rna_codon_list_UCAG_matrix'

    #reshape(rna_codon_list_UCAG_matrix,16,4)

    #rna_codon_list_UCAG

    gc_ucag_aa_matrix = map(codon -> gc.aa_order[codon], rna_codon_UCAG_matrix)
    #reshape(sgc_ucag,4,16)

    gc_ucag_amino_acid_in_numerical_matrix = [amino_acid_to_number_for_vis_dict[aa] for aa in gc_ucag_aa_matrix]



    #sgc/gc-Farbskale vorbereiten
    #amino_acid_colors
    #collect(0:1/20:1)
    gc_colorscale = [[x, y] for (x, y) in zip(collect(0:1/20:1), amino_acid_colors)]
    #sgc_colorscale[1]


    # Neue Beschriftungen für die Achsen
    y_labels_left = ["G", "G", "G", "G", "A", "A", "A", "A", "C", "C", "C", "C", "U", "U", "U", "U"]  # Linke Y-Achse
    y_labels_right = ["G", "A", "C", "U", "G", "A", "C", "U", "G", "A", "C", "U", "G", "A", "C", "U"]  # Rechte Y-Achse
    x_labels = ["U", "C", "A", "G"]  # X-Achse


    # Heatmap erstellen
    hm = PlotlyJS.heatmap(
        x=x,
        y=y,
        #z=data,
        #colorscale=colorscale,  # Kategoriale Colorscale
        z=gc_ucag_amino_acid_in_numerical_matrix,
        colorscale=gc_colorscale,
        #colorbar=attr(title="Kategorien")  # Farblegende für Kategorien hinzufügen
        showscale=false,
        hoverinfo="none"
    )

    # Unsichtbare Dummy-Trace für die zweite Y-Achse
    dummy_trace = PlotlyJS.scatter(
        x=[NaN],  # Platzhalterwert
        y=[NaN],  # Platzhalterwert
        mode="markers",  # Dummy-Plot ohne Linien
        yaxis="y2",  # Verknüpfung mit der zweiten Y-Achse
        marker=attr(color="rgba(0,0,0,0)")  # Unsichtbarer Marker
    )

    # Annotationen erstellen
    annotations = []
    for i in 1:length(y)  # Schleife über die Y-Werte
        for j in 1:length(x)  # Schleife über die X-Werte
            push!(annotations, attr(
                x=x[j],  # X-Position
                y=y[i],  # Y-Position
                text=string(rna_codon_UCAG_matrix[i, j], ": (", gc_ucag_aa_matrix[i, j], ")"),
                showarrow=false,  # Keine Pfeile
                font=attr(size=12, color="white"),  # Weiße Schrift
                align="center"  # Zentrierte Position der Annotation
            ))
        end
    end

    # Layout mit synchronisierten Y-Achsen und sichtbaren Annotationen
    layout = Layout(
        annotations=annotations,  # Annotationen hinzufügen
        yaxis=attr(
            title="Erste Base im Codon",  # Titel der linken Achse
            tickvals=1:16,         # Werte von 1 bis 16 (Positionen)
            ticktext=y_labels_left,# Neue Beschriftungen für die linke Achse
            tickmode="array",      # Array-Modus
            range=[0, 17],         # Wertebereich synchronisieren
            side="left",           # Platzierung der Achse links
            showgrid=true          # Gitterlinien aktivieren
        ),
        yaxis2=attr(
            title="Dritte Base im Codon",# Titel der rechten Achse
            tickvals=1:16,         # Werte von 1 bis 16 (Positionen)
            ticktext=y_labels_right,# Neue Beschriftungen für die rechte Achse
            tickmode="array",      # Array-Modus
            range=[0, 17],         # **Wertebereich synchronisieren**
            overlaying="y",        # Überlagerung der linken Y-Achse
            side="right",          # Platzierung der Achse rechts
            showgrid=false         # Keine Gitterlinien für die rechte Achse
        ),
        xaxis=attr(
            title="Zweite Base im Codon",       # Titel der X-Achse
            tickvals=1:4,          # Werte von 1 bis 4
            ticktext=x_labels,
            side="top"      # Neue Beschriftungen für die X-Achse
        ), margin=attr(
            l=80,   # Platz links
            r=80,   # Platz rechts
            t=100,  # Platz oben
            b=100   # Platz unten
        ))

    # Plotten mit Dummy-Trace und Heatmap
    p = PlotlyJS.plot([hm, dummy_trace], layout)
    #PlotlyJS.savefig(p, "sgcvis_example.png")

end

#genetic_code_visualisation(isomorph_sgc_list[1])
=#

module GcvisForGCAT
export genetic_code_visualisation,
    top_visualisations, comparison_scatter_plot, course_of_evolution_line_plot
using Plots
using PlotlyJS
using BioSymbols
using BioSequences
using DataFrames
import PlotlyKaleido

#include("aminoacids.jl")
using ..AminoAcidsForGCAT
#include("genetic_codes.jl")
using ..GeneticCodesForGCAT
using DataFrames
import PlotlyKaleido

#include("aminoacids.jl")
#using ..AminoAcidsForGCAT
#include("genetic_codes.jl")
#using ..GeneticCodesForGCAT

#function genetic_code_visualisation(gc::GeneticCode = GeneticCodesForGCAT.sgc; isomorphie = isomorph_info[1])
"""
    genetic_code_visualisation(
        gc = GeneticCodesForGCAT.sgc;
        titletext = "",
        display_in_jupyternotebook = false,
    ) -> PlotlyJS.Plot

Generates a color-coded heatmap visualization of a genetic code, showing the mapping from codons to amino acids in UCAG order.

# Arguments
- `gc`: The genetic code object to visualize (default: the standard genetic code `GeneticCodesForGCAT.sgc`).
- `titletext`: (Optional) Title string for the plot.
- `display_in_jupyternotebook::Bool = false`: If `true`, saves and displays the plot as a PNG image in a Jupyter notebook; otherwise, returns the PlotlyJS plot object.

# Returns
- `PlotlyJS.Plot`: The plot object for the codon-to-amino acid mapping heatmap (unless `display_in_jupyternotebook` is `true`).

# Description
- Codons are arranged in UCAG order and mapped to their corresponding amino acids.
- Each amino acid is represented by a distinct color according to [`amino_acid_colors`](@ref).
- Cell annotations indicate both the codon and its corresponding amino acid.
- The axes label the positions of the first, second, and third bases in the codon sequence.

# Notes
- If `display_in_jupyternotebook` is `true`, the plot is saved as `"codon_table.png"` and displayed in the notebook.
- By default, no color scale legend is shown in the plot.
- Designed for use with PlotlyJS and PlotlyKaleido.

# See also
[`amino_acid_colors`](@ref), [`GeneticCodesForGCAT.sgc`](@ref)
"""
function genetic_code_visualisation(
    gc = GeneticCodesForGCAT.sgc;
    #show_isomorphie = true,
    #isomorphie = GeneticCodesForGCAT.isomorph_info[1],
    titletext = "",
    display_in_jupyternotebook = false,
)
    #println(isomorphie)
    #println(isomorphie[1])
    #println(isomorphie[2])
    # Map amino acids to numbers
    amino_acid_to_number_for_vis_dict =
        Dict(zip(AminoAcidsForGCAT.standard_amino_acids, collect(1:21)))
    Σ_UCAG = [RNA_U, RNA_C, RNA_A, RNA_G]

    # Generate codons in UCAG order
    rna_codon_list_UCAG =
        [LongRNA{2}([a, b, c]) for a ∈ Σ_UCAG for b ∈ Σ_UCAG for c ∈ Σ_UCAG]
    rna_codon_UCAG_matrix = reshape(rna_codon_list_UCAG, 4, 16)

    # Reorder blocks for U, C, A, G
    rna_codon_U_block = rna_codon_UCAG_matrix[1:4, 1:4]
    rna_codon_C_block = rna_codon_UCAG_matrix[1:4, 5:8]
    rna_codon_A_block = rna_codon_UCAG_matrix[1:4, 9:12]
    rna_codon_G_block = rna_codon_UCAG_matrix[1:4, 13:16]
    rna_codon_UCAG_matrix = cat(
        dims = 1,
        rna_codon_U_block,
        rna_codon_C_block,
        rna_codon_A_block,
        rna_codon_G_block,
    )
    reverse!(rna_codon_UCAG_matrix, dims = 1)

    # Map codons to amino acids
    gc_ucag_aa_matrix = map(codon -> gc.aa_order[codon], rna_codon_UCAG_matrix)
    gc_ucag_amino_acid_in_numerical_matrix =
        [amino_acid_to_number_for_vis_dict[aa] for aa in gc_ucag_aa_matrix]

    # Colorscale
    gc_colorscale =
        [[x, y] for (x, y) in zip(collect(0:(1/20):1), AminoAcidsForGCAT.amino_acid_colors)]

    # Labels
    y_labels_left =
        ["G", "G", "G", "G", "A", "A", "A", "A", "C", "C", "C", "C", "U", "U", "U", "U"]
    y_labels_right =
        ["G", "A", "C", "U", "G", "A", "C", "U", "G", "A", "C", "U", "G", "A", "C", "U"]
    x_labels = ["U", "C", "A", "G"]

    # Heatmap
    hm = PlotlyJS.heatmap(
        x = 1:4,
        y = 1:16,
        z = gc_ucag_amino_acid_in_numerical_matrix,
        colorscale = gc_colorscale,
        showscale = false,
        hoverinfo = "none",
    )

    # Dummy trace for secondary axis
    dummy_trace = PlotlyJS.scatter(
        x = [NaN],
        y = [NaN],
        mode = "markers",
        yaxis = "y2",
        marker = attr(color = "rgba(0,0,0,0)"),
    )

    # Annotations
    annotations = []
    for i = 1:16, j = 1:4
        push!(
            annotations,
            attr(
                x = j,
                y = i,
                text = string(
                    rna_codon_UCAG_matrix[i, j],
                    ": (",
                    gc_ucag_aa_matrix[i, j],
                    ")",
                ),
                showarrow = false,
                font = attr(size = 12, color = "white"),
                align = "center",
            ),
        )
    end







    titlestring = titletext

    #=
    if show_isomorphie == true


    titlestring = string(
        "Base: A -> ",
        isomorphie[1][1],
        ", C -> ",
        isomorphie[1][2],
        ", G -> ",
        isomorphie[1][3],
        ", U -> ",
        isomorphie[1][4],
        "; Position: 1 -> ",
        isomorphie[2][1],
        ", 2 -> ",
        isomorphie[2][2],
        ", 3 -> ",
        isomorphie[2][3],
    )
    #println(titlestring)
    end
    =#



    # Layout
    layout = Layout(
        annotations = annotations,
        title = titlestring,
        yaxis = attr(
            title = "First base in codon",
            tickvals = 1:16,
            ticktext = y_labels_left,
            tickmode = "array",
            range = [0, 17],
            side = "left",
            showgrid = true,
        ),
        yaxis2 = attr(
            title = "Third base in codon",
            tickvals = 1:16,
            ticktext = y_labels_right,
            tickmode = "array",
            range = [0, 17],
            overlaying = "y",
            side = "right",
            showgrid = false,
        ),
        xaxis = attr(
            title = "Second base in codon",
            tickvals = 1:4,
            ticktext = x_labels,
            side = "top",
        ),
        margin = attr(l = 80, r = 80, t = 100, b = 100),
    )

    # Return plot object instead of displaying immediately

    p = PlotlyJS.plot([hm, dummy_trace], layout)

    if display_in_jupyternotebook
        #savefig(p, "codon_table.png")
        PlotlyKaleido.savefig(p, "codon_table.png")
        display("image/png", read("codon_table.png"))

        return Nothing
    else

        return p
    end
end

#genetic_code_visualisation(sgc, isomorphie = isomorph_info[7])

#=
function top_visualisations(
    df::DataFrame,
    col::Symbol = :fitness;
    top_n::Int = 10,
    rev::Bool = true,
    titletext ::String= "",
    display_in_jupyternotebook ::Bool = false
    )
    sorted_df = sort(df, col, rev = rev)
    first_n = sorted_df[1:top_n, :]
    plots = []
    i=1
    for row in eachrow(first_n)
        gc = row[:genetic_code]
        p = genetic_code_visualisation(
            gc;
            titletext = string(titletext, ", Place $i: ", row[col]),
            display_in_jupyternotebook = display_in_jupyternotebook,
        )
        if !display_in_jupyternotebook
            push!(plots, p)
        end
        i += 1
    end
    if !display_in_jupyternotebook
        return plots
    else
        return Nothing
    end

end



function comparison_scatter_plot(df::DataFrame, x_col::Symbol, y_col::Symbol; xlabel::String = "", ylabel::String = "", title::String = "")
    # Check if the columns exist in the DataFrame
    if x_col in names(df) == false 
        throw(ArgumentError("Column does not exist in DataFrame"))
    elseif y_col in names(df) == false 
        throw(ArgumentError("Column does not exist in DataFrame"))
    end

    # Set default labels if none are provided
    xlabel = isempty(xlabel) ? string(x_col) : xlabel
    ylabel = isempty(ylabel) ? string(y_col) : ylabel

    # Set default title if none is provided
    title = isempty(title) ? "Scatter-Plot: $(string(x_col)) vs $(string(y_col))" : title

    # Extract data from the DataFrame
    x_data = df[!, x_col]
    y_data = df[!, y_col]

    # Check if the values are integers and adjust axis labels
    xticks = typeof(x_data[1]) <: Integer ? collect(unique(x_data)) : :auto
    yticks = typeof(y_data[1]) <: Integer ? collect(unique(y_data)) : :auto

    # Create the scatter plot with title
    Plots.scatter(x_data, y_data, xlabel=xlabel, ylabel=ylabel, title=title, xticks=xticks, yticks=yticks, legend = false)
end
=#


"""
    top_visualisations(
        df::DataFrame,
        col::Symbol = :fitness;
        top_n::Int = 10,
        rev::Bool = true,
        titletext::String = "",
        display_in_jupyternotebook::Bool = false,
    ) -> Vector{PlotlyJS.Plot} | Nothing

Generates and returns heatmap visualizations for the top `n` genetic codes in a DataFrame, ranked by a specified column.

# Arguments
- `df::DataFrame`: The DataFrame containing genetic code data.
- `col::Symbol = :fitness`: The column to use for ranking (default: `:fitness`).
- `top_n::Int = 10`: The number of top entries to visualize (default: 10).
- `rev::Bool = true`: If `true`, sort in descending order (higher values first); if `false`, ascending order.
- `titletext::String = ""`: Optional prefix for plot titles.
- `display_in_jupyternotebook::Bool = false`: If `true`, display each plot as a PNG image in a Jupyter notebook; otherwise, return a vector of PlotlyJS plot objects.

# Returns
- `Vector{PlotlyJS.Plot}`: A vector of plot objects (if `display_in_jupyternotebook == false`).
- `Nothing`: If plots are displayed directly in a Jupyter notebook.

# Description
- Sorts the DataFrame according to the specified column and order.
- Visualizes the top `n` genetic codes using `genetic_code_visualisation`, labeling each plot with its rank and value.
- Designed for comparative analysis of the best-performing genetic codes.

# Notes
- Assumes each row has a `:genetic_code` field compatible with `genetic_code_visualisation`.
- Plots are either returned as a vector or displayed inline, depending on the `display_in_jupyternotebook` flag.

# See also
[`genetic_code_visualisation`](@ref)
"""
function top_visualisations(
    df::DataFrame,
    col::Symbol = :fitness;
    top_n::Int = 10,
    rev::Bool = true,
    titletext::String = "",
    display_in_jupyternotebook::Bool = false,
)
    sorted_df = sort(df, col, rev = rev)
    first_n = sorted_df[1:top_n, :]
    plots = []
    i=1
    for row in eachrow(first_n)
        gc = row[:genetic_code]
        p = genetic_code_visualisation(
            gc;
            titletext = string(titletext, ", Place $i: ", row[col]),
            display_in_jupyternotebook = display_in_jupyternotebook,
        )
        if !display_in_jupyternotebook
            push!(plots, p)
        end
        i += 1
    end
    if !display_in_jupyternotebook
        return plots
    else
        return Nothing
    end

end


"""
    comparison_scatter_plot(
        df::DataFrame,
        x_col::Symbol,
        y_col::Symbol;
        xlabel::String = "",
        ylabel::String = "",
        title::String = "",
    ) -> Plots.Plot

Creates a scatter plot comparing two columns of a DataFrame.

# Arguments
- `df::DataFrame`: The DataFrame containing the data to plot.
- `x_col::Symbol`: The column to use for the x-axis.
- `y_col::Symbol`: The column to use for the y-axis.
- `xlabel::String = ""`: Label for the x-axis (default: uses `x_col` name).
- `ylabel::String = ""`: Label for the y-axis (default: uses `y_col` name).
- `title::String = ""`: Plot title (default: `"Scatter-Plot: x_col vs y_col"`).

# Returns
- `Plots.Plot`: The generated scatter plot object.

# Notes
- Throws an `ArgumentError` if either `x_col` or `y_col` does not exist in `df`.
- Axis labels and title are automatically generated if not provided.
- If the column values are integers, axis ticks are set to the unique values.

# Example
```julia
comparison_scatter_plot(df, :fitness, :gap_to_sgc, xlabel="Fitness", ylabel="Gap", title="Fitness vs Gap to SGC")
"""
function comparison_scatter_plot(
    df::DataFrame,
    x_col::Symbol,
    y_col::Symbol;
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
)
    # Check if the columns exist in the DataFrame
    if x_col in names(df) == false
        throw(ArgumentError("Column does not exist in DataFrame"))
    elseif y_col in names(df) == false
        throw(ArgumentError("Column does not exist in DataFrame"))
    end

    # Set default labels if none are provided
    xlabel = isempty(xlabel) ? string(x_col) : xlabel
    ylabel = isempty(ylabel) ? string(y_col) : ylabel

    # Set default title if none is provided
    title = isempty(title) ? "Scatter-Plot: $(string(x_col)) vs $(string(y_col))" : title

    # Extract data from the DataFrame
    x_data = df[!, x_col]
    y_data = df[!, y_col]

    # Check if the values are integers and adjust axis labels
    xticks = typeof(x_data[1]) <: Integer ? collect(unique(x_data)) : :auto
    yticks = typeof(y_data[1]) <: Integer ? collect(unique(y_data)) : :auto

    # Create the scatter plot with title
    Plots.scatter(
        x_data,
        y_data,
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        xticks = xticks,
        yticks = yticks,
        legend = false,
    )
end


using DataFrames
using Plots
using Statistics

"""
    course_of_evolution_line_plot(
        df::DataFrame,
        x_col::Symbol,
        y_col::Symbol;
        xlabel::String = "",
        ylabel::String = "",
        title::String = "",
    ) -> Plots.Plot

Creates a line plot showing the minimum, maximum, and mean of a specified column over the course of evolution, grouped by another column.

# Arguments
- `df::DataFrame`: The DataFrame containing the data to plot.
- `x_col::Symbol`: The column to use for the x-axis (grouping variable).
- `y_col::Symbol`: The column to use for the y-axis (value to aggregate).
- `xlabel::String = ""`: Label for the x-axis (default: uses `x_col` name).
- `ylabel::String = ""`: Label for the y-axis (default: uses `y_col` name).
- `title::String = ""`: Plot title (default: `"Line-Plot: x_col vs y_col"`).

# Returns
- `Plots.Plot`: The generated line plot object.

# Description
- Groups the DataFrame by `x_col`.
- Plots three lines: minimum, maximum, and mean of `y_col` for each group.
- The mean is shown as a dashed line, minimum and maximum as solid lines.

# Notes
- Throws an `ArgumentError` if either `x_col` or `y_col` does not exist in `df`.
- Axis labels and title are set automatically if not provided.

# Example
```julia
course_of_evolution_line_plot(df, :step_of_evolution, :fitness, xlabel="Step", ylabel="Fitness", title="Fitness over Evolution")
```
"""
function course_of_evolution_line_plot(
    df::DataFrame,
    x_col::Symbol,
    y_col::Symbol;
    xlabel::String = "",
    ylabel::String = "",
    title::String = "",
)
    # Check, if columns exist in Dataframe
    if !(x_col in names(df)) || !(y_col in names(df))
        throw(ArgumentError("One or both columns do not exist in the DataFrame"))
    end

    # Groupby x_col
    grouped = groupby(df, x_col)

    # Calculate Minimum, Maximum and Mean for the y_col per group
    stats_df = combine(
        grouped,
        :x => first => :x, # The grouping column is retained
        y_col => minimum => :min,
        y_col => maximum => :max,
        y_col => mean => :mean,
    )

    # Extract the data for plotting
    x_data = stats_df[:, :x]
    y_min = stats_df[:, :min]
    y_max = stats_df[:, :max]
    y_mean = stats_df[:, :mean]

    # Labels and Title
    xlabel = isempty(xlabel) ? string(x_col) : xlabel
    ylabel = isempty(ylabel) ? string(y_col) : ylabel
    title = isempty(title) ? "Line-Plot: $(string(x_col)) vs $(string(y_col))" : title

    # Create the plot
    plot(
        x_data,
        y_min,
        label = "Minimum",
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        lw = 2,
    )
    plot!(x_data, y_max, label = "Maximum", lw = 2)
    plot!(x_data, y_mean, label = "Mean", lw = 2, linestyle = :dash)
end







end # module GCVISForGCAT
