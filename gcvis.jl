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


using PlotlyJS
using BioSymbols
using BioSequences

include("aminoacids.jl")
using .AminoAcidsForGCAT
include("genetic_codes.jl")
using .GeneticCodesForGCAT

#function genetic_code_visualisation(gc::GeneticCode = GeneticCodesForGCAT.sgc; isomorphie = isomorph_info[1])
function genetic_code_visualisation(
    gc = GeneticCodesForGCAT.sgc;
    isomorphie = GeneticCodesForGCAT.isomorph_info[1],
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
    return PlotlyJS.plot([hm, dummy_trace], layout)
end

#genetic_code_visualisation(sgc, isomorphie = isomorph_info[7])




#=
using CairoMakie
using MakieLayout    # used only for Aspect() if you need it below (optional)
using BioSymbols
using BioSequences
using Colors

include("aminoacids.jl")
include("genetic_codes.jl")

function genetic_code_visualisation(gc::GeneticCode = sgc; savepath::Union{Nothing,String}=nothing)

    # --- Color setup ---
    amino_acid_colors = collect(palette(:tab10, 21))  # Vector of colors
    amino_acid_color_dict = Dict(standard_amino_acids .=> amino_acid_colors)

    # Map amino acids → numeric IDs
    amino_acid_to_number_for_vis_dict = Dict(zip(standard_amino_acids, collect(1:21)))
    Σ_UCAG = [RNA_U, RNA_C, RNA_A, RNA_G]

    # Build codon matrix (UCAG order)
    rna_codon_list_UCAG = [LongRNA{2}([a, b, c]) for a ∈ Σ_UCAG for b ∈ Σ_UCAG for c ∈ Σ_UCAG]
    rna_codon_UCAG_matrix = reshape(rna_codon_list_UCAG, 4, 16)

    # Rearrange into U/C/A/G blocks
    rna_codon_U_block = rna_codon_UCAG_matrix[1:4, 1:4]
    rna_codon_C_block = rna_codon_UCAG_matrix[1:4, 5:8]
    rna_codon_A_block = rna_codon_UCAG_matrix[1:4, 9:12]
    rna_codon_G_block = rna_codon_UCAG_matrix[1:4, 13:16]
    rna_codon_UCAG_matrix = cat(dims=1, rna_codon_U_block, rna_codon_C_block,
                                rna_codon_A_block, rna_codon_G_block)

    reverse!(rna_codon_UCAG_matrix, dims=1)

    # Map codons → amino acids
    gc_ucag_aa_matrix = map(codon -> gc.aa_order[codon], rna_codon_UCAG_matrix)

    # Numeric representation for heatmap (16×4)
    gc_ucag_amino_acid_in_numerical_matrix =
        [amino_acid_to_number_for_vis_dict[aa] for aa in gc_ucag_aa_matrix]

    # Axis labels
    y_labels_left  = ["G","G","G","G","A","A","A","A","C","C","C","C","U","U","U","U"]
    y_labels_right = ["G","A","C","U","G","A","C","U","G","A","C","U","G","A","C","U"]
    x_labels       = ["U","C","A","G"]

    # --- Plotting ---
    # make the canvas taller because grid is 4×16
    fig = CairoMakie.Figure(resolution=(600, 1200))

    # Pass DataAspect() to the Axis (DO NOT call it later)
    ax = CairoMakie.Axis(fig[1,1],
        title="Genetic Code Heatmap",
        xticks=(1:4, x_labels),
        yticks=(1:16, y_labels_left),
        xlabel="Second Base in Codon",
        ylabel="First Base in Codon",
        yreversed=true,
        limits=((0.5,4.5), (0.5,16.5)),
        aspect = CairoMakie.DataAspect()   # <-- correct usage
    )

    # Heatmap (qualified to avoid any ambiguity)
    CairoMakie.heatmap!(ax, 1:4, 1:16, gc_ucag_amino_acid_in_numerical_matrix;
                        colormap=amino_acid_colors,
                        colorrange=(1,21))

    # Codon + amino acid annotations (centered)
    for i in 1:16, j in 1:4
        CairoMakie.text!(ax, j, i,
              text=string(rna_codon_UCAG_matrix[i,j], ": (", gc_ucag_aa_matrix[i,j], ")"),
              align=(:center,:center),
              color=:white,
              fontsize=10)
    end

    # Secondary (overlay) axis on the right — make it use same aspect so ticks align
    ax_right = CairoMakie.Axis(fig[1,1],
        yaxisposition=:right,
        yticks=(1:16, y_labels_right),
        ylabel="Third Base in Codon",
        yreversed=true,
        backgroundcolor=:transparent,
        aspect = CairoMakie.DataAspect()   # keep same aspect for alignment
    )
    CairoMakie.hidexdecorations!(ax_right, grid=false, ticks=false, label=false)
    CairoMakie.hidespines!(ax_right, :t, :b, :l)

    # Legend for amino acids
    legend_labels = string.(standard_amino_acids)
    elements = [CairoMakie.MarkerElement(color=amino_acid_colors[i], marker=:rect, markersize=15)
                for i in 1:21]
    CairoMakie.Legend(fig[2,1], elements, legend_labels, nbanks=3, tellheight=true, tellwidth=false)

    # Ask layout to resize tightly to content (helps when aspects are set)
    resize_to_layout!(fig)

    # OPTIONAL: if you still see cells not perfectly square, force the layout column to an Aspect:
    # (uncomment the two lines below; requires `using MakieLayout` above)
    # colsize!(fig.layout, 1, Aspect(1, 1.0))
    # resize_to_layout!(fig)

    if savepath !== nothing
        CairoMakie.save(savepath, fig)
    end

    return fig
end


fig = genetic_code_visualisation()
=#



#=
using CairoMakie
using Colors

"""
    categorical_heatmap_dual_axes(z;
        x_labels = nothing,
        y_left_labels = nothing,
        y_right_labels = nothing,
        category_colors = nothing,
        category_labels = nothing,
        annotate = true,
        figsize = (600, 1200),
        savepath = nothing)

Draw a categorical heatmap for integer categories in `z` (ny × nx).

- `z` : matrix of integers (rows = y positions, cols = x positions).
- `x_labels` : vector of length nx (shown on the top axis).
- `y_left_labels`, `y_right_labels` : each length ny.
- `category_colors` : Vector of Colors for each category (if `nothing`, a palette is created).
- `category_labels` : labels for the legend (defaults to string of sorted categories).
- `annotate` : whether to print the cell value inside each cell.
- `figsize` : (width, height) in pixels.
- `savepath` : if provided, the figure is saved to this path.
"""
function categorical_heatmap_dual_axes(z::AbstractMatrix{<:Integer};
        x_labels = nothing,
        y_left_labels = nothing,
        y_right_labels = nothing,
        category_colors = nothing,
        category_labels = nothing,
        annotate::Bool = true,
        figsize = (600, 1200),
        savepath::Union{Nothing,String} = nothing)

    ny, nx = size(z)
    # defaults for labels
    if x_labels === nothing
        x_labels = string.(1:nx)
    elseif length(x_labels) != nx
        error("x_labels length must equal number of columns (nx = $nx).")
    end

    if y_left_labels === nothing
        y_left_labels = string.(1:ny)
    elseif length(y_left_labels) != ny
        error("y_left_labels length must equal number of rows (ny = $ny).")
    end

    if y_right_labels === nothing
        y_right_labels = copy(y_left_labels)
    elseif length(y_right_labels) != ny
        error("y_right_labels length must equal number of rows (ny = $ny).")
    end

    # Categories present (sorted for determinism)
    cats = sort(unique(vec(z)))
    ncat = length(cats)
    # mapping original category value -> 1..ncat
    cat_to_idx = Dict(cat => i for (i, cat) in enumerate(cats))
    # remap z to 1..ncat (Makie colorrange expects numeric range)
    zmap = [cat_to_idx[v] for v in z]

    # create or validate category_colors
    if category_colors === nothing
        # choose palette big enough
        palette_name = :tab10
        # ensure we request at least ncat colors from a palette
        category_colors = collect(palette(palette_name, max(ncat, 10)))
    else
        category_colors = collect(category_colors)
        if length(category_colors) < ncat
            error("category_colors must contain at least $ncat colors")
        end
    end
    # choose the first ncat colors
    category_colors = category_colors[1:ncat]

    # default legend labels
    if category_labels === nothing
        category_labels = string.(cats)
    else
        if length(category_labels) != ncat
            error("category_labels length must equal number of unique categories ($ncat).")
        end
    end

    # --- Plot ---
    fig = CairoMakie.Figure(resolution = figsize)

    # main axis (bottom x axis will be hidden; top axis will show labels)
    ax = CairoMakie.Axis(fig[1,1],
        xticks = (1:nx, x_labels),    # set ticks (we will hide bottom labels)
        yticks = (1:ny, y_left_labels),
        xlabel = "", ylabel = "",
        yreversed = true,
        limits = ((0.5, nx + 0.5), (0.5, ny + 0.5)),
        aspect = CairoMakie.DataAspect()  # ensure square cells
    )

    # hide the bottom x decorations (we want x labels on the TOP axis)
    CairoMakie.hidexdecorations!(ax, grid = false, ticks = false, label = false)

    # draw heatmap (z must be ny × nx)
    CairoMakie.heatmap!(ax, 1:nx, 1:ny, reshape(zmap, ny, nx);
                       colormap = category_colors,
                       colorrange = (1, ncat))

    # optional annotations (show original category value or mapped label)
    if annotate
        for i in 1:ny, j in 1:nx
            val = z[i, j]
            CairoMakie.text!(ax, j, i,
                text = string(val),
                align = (:center, :center),
                color = :white,
                fontsize = 10)
        end
    end

    # overlay axis on the right (third base in your original use-case)
    ax_right = CairoMakie.Axis(fig[1,1],
        yaxisposition = :right,
        yticks = (1:ny, y_right_labels),
        ylabel = "",
        yreversed = true,
        limits = ((0.5, nx + 0.5), (0.5, ny + 0.5)),
        aspect = CairoMakie.DataAspect(),
        backgroundcolor = :transparent
    )
    # hide x decorations on overlay
    CairoMakie.hidexdecorations!(ax_right, grid = false, ticks = false, label = false)
    CairoMakie.hidespines!(ax_right, :t, :b, :l)

    # top axis to show x labels
    ax_top = CairoMakie.Axis(fig[1,1],
        xaxisposition = :top,
        xticks = (1:nx, x_labels),
        yticks = ([], []),     # no y ticks
        limits = ((0.5, nx + 0.5), (0.5, ny + 0.5)),
        aspect = CairoMakie.DataAspect(),
        backgroundcolor = :transparent
    )
    # hide y decorations on top axis
    CairoMakie.hideydecorations!(ax_top, grid = false, ticks = false, label = false)
    CairoMakie.hidespines!(ax_top, :l, :r, :b)

    # Legend (one rectangle per category)
    elements = [CairoMakie.MarkerElement(color = category_colors[i], marker = :rect, markersize = 12)
                for i in 1:ncat]
    CairoMakie.Legend(fig[2,1], elements, category_labels, nbanks = ceil(Int, ncat / 6))

    # tighten layout to account for aspects
    try
        resize_to_layout!(fig)
    catch
        # harmless if function not exported; plot still OK
    end

    if savepath !== nothing
        CairoMakie.save(savepath, fig)
    end

    return fig
end


# create a 16×4 categorical matrix with values 1..4 repeating
ny, nx = 16, 4
z = [ ((i-1) % 4) + 1 for i in 1:ny, j in 1:nx ]  # 16×4 Int matrix

x_labels = ["U","C","A","G"]
y_left  = ["G","G","G","G","A","A","A","A","C","C","C","C","U","U","U","U"]
y_right = ["G","A","C","U","G","A","C","U","G","A","C","U","G","A","C","U"]

fig = categorical_heatmap_dual_axes(z;
    x_labels = x_labels,
    y_left_labels = y_left,
    y_right_labels = y_right,
    annotate = true,
    savepath = "categorical_heatmap_example.png")

# If running interactively, just:
 fig = categorical_heatmap_dual_axes(z, x_labels = x_labels, y_left_labels = y_left, y_right_labels = y_right)

=#





#=
using CairoMakie
using DataFrames

function categorical_heatmap_dual_y(df::DataFrame, xcol::Symbol, ycol1::Symbol, ycol2::Symbol, valuecol::Symbol)
    # Ensure reproducible ordering
    x_levels = sort!(unique(df[:, xcol]))
    y1_levels = sort!(unique(df[:, ycol1]))
    y2_levels = sort!(unique(df[:, ycol2]))

    # Combined axis rows
    y_labels = [(y1, y2) for y1 in y1_levels for y2 in y2_levels]

    # Mapping
    x_map = Dict(v => i for (i,v) in enumerate(x_levels))
    y_map = Dict(v => i for (i,v) in enumerate(y_labels))

    # Fill matrix
    mat = fill(NaN, length(y_labels), length(x_levels))
    for row in eachrow(df)
        key = (row[ycol1], row[ycol2])
        mat[y_map[key], x_map[row[xcol]]] = row[valuecol]
    end

    fig = Figure(resolution = (700, 500))

    # Main axis (left)
    ax_left = Axis(fig[1,1],
        xticks=(1:length(x_levels), String.(x_levels)),
        yticks=(1:length(y_labels), string.([y1 for (y1, _) in y_labels])),
        xlabel=string(xcol),
        ylabel=string(ycol1),
        title="Categorical Heatmap"
    )

    hm = heatmap!(ax_left, 1:length(x_levels), 1:length(y_labels), mat; colormap=:viridis)

    # Secondary axis (right)
    ax_right = Axis(fig[1,1],
        yaxisposition = :right,
        yticks=(1:length(y_labels), string.([y2 for (_, y2) in y_labels])),
        ylabel=string(ycol2)
    )

    hidespines!(ax_right, :t, :b, :l) # keep only right spine
    hidexdecorations!(ax_right)       # hide x labels & ticks
    linkyaxes!(ax_left, ax_right)     # keep y aligned

    Colorbar(fig[1,2], hm, label=string(valuecol))

    fig
end


df = DataFrame(
    x = repeat(["A", "B", "C"], inner=6),
    y1 = repeat(["Type1", "Type2"], inner=3, outer=3),
    y2 = repeat(["Low", "High", "Medium"], outer=6),
    value = rand(18)
)

categorical_heatmap_dual_y(df, :x, :y1, :y2, :value)


using CairoMakie
using BioSequences
using DataFrames

include("genetic_codes.jl")
include("aminoacids.jl")

using CairoMakie
using BioSequences

"""
    genetic_code_visualisation(gc::GeneticCode=sgc; show_annotations=true)

Visualise a genetic code as a codon heatmap with:
- X-axis = second base
- Left Y-axis = first base
- Right Y-axis = third base
- Colors = amino acids
- Optional annotations = codon + amino acid
"""
function genetic_code_visualisation(gc::GeneticCode = sgc; show_annotations::Bool = true)

    # Map amino acids → indices (for categorical colormap)
    amino_acid_to_number = Dict(zip(standard_amino_acids, 1:length(standard_amino_acids)))

    # Bases in UCAG order
    Σ_UCAG = [RNA_U, RNA_C, RNA_A, RNA_G]

    # Build codon list in UCAG order
    codons = [RNASeq([a, b, c]) for a ∈ Σ_UCAG, b ∈ Σ_UCAG, c ∈ Σ_UCAG]

    # Arrange into 16×4 codon matrix (UCAG-block arrangement like your PlotlyJS code)
    codon_matrix = reshape(codons, 4, 16)
    codon_matrix = vcat(
        codon_matrix[:, 1:4],
        codon_matrix[:, 5:8],
        codon_matrix[:, 9:12],
        codon_matrix[:, 13:16]
    )
    reverse!(codon_matrix, dims=1)

    # Map codons → amino acids and numeric values
    aa_matrix = map(c -> gc.aa_order[c], codon_matrix)
    aa_num_matrix = [amino_acid_to_number[aa] for aa in aa_matrix]

    # Axis labels
    x_labels = ["U", "C", "A", "G"] # second base
    y_labels_left  = repeat(["G","A","C","U"], inner=4) # first base
    y_labels_right = ["G","A","C","U","G","A","C","U",
                      "G","A","C","U","G","A","C","U"] # third base

    fig = Figure(resolution = (850, 700))

    # Left axis
    ax_left = Axis(fig[1,1],
        xticks=(1:4, x_labels),
        yticks=(1:16, y_labels_left),
        xlabel="Second base in codon",
        ylabel="First base in codon",
        title="Genetic Code Heatmap"
    )

    hm = heatmap!(ax_left, 1:4, 1:16, aa_num_matrix;
        colormap=amino_acid_colors,
        colorrange=(1, length(standard_amino_acids))
    )

    # Right axis
    ax_right = Axis(fig[1,1],
        yaxisposition=:right,
        yticks=(1:16, y_labels_right),
        ylabel="Third base in codon"
    )
    hidespines!(ax_right, :t, :b, :l)
    hidexdecorations!(ax_right)
    linkyaxes!(ax_left, ax_right)

    # Annotations inside cells
    if show_annotations
        for i in 1:16, j in 1:4
            text!(ax_left, j, i,
                text=string(codon_matrix[i,j], " (", aa_matrix[i,j], ")"),
                align=(:center, :center),
                color=:white,
                fontsize=10
            )
        end
    end

    Colorbar(fig[1,2], hm, label="Amino acids")

    fig
end


genetic_code_visualisation()
=#
