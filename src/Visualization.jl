module Gcvis
export top_visualisations, comparison_scatter_plot, course_of_evolution_line_plot,
    amino_acid_colors, amino_acid_color_dict, format
using Plots
import Plots.plot
using SimpleWeightedGraphs
using Graphs
using Plots
using NamedArrays
using GraphPlot
using GraphRecipes
using BioSymbols, BioSequences, BioCodes
using DataFrames
using Statistics
using DocStringExtensions
using Printf
using ..AminoAcids
using ..GeneticCodes
using ..MutationGraphs

"""
    $(TYPEDSIGNATURES)

Visualizes a point mutation graph as a force-directed node-link diagram.

# Arguments
- `pm::DistPointMutationGraph`: The graph to visualize, containing the underlying
  weighted graph, per-node amino-acid labels (`label_order`), and the
  adjacency/weight matrix (`adjm`).
- `title`: An optional title.
- `axisbuffer`: Margin around the nodes as a fraction of the layout extent
  (GraphRecipes' `axis_buffer`). Smaller values zoom into the graph.
- `kwargs...`: Further keyword arguments passed on to `GraphRecipes.graphplot`.

# Returns
- `Plots.Plot`: The generated graph plot.

# Description
- Each node represents a codon and is labeled with its position and assigned amino acid.
- Nodes are colored by amino acid using `BioCodes.amino_acid_colors`.
- Edges are labeled with their mutation weight (from `pm.adjm`).
- Layout is computed with the `:sfdp` force-directed algorithm.
- `size` controls the figure dimensions in pixels (width, height).

# See also
[`DistPointMutationGraph`](@ref)
"""
function plot(pm::AbstractPointMutationGraph; title="Conductance graph",
    layout=:sfdp, size=(800, 800), axisbuffer=0.15, kwargs...)

    function _bg_rgb(label)
        r, g, b = BioCodes.amino_acid_colors[label]
        RGB(r / 255, g / 255, b / 255)
    end

    labels = partition_labels(pm)

    GraphRecipes.graphplot(pm.graph;
        method=layout, # :circular, :sfdp,
        names=[join([a, ": ", b]) for (a, b) in zip(names(labels)[1], labels)],
        markercolor=[_bg_rgb(aa) for aa in labels],
        # edgelabel=round.(pm.adjm; digits=3),
        edgelabel=format.(pm.adjm; digits=2),
        nodeshape=:circle,
        nodesize=0.1,
        fontsize=11,
        title,
        axisbuffer, # margin around the nodes as a fraction of the layout extent
        size, # width, height in px
        kwargs...
    )
end

"""
A vector of 21 distinct colors assigned to the 20 standard amino acids and the stop codon.

# Contents
- Each color is selected from the `:tab10` color palette.
- The order of colors corresponds to the order in [`standard_amino_acids`](@ref), with the last color assigned to the stop codon.

# Returns
- `Vector{Color}`: A vector of colors, one for each amino acid and the stop codon.

# Notes
- The colors are typically used for consistent visualization of amino acids in plots and figures.
- The color palette can be changed by modifying the palette argument.

# See also
[`standard_amino_acids`](@ref)
"""
const amino_acid_colors = palette(:tab10, 21)

"""
A dictionary mapping each standard amino acid and the stop codon to a distinct color.

# Contents
- Keys: Amino acid objects from [`standard_amino_acids`](@ref)
- Values: Corresponding colors from [`BioConductance.Gcvis.amino_acid_colors`](@ref)

# Returns
- `Dict{AminoAcid, Color}`: A dictionary assigning a unique color to each amino acid and the stop codon.

# Notes
- Useful for consistent coloring of amino acids in visualizations and plots.
- The mapping order corresponds to the order in [`standard_amino_acids`](@ref).

# See also
[`standard_amino_acids`](@ref), [`BioConductance.Gcvis.amino_acid_colors`](@ref)
"""
amino_acid_color_dict = Dict(standard_amino_acids .=> amino_acid_colors)


"""
    $(TYPEDSIGNATURES)

Generates and returns heatmap visualizations for the top `n` genetic codes in a DataFrame, 
ranked by a specified column.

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
- Visualizes the top `n` genetic codes using `plot`, labeling each plot with its rank and value.
- Designed for comparative analysis of the best-performing genetic codes.

# Notes
- Assumes each row has a `:genetic_code` field compatible with `plot`.

# See also
[`plot`](@ref)
"""
function top_visualisations(
    df::DataFrame,
    col::Symbol=:fitness;
    top_n::Int=10,
    rev::Bool=true,
    titletext::String="",
    display_in_jupyternotebook::Bool=false,
)
    sorted_df = sort(df, col, rev=rev)
    first_n = sorted_df[1:top_n, :]
    plots = []
    i = 1
    for row in eachrow(first_n)
        gc = row[:genetic_code]
        p = plot(
            gc;
            title=string(titletext, ", Place $i: ", row[col])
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
    $(TYPEDSIGNATURES)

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
```
"""
function comparison_scatter_plot(
    df::DataFrame,
    x_col::Symbol,
    y_col::Symbol;
    xlabel::String="",
    ylabel::String="",
    title::String="",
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
        xlabel=xlabel,
        ylabel=ylabel,
        title=title,
        xticks=xticks,
        yticks=yticks,
        legend=false,
    )
end


"""
    $(TYPEDSIGNATURES)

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
    xlabel::String="",
    ylabel::String="",
    title::String="",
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
        label="Minimum",
        xlabel=xlabel,
        ylabel=ylabel,
        title=title,
        lw=2,
    )
    plot!(x_data, y_max, label="Maximum", lw=2)
    plot!(x_data, y_mean, label="Mean", lw=2, linestyle=:dash)
end

"""
    $(TYPEDSIGNATURES)

Format `x` as a string. Integer-like values (e.g. `3.0`) are shown without
decimal digits; otherwise `x` is rounded to at most `n` decimal digits and
trailing zeros are removed. Scientific notation is never used.

# Examples
```julia
format(3.0)        # "3"
format(3.14159)    # "3.14"
format(2.999)      # "3"
format(1e-5, 6)    # "0.00001"
```
"""
function format(x::R; digits::Integer=2) where {R<:Real}
    digits >= 0 || throw(ArgumentError("digits must be non-negative"))
    s = @sprintf("%.*f", digits, x)
    if occursin('.', s)
        s = rstrip(rstrip(s, '0'), '.')   # "3.140" -> "3.14", "3.00" -> "3"
    end
    return s == "-0" ? "0" : String(s)
end

end # module Gcvis
