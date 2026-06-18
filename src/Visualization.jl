module Gcvis
export top_visualisations, comparison_scatter_plot, course_of_evolution_line_plot,
    amino_acid_colors, amino_acid_color_dict
using Plots
import Plots.plot
using BioSymbols
using BioSequences
using DataFrames
using Statistics
using ..AminoAcids
using ..GeneticCodes

"""
    amino_acid_colors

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
    amino_acid_color_dict

A dictionary mapping each standard amino acid and the stop codon to a distinct color.

# Contents
- Keys: Amino acid objects from [`standard_amino_acids`](@ref)
- Values: Corresponding colors from [`GCATConductance.AminoAcids.amino_acid_colors`](@ref)

# Returns
- `Dict{AminoAcid, Color}`: A dictionary assigning a unique color to each amino acid and the stop codon.

# Notes
- Useful for consistent coloring of amino acids in visualizations and plots.
- The mapping order corresponds to the order in [`standard_amino_acids`](@ref).

# See also
[`standard_amino_acids`](@ref), [`GCATConductance.AminoAcids.amino_acid_colors`](@ref)
"""
amino_acid_color_dict = Dict(standard_amino_acids .=> amino_acid_colors)


"""
    plot(
        gc::GeneticCodes;
        title = "",
    ) -> Plot

Generates a color-coded heatmap visualization of a genetic code, showing the mapping 
from codons to amino acids in UCAG order.

# Arguments
- `gc`: The genetic code object to visualize.
- `titletext`: (Optional) Title string for the plot.
- `display_in_jupyternotebook::Bool = false`: If `true`, saves and displays the plot as a PNG image in a Jupyter notebook; otherwise, returns the PlotlyJS plot object.

# Returns
- `Plots.Plot`: The plot object for the codon-to-amino acid mapping heatmap.

# Description
- Codons are arranged in UCAG order and mapped to their corresponding amino acids.
- Each amino acid is represented by a distinct color according to [`GCATConductance.AminoAcids.amino_acid_colors`](@ref).
- Cell annotations indicate both the codon and its corresponding amino acid.
- The axes label the positions of the first, second, and third bases in the codon sequence.

# Notes
- By default, no color scale legend is shown in the plot.

# See also
[`GCATConductance.AminoAcids.amino_acid_colors`](@ref), `BioCodes.GeneticCodes.sgc`
"""
function Plots.plot(gc::GeneticCode; title="")
    # Map amino acids to numbers
    amino_acid_to_number_for_vis_dict =
        Dict(zip(AminoAcids.standard_amino_acids, collect(1:21)))
    Σ_UCAG = [RNA_U, RNA_C, RNA_A, RNA_G]

    # Generate codons in UCAG order
    rna_codon_list_UCAG =
        [LongRNA{4}([a, b, c]) for a ∈ Σ_UCAG for b ∈ Σ_UCAG for c ∈ Σ_UCAG]
    rna_codon_UCAG_matrix = reshape(rna_codon_list_UCAG, 4, 16)

    # Reorder blocks for U, C, A, G
    rna_codon_U_block = rna_codon_UCAG_matrix[1:4, 1:4]
    rna_codon_C_block = rna_codon_UCAG_matrix[1:4, 5:8]
    rna_codon_A_block = rna_codon_UCAG_matrix[1:4, 9:12]
    rna_codon_G_block = rna_codon_UCAG_matrix[1:4, 13:16]
    rna_codon_UCAG_matrix = vcat(
        rna_codon_U_block,
        rna_codon_C_block,
        rna_codon_A_block,
        rna_codon_G_block,
    )
    reverse!(rna_codon_UCAG_matrix, dims=1)

    # Map codons to amino acids
    gc_ucag_aa_matrix = map(codon -> gc.label_order[codon], rna_codon_UCAG_matrix)
    gc_ucag_amino_acid_in_numerical_matrix =
        [amino_acid_to_number_for_vis_dict[aa] for aa in gc_ucag_aa_matrix]

    # Color gradient (one color per amino acid value)
    gc_cgrad = cgrad(AminoAcids.amino_acid_colors, 21, categorical=true)

    # Labels
    y_labels_left =
        ["G", "G", "G", "G", "A", "A", "A", "A",
            "C", "C", "C", "C", "U", "U", "U", "U"]
    # Note: Plots.jl does not natively support two independent y-axes
    # with different tick labels as cleanly as Plotly.
    # We keep only the left axis here.
    x_labels = ["U", "C", "A", "G"]

    # Create heatmap
    p = heatmap(
        1:4, 1:16, gc_ucag_amino_acid_in_numerical_matrix;
        color=gc_cgrad,
        colorbar=false,
        xlabel="Second base in codon",
        ylabel="First base in codon",
        xticks=(1:4, x_labels),
        yticks=(1:16, y_labels_left),
        title,
        yflip=false,
    )

    # Annotations (codon: amino acid in each cell)
    ann = [(j, i,
        string(rna_codon_UCAG_matrix[i, j], ": ", gc_ucag_aa_matrix[i, j]))
           for i in 1:16, j in 1:4]
    annotate!(p, ann...)

    return p
end


"""
    top_visualisations(
        df::DataFrame,
        col::Symbol = :fitness;
        top_n::Int = 10,
        rev::Bool = true,
        titletext::String = "",
        display_in_jupyternotebook::Bool = false,
    ) -> Vector{PlotlyJS.Plot} | Nothing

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
- Plots are either returned as a vector or displayed inline, depending on the `display_in_jupyternotebook` flag.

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

end # module Gcvis
