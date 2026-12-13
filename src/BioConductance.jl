module BioConductance

using Printf, DocStringExtensions

include("AminoAcids.jl")
include("PointMutations.jl")
include("GeneticCodes.jl")
include("MutationGraphs.jl")
include("Conductance.jl")
include("GeneticAlgorithms.jl")
include("Optimizer.jl")
include("Analysis.jl")
include("Visualization.jl")

export AminoAcids, Conductance, PointMutations, MutationGraphs
export GeneticCodes, Visualization, GeneticAlgorithms, Optimizer, format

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

end # module
