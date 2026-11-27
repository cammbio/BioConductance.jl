using BioConductance, BioConductance.GeneticCodes, BioConductance.PointMutations,
    BioConductance.MutationGraphs
using Test, NamedArrays

# Copy of `w` (Float64) with an asymmetric entry in position slice `p`.
function asymmetric_in(w::Weights, p::Int)
    arr = Float64.(w.weights.array)
    arr[1, 2, p] = arr[2, 1, p] + 1.0
    Weights(NamedArray(arr, Tuple(names(w.weights))), "asymmetric in position $p")
end

is_directed_graph(w) = MutationGraphs.Graphs.is_directed(PointMutationGraph(EmptyGeneticCode(); weights=w).graph)

@testset "Point Mutations" begin

    @testset "issymmetric checks every position" begin
        w = OneWeights(EmptyGeneticCode())
        d = size(w.weights.array, 3)
        @test d > 1 # otherwise the test below cannot tell slices apart

        @test PointMutations.issymmetric(w)
        for p in 1:d
            # The asymmetry must be detected in any slice, not only the last one.
            @test !PointMutations.issymmetric(asymmetric_in(w, p))
        end
    end

    @testset "Graph directedness follows weight symmetry" begin
        w = OneWeights(EmptyGeneticCode())
        @test !is_directed_graph(w)
        @test is_directed_graph(asymmetric_in(w, 1)) # asymmetric only in the first position
    end

end
