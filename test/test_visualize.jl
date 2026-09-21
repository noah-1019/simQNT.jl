using CairoMakie, GraphMakie

edges, terminals = dumbbell(2, 2)
net = Network(edges, terminals, [0.05, 0.1125, 0.175, 0.2375, 0.3])
probe = [2, 0, 0, 0, 2]
w = compile(net, probe)
d = closed_form_design(shrink.(Ref(BitFlip()), net.θ))

@testset "four views" begin
    for fig in (visualize(net), visualize(net, probe), visualize(net, w), visualize(net, d))
        @test fig isa Makie.Figure
        path = tempname() * ".png"
        save(path, fig)
        @test isfile(path)
    end
end

@testset "layout options" begin
    for layout in (:tree, GraphMakie.NetworkLayout.Spring(seed = 1), simQNT.layout_positions(net, :tree))
        fig = visualize(net; layout)
        @test fig isa Makie.Figure
    end
end

@test_throws ArgumentError visualize(net, [1, 2])   # wrong-length probe

# The fallback method (no Makie-specific dispatch matches `nothing`) still
# fires even with the extension loaded, since nothing about this call
# resolves to an extension method.
@testset "fallback error mentions Makie" begin
    e = try
        visualize(nothing)
        nothing
    catch err
        err
    end
    @test e isa ErrorException
    @test occursin("Makie", sprint(showerror, e))
end
