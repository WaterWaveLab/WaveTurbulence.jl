# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test

const groups = ["signals", "waits", "laws", "surrogates", "spectra", "scales", "variance", "cascades",
                "higher_order", "dispersion", "spatial2d", "benchmarks_wt",
                "rpa", "multifractal", "nonstationary", "clustering",
                "singularities", "wave_zeros",
                "precision", "messages", "readers"]
@testset "WaveTurbulence" begin
    for group in (isempty(ARGS) ? groups : ARGS)
        group in groups || error("choose one of $(join(groups, ", "))")
        @testset "$group" begin
            # Each group has a module of its own, so that no name passes from one to another.
            place = Module(Symbol(group))
            foreach(file -> Base.include(place, joinpath(@__DIR__, file)), ("tools.jl", "$group.jl"))
        end
    end
end
