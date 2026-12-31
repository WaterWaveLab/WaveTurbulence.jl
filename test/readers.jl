# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Aqua, Documenter, ExplicitImports, WaterWaveTestSuite

@test isnothing(check_no_implicit_imports(WaveTurbulence))
@test isnothing(check_no_stale_explicit_imports(WaveTurbulence))
@test isnothing(check_all_explicit_imports_are_public(WaveTurbulence))

# The examples draw random records. With a seed they give the same answer in each run.
Random.seed!(2026)
@test passed(check_help(WaveTurbulence))
@test mktempdir() do root
    mkdir(joinpath(root, "src"))
    format = Documenter.HTML(edit_link = nothing, disable_git = true)
    Documenter.makedocs(; root, format, sitename = "WaveTurbulence", remotes = nothing,
                        doctest = :only, modules = [WaveTurbulence])
    true
end
root = pkgdir(WaveTurbulence)
for file in ("README.md", "AGENTS.md", "llms.txt")
    text = read(joinpath(root, file), String)
    examples = collect(eachmatch(r"```julia\n(.*?)```"s, text))
    @test !isempty(examples)
    for block in examples
        @test (include_string(Module(), block[1], file); true)
    end
    for block in eachmatch(r"```(?:sh|julia)\n(.*?)```"s, text)
        @test all(line -> textwidth(line) <= 80, eachline(IOBuffer(block[1])))
    end
end
@test length(split(read(joinpath(root, "README.md"), String))) <= 800
# Each tutorial starts with an empty workspace and checks its own predictions.
for name in ("gauge", "travel", "tut_surrogates", "tut_laws", "tut_intermittency",
             "tut_cascades", "tut_coupling", "tut_spatial2d", "tut_rpa", "tut_nonstationary",
             "tut_singularities", "tut_zeros")
    session = Module()
    @test (Base.include(session, joinpath(root, "docs", "examples", "$name.jl")); true)
    if name == "travel"
        validation = read(joinpath(root, "VALIDATION.md"), String)
        check = only(eachmatch(r"```julia\n(.*?)```"s, validation))
        @test (Base.include_string(session, check[1], "VALIDATION.md"); true)
    end
end
# Every table of the measurements and tutorial records has its header line, its names and full rows.
for name in ("tapers", "bars", "slopes", "exponents", "surrogates", "ends", "mixtures", "windows",
             "tut_surrogates_ends", "tut_surrogates_spec", "tut_laws_weib", "tut_laws_mix",
             "tut_intermittency_kt", "tut_intermittency_mem", "tut_cascades_flux", "tut_cascades_spec",
             "tut_coupling_bi", "tut_coupling_disp", "tut_spatial2d_bench", "tut_spatial2d_dir",
             "tut_rpa_pdf", "tut_rpa_lim", "tut_nonstationary_collapse", "tut_nonstationary_env",
             "tut_singularities_3w", "tut_singularities_prot", "tut_zeros_screen", "tut_zeros_euler",
             "vortex_tracks", "vortex_movie", "winding_steps", "probe_variance",
             "radial_trap", "excursion_field", "excursion_curve")
    lines = readlines(joinpath(root, "docs", "data", "$name.csv"))
    # A comma within quotation marks belongs to the text.
    fields(line) = count(==(','), replace(line, r"\"[^\"]*\"" => "")) + 1
    @test startswith(lines[1], "# Dr. Denys Dutykh") && length(lines) > 5 && allequal(fields.(lines[2:end]))
end
let lines = readlines(joinpath(root, "docs", "data", "local_decomp.csv"))
    fields(line) = count(==(','), replace(line, r"\"[^\"]*\"" => "")) + 1
    @test startswith(lines[1], "# Dr. Denys Dutykh") && length(lines) == 4 && allequal(fields.(lines[2:end]))
end
Aqua.test_all(WaveTurbulence)
