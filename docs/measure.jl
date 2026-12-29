# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The measurements behind the defaults, on records whose spectrum, exponent or variance is known. From the folder of
# the library run all tables, or those that are named:
#     julia --project=test docs/measure.jl tapers bars slopes exponents surrogates ends mixtures windows
using WaveTurbulence, StableRNGs, Statistics, SpecialFunctions
const WT = WaveTurbulence

# Spectra with a steep fall, a weak one, a narrow peak on noise, and the divergence of a path at long times.
sea(ω) = (s = ω <= 0.8 ? 0.07 : 0.09; ω^-5*exp(-1.25*(0.8/ω)^4)*3.3^exp(-(ω - 0.8)^2/(2*(0.8s)^2)))
turbulent(ω) = (0.05^2 + ω^2)^(-5/6)
swell(ω) = 1e-4/(1 + ω^2) + exp(-(ω - 0.6)^2/(2*0.02^2))
path(ω) = 1/(0.01^2 + ω^2)
# A piece of a much longer record, so that it does not repeat itself.
piece(rng, G, n, dt) = gaussian_signal(G, 8n; dt, rng)[n+1:2n]
rms(v) = sqrt(mean(abs2, v))
digits3(x) = x isa AbstractFloat ? round(x; sigdigits = 3) : x

# The error of the logarithm of the density for every taper, overlap and length of the segments, on five spectra and
# three lengths of the record. Each is divided by the least error of the same records and frequencies, first among all
# choices, then among those of the same length, which judges the taper and the overlap alone. The rows named "best" take
# the best of the lengths for each of the fifteen, as a user does who fits the length to the record.
function tapers()
    cases = ((sea, 0.5, 0.6, 5.5), (sea, 0.1, 0.6, 28.0), (turbulent, 0.5, 0.03, 6.0), (swell, 0.5, 0.1, 6.0), (path, 0.5, 0.03, 6.0))
    shapes = ("none" => t -> 1.0, "parabola" => t -> 1 - (2t - 1)^2, "cosine" => t -> sinpi(t), "Hann" => t -> sinpi(t)^2,
              "Blackman" => t -> 0.42 - 0.5cospi(2t) + 0.08cospi(4t))
    overlaps, lengths = (0, 1//2, 2//3, 3//4), (2, 4, 6, 8, 10, 12, 16)
    choices = [(name, taper, overlap, c) for (name, taper) in shapes for overlap in overlaps for c in lengths]
    found = zeros(length(choices), 15)
    for (case, (G, dt, a, b)) in enumerate(cases), (k, n) in enumerate((1024, 8192, 65536))
        rng = StableRNG(100case + ndigits(n))
        records = [piece(rng, G, n, dt) for _ in 1:(n > 50_000 ? 16 : 100)]
        at = exp.(range(log(a), log(b); length = 60))
        found[:, 3case-3+k] = map(choices) do (_, taper, overlap, c)
            segment = min(n, nextprod((2, 3, 5), c*isqrt(n)))
            rms([begin
                s = spectrum(x; dt, segment, overlap, taper)
                rms([log(s.density[clamp(round(Int, ω/s.frequencies[1]), 1, end)]/G(ω)) for ω in at])
            end for x in records])
        end
    end
    ratios = found ./ minimum(found; dims = 1)
    same = reduce(vcat, permutedims(found[i, :]) ./ minimum(found[[c[4] == choices[i][4] for c in choices], :]; dims = 1)
                  for i in eachindex(choices))
    rows = Any[(name, Float64(overlap), c, maximum(ratios[i, :]), mean(ratios[i, :]), maximum(same[i, :]))
               for (i, (name, _, overlap, c)) in enumerate(choices)]
    fitted = [(name, overlap) => minimum(ratios[[c[1] == name && c[3] == overlap for c in choices], :]; dims = 1)
              for (name, _) in shapes for overlap in overlaps]
    least = minimum(reduce(vcat, last.(fitted)); dims = 1)
    for ((name, overlap), r) in fitted
        push!(rows, (name, Float64(overlap), "best", maximum(r), mean(r), maximum(r ./ least)))
    end
    return ("taper", "overlap", "segment over √n", "worst ratio", "mean ratio", "worst ratio at this length"), rows
end

# How often the density plus or minus 1.96 errors holds the true mean, for four ways to find the error.
function bars()
    rows = []
    slow(ω) = ω < 0.05 ? 20.0 : 0.0                         # variance one, times of a few hundred samples
    for λ in (0.0, 0.5), K in (7, 15, 63)
        m, rng, R = 512, StableRNG(K), 2000
        n = 256(K + 1)
        bins = round.(Int, [0.8, 1.0, 1.5, 2.5] .* (m*0.5/2π))
        w = WT.weights(Float64, t -> sinpi(t)^2, m)
        starts = WT.beginnings(n, m, 1//2)
        F = WT.mean_variance(w, starts)
        means, errors = zeros(R, 4), zeros(R, 4, 4)
        for r in 1:R
            x = piece(rng, sea, n, 0.5)
            λ > 0 && (x .*= exp.(λ .* piece(rng, slow, n, 0.5)))
            s = spectrum(x; dt = 0.5, segment = m, overlap = 1//2)
            each = reduce(hcat, [spectrum(x[i:i+m-1]; dt = 0.5, segment = m).density[bins] for i in starts])
            means[r, :] = s.density[bins]
            theory = s.density[bins] .* sqrt(F)
            scatter = vec(std(each; dims = 2, corrected = false)) .* sqrt(F/(1 - F))
            errors[r, :, 1], errors[r, :, 2], errors[r, :, 3], errors[r, :, 4] = theory, scatter, max.(theory, scatter), s.error[bins]
        end
        push!(rows, (λ^2, K, (mean(abs.(means .- mean(means; dims = 1)) .< 1.96 .* errors[:, :, k]) for k in 1:4)...))
    end
    return ("variance of log σ", "segments", "theory", "scatter", "larger", "pooled"), rows
end

# The exponent of a power law from a spectrum of slope −5/3 and from independent points about x⁻².
function slopes()
    rows = []
    function add(name, draw, truth)
        for method in (:likelihood, :logarithms)
            f = [draw(StableRNG(r), method) for r in 1:1000]
            e = [g.exponent for g in f]
            centre = isnothing(truth) ? mean(e) : truth
            push!(rows, (name, method, std(e), rms(e .- centre), mean(abs.(e .- centre) .< 1.96 .* [g.error for g in f])))
        end
    end
    for (n, segment) in ((4096, 4096), (4096, 1024), (16384, 512))
        add("spectrum of $n samples in segments of $segment", (rng, method) ->
            power_law(spectrum(piece(rng, turbulent, n, 0.5); dt = 0.5, segment); from = 0.5, to = 5.5, method), nothing)
    end
    for n in (6, 20, 200), ν in (2, 20)
        add("$n points with $ν degrees of freedom", (rng, method) ->
            power_law(1:n, [sum(abs2, randn(rng, ν))/ν/x^2 for x in 1:n]; method), -2)
    end
    return ("points", "method", "spread", "error", "coverage"), rows
end

# The error of the exponent H of fractional noise, and how often 1.96 standard errors hold the truth.
function exponents()
    rows = []
    for n in (1000, 10_000), H in (0.2, 1/3, 0.5, 0.7, 0.9)
        rng = StableRNG(round(Int, 100H) + n)
        windows = unique(round.(Int, 2 .^ (2:0.5:log2(n/8))))
        lags = unique(round.(Int, 2 .^ (0:0.5:log2(n/20))))
        found, errors = Dict{String,Vector{Float64}}(), Dict{String,Vector{Float64}}()
        add(name, value, error) = (push!(get!(found, name, Float64[]), value); push!(get!(errors, name, Float64[]), error))
        for _ in 1:200
            x = fractional_noise(H, n; rng)
            for order in (1, 2), method in (:matched, :corrected, :plain)
                f = detrended_fluctuation(x, order == 1 ? windows : windows[2:end]; order, method)
                add("fluctuation of order $order, $method", f.exponent, f.error)
            end
            for parts in (8, 32)
                f = detrended_fluctuation(x, windows; parts)
                add("fluctuation of order 1, matched, $parts parts", f.exponent, f.error)
                s = structure_functions(cumsum(x), lags; orders = [2], parts)
                add("structure function, $parts parts", s.exponents[1]/2, s.errors[1]/2)
            end
            s = structure_functions(cumsum(x), lags; orders = [2])
            add("structure function", s.exponents[1]/2, s.errors[1]/2)
            p = power_law(spectrum(x); to = 0.5)
            add("spectrum below ω = 0.5", (1 - p.exponent)/2, p.error/2)
        end
        for name in sort!(collect(keys(found)))
            v, e = found[name], errors[name]
            push!(rows, (n, H, name, mean(v) - H, std(v), rms(v .- H), mean(abs.(v .- H) .< 1.96 .* e)))
        end
    end
    return ("samples", "H", "estimator", "bias", "spread", "error", "coverage"), rows
end

# How often records that are distorted linear seas fail a test against their surrogates that allows one failure in ten.
function surrogates()
    rows = []
    n, R = 2048, 600
    function memory(rng)                                    # x√|x| of a record with the correlation 0.95 per step
        y = zeros(n + 300)
        for k in 2:n+300
            y[k] = 0.95y[k-1] + randn(rng)
        end
        return (x = y[301:end]; x .* sqrt.(abs.(x)))
    end
    unit(x) = x ./ std(x)
    crests(rng) = exp.(unit(piece(rng, sea, n, 0.5)) ./ 2)
    bound(rng) = (x = unit(piece(rng, sea, n, 0.5)); x .+ 0.15 .* x .^ 2)      # the second harmonics of steep waves
    bursts(rng) = sinh.(unit(piece(rng, turbulent, n, 0.5)))
    flat(y) = (d = diff(y); mean(d .^ 4)/mean(d .^ 2)^2)
    crossings(y) = length(waiting_times(y, quantile(y, 0.8)).times)
    tilt(y) = (d = diff(y); mean(d .^ 3)/mean(d .^ 2)^1.5)
    kinds = [(:phases, 0); (:adjusted, 0); [(:iterated, k) for k in (1, 3, 10, 30, 100)]]
    for (name, make) in ("memory" => memory, "crests" => crests, "bound" => bound, "bursts" => bursts), (kind, iterations) in kinds
        rng = StableRNG(9)
        failures, distance, time = zeros(4), Float64[], 0.0
        for _ in 1:R
            x = make(rng)
            x = x[matched_ends(x).range]
            time += @elapsed ys = [surrogate(x; kind, iterations = max(iterations, 1), rng) for _ in 1:19]
            for (k, statistic) in enumerate((flat, crossings, tilt, y -> mean(abs2, diff(y))))
                failures[k] += comparison_rank(statistic(x), statistic.(ys)).p <= 0.1
            end
            P = abs.(WT.half_transform(x))
            push!(distance, sqrt(sum(abs2, abs.(WT.half_transform(ys[1])) .- P)/sum(abs2, P)))
        end
        push!(rows, (name, kind, iterations, mean(distance), (failures ./ R)..., 1000time/(19R)))
    end
    return ("record", "kind", "iterations", "distance of the spectra", "flatness", "crossings", "skewness", "steps", "milliseconds"), rows
end

# The periodogram at high frequencies, over its true value, of the whole record and of the part with matched ends.
function ends()
    rows = []
    n = 2000
    high(x) = (p = abs2.(WT.half_transform(x .- mean(x))) ./ length(x); mean(p[length(x)÷4+1:length(x)÷2]))
    level(G, dt) = mean(π*G(ω)/dt for ω in range(π/2dt, π/dt; length = 2001))
    # The published rule compares the values and the slopes at the two ends themselves (Schreiber and Schmitz 2000).
    function published(x)
        best, range = Inf, 1:n
        for i in 1:n÷10+1, j in i+9n÷10-1:n
            g = ((x[i] - x[j])^2 + (x[i+1] - x[i] - x[j] + x[j-1])^2)/var(@view x[i:j]; corrected = false)/(j - i + 1)
            g < best && ((best, range) = (g, i:j))
        end
        return range
    end
    for (name, G, dt) in (("sea, 15 samples per period", sea, 0.5), ("sea, 30 samples per period", sea, 0.25),
                          ("sea, 80 samples per period", sea, 0.1), ("spectrum of slope −5/3", turbulent, 0.5), ("path", path, 0.5))
        rng = StableRNG(11)
        found = [Float64[] for _ in 1:3]
        for _ in 1:40
            x = piece(rng, G, n, dt)
            foreach((f, part) -> push!(f, high(x[part])/level(G, dt)), found, (1:n, published(x), matched_ends(x).range))
        end
        push!(rows, (name, (g(f) for f in found for g in (median, maximum))...))
    end
    return ("record", "whole", "whole, worst", "published rule", "published rule, worst", "matched_ends", "matched_ends, worst"), rows
end

# The error of λ² for independent increments, from the likelihood, the flatness and the variance of the logarithms.
function mixtures()
    rows = []
    for n in (300, 3000, 30_000), λ² in (0.0, 0.02, 0.1, 0.3, 0.6, 1.5)
        R = n > 10_000 ? 200 : 500
        fits = map(1:R) do r
            rng = StableRNG(r)
            u = exp.(sqrt(λ²) .* randn(rng, n)) .* randn(rng, n)
            f, d = lognormal_mixture(u), u .- mean(u)
            (f.λ², max(log(mean(d .^ 4)/mean(d .^ 2)^2/3)/4, 0), max(var(log.(abs.(d))) - π^2/8, 0), abs(f.λ² - λ²) < 1.96f.error, f.p < 0.05)
        end
        push!(rows, (λ², n, (rms([f[k] for f in fits] .- λ²) for k in 1:3)..., mean(f[4] for f in fits), mean(f[5] for f in fits)))
    end
    return ("λ²", "samples", "likelihood", "flatness", "logarithms", "coverage", "called a mixture"), rows
end

# Records whose variance changes after a known time. The passage of the local kurtosis through 3, the width of windows
# with the least error of the logarithm of the variance, and the time that the memory of the variance gives.
function windows()
    rows = []
    n = 2^18
    for ρ in (0.0, 0.9), L in (100, 1000), V in (0.2, 1.0)
        m = (1 + ρ^2)/(1 - ρ^2)                              # the sum of the squares of ρ^|k|
        found = map(1:12) do r
            rng = StableRNG(r)
            g = randn(rng, n)
            for k in 2:n
                g[k] = ρ*g[k-1] + sqrt(1 - ρ^2)*g[k]
            end
            shift, steps = rand(rng, 0:L-1), sqrt(V) .* randn(rng, n÷L + 2)
            h = [steps[(k+shift)÷L+1] for k in 1:n]           # the logarithm of the variance
            x = exp.(h ./ 2) .* g
            widths = unique(round.(Int, exp.(range(log(4), log(20L); length = 50))))
            errors = map(widths) do w
                mean(1:max(w ÷ 2, 16):n-w+1) do i
                    e = log(var(@view(x[i:i+w-1]); corrected = false))
                    mean(y -> abs2(y - e), @view h[i:i+w-1])
                end
            end
            memory = variance_memory(x; longest = 5L)
            (something(variance_time(x, widths), NaN), widths[argmin(errors)], something(memory.decay, NaN)/(1 - exp(-1)), 4memory.spread)
        end
        push!(rows, (L, V, m, (f(getindex.(found, k)) for k in 1:4 for f in (mean, std))..., sqrt(6m*L/V)))
    end
    return ("L", "V", "m", "passage", "±", "best width", "±", "L from the memory", "±", "V from the memory", "±", "√(6mL/V)"), rows
end

const tables = (; tapers, bars, slopes, exponents, surrogates, ends, mixtures, windows)
for name in (isempty(ARGS) ? keys(tables) : Symbol.(ARGS))
    haskey(tables, name) || error("choose from $(join(keys(tables), ", "))")
    time = @elapsed (header, rows) = tables[name]()
    open(joinpath(@__DIR__, "data", "$name.csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        for row in (header, rows...)
            println(io, join((x isa AbstractString && occursin(',', x) ? "\"$x\"" : digits3(x) for x in row), ','))
        end
    end
    println(name, ": ", length(rows), " rows in ", round(Int, time), " s")
end
