# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

# All floating point numbers in an answer, whatever it is made of.
leaves(a::AbstractFloat) = Any[a]
leaves(a::Union{Symbol,Integer,Nothing,AbstractUnitRange{<:Integer}}) = Any[]
leaves(a::Union{Tuple,NamedTuple,AbstractArray}) = reduce(vcat, map(leaves, collect(values(a))); init = Any[])
leaves(a) = reduce(vcat, [leaves(getfield(a, f)) for f in fieldnames(typeof(a))]; init = Any[])
close(a, b, tolerance) = length(a) == length(b) && all(((x, y),) -> isequal(x, y) || abs(x - y) <= tolerance*(1 + abs(y)), zip(a, b))

# The same record in every type of number. Its values are exact in all of them.
rng = StableRNG(16)
eighths(n) = round.(1024 .* randn(rng, n)) ./ 1024
x = eighths(400)
wave, field = cumsum(x[1:120]), reshape(eighths(8*40), 8, 40)
complex_field = complex.(field, reverse(field; dims = 1))
waits = abs.(eighths(200)) .+ 1/64
level, step, start = 1/4, 1/8, 1/4
evaluated(f, T) = (f.parameters, f.loglikelihood, fitted_density(f, T(1)), fitted_survival(f, T(1)))
functions = (;
    waiting_times = (T, c) -> waiting_times(c(x), T(level); dt = T(step), together = T(step)),
    survival_curve = (T, c) -> survival_curve(c(waits); unfinished = T[1]),
    log_density = (T, c) -> log_density(c(waits); bins = 7),
    exponential = (T, c) -> fit_waits(c(waits), :exponential; to = T(2)),
    power = (T, c) -> fit_waits(c(waits), :power; from = T(start)),
    weibull = (T, c) -> fit_waits(c(waits), :weibull),
    stretched = (T, c) -> evaluated(fit_waits(c(waits), :stretched), T),
    stretched_range = (T, c) -> evaluated(fit_waits(c(waits), :stretched; from = T(start), to = T(2)), T),
    qexponential = (T, c) -> evaluated(fit_waits(c(waits) .^ 2, :qexponential), T),
    compare = (T, c) -> (f = fit_waits(c(waits), :weibull); compare_fits(f, fit_waits(c(waits), :exponential))),
    matched_ends = (T, c) -> matched_ends(c(wave)),
    spectrum = (T, c) -> spectrum(c(x); dt = T(step), segment = 100),
    snapshots = (T, c) -> wavenumber_spectrum(c(field); length = T(8), parts = 5),
    complex_snapshots = (T, c) -> wavenumber_spectrum(c(complex_field); length = T(8), parts = 5),
    space_time = (T, c) -> space_time_spectrum(c(field); length = T(8), dt = T(step), segment = 20),
    likelihood = (T, c) -> power_law(T.(1:200), c(waits)),
    logarithms = (T, c) -> power_law(T.(1:200), c(waits); method = :logarithms),
    structure = (T, c) -> structure_functions(c(wave), [1, 3, 9]; orders = [1, 2, 3], parts = 4),
    matched = (T, c) -> detrended_fluctuation(c(x), [4, 8, 20, 50]; parts = 8),
    corrected = (T, c) -> detrended_fluctuation(c(x), [6, 20, 50]; order = 2, method = :corrected, parts = 8),
    mixture = (T, c) -> lognormal_mixture(c(x)),
    correlation = (T, c) -> correlation_time(c(wave); dt = T(step), longest = T(4)),
    memory = (T, c) -> variance_memory(c(wave); dt = T(step), longest = T(1)),
    kurtosis = (T, c) -> local_kurtosis(c(x), [4, 10]),
    passage = (T, c) -> variance_time(c(x .^ 3), [4, 100]; dt = T(step)),
    precisions = (T, c) -> local_precisions(c(x), 10),
    fits = (T, c) -> fit_precisions(c(waits)),
    flux = (T, c) -> cumulative_flux(T.(-3:4), c(x[1:8])),
    split = (T, c) -> cascade_split(T.(-3:4), c(x[1:8]); at = T(5)/2),
    slopes = (T, c) -> cascade_slopes(T(1)/2, T(1)/4),
    analytic = (T, c) -> analytic_field(c(field); dim = 1),
    sings = (T, c) -> phase_singularities(c(complex_field); dx = T(1)/4, dt = T(1)/4, periodic = (true, false)),
    tracks = (T, c) -> track_singularities(cat(c(complex_field), c(circshift(complex_field, (1, 0))); dims = 3);
                                           length = (T(2), T(10)), dt = T(1)/2, periodic = (true, true)),
    winding = (T, c) -> winding_number(c(complex_field); periodic = true),
    wstats_sp = (T, c) -> winding_statistics([-2, -1, 0, 2, 3], T[1/10, 2/10, 3/10, 25/100, 15/100]; quad_points = 64),
    wstats_pr = (T, c) -> winding_statistics(T[-1, 1/2, 2], T[1/5, 1/2, 3/10], T[3/2]),
    cpers = (T, c) -> charged_persistence(c(complex_field); dx = T(1)/4, dt = T(1)/4, periodic = (true, false)),
    pzeros = (T, c) -> protected_zeros(c(complex_field); levels = T[0, 1/2], periodic = (true, false)),
    zdens = (T, c) -> zero_density_gaussian(c(complex_field); dx = T(1)/4, dt = T(1)/4, periodic = (true, false)),
    zcut = (T, c) -> zero_density_cutoff(T(5)/2, T(1)/2; ratio = T(100), sided = :positive),
    gcorr = (T, c) -> gaussian_charge_correlation(s -> exp(-s^2/2), s -> -s*exp(-s^2/2), s -> (s^2 - 1)*exp(-s^2/2), T[1, 2]),
    locdec = (T, c) -> local_spectral_decomposition(c(complex_field); tiles = (2, 2), dx = T(1)/4, dt = T(1)/4, periodic = (true, false)),
    eulerc = (T, c) -> euler_characteristic_curve(c(complex_field), T[1/4, 1, 2]; dx = T(1)/4, dt = T(1)/4, periodic = (true, false)),
    fourth = (T, c) -> fourth_order_topology(c(complex_field); levels = T[0, 1, 2], dx = T(1)/4, dt = T(1)/4, periodic = (true, false)))
for name in keys(functions)
    known = leaves(functions[name](Float64, identity))
    for (T, tolerance) in ((Float32, 2f-3), (Double64, 1e-6), (BigFloat, 1e-6))
        convert_all(a) = eltype(a) <: Complex ? Complex{T}.(a) : T.(a)
        found = leaves(functions[name](T, convert_all))
        all(a -> a isa T, found) && close(Float64.(found), known, tolerance) || println("look at $name in $T")
        @test !isempty(found) && all(a -> a isa T, found)
        @test close(Float64.(found), known, tolerance)
    end
end
# Random records in every type have its digits, and the surrogates keep what they should to its last digits.
for T in (Float32, Float64, Double64, BigFloat)
    tolerance = 1000eps(T)
    a, b = gaussian_signal(ω -> exp(-ω^2), 60; dt = T(1)/2, rng), fractional_noise(T(3)/10, 50; rng)
    @test eltype(a) == T && eltype(b) == T && abs(sum(a)) < tolerance
    @test eltype(random_waits(:weibull, 5; τ = T(2), c = T(3)/2, rng)) == T
    v = T.(wave)
    for kind in (:phases, :shuffled, :adjusted, :iterated)
        y = surrogate(v; kind, rng)
        @test eltype(y) == T && abs(sum(y) - sum(v)) < tolerance*sum(abs, v)
        kind === :phases && @test abs(sum(abs2, y)/sum(abs2, v) - 1) < tolerance
    end
end
# The best q of exponential waits lies at the edge of its family, and the exponent of a path at the edge of its range.
for _ in 1:100
    t = random_waits(:exponential, 100; τ = 1f0, rng)
    f, g = fit_waits(t, :qexponential), fit_waits(Float64.(t), :qexponential)
    @test f.parameters.q isa Float32 && f.parameters.q ≈ g.parameters.q && f.loglikelihood ≈ g.loglikelihood
end
@test detrended_fluctuation(cumsum(cumsum(randn(rng, Float32, 2000))), [4, 8, 16, 32]).error isa Float32
# The incomplete gamma function of number types for which there is no other, on both sides of its change of method.
for s in (0.1, 1.5, 20.0), x in (0.05, 1.0, 2.6, 30.0)
    p, q = WT.gamma_shares(Double64(s), Double64(x))
    known = gamma_inc(big(s), big(x))
    @test abs(p - known[1]) < 1e-28 && abs(q - known[2]) < 1e-28
end
@test first(WT.gamma_shares(big(20.0), big(1e-9))) ≈ big(1e-9)^20/factorial(big(20)) rtol = 1e-8
# Exact answers to seventy digits.
big_x = BigFloat.(x[1:60])
s = spectrum(big_x; dt = big(1)/8, segment = 60)
w = [sinpi(big(j)/60)^2 for j in 0:59]
y = w .* (big_x .- sum(w .* big_x)/sum(w))
@test (sum(s.density) - s.density[end]/2)*s.frequencies[1] ≈ sum(abs2, y)/sum(abs2, w) rtol = 1e-70
f = detrended_fluctuation(big.(-10:10), [4, 6, 9])
@test f.fluctuation .^ 2 ≈ [big((s^2 - 1)*(s^2 - 4))/720 for s in (4, 6, 9)] rtol = 1e-70
f = power_law(big.(1:20), 3 .* big.(1:20) .^ (-big(5)/2))
@test f.exponent ≈ -big(5)/2 rtol = 1e-70
@test log_density(big.([1, 1, 2, 4, 4, 8]); bins = 3, step = 1).error[1] ≈ sqrt(big(2))/6 rtol = 1e-70
@test fit_waits(big.([1, 2, 6]), :exponential).parameters.τ ≈ 3 rtol = 1e-70
@test fit_waits(big.([1, 2, 4]), :power; from = 1, to = 4).errors.γ ≈ inv(log(big(2))) rtol = 1e-70
@test iszero(WT.best_rate(big"1.0", 2, big"1.0"))
@test cascade_slopes(big(1)/3, 1).action ≈ -big(2)/9 rtol = 1e-70
# Exact 70-digit wave-zero and phase-singularity identities.
@test zero_density_gaussian(big.([2, -1, -1]), [big"0", sqrt(big(3)), -sqrt(big(3))], fill(big(1)/3, 3)).density ≈ inv(big(π)) rtol = 1e-70
@test zero_density_cutoff(big(5)/2, big(1)/2; ratio = big(10)^20, sided = :positive).asymptotic_dimensionless / (big(10)^5) ≈ big(3)/2 rtol = 1e-70
f_big(s) = exp(-s^2/2); df_big(s) = -s*exp(-s^2/2); d2f_big(s) = (s^2 - 1)*exp(-s^2/2)
gc_big = gaussian_charge_correlation(f_big, df_big, d2f_big, [big(2)])
@test gc_big.screening_integral[1] ≈ (big(4)/expm1(big(4)) - 1)/(2*big(π)) rtol = 1e-70
r_big(h) = exp(-(h[1]^2 + h[2]^2)/2)
dr_big(h) = (-h[1]*r_big(h), -h[2]*r_big(h))
d2r_big(h) = [(h[1]^2 - 1)*r_big(h)  h[1]*h[2]*r_big(h); h[1]*h[2]*r_big(h)  (h[2]^2 - 1)*r_big(h)]
gc_an_big = gaussian_charge_correlation(r_big, dr_big, d2r_big, [(big(2), big(0))])
@test gc_an_big.G[1] ≈ gc_big.G[1] rtol = 1e-70
@test eltype(gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/2), 8, 8; length = (big(4), big(4)), rng)) == Complex{BigFloat}
