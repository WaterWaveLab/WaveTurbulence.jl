# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Every refusal names the argument and says what is wrong with it or what to give instead.
function refused(call, words)
    try
        call()
    catch e
        e isa ArgumentError && occursin(words, e.msg) && return true
        println("expected \"", words, "\", got ", e)
        return false
    end
    println("nothing refused where \"", words, "\" was expected")
    return false
end
x = [1.0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 12, 5, 6, 7, 1, 2, 3, 2, 4, 3]
gap, still = [1.0, NaN, 2, 3, 4, 5, 6, 7], fill(2.0, 30)
w = waiting_times(x, 4)

@test refused(() -> spectrum("sea"), "give the record as a vector of real numbers")
@test refused(() -> spectrum([1.0 2; 3 4]), "give the record as a vector of real numbers")
@test refused(() -> spectrum(x .+ im), "give the record as a vector of real numbers")
@test refused(() -> spectrum([1, 2]), "give at least 4 values in the record (got 2)")
for f in (spectrum, x -> waiting_times(x, 1), surrogate, matched_ends, x -> structure_functions(x, [1, 2]; parts = 2),
          x -> detrended_fluctuation(x, [4, 6]), correlation_time, variance_memory, x -> local_kurtosis(x, [3]), x -> local_precisions(x, 3))
    @test refused(() -> f(gap), "NaN or Inf stands in the record: cut the gaps out or fill them first")
end
for f in (matched_ends, x -> structure_functions(x, [1, 2]), x -> detrended_fluctuation(x, [4, 6]), correlation_time, variance_memory)
    @test refused(() -> f(still), "the record never changes")
end
for dt in (0, -1, NaN, Inf)
    @test refused(() -> spectrum(x; dt), "dt must be a positive finite number (got $dt)")
    @test refused(() -> gaussian_signal(ω -> 1.0, 8; dt), "dt must be a positive finite number (got $dt)")
end

@test refused(() -> gaussian_signal(ω -> 1.0, 2), "n must be a whole number of at least 3 (got 2)")
@test refused(() -> gaussian_signal(ω -> 1.0 - ω, 8), "the spectrum must be finite and never negative")
@test refused(() -> gaussian_signal(ω -> 1/(ω > 1), 8), "the spectrum must be finite and never negative")
@test refused(() -> fractional_noise(1, 8), "H must lie between 0 and 1 (got 1)")

@test refused(() -> waiting_times(x, NaN), "the level must be finite")
@test refused(() -> waiting_times(x, 1; together = -1), "together must be a time of zero or more")
@test refused(() -> waiting_times(x, 1; event = :peak), "event is :crossing or :sample (got :peak)")
@test refused(() -> survival_curve([1.0, 0]), "waits must be positive")
@test refused(() -> survival_curve([1.0]; unfinished = [-1]), "unfinished waits must not be negative")
@test refused(() -> survival_curve(Float64[]), "give at least 1 values in the waits (got 0)")
@test refused(() -> log_density([1, 1]), "the values must be positive and not all equal")
@test refused(() -> log_density([1, 2.5]; step = 1), "the values are no multiples of the step 1")
@test refused(() -> log_density([1, 2]; bins = 0), "bins must be a whole number of at least 1 (got 0)")

@test refused(() -> fit_waits([1, 2, 3], :gauss), "choose one of the laws :exponential, :stretched, :weibull, :qexponential or :power (got :gauss)")
@test refused(() -> fit_waits([1, 2, 3], :power), "a power law needs a shortest wait: give from > 0")
@test refused(() -> fit_waits([1, 2, 3], :exponential; from = 3, to = 2), "give a range with 0 ⩽ from < to (got 3 and 2)")
@test refused(() -> fit_waits([1, 2, -3], :exponential), "the waits must be positive")
@test refused(() -> fit_waits([1, 2, 3], :weibull; from = 2), "the range from 2 to Inf holds 2 waits, too few for the weibull law")
@test refused(() -> fit_waits([4, 4], :exponential; unfinished = [2]), "at least two distinct durations")
@test refused(() -> random_waits(:weibull, 3; τ = 1), "the weibull law has the parameters τ and c: give τ = …, c = …")
@test refused(() -> random_waits(:weibull, 3; τ = 1, c = -1), "do not belong to the weibull law")
@test refused(() -> random_waits(:power, 3; γ = 2), "from > 0 for a power law")
@test refused(() -> random_waits(:power, 3; γ = 0.5, from = 1), "no finite total on the range: give a finite `to`")
f = fit_waits([1, 2, 3], :exponential)
@test refused(() -> compare_fits(f, f), "give the fits of two different laws")
@test refused(() -> compare_fits(f, fit_waits([1, 2, 4], :weibull)), "must be fitted to the same waits on the same range")
@test refused(() -> goodness_of_fit(f; trials = 0), "trials must be a whole number of at least 1 (got 0)")

@test refused(() -> surrogate(x; kind = :fourier), "kind is :phases, :shuffled, :adjusted or :iterated (got :fourier)")
@test refused(() -> surrogate(x; iterations = 0), "iterations must be a whole number of at least 1 (got 0)")
@test refused(() -> matched_ends(x; keep = 0), "keep is a share of the record between 0 and 1 (got 0)")
@test refused(() -> comparison_rank(1.0, Float64[]), "at least one other")
@test refused(() -> comparison_rank(1.0, [NaN]), "must be finite numbers")
@test refused(() -> comparison_rank(1.0, [2]; side = :left), "side is :larger, :smaller or :both (got :left)")
@test refused(() -> comparison_rank(maximum, x; trials = 0), "trials must be a whole number of at least 1 (got 0)")

@test refused(() -> spectrum(x; segment = 50), "the segment of 50 samples is longer than the record of 21: give a shorter one")
@test refused(() -> spectrum(x; segment = 2), "segment must be a whole number of at least 4 (got 2)")
@test refused(() -> spectrum(x; overlap = 1), "overlap is a share of the segment, 0 ⩽ overlap < 1 (got 1)")
@test refused(() -> spectrum(x; taper = t -> 0.0), "the taper must be finite and not zero everywhere")
@test refused(() -> wavenumber_spectrum(ones(2, 2)), "give at least 3 points and 1 snapshots (got 2 and 2)")
@test refused(() -> wavenumber_spectrum([1, NaN, 2]), "NaN or Inf stands in the field")
@test refused(() -> wavenumber_spectrum(ones(2, 2, 2)), "give the field as a vector, or as a matrix with a snapshot in each column")
@test refused(() -> wavenumber_spectrum(x; length = 0), "length must be a positive finite number (got 0)")
@test refused(() -> space_time_spectrum(x), "give at least 3 points and 4 snapshots (got 21 and 1)")
@test refused(() -> power_law(1:3, 1:4), "give as many values y as x (got 4 and 3)")
@test refused(() -> power_law(1:9, 1:9; method = :median), "method is :likelihood or :logarithms (got :median)")
@test refused(() -> power_law(1:9, 1:9; from = 8), "the range from 8 to Inf holds 2 points, and 3 are needed")
@test refused(() -> power_law(1:9, 1:9; from = 8, to = 1), "give a range with 0 ⩽ from < to (got 8 and 1)")
@test refused(() -> power_law(1:9, -1:7), "the values y must not be negative")
@test refused(() -> power_law(1:9, 0:8; method = :logarithms), "use method = :likelihood")
@test refused(() -> power_law(ones(5), 1:5), "the points x are all equal")
for fraction in (0, -0.1, 1.1, NaN)
    @test refused(() -> power_law(1:5, 1:5; independent = fraction), "independent must be a fraction")
end
@test refused(() -> power_law(1:9, [0, 0, 0, 0, 0, 0, 0, 5, 1]), "too many values y are zero: no power law fits them best")
@test refused(() -> power_law((; a = 1)), "give the answer of spectrum or of wavenumber_spectrum")

@test refused(() -> structure_functions(x, [1]), "give at least two different lags, from 1 to 5 samples for this record")
@test refused(() -> structure_functions(x, [1, 2]; orders = [-1]), "the orders must be finite numbers above −1")
@test refused(() -> structure_functions(repeat([1, 2], 20), [1, 2]; orders = [-0.5]), "the increment vanishes at lag 2")
@test refused(() -> structure_functions(x, [1, 2]; parts = 1), "parts must be a whole number of at least 2 (got 1)")
@test refused(() -> detrended_fluctuation(x, [3, 9]), "windows must be a whole number of at least 4 (got 3)")
@test refused(() -> detrended_fluctuation(x, [4, 99]), "give at least two different windows, from 4 to 21 samples for this record")
@test refused(() -> detrended_fluctuation(x, [4, 9]; method = :best), "method is :matched, :corrected or :plain (got :best)")
@test refused(() -> detrended_fluctuation(x, [4, 9]; order = 0), "order must be a whole number of at least 1 (got 0)")
@test refused(() -> lognormal_mixture(x[1:9]), "give at least 20 values in the increments (got 9)")
@test refused(() -> lognormal_mixture(still), "the increments are all equal")
@test refused(() -> lognormal_mixture([zeros(30); 1:9]), "more than half of the increments are equal: take a larger lag or a finer record")
@test refused(() -> lognormal_mixture(repeat([-1, 1], 20)), "the increments do not resolve a mixture")

@test refused(() -> correlation_time(x; longest = 0.5), "longest must lie between one step and the length of the record (got 0.5)")
@test refused(() -> correlation_time(x; longest = 21), "longest must lie between one step and the length of the record (got 21)")
@test refused(() -> local_kurtosis(x, [1]), "widths must be a whole number of at least 2 (got 1)")
@test refused(() -> local_kurtosis(x, [22]), "a window is longer than the record of 21 samples: give shorter widths")
@test refused(() -> local_precisions(x, 22), "the width of 22 samples is longer than the record of 21")
@test refused(() -> local_precisions(x, 3; step = 0), "step must be a whole number of at least 1 (got 0)")
@test refused(() -> fit_precisions([1, 1, 1]), "the precisions must be positive and not all equal")
@test refused(() -> fit_precisions([1, 2, Inf]), "NaN or Inf stands in the precisions")

@test refused(() -> cumulative_flux(1:3, 1:2), "give one of the rates for each wavenumber (got 2 for 3)")
@test refused(() -> cascade_split(1:3, 1:2; at = 1), "give one of the losses for each wavenumber (got 2 for 3)")
@test refused(() -> cascade_split(1:3, 1:3; at = 2), "the wavenumber 2 belongs to a wave: choose a cut between two waves")
@test refused(() -> cascade_split(1:3, 1:3; at = -1), "at must be a positive finite number (got -1)")
@test refused(() -> cascade_slopes(1, 0), "only for 0 < α < 1 (got α = 1)")
@test refused(() -> cascade_slopes(0.5, NaN), "the exponent β must be finite")

@test refused(() -> log_density([0.001, 2]; step = 1), "the values are no multiples of the step 1")
for c in (-1.0, NaN, Inf), to in (4.0, Inf)
    @test refused(() -> fit_waits([1, 2, 3], :exponential; unfinished = [c], to), "unfinished waits")
end

# Wave-zero and phase-singularity argument validation messages.
zc = [complex(i - 2.3, j - 1.7) for i in 1:4, j in 1:4]
@test refused(() -> analytic_field(zc), "give a real array to lift with analytic_field")
@test refused(() -> analytic_field(ones(4, 4); dim = 3), "dim must lie between 1 and 2")
@test refused(() -> phase_singularities(ones(4, 4)), "lift a real field with analytic_field first")
@test refused(() -> phase_singularities(zc; method = :newton), "method is :bilinear, :triangulation or :plaquette")
@test refused(() -> phase_singularities(zc; dy = 1.0, dt = 1.0), "give either dy or dt")
@test refused(() -> phase_singularities(zc; periodic = :yes), "periodic must be a Bool or a pair")
@test refused(() -> track_singularities(zc), "three-dimensional array")
@test refused(() -> winding_number(ones(5)), "give a complex wave vector or matrix")
@test refused(() -> winding_number([0.0im, 1.0 + 0im, 2.0 + 0im]), "the wave vanishes at a sample")
@test refused(() -> winding_statistics([1, 2], [-1.0, 1.0]), "weights must be finite and nonnegative")
@test refused(() -> charged_persistence(ones(4, 4)), "lift a real field with analytic_field first")
@test refused(() -> protected_zeros((; foo = 1)), "result of charged_persistence")
@test refused(() -> zero_density_cutoff(2.0, 0.5; ratio = 1.0), "ratio must exceed 1")
@test refused(() -> zero_density_cutoff(2.0, 0.5; sided = :left), "sided is :both or :positive")
@test refused(() -> gaussian_charge_correlation(s -> 2*exp(-s^2), s -> 0.0, s -> -1.0, [1.0]), "f(0) = 1")
@test refused(() -> singularity_correlations((; x = [1.0], y = [1.0], charge = [1]), [2.0, 1.0]; periodic = false, area = 1.0), "strictly increasing")
@test refused(() -> local_spectral_decomposition(zc; tiles = (10, 10)), "too many tiles")
@test refused(() -> euler_characteristic_curve(zc, [-1.0]), "levels must be finite and nonnegative")
@test refused(() -> fourth_order_topology(fill(1.0 + 0im, 6, 6)), "spectral covariance is singular")
