# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function mode_series(a)
    a isa AbstractVector{<:Complex} && !isempty(a) ||
        throw(ArgumentError("give one Fourier mode as a nonempty vector of complex values"))
    all(isfinite, a) || throw(ArgumentError("NaN or Inf stands in the Fourier mode"))
    return collect(float(eltype(a)), a)
end

function mode_intensity_anchored(a, intensities)
    v = intensities ? record(a; name = "intensities") : mode_series(a)
    intensities && any(<(0), v) && throw(ArgumentError("the intensities must be nonnegative"))
    T = real(eltype(v))
    top = maximum(abs, v)
    top > 0 || throw(ArgumentError("the mean intensity must be positive"))
    # Two-step power-of-two scaling avoids rounding tiny differences between
    # nearly equal intensities and stays finite even for subnormal inputs.
    e = exponent(top)
    half_e = e ÷ 2
    p1, p2 = ldexp(one(T), -half_e), ldexp(one(T), -(e - half_e))
    q1, q2 = ldexp(one(T), half_e), ldexp(one(T), e - half_e)
    I = if intensities
        [(x * p1) * p2 for x in v]
    else
        [abs2((z * p1) * p2) for z in v]
    end
    n = length(I)
    I0 = minimum(I)/2 + maximum(I)/2
    d = I .- I0
    md = sum(d)/n
    d .-= md
    m = I0 + md
    mean_intensity = if intensities
        (m * q1) * q2
    elseif abs(e) < 200
        (((m * q1) * q1) * q2) * q2
    else
        W = promote_type(T, Float64)
        T(exp(log(W(m)) + W(2*e)*log(W(2))))
    end
    isfinite(mean_intensity) && mean_intensity > 0 ||
        throw(ArgumentError("the mean intensity is out of range: rescale the mode"))
    return mean_intensity, I ./ m, d ./ m
end

mode_intensity(a, intensities) = ((mi, s, _) = mode_intensity_anchored(a, intensities); (mi, s))

# Form each moment in units of its Gaussian value before taking the mean.
function mode_moments(s, orders)
    p = [whole("orders", q) for q in orders]
    isempty(p) && throw(ArgumentError("give at least one moment order"))
    T, n = eltype(s), length(s)
    smax = maximum(s)
    W = promote_type(T, Float64)
    lim = log(W(floatmax(T))) - 4
    moments = map(p) do q
        q == 1 && return one(T)
        if q <= 12 && W(q)*log(W(smax)) < lim
            return sum(t -> prod(j -> t/j, 1:q), s)/n
        end
        M = W(q)*log(W(smax))
        acc = sum(t -> t > 0 ? exp(W(q)*log(W(t)) - M) : zero(W), s)
        # Double64 lacks a native loggamma method; evaluate loggamma in BigFloat when W is wider than Float64.
        lg = W === Float64 ? loggamma(W(q) + 1) :
             W === BigFloat ? loggamma(W(q) + 1) :
             W(loggamma(BigFloat(q) + 1))
        return T(exp(M + log(acc) - lg - log(W(n))))
    end
    return p, moments
end

# Unit-mean intensities and rescaled waits both start at zero. Retain empty bins.
function scaled_density(s, bins)
    T, n = eltype(s), length(s)
    edges = collect(range(zero(T), maximum(s); length = bins + 1))
    centres = [(edges[i] + edges[i+1])/2 for i in 1:bins]
    counts = zeros(Int, bins)
    for x in s
        counts[min(searchsortedlast(edges, x), bins)] += 1
    end
    return (; edges, centres, counts, density = T.(counts) ./ n ./ diff(edges))
end

function exponential_gap(sorted)
    T, n = eltype(sorted), length(sorted)
    return maximum(eachindex(sorted)) do i
        F = -expm1(-sorted[i])
        max(T(i)/n - F, F - T(i-1)/n)
    end
end

"""
    mode_amplitude_pdf(a; bins = 25, orders = 1:4, trials = 0,
                       intensities = false, rng = Random.default_rng())

Compare one complex Fourier mode with a circular Gaussian mode. Give snapshots
of the mode, or its nonnegative squared moduli with `intensities = true`.
The field `s` holds the intensities divided by their positive `mean_intensity`.
The `edges` run from zero to the largest `s`, with the last endpoint included.
Compare the `density` from the bin `counts` and the empirical `survival`
(fraction strictly above each centre) with `rpa_density` and `rpa_survival`,
both `exp(−s)` at the `centres`.

The Gaussian law gives one for each of the `moments`, the means of `s^p/p!`
at the requested positive integer `orders`, as in
[Nazarenko (2011)](@cite:Nazarenko2011), Chapter 11. Random phases and
independent amplitudes alone allow other laws, as stressed by
[Choi et al. (2005)](@cite:Choi2005d), Section 2.1.

The Kolmogorov–Smirnov `distance` uses the individual samples. With positive
`trials` the probability `p` counts equally large or larger distances,
including the observation, after fitting the mean anew to each independent
exponential sample as in [Lilliefors (1969)](@cite:Lilliefors1969).
Otherwise `p` is `nothing`. Thin correlated snapshots before using this test.

```jldoctest
julia> using WaveTurbulence

julia> f = mode_amplitude_pdf([1, 3, 0, 4]; intensities = true, bins = 2);

julia> f.mean_intensity, f.counts, f.moments[2]
(2.0, [2, 2], 0.8125)
```
"""
function mode_amplitude_pdf(a; bins = 25, orders = 1:4, trials = 0, intensities::Bool = false,
                            rng::AbstractRNG = TaskLocalRNG())
    bins, trials = whole("bins", bins), whole("trials", trials, 0)
    mean_intensity, s = mode_intensity(a, intensities)
    orders, moments = mode_moments(s, orders)
    h = scaled_density(s, bins)
    T, n, sorted = eltype(s), length(s), sort(s)
    survival = [T(n - searchsortedlast(sorted, c))/n for c in h.centres]
    distance = exponential_gap(sorted)
    p = if trials > 0
        larger = count(1:trials) do _
            sample = random_waits(:exponential, n; τ = one(T), rng)
            sample ./= sum(sample)/n
            exponential_gap(sort!(sample)) >= distance
        end
        T(larger + 1)/(trials + 1)
    end
    return (; mean_intensity, s, h..., survival, rpa_density = exp.(-h.centres),
            rpa_survival = exp.(-h.centres), orders, moments, distance, p, trials)
end

# For small x sum the complementary series obtained by Poisson summation.
# The original series would cancel many terms of opposite sign.
function kuiper_tail(x::T) where T
    small = x < T(4)/5
    u = small ? T(π)^2/(2x^2) : 2x^2
    factor = small ? sqrt(2T(π))*T(π)^2/x^3 : T(2)
    total, j = zero(T), 1
    while true
        z = u*j^2
        term = (small ? j^2 : 2z - 1)*exp(-z)
        total += term
        term <= eps(T)*total && break
        j += 1
    end
    return clamp(small ? 1 - factor*total : factor*total, zero(T), one(T))
end

"""
    phase_uniformity(a; phases = false)

Test whether a complex Fourier mode points equally often in all directions.
This checks the random-phase assumption separately from mode amplitudes, as
discussed in [Choi et al. (2005)](@cite:Choi2005d). Exact zeros have no phase. The test
omits them, reports `zero_count` and uses the remaining `n` samples.
With `phases = true` give angles in radians, including zero.

The mean resultant length `R` gives the statistic `Z = n R²` of
[Rayleigh (1880)](@cite:Rayleigh1880). Its tail `p_rayleigh` uses an
asymptotic expansion through order `1/n²` (`1` identically for `n = 1`).
Opposite peaks can cancel in this test.
The rotation-invariant `V` of [Kuiper (1960)](@cite:Kuiper1960) adds the
largest deviations above and below the uniform distribution. The asymptotic
tail `p_kuiper` (`1` for `n = 1`) uses the Stephens finite-sample adjustment
`Vstar = V(√n + 0.155 + 0.24/√n)` as given in
[Press et al. (2007)](@cite:Press2007), page 739, equation (14.3.25).
Both probabilities are approximations for independent marginal phases of
one mode and do not test independence across distinct modes.

```jldoctest
julia> using WaveTurbulence

julia> f = phase_uniformity(repeat([1im, -1im], 50));

julia> f.R < 1e-12, f.p_kuiper < 1e-4
(true, true)
```
"""
function phase_uniformity(a; phases::Bool = false)
    φ = if phases
        angle.(cis.(record(a; name = "phases")))
    else
        angle.(filter(!iszero, mode_series(a)))
    end
    T, n = eltype(φ), length(φ)
    n > 0 || throw(ArgumentError("give a nonzero Fourier mode to measure its phase"))
    R = min(abs(sum(cis, φ))/n, one(T))
    Z = n*R^2
    correction = 1 + Z*(2 - Z)/(4n) - Z*(24 - Z*(132 - Z*(76 - 9Z)))/(288T(n)^2)
    p_rayleigh = n == 1 ? one(T) : clamp(exp(-Z)*correction, zero(T), one(T))
    u = sort!(map(φ) do x
        r = x < 0 ? x/(2T(π)) + one(T) : x/(2T(π))
        r >= one(T) ? zero(T) : r
    end)
    plus = maximum(i -> T(i)/n - u[i], 1:n)
    minus = maximum(i -> u[i] - T(i-1)/n, 1:n)
    V = plus + minus
    Vstar = V*(sqrt(T(n)) + T(155)/1000 + T(24)/100/sqrt(T(n)))
    p_kuiper = n == 1 ? one(T) : kuiper_tail(Vstar)
    return (; n, zero_count = length(a) - n, R, Z, p_rayleigh, V, Vstar, p_kuiper)
end

"""
    mode_cumulants(a; orders = 1:6, intensities = false)

Measure departures from the exponential intensity law of a circular Gaussian
mode in [Nazarenko (2011)](@cite:Nazarenko2011), Section 11.1. Give the
complex mode or, with `intensities = true`, its squared moduli. For each
integer order `p` from one to six, `moments` gives the intensity moment
divided by `p! n^p`, where `n` is the positive `mean_intensity`. The field
`excess` subtracts one from these ratios. The field `cumulants` divides the
intensity cumulant by `(p−1)! n^p`, also giving one in the exponential law.

The empirical cumulants use central moments with the full sample size as
divisor. The normalized fourth cumulant `c4 = ⟨|a|⁴⟩/(2n²) − 1` assumes a
centred circular mode. Large high moments can be driven by very few waves.

```jldoctest
julia> using WaveTurbulence

julia> f = mode_cumulants([1im, -1im, 1im, -1im]);

julia> f.c4, f.cumulants[2]
(-0.5, 0.0)
```
"""
function mode_cumulants(a; orders = 1:6, intensities::Bool = false)
    mean_intensity, s, δ = mode_intensity_anchored(a, intensities)
    p = [whole("orders", q) for q in orders]
    all(<=(6), p) || throw(ArgumentError("give cumulant orders from one to six"))
    _, moments = mode_moments(s, p)
    T, n = eltype(s), length(s)
    # The Bell recursion on the anchored relative deviation δ = s − 1 has zero
    # first moment and preserves tiny fluctuations near constant intensity.
    μ, κ = zeros(T, maximum(p)), zeros(T, maximum(p))
    for r in 2:maximum(p)
        μ[r] = sum(t -> t^r, δ)/n
        κ[r] = μ[r]
        for j in 2:r-2
            κ[r] -= binomial(r-1, j-1)*κ[j]*μ[r-j]
        end
    end
    κ[1] = one(T)
    cumulants = [κ[q]/factorial(q-1) for q in p]
    m2 = maximum(p) >= 2 ? μ[2] : sum(abs2, δ)/n
    return (; mean_intensity, orders = p, moments, excess = moments .- 1, cumulants,
            c4 = (m2 - one(T))/2)
end
