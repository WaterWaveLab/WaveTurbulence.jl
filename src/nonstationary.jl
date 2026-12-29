# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Log coordinates relative to the first element, preserving tight spreads via log1p.
function anchored_log(v)
    T = eltype(v)
    base = first(v)
    shift = log(base)
    δ = map(v) do u
        r = u/base
        T(0.5) < r < T(2) ? log1p((u - base)/base) : log(u) - shift
    end
    return δ, shift
end

# Fit a straight line in the coordinates of each model. Work with centred
# residuals even when the extrapolated intercept is very far from the data.
function evolution_line(x, y)
    T, n = eltype(x), length(x)
    mx, my = sum(x)/n, sum(y)/n
    dx, dy = x .- mx, y .- my
    slope = line_slope(dx, dy, ones(T, n))
    residual = dy .- slope .* dx
    rss = sum(abs2, residual)
    error = n > 2 ? sqrt(rss/(n-2)/sum(abs2, dx)) : T(NaN)
    return (; slope, intercept = my - slope*mx, error, rss, residual)
end

# Include the unknown variance of the errors in the parameter count.
function decay_score(rss::T, n, k) where T
    n > k + 1 || return T(Inf)
    return n*log(rss/n) + 2k + T(2k*(k+1))/(n-k-1)
end

function shifted_decay(t, y_δ, y_shift)
    T, n = eltype(t), length(t)
    first_t, last_t = extrema(t)
    span = last_t - first_t
    u = (t .- first_t) ./ span
    # The earliest shifted time is span*exp(q). The log1p form retains the
    # curvature even when the optimum is close to an exponential decay.
    coord(q) = log1p.(u ./ exp(q))
    bound = -log(eps(T))/2
    q = peak(z -> -evolution_line(coord(z), y_δ).rss, -bound, bound; scan = 64)
    τ = span*exp(q)
    t0 = τ - first_t
    t0 > -first_t || throw(ArgumentError("the fitted origin cannot be resolved: shift the time axis"))
    x = coord(q)
    fit = evolution_line(x, y_δ)
    # A free origin costs both one degree of freedom and the component of
    # the log-time direction parallel to the derivative with respect to it.
    information = evolution_line(inv.(u .+ exp(q)), x).rss
    at_boundary = abs(q) >= bound - max(T(1e-4), 16sqrt(eps(T))*bound) || allequal(y_δ)
    log_amplitude = y_shift + fit.intercept - fit.slope*log(τ)
    amplitude = exp(log_amplitude)
    identified = !at_boundary && information > 0 && !iszero(fit.slope) && isfinite(amplitude)
    error = identified ? sqrt(fit.rss/(n-3)/information) : T(NaN)
    return (; exponent = -fit.slope, amplitude, log_amplitude, t0, boundary = at_boundary,
            error, rss = fit.rss, aicc = decay_score(fit.rss, n, 4))
end

"""
    decay_exponent(t, E; from = -Inf, to = Inf, virtual_origin = false)

Compare algebraic power-law and viscous exponential stages of free energy decay.
This distinguishes the two decay regimes observed in laboratory wave turbulence
by [Deike et al. (2015)](@cite:Deike2015), Figure 13. The fits use the same
positive energies between `from` and `to` inclusive, with equal weights in
`log E`. A decay alone need not identify its mechanism, as discussed by
[Falcon and Mordant (2022)](@cite:Falcon2022), Section 7.2.

The `power_law` is `A (t + t0)^(−exponent)`. By default `t0` is zero and
only positive times count. With `virtual_origin = true` the earliest shifted
time is fitted on a logarithmic scale between `√eps` and `1/√eps` times the
time span. Very distant origins and their amplitudes are poorly determined.
The `exponential` is `E₀ exp(−2γ t)`, where `rate` is the amplitude damping
rate `γ` and `dissipation_time` is the energy decay time `1/(2γ)`.

Each fit gives its `amplitude`, `log_amplitude`, the standard `error` of
the exponent or rate for independent log errors, the residual sum of
squares `rss` and the corrected information criterion `aicc`. The
`power_law` record also reports `boundary`, true when a `virtual_origin`
search hits its search limit or is unidentified on constant energy (in
which case `error` is `NaN`). The AICc counts the noise variance
and omits a common additive constant. The `preferred` model has smaller AICc,
using the smaller residual in a tie (preferring the simpler `:exponential`
on an exact tie when `virtual_origin = true`) or if either AICc is undefined
(reported as infinity). A negative exponent or rate indicates growth.

```jldoctest
julia> using WaveTurbulence

julia> f = decay_exponent(1:12, 3 ./ sqrt.(1:12));

julia> f.preferred, f.power_law.exponent ≈ 0.5
(:power_law, true)
```
"""
function decay_exponent(t, E; from::Real = -Inf, to::Real = Inf, virtual_origin::Bool = false)
    times, energies = record(t; name = "times"), record(E; name = "energies")
    length(times) == length(energies) || throw(ArgumentError("give one energy per time"))
    from < to || throw(ArgumentError("give a time interval with from < to"))
    keep = [from <= s <= to && (virtual_origin || s > 0) && e > 0 for (s, e) in zip(times, energies)]
    T = float(promote_type(eltype(t), eltype(E)))
    x, e_keep = T.(times[keep]), T.(energies[keep])
    n, least = length(x), virtual_origin ? 4 : 3
    length(unique(x)) >= least ||
        throw(ArgumentError("give positive energies at $least or more distinct admissible times in the interval"))
    y_δ, y_shift = anchored_log(e_keep)
    power_law = if virtual_origin
        shifted_decay(x, y_δ, y_shift)
    else
        lx_δ, lx_shift = anchored_log(x)
        f = evolution_line(lx_δ, y_δ)
        log_amplitude = y_shift + f.intercept - f.slope*lx_shift
        (; exponent = -f.slope, amplitude = exp(log_amplitude), log_amplitude, t0 = zero(T),
         boundary = false, error = f.error, rss = f.rss, aicc = decay_score(f.rss, n, 3))
    end
    x0 = first(x)
    g = evolution_line(x .- x0, y_δ)
    rate = -g.slope/2
    exp_log_amp = y_shift + g.intercept - g.slope*x0
    exponential = (; rate, dissipation_time = iszero(rate) ? T(Inf) : inv(2rate),
                   amplitude = exp(exp_log_amp), log_amplitude = exp_log_amp,
                   error = g.error/2, rss = g.rss, aicc = decay_score(g.rss, n, 3))
    a, b = power_law.aicc, exponential.aicc
    by_rss = a == b || a == Inf || b == Inf
    prefer_power = if by_rss
        power_law.rss < exponential.rss || (power_law.rss == exponential.rss && !virtual_origin)
    else
        a < b
    end
    preferred = prefer_power ? :power_law : :exponential
    return (; power_law, exponential, preferred)
end

function evolving_spectra(k, spectra, t)
    wave = record(k, 2; name = "wavenumbers")
    times = record(t; name = "times")
    spectra isa AbstractMatrix{<:Real} && size(spectra) == (length(wave), length(times)) ||
        throw(ArgumentError("give a matrix of spectra with one row per wavenumber and one column per time"))
    all(s -> isfinite(s) && s >= 0, spectra) ||
        throw(ArgumentError("the spectra must be finite and nonnegative"))
    all(c -> any(>(0), c), eachcol(spectra)) ||
        throw(ArgumentError("give positive spectral power in every snapshot"))
    T = float(promote_type(eltype(k), eltype(spectra), eltype(t)))
    wave = T.(wave)
    first(wave) > 0 && all(>(0), diff(wave)) ||
        throw(ArgumentError("give strictly increasing positive wavenumbers"))
    return wave, collect(T, spectra), T.(times)
end

function threshold_front(k, y, level)
    i = findlast(>=(level), y)
    isnothing(i) && throw(ArgumentError("the absolute level exceeds the maximum of a spectrum"))
    (i == length(k) || y[i] == level) && return k[i]
    # A zero on the far side has no logarithm. Use the straight segment there.
    r = if iszero(y[i+1])
        (y[i] - level)/y[i]
    else
        # Anchor at y[i] with log1p so tight spreads preserve full precision.
        a = y[i]
        T = typeof(a)
        num = level/a > T(0.5) ? log1p((level - a)/a) : log(level) - log(a)
        den = y[i+1]/a > T(0.5) ? log1p((y[i+1] - a)/a) : log(y[i+1]) - log(a)
        num/den
    end
    return k[i] + r*(k[i+1] - k[i])
end

function quantile_front(k, y, level)
    # Integrate the linear interpolant in normalized k, then invert its quadratic
    # primitive. For level <= 1/2 integrate from the high-k end so tiny levels
    # such as 1e-20 are not lost in 1 - level.
    ks = k ./ last(k)
    area = diff(ks) .* (y[1:end-1] .+ y[2:end]) ./ 2
    total = sum(area)
    T = eltype(area)
    if level <= T(0.5)
        tail = level*total
        for i in reverse(eachindex(area))
            if tail <= area[i] && area[i] > 0
                z = tail/(ks[i+1] - ks[i])
                stop = sqrt(max(y[i+1]^2 + 2z*(y[i] - y[i+1]), zero(z)))
                s = iszero(z) ? zero(z) : 2z/(y[i+1] + stop)
                return k[i+1] - s*(k[i+1] - k[i])
            end
            tail -= area[i]
        end
        return first(k)
    end
    target = (1 - level)*total
    for i in eachindex(area)
        if target <= area[i] && area[i] > 0
            z = target/(ks[i+1] - ks[i])
            stop = sqrt(max(y[i]^2 + 2z*(y[i+1] - y[i]), zero(z)))
            r = iszero(z) ? zero(z) : 2z/(y[i] + stop)
            return k[i] + r*(k[i+1] - k[i])
        end
        target -= area[i]
    end
    return last(k)
end

function moment_front(k, y, order)
    # Trapezoidal weights in normalized k avoid k^2 overflow at large wavenumbers.
    top = last(k)
    ks = k ./ top
    Δ = diff(ks)
    weights = [first(Δ); Δ[1:end-1] .+ Δ[2:end]; last(Δ)]
    mass = weights .* y .* ks.^order
    total = sum(mass)
    total > 0 || throw(ArgumentError("the order is too high to resolve the spectral moment"))
    return top*(sum(ks .* mass)/total)
end

"""
    cascade_front(k, spectra, t; method = :threshold, level = 0.1, order = 2,
                  absolute = false)

Track a propagating spectral front as in [Nazarenko (2011)](@cite:Nazarenko2011),
Section 9.2.3. Supply increasing positive wavenumbers `k` and one nonnegative
spectrum per column. The three conventions measure different parts of a front.

The `:threshold` is the last crossing of `level` times the snapshot maximum,
or of `level` itself with `absolute = true`. Interpolation is linear in log
power versus wavenumber, linear in power next to zero. A front still above
threshold at the upper boundary is reported at that boundary. The `:quantile`
leaves a fraction `level` of the integral above the front, using a piecewise
linear spectrum. The `:moment` is the mean wavenumber weighted by `k^order`
times the spectrum with trapezoidal integration.

The `front` is returned at all `times`. The `exponent` in `front ∝ t^exponent`
and its standard `error` come from a straight line in logarithms at positive
times. A fit with fewer than two distinct times or an error with fewer than
three points is `NaN`.

```jldoctest
julia> using WaveTurbulence

julia> S = [exp(-k/t) for k in 1:20, t in 1:4];

julia> f = cascade_front(1:20, S, 1:4; level = exp(-1));

julia> f.front ≈ [2, 3, 4, 5]
true
```
"""
function cascade_front(k, spectra, t; method::Symbol = :threshold, level = 0.1, order = 2, absolute::Bool = false)
    wave, S, times = evolving_spectra(k, spectra, t)
    T = eltype(wave)
    method in (:threshold, :quantile, :moment) ||
        throw(ArgumentError("method is :threshold, :quantile or :moment (got :$method)"))
    absolute && method !== :threshold && throw(ArgumentError("absolute levels apply only to :threshold"))
    u = positive(T, "level", level)
    (method === :moment || absolute || u < 1 || (method === :threshold && u == 1)) ||
        throw(ArgumentError("give a relative level between zero and one"))
    order isa Real && isfinite(order) && order >= 0 ||
        throw(ArgumentError("give a finite nonnegative moment order"))
    front = map(eachcol(S)) do column
        m = maximum(column)
        if method === :threshold
            threshold_front(wave, column, absolute ? u : u*m)
        elseif method === :quantile
            quantile_front(wave, column ./ m, u)
        else
            moment_front(wave, column ./ m, T(order))
        end
    end
    positive_times = times .> 0
    x = times[positive_times]
    if length(unique(x)) < 2
        return (; front, times, exponent = T(NaN), error = T(NaN))
    end
    lx, _ = anchored_log(x)
    lf, _ = anchored_log(front[positive_times])
    fit = evolution_line(lx, lf)
    return (; front, times, exponent = fit.slope, error = fit.error)
end

# Interpolate log power on the more evenly spaced wavenumber coordinate.
# The local polynomial avoids the slope jumps of straight segments. Beside
# a spectral zero, interpolate the two bounding powers directly.
function shifted_power(x, y, logs, u)
    n = length(x)
    j = clamp(searchsortedlast(x, u), 1, n-1)
    u <= first(x) && return first(y)
    u >= last(x) && return last(y)
    u == x[j] && return y[j]
    m = min(n, 6)
    start = clamp(j - (m-1)÷2, 1, n-m+1)
    nodes = start:start+m-1
    r = (u - x[j])/(x[j+1] - x[j])
    if any(iszero, @view y[nodes])
        return (1-r)*y[j] + r*y[j+1]
    end
    v = zero(u)
    for i in nodes
        weight = one(u)
        for k in nodes
            i == k || (weight *= (u - x[k])/(x[i] - x[k]))
        end
        v += weight*logs[i]
    end
    # Strongly uneven spacing can amplify polynomial overshoots.
    lo, hi = extrema(@view logs[nodes])
    lo - 1 <= v <= hi + 1 || (v = (1-r)*logs[j] + r*logs[j+1])
    return exp(v)
end

function collapse_grid(x, nodes, S, logs, times, b)
    shifts = b .* times
    lo, hi = first(x) + maximum(shifts), last(x) + minimum(shifts)
    lo < hi || throw(ArgumentError("the scaled spectra have no common wavenumber interval"))
    grid = collect(range(lo, hi; length = length(x)))
    values = similar(S)
    for j in eachindex(times)
        y, z = @view(S[:, j]), @view(logs[:, j])
        for i in eachindex(grid)
            u = grid[i] - shifts[j]
            values[i, j] = shifted_power(nodes, y, z, nodes === x ? u : exp(u))
        end
    end
    return grid, values
end

# Remove a common factor in the trial amplitudes and centre before
# squaring. Even a very close collapse then has a nonnegative mismatch.
function collapse_profile(values, heights, times, a, bounds)
    T, n = eltype(values), length(times)
    units = [maximum(c) for c in eachcol(values)]
    all(>(0), units) || return (zero(T), T(Inf))
    shapes = values ./ transpose(units)
    norms = [sqrt(sum(abs2, c)) for c in eachcol(shapes)]
    shapes ./= transpose(norms)
    amplitudes = heights .+ log.(units) .+ log.(norms)
    centre = zeros(T, size(values, 1))
    function mismatch(α)
        z = amplitudes .- α .* times
        w = exp.(z .- maximum(z))
        fill!(centre, zero(T))
        for j in 1:n, i in eachindex(centre)
            centre[i] += w[j]*shapes[i, j]
        end
        centre ./= n
        scatter = zero(T)
        for j in 1:n, i in eachindex(centre)
            scatter += abs2(w[j]*shapes[i, j] - centre[i])
        end
        return scatter/sum(abs2, w)
    end
    !isnothing(a) && return a, mismatch(a)
    lo, hi = bounds
    α = peak(u -> -mismatch(u), lo, hi; scan = 12)
    # A regression gives the exact amplitude exponent for proportional curves.
    guess = clamp(line_slope(times, amplitudes, ones(T, n)), lo, hi)
    best = argmin(mismatch, (lo, guess, α, hi))
    return best, mismatch(best)
end

function collapse_bounds(::Type{T}, name, bounds) where T
    length(bounds) == 2 && all(x -> x isa Real && isfinite(T(x)), bounds) &&
        T(first(bounds)) < T(last(bounds)) ||
        throw(ArgumentError("give two increasing finite numbers for $name"))
    return T(first(bounds)), T(last(bounds))
end

"""
    self_similar_collapse(k, spectra, t; a = nothing, b = nothing,
                          a_bounds = (-6.0, 6.0), b_bounds = (-4.0, 4.0))

Test the similarity form `n(k,t) = t^a f(k t^b)` of
[Nazarenko (2011)](@cite:Nazarenko2011), equation (9.39). Give positive
times (or times remaining to the front arrival), increasing positive `k`
and one nonnegative spectrum per column. The columns of `curves` give
`t^(−a) n` on the common logarithmic grid `ξ = k t^b`. Interpolation uses
up to six neighbouring log powers against `k` or `log k`, whichever has
more even spacing, with straight segments near zeros. The `mismatch` is the sum of squared
deviations from `mean_curve` divided by the sum of squared curve values.

Supply either or both exponents to fix them. For each trial `b`, the search
minimizes over free `a`, then refines several minima in `b`. When fitting `b`
it retains at least one average grid interval of overlap. The bounds apply
only to fitted exponents. A pure power law cannot determine both exponents
separately. Check the overlap and the presence of a resolved front.

```jldoctest
julia> using WaveTurbulence

julia> S = [t^2 * exp(-k) for k in 1:12, t in 1:4];

julia> f = self_similar_collapse(1:12, S, 1:4; b = 0);

julia> f.a ≈ 2, f.mismatch < 1e-20
(true, true)
```
"""
function self_similar_collapse(k, spectra, t; a = nothing, b = nothing,
                               a_bounds = (-6.0, 6.0), b_bounds = (-4.0, 4.0))
    wave, S, times = evolving_spectra(k, spectra, t)
    T = eltype(wave)
    all(>(0), times) && !allequal(times) ||
        throw(ArgumentError("give at least two distinct positive times for collapse"))
    for (name, value) in (("a", a), ("b", b))
        isnothing(value) || (value isa Real && isfinite(T(value))) ||
            throw(ArgumentError("give a finite exponent $name or leave it free"))
    end
    α = isnothing(a) ? nothing : T(a)
    bounds = isnothing(a) ? collapse_bounds(T, "a_bounds", a_bounds) : nothing
    x, τ = log.(wave), log.(times)
    spread(v) = (d = diff(v); maximum(d)/minimum(d))
    nodes = spread(x) <= spread(wave) ? x : wave
    units = [maximum(c) for c in eachcol(S)]
    heights = log.(units)
    S ./= transpose(units)
    logs = log.(S)
    profile(β) = collapse_profile(last(collapse_grid(x, nodes, S, logs, τ, β)), heights, τ, α, bounds)
    β = if isnothing(b)
        lo, hi = collapse_bounds(T, "b_bounds", b_bounds)
        limit = (last(x) - first(x))/(maximum(τ) - minimum(τ))*(length(x)-2)/(length(x)-1)
        lo, hi = max(lo, -limit), min(hi, limit)
        lo < hi || throw(ArgumentError("give more wavenumbers or b_bounds with common overlap"))
        grid = collect(range(lo, hi; length = 41))
        loss(v) = last(profile(v))
        costs = loss.(grid)
        minima = [j for j in 2:length(grid)-1 if costs[j] <= min(costs[j-1], costs[j+1])]
        push!(minima, argmin(costs))
        sort!(unique!(minima); by = j -> costs[j])
        candidates = [lo, hi, grid[argmin(costs)], clamp(zero(T), lo, hi)]
        for j in Iterators.take(minima, 4)
            l, r = grid[max(j-1, 1)], grid[min(j+1, length(grid))]
            push!(candidates, peak(v -> -loss(v), l, r; scan = 4))
        end
        argmin(loss, candidates)
    else
        T(b)
    end
    grid, values = collapse_grid(x, nodes, S, logs, τ, β)
    best, mismatch = collapse_profile(values, heights, τ, α, bounds)
    isfinite(mismatch) || throw(ArgumentError("the overlap must contain power from every spectrum"))
    ξ = exp.(grid)
    all(u -> isfinite(u) && u > 0, ξ) && length(unique(ξ)) == length(ξ) ||
        throw(ArgumentError("rescale wavenumbers or times to represent the collapsed grid ξ in $T"))
    curves = values .* transpose(exp.(heights .- best .* τ))
    all(isfinite, curves) && all(c -> any(>(0), c), eachcol(curves)) ||
        throw(ArgumentError("rescale the spectra or times to represent the collapsed curves in $T"))
    scale = maximum(curves)
    mean_curve = (vec(sum(curves ./ scale; dims = 2)) ./ length(τ)) .* scale
    return (; a = best, b = β, ξ, curves, mean_curve, mismatch)
end
