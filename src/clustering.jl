# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    burstiness(w::WaitingTimes)
    burstiness(waits)

Do short waits follow short waits, or is the distribution merely broad?
For complete positive waits with mean `μ` and population standard deviation
`σ`, [Goh and Barabási (2008)](@cite:Goh2008) measure burstiness by
`B = (σ − μ)/(σ + μ)` and memory by the correlation `M` between consecutive
waits. Each of the two lagged series has its own mean and deviation.
The memory is `NaN` when either series is constant.

The finite-sample index `B_n` of [Kim and Jo (2016)](@cite:Kim2016),
equation (22), uses `n` complete intervals. Regular spacing gives minus one
for both indices. Independent exponential waits give values near zero in
long records. The unfinished intervals of a [`WaitingTimes`](@ref) are omitted.

```jldoctest
julia> using WaveTurbulence

julia> b = burstiness([1, 3, 1, 3, 1]);

julia> b.B < 0, b.M ≈ -1
(true, true)
```
"""
function burstiness(waits)
    v = record(waits, 2; name = "waits")
    all(>(0), v) || throw(ArgumentError("the waits must be positive"))
    T, n = eltype(v), length(v)
    # Two-step power-of-two scaling avoids rounding tiny differences between nearly equal waits.
    e = exponent(largest(v))
    half_e = e ÷ 2
    p1, p2 = ldexp(one(T), -half_e), ldexp(one(T), -(e - half_e))
    q1, q2 = ldexp(one(T), half_e), ldexp(one(T), e - half_e)
    for i in eachindex(v)
        v[i] = (v[i] * p1) * p2
    end
    v0 = minimum(v)/2 + maximum(v)/2
    dv = v .- v0
    mdv = sum(dv)/n
    dv .-= mdv
    μ = v0 + mdv
    σ = sqrt(sum(abs2, dv)/n)
    r = σ/μ
    a, b = sqrt(T(n+1)), sqrt(T(n-1))
    B = (r - 1)/(r + 1)
    B_n = clamp((a*r - b)/((a - 2)*r + b), -one(T), one(T))
    x, y = @view(v[1:end-1]), @view(v[2:end])
    M = if allequal(x) || allequal(y)
        T(NaN)
    else
        # Anchor and normalize each lagged series independently before taking their dot product.
        x0 = minimum(x)/2 + maximum(x)/2
        y0 = minimum(y)/2 + maximum(y)/2
        dx = x .- x0; dx .-= sum(dx)/(n-1); dx ./= largest(dx)
        dy = y .- y0; dy .-= sum(dy)/(n-1); dy ./= largest(dy)
        clamp(sum(dx .* dy)/sqrt(sum(abs2, dx)*sum(abs2, dy)), -one(T), one(T))
    end
    return (; B, B_n, M, n, mean_wait = (μ * q1) * q2)
end
burstiness(w::WaitingTimes) = burstiness(w.waits)

# Round exact window boundaries that moved by a few ulps in the division.
function window_number(x)
    isfinite(x) && x < typemax(Int) || throw(ArgumentError("too many counting windows: increase the width"))
    j = round(Int, x)
    return abs(x - j) <= 4eps(typeof(x))*x ? oftype(x, j) : x
end

"""
    fano_factor(w::WaitingTimes, windows)
    fano_factor(times, windows; duration = maximum(times))

Measure count fluctuations by the variance-to-mean ratio of
[Fano (1947)](@cite:Fano1947). Each width `T` partitions the observation
into `n_windows` complete intervals `((j−1)T, jT]`, including time zero
in the first one. A final partial interval is discarded. For
[`WaitingTimes`](@ref) count group starts over the whole record.

For each of the `windows`, `counts_mean` is the mean count and `fano`
divides the sample variance by that mean. The ratio is `NaN` for a single
window or no events. Independent Poisson counts give a ratio near one.
For sparse events supply the observation duration including the final
quiet stretch.

```jldoctest
julia> using WaveTurbulence

julia> f = fano_factor(1:100, [1, 5]);

julia> f.counts_mean, f.fano
([1.0, 5.0], [0.0, 0.0])
```
"""
function fano_factor(times, windows; duration = nothing)
    t = record(times, 0; name = "event times")
    T = eltype(t)
    isempty(t) && isnothing(duration) && throw(ArgumentError("give the duration for an empty list of events"))
    stop = positive(T, "duration", isnothing(duration) ? maximum(t) : duration)
    all(u -> 0 <= u <= stop, t) || throw(ArgumentError("event times must lie between zero and duration"))
    issorted(t) || sort!(t)
    widths = [positive(T, "windows", v) for v in windows]
    isempty(widths) && throw(ArgumentError("give at least one counting window"))
    n_windows = [floor(Int, window_number(stop/v)) for v in widths]
    all(>(0), n_windows) || throw(ArgumentError("the counting windows must fit within the duration"))
    fano, counts_mean = similar(widths), similar(widths)
    for (i, width) in enumerate(widths)
        n = n_windows[i]
        # Accumulate only occupied windows. A long empty stretch costs no storage.
        current, counts = 0, Int[]
        for u in t
            # Place u in the right-closed window ((j−1)width, j*width] using exact
            # boundary comparison rather than snapping across a window edge.
            j = if iszero(u)
                1
            else
                c = ceil(Int, u/width)
                while c > 1 && fma(T(c - 1), width, -u) >= 0
                    c -= 1
                end
                while c <= n && fma(T(c), width, -u) < 0
                    c += 1
                end
                c
            end
            j > n && break
            if j != current
                push!(counts, 0)
                current = j
            end
            counts[end] += 1
        end
        # Centre before squaring to retain a one-event difference even at high rates.
        μ = T(sum(counts))/n
        counts_mean[i] = μ
        scatter = sum(c -> abs2(c - μ), counts; init = zero(T)) + (n - length(counts))*μ^2
        fano[i] = n < 2 || isempty(counts) ? T(NaN) : scatter/((n-1)*μ)
    end
    return (; windows = widths, fano, counts_mean, n_windows)
end
fano_factor(w::WaitingTimes, windows) = fano_factor(w.times, windows; duration = w.duration)

"""
    hilbert_envelope(x; dt = 1)

Resolve a real periodic record into amplitude and phase by the discrete
analytic signal of [Marple (1999)](@cite:Marple1999). The Fourier multiplier
is one at zero and at the even Nyquist bin, two at positive frequencies and
zero at negative frequencies. Keeping `x` as the real part of `analytic`
preserves every input sample. Its modulus is `envelope` and its principal
argument in radians is `phase`.

The `instantaneous_frequency` is the derivative of unwrapped phase in
radians per unit time, with centred differences inside and one-sided
differences at the ends. A difference touching a zero amplitude gives
`NaN`. Phase advances of half a turn or more per step are ambiguous.
For a resolved cosine see [Percival and Walden (2020)](@cite:Percival2020a),
page 562.

```jldoctest
julia> using WaveTurbulence

julia> z = hilbert_envelope([2, 0, -2, 0]; dt = 0.5);

julia> z.envelope ≈ fill(2, 4), z.instantaneous_frequency ≈ fill(π, 4)
(true, true)
```
"""
function hilbert_envelope(x; dt = 1)
    v = record(x, 2)
    T, n = eltype(v), length(v)
    step = positive(T, "dt", dt)
    # Multiplication by −i on the positive half gives the real Hilbert
    # transform after reflection. DC and the even Nyquist have no quadrature.
    offset = minimum(v)/2 + maximum(v)/2
    centred = v .- offset
    unit = largest(centred)
    c = half_transform(centred ./ unit)
    c[1] = zero(Complex{T})
    iseven(n) && (c[end] = zero(Complex{T}))
    analytic = complex.(v, from_half((-im) .* c, n) .* unit)
    phase, envelope = angle.(analytic), abs.(analytic)
    all(isfinite, envelope) || throw(ArgumentError("rescale the record to represent its envelope"))
    # Unwrap each increment locally to avoid subtracting large accumulated phases.
    δ = diff(phase)
    for i in eachindex(δ)
        δ[i] > T(π) && (δ[i] -= 2T(π))
        δ[i] < -T(π) && (δ[i] += 2T(π))
        (iszero(envelope[i]) || iszero(envelope[i+1])) && (δ[i] = T(NaN))
    end
    instantaneous_frequency = [first(δ); (δ[1:end-1] .+ δ[2:end]) ./ 2; last(δ)] ./ step
    return (; analytic, envelope, phase, instantaneous_frequency)
end

"""
    groupiness_factor(x; dt = 1, level = nothing, smooth = 1)

How strongly does wave energy fluctuate and how long do large envelopes
persist? Following the wave grouping discussion of [Goda (2000)](@cite:Goda2000),
pages 239 and 270, use the squared Hilbert envelope as an energy proxy.
Here `gf` is its population standard deviation divided by its mean after
averaging over `smooth` samples in each complete sliding window. The same
ratio for the unsmoothed amplitude is `gf_amplitude`. For a narrowband
Rayleigh envelope without smoothing the population values are one and
`√(4/π − 1)` respectively.

The `run_lengths` count consecutive samples strictly above `level`, by
default the mean amplitude (strict comparison to a computed mean is
tie-sensitive on a numerically constant envelope, so pass an explicit
`level` for monochromatic waves). Runs at the ends remain separate. The
`mean_run_length` is in samples and `mean_run_time` in units of `dt`.
Both means are `NaN` without a run. These are envelope runs in samples,
distinct from runs of individual wave heights.

```jldoctest
julia> using WaveTurbulence

julia> f = groupiness_factor([2, 0, -2, 0]; level = 1);

julia> f.gf, f.run_lengths
(0.0, [4])
```
"""
function groupiness_factor(x; dt = 1, level = nothing, smooth = 1)
    A = hilbert_envelope(x; dt).envelope
    T, n = eltype(A), length(A)
    m = whole("smooth", smooth)
    m <= n || throw(ArgumentError("smooth cannot exceed the number of samples"))
    unit = maximum(A)
    unit > 0 || throw(ArgumentError("the mean wave envelope must be positive"))
    A ./= unit
    μ = sum(A)/n
    u = isnothing(level) ? μ*unit : level
    u isa Real && isfinite(T(u)) && u >= 0 ||
        throw(ArgumentError("the envelope level must be finite and nonnegative"))
    threshold = isnothing(level) ? μ : T(u)/unit
    gf_amplitude = sqrt(sum(a -> abs2(a - μ), A)/n)/μ
    # The common divisor m of all moving sums cancels from the ratio.
    E = abs2.(A)
    v = sum(@view E[1:m])
    for i in 1:n-m
        next = v + (E[i+m] - E[i])
        E[i], v = v, next
    end
    resize!(E, n-m+1)
    E[end] = v
    mean_energy = sum(E)/length(E)
    gf = sqrt(sum(e -> abs2(e - mean_energy), E)/length(E))/mean_energy
    run_lengths = Int[]
    run = 0
    for a in A
        if a > threshold
            run += 1
        elseif run > 0
            push!(run_lengths, run)
            run = 0
        end
    end
    run > 0 && push!(run_lengths, run)
    mean_run_length = isempty(run_lengths) ? T(NaN) : T(sum(run_lengths))/length(run_lengths)
    mean_run_time = mean_run_length*T(dt)
    isnan(mean_run_length) || isfinite(mean_run_time) ||
        throw(ArgumentError("dt overflows mean_run_time in $T"))
    return (; gf, gf_amplitude, level = T(u), run_lengths, mean_run_length, mean_run_time)
end

# Walk both right-continuous empirical distributions, jumping over all
# observations tied at the same time before comparing the probabilities.
function wait_distance(x, y)
    T, m, n = eltype(x), length(x), length(y)
    i, j, distance = 0, 0, zero(T)
    while i < m || j < n
        u = i == m ? y[j+1] : j == n ? x[i+1] : min(x[i+1], y[j+1])
        while i < m && x[i+1] <= u
            i += 1
        end
        while j < n && y[j+1] <= u
            j += 1
        end
        distance = max(distance, abs(T(i)/m - T(j)/n))
    end
    return distance
end

"""
    rescaled_waits(x, levels; dt = 1, event = :crossing, together = 0, bins = 15)

Do rare waves and common waves share a waiting-time law after a change
of clock? At each level use [`waiting_times`](@ref) and divide its complete
waits by their `mean_wait`, as in the scaling comparisons of
[Bunde et al. (2005)](@cite:Bunde2005) and [Corral (2004)](@cite:Corral2004).
Each level requires at least two groups.

The `results` give the `level`, `mean_wait` in time units, dimensionless
`waits`, the `times` and `survival` of the rescaled empirical steps and the
`density` per unit rescaled time with its `edges`, `centres` and `counts`.
The `collapse_distance` is the greatest pairwise Kolmogorov–Smirnov
distance of the individual rescaled samples, independent of the bins.
Levels share observations, so this distance is descriptive.

```jldoctest
julia> using WaveTurbulence

julia> x = repeat([0, 2, 0, 4], 10);

julia> f = rescaled_waits(x, [1, 3]; event = :sample);

julia> getproperty.(f.results, :mean_wait), f.collapse_distance
([2.0, 4.0], 0.0)
```
"""
function rescaled_waits(x, levels; dt = 1, event::Symbol = :crossing, together = 0, bins = 15)
    bins = whole("bins", bins)
    levels isa AbstractVector{<:Real} || throw(ArgumentError("give the levels as a vector of real numbers"))
    raw = collect(levels)
    length(raw) >= 2 || throw(ArgumentError("give at least 2 values in the levels (got $(length(raw)))"))
    all(isfinite, raw) || throw(ArgumentError("NaN or Inf stands in the levels: cut the gaps out or fill them first"))
    results = map(raw) do u
        w = waiting_times(x, u; dt, event, together)
        isempty(w.waits) && throw(ArgumentError("need at least two event groups at level $u"))
        mean_wait = sum(w.waits)/length(w.waits)
        waits = w.waits ./ mean_wait
        curve = survival_curve(waits)
        h = scaled_density(waits, bins)
        (; level = w.level, mean_wait, waits, times = curve.times, survival = curve.survival, h...)
    end
    sorted = [sort(r.waits) for r in results]
    collapse_distance = maximum(wait_distance(sorted[i], sorted[j]) for j in 2:length(results) for i in 1:j-1)
    return (; levels = getproperty.(results, :level), results, collapse_distance)
end
