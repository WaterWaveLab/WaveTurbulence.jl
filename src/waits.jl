# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    WaitingTimes

The answer of [`waiting_times`](@ref). The field `times` holds the start of
each group of events, `waits` the complete waits between them and `sizes` the
number of events in each group, supporting recurrence and cluster analysis as
in [Kac (1947)](@cite:Kac1947) and [Ferro and Segers (2003)](@cite:Ferro2003).
The record was open for the time `before` until the first group start. The
time `after` runs from the last group start to the end. Both are `nothing`
without an event. Otherwise they add to the complete waits to give the
duration. The fields `duration`, `level`, `event` and `together` repeat what
was asked.

```jldoctest
julia> using WaveTurbulence

julia> w = waiting_times([0, 3, 3, 0, 3, 0, 0], 1; event = :sample, together = 1)
WaitingTimes: 3 samples above 1.0 in 2 groups, duration 6.0, mean wait 3.0

julia> w.times, w.sizes
([1.0, 4.0], [2, 1])
```
"""
struct WaitingTimes{T<:AbstractFloat}
    times::Vector{T}
    waits::Vector{T}
    sizes::Vector{Int}
    before::Union{Nothing,T}
    after::Union{Nothing,T}
    duration::T
    level::T
    event::Symbol
    together::T
end
short(x) = string(round(x; sigdigits = 4))
function Base.show(io::IO, w::WaitingTimes)
    what = w.event === :crossing ? "crossings of" : "samples above"
    n, m = sum(w.sizes; init = 0), length(w.times)
    print(io, "WaitingTimes: $n $what $(short(w.level)) in $m group$(m == 1 ? "" : "s"), duration $(short(w.duration))")
    isempty(w.waits) || print(io, ", mean wait $(short(sum(w.waits)/length(w.waits)))")
end

"""
    waiting_times(x, level; dt = 1, event = :crossing, together = 0)

Find the events of the record `x`, sampled a step `dt` apart from the time
zero on, and the times between them. An event is an upward crossing of the
`level`, placed by linear interpolation, following the level-crossing theory of
[Rice (1945)](@cite:Rice1945) and
[Leadbetter et al. (1983)](@cite:Leadbetter1983) (whose Poisson limit requires
weak long-range dependence and absence of clustering). With `event = :sample`
it is every sample above the level, neighbours in one wave included, whose mean
recurrence interval before declustering is governed by
[Kac (1947)](@cite:Kac1947) for stationary recurrent series. Events that follow
each other within the time `together` (compared in the element type of the
record) form one group by runs declustering as analysed by
[Ferro and Segers (2003)](@cite:Ferro2003), which counts once at its first
event. The result is a [`WaitingTimes`](@ref).

The two unfinished waits at the ends of the record are kept apart, since
leaving them out makes rare events look more frequent.

```jldoctest
julia> using WaveTurbulence

julia> x = [0, 3, 0, 0, 0, 3, 3, 0, 0, 3, 0];

julia> w = waiting_times(x, 1.5)
WaitingTimes: 3 crossings of 1.5 in 3 groups, duration 10.0, mean wait 4.0

julia> w.before, w.waits, w.after
(0.5, [4.0, 4.0], 1.5)

julia> waiting_times(x, 1.5; event = :sample).waits
3-element Vector{Float64}:
 4.0
 1.0
 3.0
```
"""
function waiting_times(x, level::Real; dt::Real = 1, event::Symbol = :crossing, together::Real = 0)
    v = record(x, 2)
    T = eltype(v)
    isfinite(level) || throw(ArgumentError("the level must be finite (got $level)"))
    u, step = T(level), positive(T, "dt", dt)
    isfinite(u) || throw(ArgumentError("the level overflows $T (got $level)"))
    isfinite(together) && together >= 0 || throw(ArgumentError("together must be a time of zero or more (got $together)"))
    width = T(together)
    isfinite(width) || throw(ArgumentError("together overflows $T (got $together)"))
    event in (:crossing, :sample) || throw(ArgumentError("event is :crossing or :sample (got :$event)"))
    # Compare against the input values before narrowing so small differences near level survive.
    raw = collect(x)
    function fraction(a, b)
        if a isa Integer && b isa Integer && level isa Integer
            num = BigInt(level) - BigInt(a)
            den = BigInt(b) - BigInt(a)
            return clamp(T(num // den), zero(T), one(T))
        end
        C = promote_type(typeof(a), typeof(b), typeof(level))
        ac, bc, uc = C(a), C(b), C(level)
        rise = bc - ac
        if isfinite(rise) && rise > 0
            f = (uc - ac)/rise
            isfinite(f) && return clamp(T(f), zero(T), one(T))
        elseif !isfinite(rise)
            f = (uc/2 - ac/2)/(bc/2 - ac/2)
            isfinite(f) && return clamp(T(f), zero(T), one(T))
        end
        # Fallback in BigFloat when a strict crossing a <= level < b collapses in C (e.g. 2^53 vs 2^53+1).
        ba, bb, bu = BigFloat(a), BigFloat(b), BigFloat(level)
        return clamp(T((bu - ba)/(bb - ba)), zero(T), one(T))
    end
    # An event stands at the sample i plus the fraction f of a step, kept apart so that long records lose no digits.
    places = Tuple{Int,T}[]
    if event === :sample
        for i in eachindex(raw)
            raw[i] > level && push!(places, (i, zero(T)))
        end
    else
        for i in 1:length(raw)-1
            raw[i] <= level < raw[i+1] && push!(places, (i, fraction(raw[i], raw[i+1])))
        end
    end
    gap((i, f), (j, g)) = ((j - i) + (g - f))*step
    first_sample, last_sample = (1, zero(T)), (length(v), zero(T))
    duration = gap(first_sample, last_sample)
    isfinite(duration) || throw(ArgumentError("dt is too large for a record of $(length(v)) samples"))
    starts, sizes = Int[], Int[]
    for (n, p) in enumerate(places)
        if n > 1 && gap(places[n-1], p) <= width
            sizes[end] += 1
        else
            push!(starts, n)
            push!(sizes, 1)
        end
    end
    times = T[gap(first_sample, places[n]) for n in starts]
    waits = T[gap(places[starts[m]], places[starts[m+1]]) for m in 1:length(starts)-1]
    none = isempty(places)
    return WaitingTimes(times, waits, sizes, none ? nothing : first(times),
                        none ? nothing : gap(places[last(starts)], last_sample), duration,
                        u, event, width)
end

function censor_times(::Type{T}, unfinished) where T
    raw = collect(unfinished)
    all(c -> c isa Real && isfinite(c) && c >= 0, raw) ||
        throw(ArgumentError("unfinished waits must not be negative or nonfinite"))
    times = T[c for c in raw]
    all(isfinite, times) ||
        throw(ArgumentError("unfinished waits overflow $T"))
    return times
end

"""
    survival_curve(w::WaitingTimes)
    survival_curve(waits; unfinished = ())

Estimate the probability that a wait lasts longer than `t`. The product-limit
estimator of [Kaplan and Meier (1958)](@cite:Kaplan1958) uses the unfinished
waits for as long as they lasted. For `w` this is the time since its last
group began; at least one complete wait is required. A complete wait ending at
the censoring time counts before the unfinished one leaves the risk set.

The fields `times` and `survival` give the steps of the curve, which holds its
value from one time to the next and starts at one. The field `error` is the
Greenwood standard error reported in [Kaplan and Meier (1958)](@cite:Kaplan1958)
for independent waits, `NaN` where the curve reaches zero, and `at_risk`
counts the waits that lasted until each time.

```jldoctest
julia> using WaveTurbulence

julia> s = survival_curve([2.0, 3.0, 3.0, 7.0]; unfinished = [5.0]);

julia> s.times, round.(s.survival; digits = 3)
([2.0, 3.0, 7.0], [0.8, 0.4, 0.0])
```
"""
function survival_curve(waits; unfinished = ())
    raw_waits = collect(waits)
    v = record(raw_waits; name = "waits")
    T = eltype(v)
    W = promote_type(T, Float64)
    all(>(0), raw_waits) && all(>(0), v) || throw(ArgumentError("waits must be positive"))
    length(unique(raw_waits)) == length(unique(v)) ||
        throw(ArgumentError("distinct waits cannot be separated in $T: convert to a wider floating type"))
    open = sort!(censor_times(T, unfinished))
    sort!(v)
    times, survival, error, at_risk = T[], T[], T[], Int[]
    S, variance = one(W), zero(W)
    for t in unique(v)
        n = length(v) - searchsortedfirst(v, t) + 1 + length(open) - searchsortedfirst(open, t) + 1
        d = searchsortedlast(v, t) - searchsortedfirst(v, t) + 1
        S *= W(n - d)/W(n)
        variance += n == d ? W(NaN) : W(d)/W(n)/W(n - d)
        push!(times, t)
        push!(survival, T(S))
        push!(error, T(S*sqrt(variance)))
        push!(at_risk, n)
    end
    return (; times, survival, error, at_risk)
end
survival_curve(w::WaitingTimes) = survival_curve(w.waits; unfinished = isnothing(w.after) ? () : (w.after,))

"""
    log_density(values; bins = 30, step = nothing)

Estimate the density of positive `values` that spread over several decades, on
bins of equal length in the logarithm. Waits between samples are multiples of
the sampling step. Give this `step`, and the edges of the bins lie halfway
between the possible values, so that each bin has the width of what it can
hold. The fields are the `edges`, the geometric `centres`, the `density`, its
Poisson-approximation `error` `√count/(n·width)` for independent values, and
the `counts`. Empty bins are left out. Use this density for display and fit
individual observations directly with [`fit_waits`](@ref), as recommended for
heavy tails by [Clauset et al. (2009)](@cite:Clauset2009).

```jldoctest
julia> using WaveTurbulence

julia> h = log_density([1, 1, 2, 4, 4, 8]; bins = 3, step = 1);

julia> sum(h.density .* (last.(h.edges) .- first.(h.edges))) ≈ 1
true
```
"""
function log_density(values; bins::Integer = 30, step = nothing)
    v = record(values, 2; name = "values")
    T = eltype(v)
    W = promote_type(T, Float64)
    whole("bins", bins)
    lo, hi = extrema(v)
    0 < lo < hi || throw(ArgumentError("the values must be positive and not all equal"))
    if isnothing(step)
        log_span = log(W(hi)) - log(W(lo))
        raw_edges = [T(lo * exp((W(j)/bins)*log_span)) for j in 0:bins]
        raw_edges[1], raw_edges[end] = lo, hi
        edges = T[raw_edges[1]]
        for e in raw_edges[2:end-1]
            e > edges[end] && e < hi && push!(edges, e)
        end
        push!(edges, hi)
    else
        s = positive(W, "step", step)
        n = round.(W.(v) ./ s)
        all(>=(one(W)), n) && all(abs.(W.(v) .- n .* s) .<= s/100) ||
            throw(ArgumentError("the values are no multiples of the step $step"))
        nmin, nmax = extrema(n)
        nmax + one(W) > nmax ||
            throw(ArgumentError("the values are too large relative to step $step to resolve discrete bin edges"))
        log_span = log(nmax + one(W)) - log(nmin)
        cuts = unique!(round.([nmin * exp((W(j)/bins)*log_span) for j in 0:bins]))
        cuts[1], cuts[end] = nmin, nmax + one(W)
        raw_edges = T.((cuts .- W(1)/2) .* s)
        all(isfinite, raw_edges) || throw(ArgumentError("discrete bin edges overflow $T"))
        edges = T[raw_edges[1]]
        for e in raw_edges[2:end]
            e > edges[end] && push!(edges, e)
        end
        length(edges) >= 2 && edges[1] <= lo && hi <= edges[end] ||
            throw(ArgumentError("discrete bin edges cannot be resolved cleanly in $T"))
    end
    nb = length(edges) - 1
    counts = zeros(Int, nb)
    for t in v
        idx = clamp(searchsortedlast(edges, t), 1, nb)
        counts[idx] += 1
    end
    keep = findall(>(0), counts)
    pairs = [(edges[j], edges[j+1]) for j in keep]
    widths = [b - a for (a, b) in pairs]
    nv = T(length(v))
    density = [(T(counts[j]) / nv) / w for (j, w) in zip(keep, widths)]
    error = [(sqrt(T(counts[j])) / nv) / w for (j, w) in zip(keep, widths)]
    centres = map(pairs) do (a, b)
        wa, wb = W(a), W(b)
        c = wb/wa < W(1e100) ? wa*sqrt(wb/wa) : exp((log(wa) + log(wb))/2)
        clamp(T(c), a, b)
    end
    return (; edges = pairs, centres, density, error, counts = counts[keep])
end
