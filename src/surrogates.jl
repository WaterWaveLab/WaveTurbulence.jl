# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

const KINDS = (:phases, :shuffled, :adjusted, :iterated)

"""
    surrogate(x; kind = :phases, iterations = 3, rng = Random.default_rng())

Draw a random record that shares chosen properties with the record `x`. The
four null-hypothesis constructions follow [Theiler et al. (1992)](@cite:Theiler1992),
[Schreiber and Schmitz (1996)](@cite:Schreiber1996),
[Schreiber and Schmitz (2000)](@cite:Schreiber2000) and the review by
[Lancaster et al. (2018)](@cite:Lancaster2018).

- `:phases` keeps the periodogram, the squared moduli of the Fourier
  coefficients, and draws the phases. It answers what a linear random sea of
  this spectrum does. For broadband spectra its values are nearly Gaussian,
  whereas single-frequency records such as a pure Nyquist alternation keep
  their non-Gaussian shape.
- `:shuffled` keeps the values and draws their order.
- `:adjusted` keeps the values. Their order is that of a Gaussian record with
  the ranks of `x` and new phases. The spectrum comes out slightly too flat.
- `:iterated` starts from `:adjusted` (adapting the shuffled initialization of
  [Schreiber and Schmitz (1996)](@cite:Schreiber1996)) and corrects the
  periodogram and the values in turn, at most `iterations` times or until the
  order no longer changes. The periodogram is then close to that of `x`, and
  the values are the same. More iterations often bring the periodogram closer,
  though finite-sample convergence and test calibration can depend on the
  statistic and record.

The last two kinds answer what a linear sea does that is seen through a
distorted scale. Exchanging values makes them too rough near the extremes, so
do not judge the increments over one step by them.

The Fourier coefficients take the record for periodic. A jump from its end to
its beginning makes all but the shuffled kind too rough: see
[`matched_ends`](@ref).

```jldoctest
julia> using WaveTurbulence

julia> x = [0.3, 0.8, -0.4, -1.1, 0.9, 0.2, -0.5];

julia> sort(surrogate(x; kind = :iterated)) == sort(x)
true

julia> sum(surrogate(x)) ≈ sum(x), sum(abs2, surrogate(x)) ≈ sum(abs2, x)
(true, true)
```
"""
function surrogate(x; kind::Symbol = :phases, iterations::Integer = 3, rng::AbstractRNG = TaskLocalRNG())
    v = record(x, 3)
    kind in KINDS || throw(ArgumentError("kind is $(listed(KINDS)) (got :$kind)"))
    whole("iterations", iterations)
    kind === :phases && return turned(rng, v)
    kind === :shuffled && return shuffle(rng, v)
    # Equal values take their Gaussian partners in a random order.
    places, gauss = shuffle(rng, collect(eachindex(v))), similar(v)
    gauss[places[sortperm(v[places])]] = sort!(randn(rng, eltype(v), length(v)))
    y, values = turned(rng, gauss), sort(v)
    order = sortperm(y)
    y[order] = values
    kind === :adjusted && return y
    T, n = eltype(v), length(v)
    pre = safe_anchor_scale(v)
    vs = isone(pre) ? v : v ./ pre
    anchor = vs[1]
    shifted = vs .- anchor
    unit = largest(shifted)
    moduli = abs.(half_transform(shifted ./ unit))
    nyq = iseven(n) ? n÷2 + 1 : 0
    for _ in 1:iterations
        ys = isone(pre) ? y : y ./ pre
        cy = half_transform((ys .- anchor) ./ unit)
        for j in eachindex(cy)
            if iszero(cy[j])
                if iszero(moduli[j])
                    cy[j] = zero(cy[j])
                elseif j == 1 || j == nyq
                    cy[j] = complex(moduli[j]*rand(rng, (-one(T), one(T))))
                else
                    cy[j] = moduli[j]*cis(2T(π)*rand(rng, T))
                end
            else
                cy[j] = moduli[j]*(cy[j]/abs(cy[j]))
            end
        end
        next = sortperm(from_half(cy, n))
        next == order && break
        order = next
        y[order] = values
    end
    return y
end

# The same Fourier moduli with new phases. The mean stays, and the highest frequency of an even record has only a sign.
function turned(rng, v::Vector{T}) where T
    n = length(v)
    pre = safe_anchor_scale(v)
    vs = isone(pre) ? v : v ./ pre
    anchor = vs[1]
    shifted = vs .- anchor
    unit = largest(shifted)
    c = half_transform(shifted ./ unit)
    for j in 1:n÷2
        c[j+1] *= 2j == n ? rand(rng, (-1, 1)) : cis(2T(π)*rand(rng, T))
    end
    out = anchor .+ unit .* from_half(c, n)
    return isone(pre) ? out : pre .* out
end

"""
    matched_ends(x; keep = 0.9)

Find the part of a record that can best be continued by itself. The straight
line through the last two samples of this part should reach, one step later,
its first sample with the same slope, adapting the endpoint-mismatch criterion
of [Schreiber and Schmitz (2000)](@cite:Schreiber2000) and
[Lancaster et al. (2018)](@cite:Lancaster2018). The `mismatch` adds the
squares of the two differences and divides them by the sum of the squared
deviations from the mean. Constant subrecords are excluded. The part holds at
least the share `keep` of the record, and its place is the `range`; for long
records at most 1,000 evenly spaced starting indices are examined.

```jldoctest
julia> using WaveTurbulence

julia> x = sinpi.((0:0.01:1.37) .* 2);

julia> length(matched_ends(x; keep = 0.7).range)
100
```
"""
function matched_ends(x; keep::Real = 0.9)
    v = record(x, 8)
    T, n = eltype(v), length(v)
    0 < keep <= 1 || throw(ArgumentError("keep is a share of the record between 0 and 1 (got $keep)"))
    allequal(v) && throw(ArgumentError("the record never changes"))
    # Scale by a safe power of two before anchoring so opposite-sign extremes never overflow.
    pre = safe_anchor_scale(v)
    isone(pre) || (v ./= pre)
    anchor = v[1]
    v .-= anchor
    v .-= sum(v)/n
    v ./= largest(v)
    least = max(4, ceil(Int, keep*n))
    W = promote_type(T, Float64)
    vw = W.(v)
    sums = pushfirst!(cumsum(vw), zero(W))
    squares = pushfirst!(cumsum(abs2.(vw)), zero(W))
    # Track exact value transitions so constant subrecords are never rewarded through cancellation.
    changes = zeros(Int, n)
    for k in 2:n
        changes[k] = changes[k-1] + (v[k] != v[k-1] ? 1 : 0)
    end
    function mismatch(i, j)
        changes[j] == changes[i] && return T(Inf)
        seg_sq = squares[j+1] - squares[i]
        power = seg_sq - (sums[j+1] - sums[i])^2/(j - i + 1)
        if power <= 1e-10*max(seg_sq, one(W))
            # Recompute anchored variance directly to avoid prefix-sum cancellation.
            a = vw[i]
            m = a + sum(k -> vw[k] - a, i:j)/(j - i + 1)
            power = sum(k -> abs2(vw[k] - m), i:j)
        end
        power > 0 || return T(Inf)
        slope = vw[j] - vw[j-1]
        return T(((vw[j] + slope - vw[i])^2 + (vw[i+1] - vw[i] - slope)^2)/power)
    end
    best, range = mismatch(1, n), 1:n
    # A thousand beginnings suffice for a long record.
    for i in 1:cld(n - least + 1, 1000):n-least+1, j in i+least-1:n
        g = mismatch(i, j)
        g < best && ((best, range) = (g, i:j))
    end
    return (; range, mismatch = best)
end

"""
    comparison_rank(statistic, x; trials = 99, side = :both, kind = :phases,
                    iterations = 3, rng = Random.default_rng())
    comparison_rank(value, others; side = :both)

Ask whether `statistic(x)` is exceptional among the same statistic of `trials`
surrogates of the record `x`. In the second form the numbers are given.

The `rank` is the number of surrogates strictly smaller than `value`, plus one.
If the record were one more surrogate and ties did not occur, every place would
be equally likely, giving the exact rank test discussed by
[Theiler et al. (1992)](@cite:Theiler1992) and
[Schreiber and Schmitz (2000)](@cite:Schreiber2000). The number `p` is the
conservative probability of a place at least as far to the `side`, which is
`:larger`, `:smaller` or `:both`, counting ties against an exception. For
`p ⩽ 0.05` take at least 19 trials on one side and 39 on both. A statistic that
the surrogates keep, such as the variance, tells nothing.

```jldoctest
julia> using WaveTurbulence

julia> comparison_rank(7.5, 1:19; side = :larger).p
0.65

julia> r = comparison_rank(maximum, [0.1, 0.4, 2.0, 0.3, 0.2]; kind = :shuffled);

julia> r.value, r.p            # shuffled values have the same maximum
(2.0, 1.0)
```
"""
function comparison_rank(value::Real, others; side::Symbol = :both)
    isfinite(value) && !isempty(others) && all(y -> y isa Real && isfinite(y), others) ||
        throw(ArgumentError("the value and the others must be finite numbers (real), at least one other"))
    side in (:larger, :smaller, :both) || throw(ArgumentError("side is :larger, :smaller or :both (got :$side)"))
    n = length(others)
    larger, smaller = (count(>=(value), others) + 1)/(n + 1), (count(<=(value), others) + 1)/(n + 1)
    p = side === :larger ? larger : side === :smaller ? smaller : min(2min(larger, smaller), 1.0)
    return (; value, others, rank = count(<(value), others) + 1, p)
end
function comparison_rank(statistic, x; trials::Integer = 99, side::Symbol = :both, options...)
    whole("trials", trials)
    v = record(x, 3)
    observed = statistic(copy(v))
    observed isa Real && isfinite(observed) ||
        throw(ArgumentError("the statistic must return a finite real number (got $observed)"))
    others = map(1:trials) do _
        val = statistic(surrogate(v; options...))
        val isa Real && isfinite(val) ||
            throw(ArgumentError("the statistic must return a finite real number (got $val)"))
        val
    end
    return comparison_rank(observed, others; side)
end
