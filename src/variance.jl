# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The mean products of values k steps apart, k = 0, …, m.
function mean_products(y::Vector{T}, m) where T
    n = length(y)
    W = promote_type(T, Float64)
    yw = W.(y)
    N = nextprod((2, 3, 5), n + m)
    c = from_half(complex.(abs2.(half_transform([yw; zeros(W, N - n)]))), N)
    out = Vector{T}(undef, m + 1)
    c0 = c[1]/n
    tol = 64*eps(W)*max(abs(c0), one(W))
    for k in 0:m
        val = c[k+1]/(n - k)
        # Recompute near-zero lags directly so FFT padding noise never flips a true zero sign.
        if k > 0 && abs(val) <= tol
            val = sum(i -> yw[i]*yw[i+k], 1:n-k)/(n - k)
        end
        out[k+1] = T(val)
    end
    return out
end
# The longest lag in steps, by default a quarter of the record.
function lag_count(longest, step::T, n) where T
    isnothing(longest) && return max(1, n ÷ 4)
    L = positive(T, "longest", longest)
    ratio = L/step
    isfinite(ratio) && ratio < n ||
        throw(ArgumentError("longest must lie between one step and the length of the record (got $longest)"))
    m = floor(Int, ratio*(1 + 4eps(T)))
    1 <= m < n || throw(ArgumentError("longest must lie between one step and the length of the record (got $longest)"))
    return m
end
# Where values that start from one first fall to 1/e, in steps, or nothing. Between two of them the logarithm is
# taken as linear, which is exact for an exponential decay.
function first_fall(c::Vector{T}) where T
    i = findfirst(<=(exp(-one(T))), c)
    isnothing(i) && return nothing
    a, b = c[i-1], c[i]
    # Use log interpolation only when b is safely above rounding noise.
    return i - 2 + (b > 64*eps(T) ? (log(a) + 1)/log(a/b) : (a - exp(-one(T)))/(a - b))
end

"""
    correlation_time(x; dt = 1, longest = nothing)

Measure how long a record remembers itself. The `correlation` at each of the
`times` is the mean product of two values this time apart, less the mean and
over the variance, following the sample autocovariance conventions of
[Percival and Walden (2020)](@cite:Percival2020a). The field `decay` is the
time after which it has fallen to `1/e`, and `integral` is its integral up to
the first zero. Each is `nothing` when it is not reached within the time
`longest`, by default a quarter of the record.

For waves both are fractions of a period. Give the envelope of a wave record
for the memory of its groups.

```jldoctest
julia> using WaveTurbulence

julia> correlation_time([1, 0, -1, 0]; dt = 0.25, longest = 0.5).correlation
3-element Vector{Float64}:
  1.0
  0.0
 -1.0
```
"""
function correlation_time(x; dt::Real = 1, longest = nothing)
    v = record(x, 3)
    allequal(v) && throw(ArgumentError("the record never changes"))
    T, n = eltype(v), length(v)
    step = positive(T, "dt", dt)
    m = lag_count(longest, step, n)
    isfinite(T(m)*step) || throw(ArgumentError("dt is too large for the requested lag count"))
    # Scale by a safe power of two before anchoring so opposite-sign extremes never overflow.
    pre = safe_anchor_scale(v)
    isone(pre) || (v ./= pre)
    v .-= v[1]
    v .-= sum(v)/n
    v ./= largest(v)
    c = mean_products(v, m)
    c ./= c[1]
    c[1] = 1
    decay, j = first_fall(c), findfirst(<=(0), c)
    integral = isnothing(j) ? nothing : sum(@view c[1:j-1]) - (c[1] + c[j-1])/2 + c[j-1]^2/(c[j-1] - c[j])/2
    return (; decay = isnothing(decay) ? nothing : step*decay, integral = isnothing(j) ? nothing : step*integral,
            times = (0:m) .* step, correlation = c)
end

"""
    variance_memory(x; dt = 1, longest = nothing)

Find how much the variance of a record wanders, and for how long. The record
is seen as `m + σ(t) g(t)`, with population median `m`, a centred Gaussian
process `g` of unit variance and an independent process `σ > 0`, extending the
scale-mixture and superstatistical models of
[Castaing et al. (1990)](@cite:Castaing1990) and
[Beck et al. (2005)](@cite:Beck2005) to temporal persistence. Then the
covariance of `log σ` over the time `τ` is exactly

`c(τ) = cov(log|x(t) − m|, log|x(t + τ) − m|) − π² s(τ)²/8`,

where `s(τ)` is the mean product of the two signs of `x − m`. The estimate
uses the sample median. Tied values get sign zero and use the smallest
nonzero distance in the logarithm. Coarse rounding can seriously bias it.

The field `spread` is `c(0)`, the variance of `log σ`, and `covariance` holds
`c` at the `times`. The field `decay` is the time after which `c` has fallen to
`spread/e`, when it is averaged over the times from `τ/1.25` to `1.25τ`. It is
`nothing` when this does not happen within the time `longest`, by default a
quarter of the record. A sample spread can be negative. Compare it with
the spread on [`surrogate`](@ref) records from a suitable null model.

```jldoctest
julia> using WaveTurbulence

julia> x = repeat(exp.(randn(500)); inner = 200) .* randn(100_000);

julia> m = variance_memory(x);           # each σ lasts for 200 samples

julia> 0.5 < m.spread < 1.5, 60 < m.decay < 200
(true, true)
```
"""
function variance_memory(x; dt::Real = 1, longest = nothing)
    v = record(x, 8)
    allequal(v) && throw(ArgumentError("the record never changes"))
    T, n = eltype(v), length(v)
    step = positive(T, "dt", dt)
    m = lag_count(longest, step, n)
    isfinite(T(m)*step) || throw(ArgumentError("dt is too large for the requested lag count"))
    med = middle(v)
    v .-= med
    unit = largest(v)
    v ./= unit
    # A value that meets the median exactly has no logarithm and takes the smallest one found.
    least = minimum(abs, filter(!iszero, v))
    l = log.(max.(abs.(v), least))
    signs = mean_products(sign.(v), m)
    # At zero lag the carrier is identical to itself. A sample median that
    # equals one observation must not reduce its known log-variance.
    signs[1] = one(T)
    c = mean_products(l .- sum(l)/n, m) .- T(π)^2/8 .* abs2.(signs)
    spread, sums = c[1], pushfirst!(cumsum(c), 0)
    averaged = [k == 0 ? one(T) : (a = cld(4k, 5); b = min(fld(5k, 4), m); (sums[b+2] - sums[a+1])/(b - a + 1)/spread) for k in 0:m]
    decay = spread > 0 ? first_fall(averaged) : nothing
    return (; spread, decay = isnothing(decay) ? nothing : step*decay, times = (0:m) .* step, covariance = c)
end

# The number, the mean and the sums of the second to fourth powers about the mean, for two sets of values together.
function together((m, a, a₂, a₃, a₄), (n, b, b₂, b₃, b₄))
    iszero(m) && return (n, b, b₂, b₃, b₄)
    iszero(n) && return (m, a, a₂, a₃, a₄)
    d, N = b - a, m + n
    p, q = oftype(a, m)/N, oftype(a, n)/N
    return (N, a + d*q, a₂ + b₂ + d^2*m*q,
            a₃ + b₃ + d^3*m*q*(p - q) + 3d*(p*b₂ - q*a₂),
            a₄ + b₄ + d^4*m*q*(p^2 - p*q + q^2) + 6d^2*(p^2*b₂ + q^2*a₂) + 4d*(p*b₃ - q*a₃))
end

"""
    local_kurtosis(x, widths)

Average the kurtosis of short windows. For each number of samples in `widths`
every window of the record gives the mean of `(x − m)⁴` over the square of the
mean of `(x − m)²`, where `m` is the mean in the window, and these ratios are
averaged as defined by [Beck et al. (2005)](@cite:Beck2005) and
[Beck et al. (2006)](@cite:Beck2006), with a related non-overlapping raw-moment
variant in [Van der Straeten and Beck (2009)](@cite:VanderStraeten2009).
Constant windows in which nothing changes are omitted; if no varying window
remains for a width, the result is `NaN`.

For independent Gaussian values of constant variance the expected local
kurtosis is `3(w − 1)/(w + 1)` for `w` samples, which approaches 3 from below
as `w` grows. Individual finite realizations of constant-variance noise can
still fluctuate across 3 by chance or decrease between adjacent widths, so a
crossing of 3 is a diagnostic rather than a proof of wandering variance. See
[`variance_time`](@ref) and [`variance_memory`](@ref).

```jldoctest
julia> using WaveTurbulence

julia> local_kurtosis([1, 1, 1, 5], [2, 4]) ≈ [1, 7/3]
true
```
"""
function local_kurtosis(x, widths)
    v = record(x, 2)
    T, n = eltype(v), length(v)
    # Scale by a safe power of two before anchoring so opposite-sign extremes never overflow.
    pre = safe_anchor_scale(v)
    isone(pre) || (v ./= pre)
    v .-= v[1]
    v ./= largest(v)
    v .-= sum(v)/n
    v ./= largest(v)
    ws = [whole("widths", w, 2) for w in widths]
    all(<=(n), ws) || throw(ArgumentError("a window is longer than the record of $n samples: give shorter widths"))
    empty = (0, zero(T), zero(T), zero(T), zero(T))
    one_value(y) = (1, y, zero(T), zero(T), zero(T))
    return map(ws) do w
        # Each window is the end of one block of w samples and the beginning of the next.
        total, windows, after = zero(T), 0, fill(empty, w)
        for block in 0:n÷w-1
            sums = empty
            for i in w:-1:1
                after[i] = sums = together(one_value(v[block*w+i]), sums)
            end
            before = empty
            for i in 1:w
                last = block*w + i + w - 1
                last <= n || break
                i > 1 && (before = together(before, one_value(v[last])))
                _, _, second, _, fourth = together(after[i], before)
                second > 0 && (total += w*fourth/second^2; windows += 1)
            end
        end
        windows == 0 ? T(NaN) : total/windows
    end
end

"""
    variance_time(x, widths; dt = 1)

Find the window width that suits the measurement of a wandering variance.
Following [Beck et al. (2005)](@cite:Beck2005) and
[Beck et al. (2006)](@cite:Beck2006) (see also the related non-overlapping
diagnostic of [Van der Straeten and Beck (2009)](@cite:VanderStraeten2009)),
this time is where [`local_kurtosis`](@ref) first crosses 3, the asymptotic
Gaussian value, by linear interpolation between consecutive sorted distinct
`widths`, given in samples. The answer is `nothing` when no upward crossing
occurs (including when fewer than two distinct widths are supplied).

For a Gaussian carrier let `m` sum the squared correlations over all lags.
Suppose that the log variance takes a new independent value of variance
`V` every `L` samples. With weak changes and well separated scales a balance
of sampling noise and averaging across changes predicts a width near
`√(6mL/V)` samples. The return value includes the factor `dt`. Because finite
samples of constant-variance noise can cross 3 by chance, pair this diagnostic
with [`variance_memory`](@ref).

```jldoctest
julia> using WaveTurbulence

julia> x = repeat(exp.(randn(500)); inner = 200) .* randn(100_000);

julia> variance_time(x, 5:5:400) < 60    # though each variance lasts for 200 samples
true
```
"""
function variance_time(x, widths; dt::Real = 1)
    ws = sort!(unique!([whole("widths", w, 2) for w in widths]))
    κ = local_kurtosis(x, ws)
    step = positive(eltype(κ), "dt", dt)
    i = findfirst(j -> κ[j-1] < 3 <= κ[j], 2:length(ws))
    isnothing(i) && return nothing
    return step*(ws[i] + (ws[i+1] - ws[i])*(3 - κ[i])/(κ[i+1] - κ[i]))
end

"""
    local_precisions(x, width; step = width)

Find the precision `β = 1/(mean of x² − square of the mean of x)` in windows of
`width` samples, which begin every `step` samples. Constant windows have zero
variance and precision `Inf`. In the superstatistical framework of
[Beck and Cohen (2003)](@cite:Beck2003) and [Beck et al. (2005)](@cite:Beck2005),
a record of wandering variance is locally Gaussian with this `β`. For the
statistics of `β` take the width from [`variance_time`](@ref) and windows that
do not overlap.

```jldoctest
julia> using WaveTurbulence

julia> local_precisions([1, 3, 0, 4, 5, 5.5], 2)
3-element Vector{Float64}:
  1.0
  0.25
 16.0
```
"""
function local_precisions(x, width; step::Integer = width)
    v = record(x, 2)
    T, n = eltype(v), length(v)
    w = whole("width", width, 2)
    w <= n || throw(ArgumentError("the width of $w samples is longer than the record of $n"))
    whole("step", step)
    return map(1:step:n-w+1) do i
        part = @view v[i:i+w-1]
        pre = safe_anchor_scale(part)
        ps = isone(pre) ? part : part ./ pre
        a = ps[1]
        δ = [y - a for y in ps]
        mδ = sum(δ)/w
        d = [di - mδ for di in δ]
        s = maximum(abs, d)
        iszero(s) && return T(Inf)
        var_scaled = sum(y -> abs2(y/s), d)/w
        ((inv(pre)*inv(s))*inv(pre))*inv(s*var_scaled)
    end
end

# log a − ψ(a) without cancellation, decreasing from ∞ to 0, and its inverse.
function digamma_gap(a)
    a < 20 && return log(a) - digamma(a)
    y = inv(a^2)
    return inv(2a) + y*(1//12 - y*(1//120 - y*(1//252 - y*(1//240 - y/132))))
end
# ψ₁(a) − 1/a without cancellation for large a: 1/(2a²) + 1/(6a³) − 1/(30a⁵) + 1/(42a⁷).
function trigamma_gap(a)
    a < 100 && return trigamma(a) - inv(a)
    y = inv(a)
    y2 = y*y
    return y2*(0.5 + y*(1/6 - y2*(1/30 - y2*(1/42 - y2/30))))
end
# Regularized lower and upper incomplete gamma shares (P, Q) safe for huge shapes a via Wilson–Hilferty.
function gamma_cdf_pair(a, x)
    if a > 1e8
        # Wilson–Hilferty normal approximation to Gamma(a, 1) has relative accuracy < 1e-12 for a > 1e8.
        z = (cbrt(x/a) - (1 - inv(9a)))*sqrt(9a)
        p = erfc(-z/sqrt(2))/2
        q = erfc(z/sqrt(2))/2
        return clamp(p, 0.0, 1.0), clamp(q, 0.0, 1.0)
    end
    return gamma_inc(a, x)
end
function shape_for(gap)
    gap > 0 || return Inf
    lo, hi = inv(2gap + 2sqrt(gap) + 1)/4, inv(gap) + 1
    while digamma_gap(lo) < gap && lo > floatmin(Float64)
        lo /= 2
    end
    while true
        a = sqrt(lo*hi)
        lo < a < hi || return a
        digamma_gap(a) > gap ? (lo = a) : (hi = a)
    end
end

"""
    fit_precisions(β)

Compare three superstatistical laws for the precision of a record whose
variance wanders. Following the universality classes of
[Beck and Cohen (2003)](@cite:Beck2003) and
[Beck et al. (2005)](@cite:Beck2005), with the mean `β₀` the densities are
proportional to

- `β^(k/2 − 1) exp(−kβ/(2β₀))` for `:chi_square`, a sum of `k` squares;
- `β^(−k/2 − 2) exp(−kβ₀/(2β))` for `:inverse_chi_square` with finite mean,
  where the variance is proportional to a chi-square with `k + 2` degrees;
- `exp(−log(β/m)²/(2s²))/β` for `:log_normal`, a product of many factors, with
  the median `m`.

Each field of this name holds the `parameters` of greatest likelihood, their
standard `errors`, the `loglikelihood` and the greatest `distance` between the
observed and the fitted distribution. When `β` spreads so widely that the
second law has no mean, its `β₀` is infinite and has no error. For every
`k > −2` the variance `1/β` has a gamma law with shape `a = 1 + k/2` and
rate `inverse_chi_square.rate = a/mean(1/β)`. This gives the fitted law even
for `k ⩽ 0`. The field `best` names the law with the greatest finite
likelihood. The fit uses double precision; high-precision inputs whose distinct
values collapse in `Float64` are rejected. Use independent windows for the
errors.

A record of constant variance has a spread of `β` from chance alone. For `w`
independent Gaussian values in each window it is the second law with
`k = w − 3`. A smaller `k` can reflect either correlation or changing variance.

```jldoctest
julia> using WaveTurbulence

julia> f = fit_precisions(exp.(-1:0.1:1));

julia> f.best, round(f.log_normal.parameters.s; digits = 3)
(:log_normal, 0.606)
```
"""
function fit_precisions(β)
    given = record(β, 3; name = "precisions")
    T, n = eltype(given), length(given)
    s_given = sort(given)
    first(s_given) > 0 && first(s_given) < last(s_given) ||
        throw(ArgumentError("the precisions must be positive and not all equal"))
    # Compute logs in input precision first so extreme subnormals or high-precision spreads stay finite.
    l = Float64.(log.(s_given))
    all(isfinite, l) && first(l) < last(l) ||
        throw(ArgumentError("the precisions cannot be distinguished in double precision"))
    # Cancellation-free excess d − log(1 + d) and Stirling remainder a log a − a − log Γ(a).
    excess_d(d) = abs(d) < 0.001 ? d^2*(1//2 - d*(1//3 - d*(1//4 - d*(1//5 - d/6)))) : d - log1p(d)
    level(a) = a < 20 ? a*log(a) - a - loggamma(a) : log(a/2π)/2 - inv(12a) + inv(360*a^3) - inv(1260*a^5)
    function answer_ll(parameters, errors, ll_raw, F)
        distance = maximum(i -> max(i/n - F[i], F[i] - (i - 1)/n), 1:n)
        return (; parameters = map(T, parameters), errors = map(T, errors), loglikelihood = T(ll_raw - sum(l)), distance = T(distance))
    end
    # Cancellation-free relative differences about the minimum sample for tight data (e.g. [1, 1, 1 + eps]).
    tight = (last(s_given) - first(s_given))/first(s_given) < 0.01
    if tight
        d_b = Float64.((s_given .- first(s_given)) ./ first(s_given))
        md_b = sum(d_b)/n
        r_b = (d_b .- md_b) ./ (1 + md_b)
        x_b = 1 .+ r_b
        log_mean_b = Float64(log(first(s_given))) + log1p(md_b)
        gap_b = sum(excess_d, r_b)/n
    else
        l_hi = maximum(l)
        scaled_b = exp.(l .- l_hi)
        mean_scaled_b = sum(scaled_b)/n
        log_mean_b = l_hi + log(mean_scaled_b)
        x_b = scaled_b ./ mean_scaled_b
        r_b = x_b .- 1
        gap_b = log_mean_b - sum(l)/n
    end
    a_b = shape_for(gap_b)
    β₀_b = exp(log_mean_b)
    tg_b = trigamma_gap(a_b)
    ll_b = n*(level(a_b) - a_b*gap_b)
    F_b = [first(gamma_cdf_pair(a_b, a_b*x_b[i])) for i in 1:n]
    chi_square = answer_ll((; k = 2a_b, β₀ = β₀_b),
        (; k = 2/sqrt(n*tg_b), β₀ = β₀_b/sqrt(n*a_b)),
        ll_b, F_b)
    # Log-domain normalization for 1/β (inverse chi-square): cancellation-free both near unity and across 600 decades.
    v_logs = -l
    if tight
        d_b = Float64.((s_given .- first(s_given)) ./ first(s_given))
        d_v = -d_b ./ (1 .+ d_b)
        md_v = sum(d_v)/n
        r_v = (d_v .- md_v) ./ (1 + md_v)
        x_v = 1 .+ r_v
        log_mean_v = -Float64(log(first(s_given))) + log1p(md_v)
        gap_v = sum(excess_d, r_v)/n
    else
        v_hi = maximum(v_logs)
        scaled_v = exp.(v_logs .- v_hi)
        mean_scaled_v = sum(scaled_v)/n
        log_mean_v = v_hi + log(mean_scaled_v)
        x_v = scaled_v ./ mean_scaled_v
        gap_v = log_mean_v - sum(v_logs)/n
    end
    a_v = shape_for(gap_v)
    tg_v = trigamma_gap(a_v)
    # Variance 1/β ~ Gamma(a_v, rate = a_v / mean(1/β)); mean(β) = rate/(a_v − 1) when a_v > 1.
    rate_v = exp(log(a_v) - log_mean_v)
    β₀_v = a_v > 1 ? exp(log(a_v) - log_mean_v - log(a_v - 1)) : Inf
    # Stable identity: ψ₁(a) − 2/(a−1) + a/(a−1)² = (ψ₁(a) − 1/a) + 1/(a(a−1)²).
    if a_v > 1
        num_v = tg_v + inv(a_v*(a_v - 1)^2)
        den_v = n*(a_v*tg_v)
        err_β₀_v = β₀_v*sqrt(num_v/den_v)
    else
        err_β₀_v = NaN
    end
    ll_v = n*(level(a_v) - a_v*gap_v)
    F_v = [last(gamma_cdf_pair(a_v, a_v*x_v[i])) for i in 1:n]
    inverse_chi_square = answer_ll((; k = 2(a_v - 1), β₀ = β₀_v),
        (; k = 2/sqrt(n*tg_v), β₀ = err_β₀_v),
        ll_v, F_v)
    inverse_chi_square = (; inverse_chi_square..., rate = T(rate_v))
    if tight
        dl = Float64.(log1p.((s_given .- first(s_given)) ./ first(s_given)))
        mdl = sum(dl)/n
        centred_l = dl .- mdl
        centre = Float64(log(first(s_given))) + mdl
    else
        centre = sum(l)/n
        centred_l = l .- centre
    end
    m_ln, s_ln = exp(centre), sqrt(sum(abs2, centred_l)/n)
    z = centred_l ./ s_ln
    ll_ln = -n*(log(2π*s_ln^2)/2 + 1/2)
    log_normal = answer_ll((; m = m_ln, s = s_ln), (; m = m_ln*s_ln/sqrt(n), s = s_ln/sqrt(2n)),
        ll_ln, erfc.(-z ./ sqrt(2)) ./ 2)
    laws = (; chi_square, inverse_chi_square, log_normal)
    scores = [isfinite(f.loglikelihood) ? Float64(f.loglikelihood) : -Inf for f in laws]
    any(isfinite, scores) || throw(ArgumentError("no precision model achieved a finite log-likelihood"))
    return (; best = keys(laws)[argmax(scores)], laws...)
end
