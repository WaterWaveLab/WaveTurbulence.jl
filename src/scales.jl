# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Checked sizes in samples, in increasing order.
function sizes(name, values, least, most)
    s = sort!(unique!([whole(name, v, least) for v in values]))
    length(s) >= 2 && last(s) <= most ||
        throw(ArgumentError("give at least two different $name, from $least to $most samples for this record"))
    return s
end

# The slope of the best straight line through the points (x, y) with the weights w, linear in y.
function line_slope(x, y, w)
    a = sum(w .* x)/sum(w)
    return sum(w .* (x .- a) .* y)/sum(w .* abs2.(x .- a))
end

# Totals of f(i), i = 1, …, n, over equal parts of the range, with their numbers of terms.
function part_totals(f, n, parts)
    edges = [n*b ÷ parts for b in 0:parts]
    return [sum(f, edges[b]+1:edges[b+1]) for b in 1:parts], diff(edges)
end
# The means without one part at a time, and the standard error of an answer that was computed from each of them.
means_without(totals, numbers) = (sum(totals) .- totals) ./ (sum(numbers) .- numbers)
function jackknife(answers)
    B = length(answers)
    m = sum(answers)/B
    return sqrt((B - 1)*sum(a -> abs2(a - m), answers)/B)
end

"""
    structure_functions(x, lags; orders = [1, 2, 3, 4], parts = 16)

Measure how the first-difference increments of a record grow with the scale.
The matrix `moments` holds the means of `|x(i + ℓ) − x(i)|^p`, a row for each
lag `ℓ` in samples and a column for each order `p > −1`. Where they follow the
power `ℓ^ζ`, the `exponents` estimate `ζ`, order by order, with their standard
`errors`. A self-similar Gaussian path with stationary increments of exponent
`H` has `ζ = pH`, and a smaller growth of `ζ` with `p` is the mark of
intermittency, as treated in [Frisch (1995)](@cite:Frisch1995) and observed
with second differences in surface wave turbulence by
[Falcon et al. (2007)](@cite:Falcon2007a). The `flatness` of the increments is
their fourth moment over the squared second one, and 3 for Gaussian increments.
A negative order requires nonzero increments at every chosen lag. If a moment
vanishes at a lag, the corresponding slope or jackknife error is `NaN`.

The straight lines in logarithms weigh each lag heuristically by `1/ℓ`. The
errors come from leaving out one of the `parts` of the increment origins at a
time, so each part should be longer than the memory of the increments.

```jldoctest
julia> using WaveTurbulence

julia> s = structure_functions((1:200) .^ 2, [1, 2, 4]; orders = [2]);

julia> s.moments[1] ≈ sum(abs2, 3:2:399)/199
true
```
"""
function structure_functions(x, lags; orders = [1, 2, 3, 4], parts::Integer = 16)
    whole("parts", parts, 2)
    v = record(x, 3)
    allequal(v) && throw(ArgumentError("the record never changes"))
    T, n = eltype(v), length(v)
    W = promote_type(T, Float64)
    ℓ = sizes("lags", lags, 1, n - max(parts, 2))
    p = collect(orders)
    !isempty(p) && all(q -> q isa Real && isfinite(q) && q > -1, p) ||
        throw(ArgumentError("the orders must be finite numbers above −1"))
    logs, w = log.(T.(ℓ)), inv.(T.(ℓ))
    moments = zeros(T, length(ℓ), length(p))
    log_moments = zeros(T, length(ℓ), length(p))
    log_left_out = zeros(T, length(ℓ), length(p), parts)
    flatness = zeros(T, length(ℓ))
    # Scale by a safe power of two before anchoring so opposite-sign extremes never overflow.
    pre = safe_anchor_scale(v)
    isone(pre) || (v ./= pre)
    log_pre = log(W(pre))
    v .-= v[1]
    for (a, k) in enumerate(ℓ)
        d = abs.(@view(v[1+k:n]) .- @view(v[1:n-k]))
        any(<(0), p) && any(iszero, d) &&
            throw(ArgumentError("the increment vanishes at lag $k: use nonnegative orders or choose other lags"))
        # Scale per lag so high powers of moderate increments stay within float range.
        unit_k = largest(d)
        ds = d ./ unit_k
        log_u = log(W(unit_k)) + log_pre
        for (b, q) in enumerate(p)
            qT = T(q)
            totals, numbers = part_totals(i -> ds[i]^qT, n - k, parts)
            m_scaled = sum(totals)/(n - k)
            if m_scaled > 0 && isfinite(m_scaled)
                lm = log(W(m_scaled)) + W(q)*log_u
                log_moments[a, b] = T(lm)
                moments[a, b] = T(exp(lm))
            else
                log_moments[a, b] = T(NaN)
                moments[a, b] = zero(T)
            end
            lo_scaled = means_without(totals, numbers)
            for c in 1:parts
                log_left_out[a, b, c] = lo_scaled[c] > 0 && isfinite(lo_scaled[c]) ?
                    T(log(W(lo_scaled[c])) + W(q)*log_u) : T(NaN)
            end
        end
        s2 = sum(abs2, ds)
        flatness[a] = iszero(s2) ? T(NaN) : (n - k)*sum(t -> t^4, ds)/s2^2
    end
    slope(lm) = all(isfinite, lm) ? line_slope(logs, lm, w) : T(NaN)
    exponents = [slope(@view log_moments[:, b]) for b in eachindex(p)]
    errors = [jackknife([slope(@view log_left_out[:, b, c]) for c in 1:parts]) for b in eachindex(p)]
    return (; lags = ℓ, orders = p, moments, flatness, exponents, errors)
end

# Orthonormal polynomials up to the given degree at s equal steps.
polynomials(::Type{T}, s, degree) where T =
    Matrix(qr([(T(2i - s - 1)/s)^k for i in 1:s, k in 0:degree]).Q)[:, 1:degree+1]

# The variances of the profile y about its best polynomials, on the windows of s samples counted from both ends.
function window_variances(y::Vector{T}, s, degree) where T
    Q, n = polynomials(T, s, degree), length(y)
    starts = [0:s:n-s; n-s:-s:0]
    res = Vector{T}(undef, length(starts))
    raw = Vector{T}(undef, length(starts))
    for (idx, first) in enumerate(starts)
        w = y[first+1:first+s]
        w .-= w[1]
        w .-= sum(w)/s
        raw[idx] = sum(abs2, w)/s
        w .-= Q*(Q'*w)
        res[idx] = sum(abs2, w)/s
    end
    return res, raw
end

# The mean of these variances for fractional noise is −(1/2s) Σ R(i, j) |i − j|^(2H), where R = I − QQᵀ takes the
# polynomials out. Return the sums of R along its diagonals d = 1, …, s − 1, both sides together.
function residual_diagonals(::Type{T}, s, degree) where T
    Q = polynomials(T, s, degree)
    return -2sum(from_half(complex.(abs2.(half_transform([q; zeros(T, s)]))), 2s)[2:s] for q in eachcol(Q))
end
expected_variance(R::Vector{T}, H) where T = -sum(R[d]*T(d)^(2H) for d in eachindex(R))/(2*(length(R) + 1))

"""
    detrended_fluctuation(x, windows; order = 1, method = :matched, parts = 16)

Measure how a noise with a memory builds up, whatever its slow trends. The
running sum of the record is cut into windows of `s` samples from both ends,
and the best polynomial of degree `order` is taken out of each window, removing
polynomial trends up to degree `order − 1` in the input record, following
[Peng et al. (1994)](@cite:Peng1994),
[Kantelhardt et al. (2001)](@cite:Kantelhardt2001) and
[Kantelhardt et al. (2002)](@cite:Kantelhardt2002). The `fluctuation` is the
root mean square of what remains. For a noise of exponent `H` it grows like
`s^H`. For a path give its differences, `diff(x)`.

The `exponent` estimates `H` with its standard `error`. Short windows lie below
the power law, and the `method` deals with this.

- `:matched` compares the squared fluctuation with its exact expectation for
  fractional noise and returns the best `H` in `[0.001, 0.999]`, weighting each
  window by `1/s` and linearizing for the jackknife error. An exponent close to
  1 suggests that the record is a path.
- `:corrected` divides by `√(1 − (order + 1)²/s²)`, which is exact for
  independent values, and returns the slope in logarithms.
- `:plain` returns the slope without a correction.

The error comes from leaving out one of the `parts` of the record at a time.
It is `NaN` if an omission leaves a width without a window.

```jldoctest
julia> using WaveTurbulence

julia> f = detrended_fluctuation(-10:10, [4, 6]);    # a ramp, whose running sum is a parabola

julia> f.fluctuation .^ 2 ≈ [(4^2 - 1)*(4^2 - 4), (6^2 - 1)*(6^2 - 4)] ./ 720
true
```
"""
function detrended_fluctuation(x, windows; order::Integer = 1, method::Symbol = :matched, parts::Integer = 16)
    whole("order", order)
    whole("parts", parts, 2)
    method in (:matched, :corrected, :plain) ||
        throw(ArgumentError("method is :matched, :corrected or :plain (got :$method)"))
    v = record(x, 4)
    allequal(v) && throw(ArgumentError("the record never changes"))
    T, n = eltype(v), length(v)
    s = sizes("windows", windows, order + 3, n)
    # Scale by a safe power of two before anchoring so opposite-sign extremes never overflow.
    pre = safe_anchor_scale(v)
    isone(pre) || (v ./= pre)
    v .-= v[1]
    v .-= sum(v)/n
    unit = largest(v)
    y = cumsum(v ./ unit)
    mean_squares, left_out = zeros(T, length(s)), zeros(T, length(s), parts)
    raw_squares = zeros(T, length(s))
    for (a, k) in enumerate(s)
        V, R_raw = window_variances(y, k, order)
        mean_squares[a] = sum(V)/length(V)
        raw_squares[a] = sum(R_raw)/length(R_raw)
        # A window belongs to the part of the record where its middle lies.
        middles = [first + k/2 for first in [0:k:n-k; n-k:-k:0]]
        part = [clamp(ceil(Int, m*parts/n), 1, parts) for m in middles]
        for b in 1:parts
            rest = part .!= b
            left_out[a, b] = any(rest) ? sum(V[rest])/count(rest) : T(NaN)
        end
    end
    any(a -> mean_squares[a] <= (16*eps(T))^2 * max(raw_squares[a], one(T)), eachindex(s)) &&
        throw(ArgumentError("the detrended residuals vanish to rounding precision: reduce order or give a fluctuating record"))
    logs, target = log.(T.(s)), log.(mean_squares)
    if method === :matched
        w, R = inv.(T.(s)), [residual_diagonals(T, k, order) for k in s]
        exact(H) = log.(expected_variance.(R, H))
        function agreement(H)
            d = target .- exact(H)
            return -sum(w .* abs2.(d .- sum(w .* d)/sum(w)))
        end
        exponent = peak(agreement, T(1)/1000, T(999)/1000)
        # Near its best value H follows the logarithms through the slope of the exact means.
        h = min(cbrt(eps(T)), T(1)/2000)              # H stays below one, where the exact means vanish
        direction = (exact(exponent + h) .- exact(exponent - h)) ./ 2h
        slope(m) = line_slope(direction, log.(m), w)
        error = jackknife([slope(@view left_out[:, b]) for b in 1:parts])
    else
        share = method === :corrected ? 1 .- (T(order + 1) ./ s).^2 : ones(T, length(s))
        plain(m) = line_slope(logs, log.(m ./ share), ones(T, length(s)))/2
        exponent = plain(mean_squares)
        error = jackknife([plain(@view left_out[:, b]) for b in 1:parts])
    end
    return (; windows = s, fluctuation = (sqrt.(mean_squares) .* unit) .* pre, exponent, error)
end

"""
    lognormal_mixture(u)

Fit a lognormal Gaussian scale mixture to a vector `u` of increments or elevations. In
the intermittency model of [Castaing et al. (1990)](@cite:Castaing1990), a
value is `σ e^(λz) ξ` with independent standard normal `z` and `ξ`, a Gaussian
variable whose standard deviation wanders. Its flatness is `3 e^(4λ²)`, and
`λ² = 0` is a Gaussian law.

The best `λ²` and `σ` have the greatest likelihood for the numbers of values
in narrow cells of `log|u|`, computed in double precision after centring and
scaling in the input precision. The field `error` is the standard error of `λ²`
for independent values. The number `p` is an approximate one-sided probability
under a Gaussian law fitted to the same cells, using the boundary likelihood
calibration of [Self and Liang (1987)](@cite:Self1987). Correlations and
coarse rounding can change its calibration. The median is removed first. The
symmetric model cannot describe skewness. Up to half of the increments may
equal the median. The first cell includes these ties. At least two occupied
cells are required.

```jldoctest
julia> using WaveTurbulence

julia> u = [s*x for s in (1.0, 5.0) for x in -2.5:0.05:2.5];

julia> f = lognormal_mixture(u);

julia> f.λ² > 0.1, f.p < 1e-3
(true, true)
```
"""
function lognormal_mixture(u)
    given = record(u, 20; name = "increments")
    T, n = eltype(given), length(given)
    allequal(given) && throw(ArgumentError("the increments are all equal"))
    # Pre-scale by an exact power of two before centring so opposite-sign extremes never overflow.
    pre = safe_anchor_scale(given)
    g_s = isone(pre) ? given : given ./ pre
    med = middle(g_s)
    centered = g_s .- med
    scale = largest(centered)
    v = Float64.(centered ./ scale)
    sort!(map!(abs, v, v))
    v[n÷2+1] > 0 || throw(ArgumentError("more than half of the increments are equal: take a larger lag or a finer record"))
    unit = sqrt(sum(abs2, v)/n)
    v ./= unit
    # Cells of log|u|, a twentieth wide. Keep the exact first cut low without exp(log(low)) round-trip jitter.
    low = max(v[cld(n, 100)], v[findfirst(>(0), v)]/2, v[n÷2+1]/10^6)
    nbins = ceil(Int, 20*log(last(v)/low)) + 1
    right_edges = [k == 0 ? low : low*exp(k/20) for k in 0:nbins]
    right_edges[end] = max(right_edges[end], last(v))
    t = log.(right_edges)
    # Count exact cuts; values within 4*eps of low count in the first cell consistently across rescalings.
    cut1 = low*(1 + 4*eps(Float64))
    counts = zeros(Int, length(right_edges))
    for x in v
        idx = x <= cut1 ? 1 : clamp(searchsortedfirst(right_edges, x), 1, length(right_edges))
        counts[idx] += 1
    end
    used = findall(>(0), counts)
    unresolved = ArgumentError("the increments do not resolve a mixture: give a wider range of magnitudes or a finer record")
    length(used) >= 2 || throw(unresolved)
    likelihood(P) = any(i -> !(P[i] > 0 && isfinite(P[i])), used) ? -Inf : sum(i -> counts[i]*log(P[i]), used)
    # The probabilities of the cells and their derivatives in μ = log σ and θ = λ². In these the law obeys the equation
    # of heat, so that the second derivative in μ gives the one in θ.
    function cells(μ, θ)
        P, Pμ, Pθ = zeros(length(t)), zeros(length(t)), zeros(length(t))
        if iszero(θ)
            a, slope, bend = 0.0, 0.0, 0.0
            for i in eachindex(t)
                b = exp(t[i] - μ)
                s = sqrt(2/π)*b*exp(-b^2/2)
                P[i] = erf(a/sqrt(2), b/sqrt(2))
                Pμ[i] = -(s - slope)
                Pθ[i] = (s*(1 - b^2) - bend)/2
                a, slope, bend = b, s, s*(1 - b^2)
            end
            return P, Pμ, Pθ
        end
        h = 1/(5ceil(sqrt(θ) + 0.01))
        for z in -8:h:8
            q, a, slope, bend = h*exp(-z^2/2)/sqrt(2π), 0.0, 0.0, 0.0
            for i in eachindex(t)
                b = exp(t[i] - μ - sqrt(θ)*z)
                s = sqrt(2/π)*b*exp(-b^2/2)
                P[i] += q*erf(a/sqrt(2), b/sqrt(2))
                Pμ[i] -= q*(s - slope)
                Pθ[i] += q*(s*(1 - b^2) - bend)/2
                a, slope, bend = b, s, s*(1 - b^2)
            end
        end
        return P, Pμ, Pθ
    end
    function info(P, Pμ, Pθ)
        rest = max(1 - sum(P), eps())
        A = n*(sum(p -> p[2] == 0 ? 0.0 : p[2]^2/p[1], zip(P, Pμ)) + sum(Pμ)^2/rest)
        B = n*(sum(p -> p[2] == 0 ? 0.0 : p[2]*p[3]/p[1], zip(P, Pμ, Pθ)) + sum(Pμ)*sum(Pθ)/rest)
        C = n*(sum(p -> p[2] == 0 ? 0.0 : p[2]^2/p[1], zip(P, Pθ)) + sum(Pθ)^2/rest)
        return A, B, C
    end
    # Fit the exact Gaussian null (θ = 0) on the same cells first.
    edges = [0.0; right_edges]
    bound(j) = log(sum(i -> counts[i]*edges[i+j]^2, used)/n)/2
    function gaussian(m)
        a = exp(-m)/sqrt(2)
        val = 0.0
        for i in used
            pr = erf(a*edges[i], a*edges[i+1])
            pr > 0 || return -Inf
            val += counts[i]*log(pr)
        end
        return val
    end
    μ_null = peak(gaussian, bound(0), bound(1); scan = 8)
    null = gaussian(μ_null)
    function optimize_from(μ0, θ0)
        μ, θ = μ0, θ0
        P, Pμ, Pθ = cells(μ, θ)
        value = likelihood(P)
        isfinite(value) || return (μ, θ, -Inf, (P, Pμ, Pθ))
        for _ in 1:100
            g = sum(i -> counts[i]*Pμ[i]/P[i], used)
            h = sum(i -> counts[i]*Pθ[i]/P[i], used)
            A, B, C = info(P, Pμ, Pθ)
            det = A*C - B^2
            isfinite(det) && det > eps()*A*C || break
            δμ, δθ = (C*g - B*h)/det, (A*h - B*g)/det
            isfinite(δμ) && isfinite(δθ) || break
            # Damp oversized Newton steps so quadrature grid size in cells(μ, θ) stays bounded.
            step_scale = min(1.0, 5.0/max(abs(δμ), 1e-30), 20.0/max(abs(δθ), 1e-30))
            δμ *= step_scale
            δθ *= step_scale
            θ + δθ < 0 && ((δμ, δθ) = ((g + B*θ)/A, -θ))
            s = 1.0
            accepted = false
            while s >= 1e-6
                cand_μ, cand_θ = μ + s*δμ, max(θ + s*δθ, 0.0)
                if cand_θ <= 100.0
                    new = cells(cand_μ, cand_θ)
                    better = likelihood(new[1])
                    if better >= value
                        μ, θ, value, (P, Pμ, Pθ) = cand_μ, cand_θ, better, new
                        accepted = true
                        break
                    end
                end
                s /= 2
            end
            (!accepted || abs(s*δμ) + abs(s*δθ) < 1e-10*(θ + 1/sqrt(n))) && break
        end
        return (μ, θ, value, (P, Pμ, Pθ))
    end
    # Start from both the log-moment guess and a mild perturbation off the Gaussian null.
    y = log.(max.(v, low))
    μ_mom = sum(y)/n + 0.64
    θ_mom = max(sum(x -> abs2(x - μ_mom + 0.64), y)/n - 1.15, 0.02)
    cand1 = optimize_from(μ_mom, θ_mom)
    cand2 = optimize_from(μ_null, 0.05)
    μ, θ, value, (P, Pμ, Pθ) = cand1[3] >= cand2[3] ? cand1 : cand2
    # Always compete directly against the fitted Gaussian null so the mixture never loses to θ = 0.
    if !(value > null) || iszero(θ)
        μ, θ, value = μ_null, 0.0, null
        P, Pμ, Pθ = cells(μ, 0.0)
    end
    A, B, C = info(P, Pμ, Pθ)
    det = A*C - B^2
    isfinite(det) && det > eps()*A*C || throw(unresolved)
    gain = max(value - null, 0.0)
    return (; λ² = T(θ), error = T(sqrt(A/det)), σ = T(pre*(scale*T(unit*exp(μ)))),
            p = iszero(θ) || iszero(gain) ? one(T) : T(erfc(sqrt(gain))/2))
end
