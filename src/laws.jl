# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

const LAWS = (exponential = (:τ,), stretched = (:τ, :c), weibull = (:τ, :c), qexponential = (:q, :β), power = (:γ,))
listed(names) = join((":$name" for name in names), ", ", " or ")

# Overflow-safe log(1 + c*d) for c >= 0, d >= 0.
function log1p_prod(c::T, d::T) where T
    (iszero(c) || iszero(d)) && return zero(T)
    isinf(d) && return T(Inf)
    return c > floatmax(T)/max(d, one(T)) ? log(c) + log(d) : log1p(c*d)
end
# Relative log ratio log(s/a) accurate even when s ≈ a.
log_ratio(s::T, a::T) where T = isinf(s) ? T(Inf) : (s/a < 2 ? log1p((s - a)/a) : log(s) - log(a))

# Four of the laws are exponential in a variable v(t) that starts from zero at the shortest wait a. With the rate r and
# V = v(b) the density of t on [a, b] is r v′(t) exp(−r v(t)) / (1 − exp(−r V)). Return v, log v′ and r.
function variable(law, p, a)
    if law === :exponential
        # Keep (t − a)/τ directly so tiny τ does not lose precision through inv(τ).
        return t -> (t - a)/p.τ, t -> -log(p.τ), one(p.τ)
    elseif law === :power
        return t -> log_ratio(t, a), t -> -log(t), p.γ - 1
    elseif law === :weibull
        # Anchor (t/τ)ᶜ − (a/τ)ᶜ at the larger argument t so tiny a never forms 0 * Inf.
        v(t) = isinf(t) ? t : iszero(a) ? (t/p.τ)^p.c : (t/p.τ)^p.c * (-expm1(-p.c*log_ratio(t, a)))
        return v, t -> log(p.c/p.τ) + (isone(p.c) ? zero(t) : (p.c - 1)*log(t/p.τ)), one(p.c)
    end
    w = inv(inv((p.q - 1)*p.β) + a)
    return t -> log1p_prod(w, t - a), t -> log(w) - log1p_prod(w, t - a), (2 - p.q)/(p.q - 1)
end

# The logarithm of r/(1 − exp(−rV)), for r of either sign when V is finite.
function log_share(r, V)
    isinf(V) && return log(r)
    x = abs(r*V)
    iszero(x) && return -log(V)
    return (r < 0 ? -x : zero(x)) - log(-expm1(-x)/x) - log(V)
end

# The logarithm of Γ(s, x) for x > s + 1 by its continued fraction (DLMF 8.9.2), which does not underflow.
function log_upper(s, x)
    b, tiny = x + 1 - s, floatmin(x)/eps(x)
    c, d = inv(tiny), inv(b)
    h = d
    for i in 1:100_000
        a = -i*(i - s)
        b += 2
        d = inv(a*d + b)
        c = b + a/c
        h *= c*d
        abs(c*d - 1) <= eps(x) && break
    end
    return s*log(x) - x + log(h)
end
# The shares of Γ(s) below and above x.
function gamma_shares(s::T, x::T) where T
    iszero(x) && return zero(T), one(T)
    isinf(x) && return one(T), zero(T)
    # The method for longer numbers forms the lower share as a difference, which loses the small ones.
    T <: Union{Float16,Float32,Float64} && return gamma_inc(s, x)
    if x > s + 1
        q = exp(log_upper(s, x) - loggamma(s))
        return 1 - q, q
    end
    term = total = inv(s)                          # the series DLMF 8.7.1, whose terms are positive
    n = 1
    while term > eps(T)*total
        term *= x/(s + n)
        total += term
        n += 1
    end
    p = total*exp(s*log(x) - x - loggamma(s))
    return p, 1 - p
end
# The logarithm of the integral of v^(s−1) exp(−v) from A to B.
function log_between(s, A, B)
    T = float(promote_type(typeof(s), typeof(A), typeof(B)))
    if isfinite(B) && A > 0 && B > A && (B - A) <= T(1e-5)*max(one(T), B)
        # Direct 8-point Gauss-Legendre quadrature on [A, B] after factoring out max log-density eliminates cancellation.
        nodes = (T(-0.96028985649753623168356086856947), T(-0.79666647741362673959155393647583),
                 T(-0.52553240991632898581773904918925), T(-0.18343464249564980493947614236018),
                 T(0.18343464249564980493947614236018), T(0.52553240991632898581773904918925),
                 T(0.79666647741362673959155393647583), T(0.96028985649753623168356086856947))
        wts = (T(0.10122853629037625915253135430996), T(0.22238103445337447054435599442624),
               T(0.31370664587788728733796220198660), T(0.36268378337836198296515044927720),
               T(0.36268378337836198296515044927720), T(0.31370664587788728733796220198660),
               T(0.22238103445337447054435599442624), T(0.10122853629037625915253135430996))
        mid, half = A/2 + B/2, (B - A)/2
        flog(v) = (s - 1)*log(v) - v
        m = max(flog(A), flog(B), flog(mid))
        acc = sum(wts[j]*exp(flog(mid + half*nodes[j]) - m) for j in 1:8)
        return m + log(half) + log(acc)
    end
    if A > s + 1
        upper = log_upper(s, A)
        if isinf(B)
            return upper
        end
        diff = log_upper(s, B) - upper
        return diff < 0 ? upper + log1p(-exp(diff)) : -T(Inf)
    end
    (p, q), (P, Q) = gamma_shares(s, A), gamma_shares(s, B)
    share = q < p || isinf(B) ? q - Q : P - p
    return share > 0 ? loggamma(s) + log(share) : -T(Inf)
end

# The logarithms of the density and of the survival probability on [a, b], as functions of the wait.
function law_on(law, p, a, b)
    # On a bounded interval the zero-rate Weibull has density proportional
    # to t^(c-1). The other zero-rate limits are uniform.
    if haskey(p, :τ) && isinf(p.τ) && isfinite(b)
        c = law === :weibull ? p.c : one(b)
        isone(c) && return (t -> -log(b-a), t -> log((b-t)/(b-a)))
        mass = t -> -expm1(c*log(t/b))
        z = log(mass(a))
        return t -> log(c/b) + (c-1)*log(t/b) - z, t -> log(mass(t)) - z
    end
    law === :qexponential && isone(p.q) && return law_on(:exponential, (; τ = inv(p.β)), a, b)
    if law === :stretched
        s, power = inv(p.c), t -> (t/p.τ)^p.c
        B = power(b)
        z = log_between(s, power(a), B)
        return t -> log(p.c/p.τ) - power(t) - z, t -> t >= b ? -oftype(z, Inf) : log_between(s, power(t), B) - z
    end
    v, slope, r = variable(law, p, a)
    V = v(b)
    z = log_share(r, V)
    function survival(t)
        isinf(V) && return -r*v(t)
        iszero(r) && return log1p(-v(t)/V)
        r < 0 && return log(expm1(r*(V - v(t)))/expm1(r*V))
        return -r*v(t) + log(expm1(-r*(V - v(t)))/expm1(-r*V))
    end
    return t -> z + slope(t) - r*v(t), survival
end

# The mean of p(x) ∝ exp(−xs), 0 ⩽ s ⩽ 1, and the rate r for which n values v of a law on [0, V] have their mean.
function share_mean(x)
    # The series stops where its next term, 5·10⁻¹⁰ x¹¹, falls below the rounding of the closed form.
    x^11 > eps(typeof(x))*2^31 && return inv(x) - inv(expm1(x))
    y = x*x
    return 1//2 - x*(1//12 - y*(1//720 - y*(1//30240 - y*(1//1209600 - y*1//47900160))))
end
function best_rate(total, n, V)
    m = total/n
    isinf(V) && return inv(m)
    # At the midpoint the maximum is exactly uniform. Waiting for the
    # bisection to underflow to zero can take billions of BigFloat steps.
    reflected = m > V/2
    target = (reflected ? V-m : m)/V
    target == 1//2 && return zero(m)
    lo, hi = zero(m), inv(target)
    while true
        x = (lo + hi)/2
        lo < x < hi || return (reflected ? -x : x)/V
        share_mean(x) > target ? (lo = x) : (hi = x)
    end
end

# The largest value of f between lo and hi: the best of a scan, refined by the golden section.
function peak(f, lo, hi; scan = 32)
    xs = range(lo, hi; length = scan + 1)
    i = argmax(map(f, xs))
    a, b = xs[max(i - 1, 1)], xs[min(i + 1, scan + 1)]
    g = (sqrt(oftype(a, 5)) - 1)/2
    x, y = b - g*(b - a), a + g*(b - a)
    fx, fy = f(x), f(y)
    while b - a > sqrt(eps(a))*max(one(a), abs(a))
        if fx >= fy
            b, y, fy = y, x, fx
            x = b - g*(b - a)
            fx = f(x)
        else
            a, x, fx = x, y, fy
            y = a + g*(b - a)
            fy = f(y)
        end
    end
    return fx >= fy ? x : y
end

# Expand an initial bracket [lo, hi] while f increases at either endpoint, capped by [ymin, ymax].
function bracket_peak(f, lo::T, hi::T, ymin::T, ymax::T; scan = 16) where T
    lo = clamp(lo, ymin, ymax)
    hi = clamp(hi, lo, ymax)
    flo, fhi = f(lo), f(hi)
    step = clamp(hi - lo, one(T)/2, T(4))
    for _ in 1:40
        lo <= ymin && break
        cand = max(ymin, lo - step)
        fc = f(cand)
        if isfinite(fc) && fc > flo
            lo, flo = cand, fc
            step = min(2step, T(32))
        else
            lo = cand
            break
        end
    end
    step = clamp(hi - lo, one(T)/2, T(4))
    for _ in 1:40
        hi >= ymax && break
        cand = min(ymax, hi + step)
        fc = f(cand)
        if isfinite(fc) && fc > fhi
            hi, fhi = cand, fc
            step = min(2step, T(32))
        else
            hi = cand
            break
        end
    end
    return peak(f, lo, hi; scan)
end

# The best parameters for waits t on [a, b] and unfinished waits o, with all times in units of their mean.
function best_parameters(law, t, o, a, b)
    T, n = eltype(t), length(t)
    along(v) = sum(v, t) + sum(v, o; init = zero(T))
    if law === :exponential
        r = best_rate(along(s -> s - a), n, b - a)
        return (; τ = r > 0 ? inv(r) : T(Inf))
    elseif law === :power
        return (; γ = 1 + best_rate(along(s -> log_ratio(s, a)), n, isinf(b) ? b : log_ratio(b, a)))
    elseif law === :qexponential
        # Softplus log(1 + exp(x)*d) in log space so extreme rates w = exp(x) up to floatmax never overflow.
        function softplus_d(x, d)
            d <= 0 && return zero(T)
            isinf(d) && return T(Inf)
            u = x + log(d)
            return u > 40 ? u + exp(-u) : u < -40 ? exp(u) : log1p(exp(u))
        end
        function at_log(x)
            V = isinf(b) ? b : softplus_d(x, b - a)
            k = max(best_rate(along(s -> softplus_d(x, s - a)), n, V), zero(T))
            w = exp(x)
            denom = iszero(a) ? one(T) : max(one(T) - a*w, eps(T))
            return (; q = 1 + inv(k + 1), β = (k + 1)*w/denom)
        end
        x_lo = log(T(1)/10^6)
        x_cap = log(floatmax(T)) - T(12)
        x_min = x_lo
        x_max = iszero(a) ? x_cap : -log(a) - 4eps(T)
        t_pos = filter(>(a), t)
        d_min = isempty(t_pos) ? one(T) : minimum(s -> s - a, t_pos)
        x_hi = iszero(a) ? min(x_max, max(log(T(10)^8), -log(d_min) + 6)) : x_max
        obj_q(x) = total_likelihood(law, at_log(x), t, o, a, b)
        x = iszero(a) ? bracket_peak(obj_q, x_lo, x_hi, x_min, x_max; scan = 32) :
                        peak(obj_q, x_lo, x_hi; scan = 32)
        best_p = at_log(x)
        best_L = total_likelihood(law, best_p, t, o, a, b)
        for xe in (x_lo, x_hi, min(x_max, -log(d_min)))
            x_min <= xe <= x_max || continue
            pe = at_log(xe)
            Le = total_likelihood(law, pe, t, o, a, b)
            if Le > best_L
                best_p, best_L = pe, Le
            end
        end
        return best_p
    end
    function scale(c)                              # the best time τ for the exponent c
        if law === :weibull
            v(s) = isinf(s) ? s : iszero(a) ? s^c : s^c * (-expm1(c*(log(a) - log(s))))
            r = best_rate(along(v), n, v(b))
            return (; τ = r > 0 ? r^(-inv(c)) : T(Inf), c)
        end
        # Include unfinished waits in the initial scale guess and use O(1) sufficient-statistic evaluation per y.
        m_t = sum(s -> s^c, t)/n
        m_all = m_t + sum(s -> s^c, o; init = zero(T))/n
        A = a^c
        B_pow = isinf(b) ? b : b^c
        span = max(m_all - A, eps(T))
        lo = log(span*min(c, one(c))/2)
        hi = log(span*max(c, one(c))*2)
        isinf(b) || (hi = max(hi, c*log(b)) + 4)
        ymax = min(log(floatmax(T))/4, T(400))
        ymin = max(log(floatmin(T))/4, -T(400))
        inv_c = inv(c)
        function value(y)
            e_neg = exp(-y)
            A_s = A*e_neg
            B_s = isinf(B_pow) ? B_pow : B_pow*e_neg
            z = log_between(inv_c, A_s, B_s)
            isfinite(z) || return -T(Inf)
            val = -m_t*e_neg - y*inv_c - z
            if !isempty(o)
                τ = exp(y*inv_c)
                isfinite(τ) && τ > 0 || return -T(Inf)
                surv = last(law_on(law, (; τ, c), a, b))
                val += sum(surv, o)/n
            end
            return isfinite(val) ? val : -T(Inf)
        end
        y_opt = bracket_peak(value, lo, hi, ymin, ymax; scan = 12)
        return (; τ = exp(y_opt/c), c)
    end
    c_lo, c_hi = log(T(1)/20), log(T(10))
    obj_c(x) = total_likelihood(law, scale(exp(x)), t, o, a, b)
    c_opt = exp(peak(obj_c, c_lo, c_hi; scan = precision(T) > 64 ? 12 : 32))
    best_p = scale(c_opt)
    best_L = total_likelihood(law, best_p, t, o, a, b)
    # Explicitly test c = 1 (the nested exponential family) and both search endpoints.
    for cand_c in (one(T), T(1)/20, T(10))
        pc = scale(cand_c)
        Lc = total_likelihood(law, pc, t, o, a, b)
        if Lc > best_L
            best_p, best_L = pc, Lc
        end
    end
    return best_p
end

function total_likelihood(law, p, t, o, a, b)
    boundary = isfinite(b) && haskey(p, :τ) && p.τ == Inf
    boundary || law === :power || all(x -> isfinite(x) && x > 0, p) || return -eltype(t)(Inf)
    law === :qexponential && !(one(eltype(t)) <= p.q <= 2) && return -eltype(t)(Inf)
    law === :qexponential && isinf(b) && p.q >= 2 && return -eltype(t)(Inf)
    density, survival = law_on(law, p, a, b)
    value = sum(density, t) + sum(survival, o; init = zero(eltype(t)))
    return isfinite(value) ? value : -eltype(t)(Inf)
end

# True when a two-parameter fit rests on an artificial box bound or the q = 2 constraint.
function active_box_boundary(law, p)
    if law === :weibull || law === :stretched
        c = Float64(p.c)
        return c <= (1/20)*(1 + 1e-4) || c >= 10*(1 - 1e-4)
    elseif law === :qexponential
        return Float64(p.q) >= 2 - 1e-5
    end
    return false
end

# Standard error of a rate on [0,V], including the log-uniform power law at r = 0.
function rate_error(r::T, V, n) where T
    x = abs(r*V)
    isinf(V) && return abs(r)/sqrt(T(n))
    if x >= 1
        ratio = isinf(x) ? zero(T) : x*exp(-x/2)/(-expm1(-x))
        return abs(r)/sqrt(n*(1-ratio^2))
    end
    # The information per observation divided by V² is 1/x² − 1/(2cosh(x) − 2).
    # Sum b = (2cosh(x) − 2 − x²)/x⁴ directly to avoid subtracting nearly equal terms.
    term = b = inv(T(12))
    j = 4
    while term > eps(T)*b
        term *= x^2/((j+1)*(j+2))
        b += term
        j += 2
    end
    return sqrt((inv(b) + x^2)/n)/V
end

# Dimensionless factor SE(τ) for an exponential rate r = 1/τ on [0, span], without forming inv(τ).
function exp_scale_se(τ::T, span::T, n::Int) where T
    isinf(span) && return τ/sqrt(T(n))
    x = span/τ
    if x >= 1
        ratio = isinf(x) ? zero(T) : x*exp(-x/2)/(-expm1(-x))
        return τ/sqrt(n*(1 - ratio^2))
    end
    term = b = inv(T(12))
    j = 4
    while term > eps(T)*b
        term *= x^2/((j+1)*(j+2))
        b += term
        j += 2
    end
    return (τ/x)*sqrt((inv(b) + x^2)/n)
end

# Standard errors from the curvature of the log-likelihood at its peak, computed in unit-scaled coordinates.
function standard_errors(law, p::NamedTuple, t, o, a, b)
    T, k = eltype(t), length(p)
    all(isfinite, p) || return map(_ -> T(NaN), p)
    active_box_boundary(law, p) && return map(_ -> T(NaN), p)
    law === :power && return (; γ = rate_error(p.γ - 1, isinf(b) ? b : log_ratio(b, a), length(t)))
    law === :exponential && return (; τ = exp_scale_se(p.τ, b - a, length(t)))
    # Differentiate in dimensionless coordinates scaled by the mean complete wait so errors are unit-invariant.
    top = maximum(t)
    unit = top*(sum(s -> s/top, t)/length(t))
    ts, os, as, bs = t ./ unit, o ./ unit, a/unit, b/unit
    ps = NamedTuple{keys(p)}(Tuple(name === :τ ? value/unit : name === :β ? value*unit : value for (name, value) in pairs(p)))
    x = collect(T, values(ps))
    f(y) = total_likelihood(law, NamedTuple{keys(ps)}(Tuple(y)), ts, os, as, bs)
    step_scale = [name === :q ? abs(value - 1) : abs(value) for (name, value) in pairs(ps)]
    h = eps(T)^(T(1)/4) .* max.(step_scale, sqrt(eps(T)))
    shift(i, j, s, r) = (y = copy(x); y[i] += s*h[i]; y[j] += r*h[j]; f(y))
    H = [i == j ? (shift(i, i, 1, 0) - 2f(x) + shift(i, i, -1, 0))/h[i]^2 :
         (shift(i, j, 1, 1) - shift(i, j, 1, -1) - shift(i, j, -1, 1) + shift(i, j, -1, -1))/(4h[i]*h[j])
         for i in 1:k, j in 1:k]
    all(isfinite, H) || return map(_ -> T(NaN), p)
    d = H[1,1]*H[2,2] - H[1,2]^2
    variance = d > 0 ? [-H[2,2]/d, -H[1,1]/d] : T[NaN, NaN]
    se_scaled = [v > 0 ? sqrt(v) : T(NaN) for v in variance]
    return NamedTuple{keys(p)}(Tuple(name === :τ ? se*unit : name === :β ? se/unit : se for (name, se) in zip(keys(p), se_scaled)))
end

"""
    WaitFit

The answer of [`fit_waits`](@ref), with the `law`, its `parameters`, their
standard `errors`, the `loglikelihood`, the `waits` and `unfinished` waits that
were used, and the range `from`, `to`. Right-censored unfinished waits follow
the likelihood conventions of [Kaplan and Meier (1958)](@cite:Kaplan1958), and
the field `limit` is `nothing`, or the fit of the simpler boundary law that
this one has become as treated in [Self and Liang (1987)](@cite:Self1987).

```jldoctest
julia> using WaveTurbulence

julia> f = fit_waits([1.0, 2.0, 3.0], :exponential)
WaitFit: exponential law of 3 waits, τ = 2.0 ± 1.2

julia> f.loglikelihood ≈ -3(1 + log(2))
true
```
"""
struct WaitFit{T<:AbstractFloat,P<:NamedTuple}
    law::Symbol
    parameters::P
    errors::P
    loglikelihood::T
    waits::Vector{T}
    unfinished::Vector{T}
    from::T
    to::T
    limit::Union{Nothing,WaitFit{T}}
end
function Base.show(io::IO, f::WaitFit)
    print(io, "WaitFit: $(f.law) law of $(length(f.waits)) waits")
    f.from > 0 && print(io, " from $(short(f.from))")
    isinf(f.to) || print(io, " to $(short(f.to))")
    for name in keys(f.parameters)
        error = f.errors[name]
        print(io, ", $name = $(short(f.parameters[name]))", isnan(error) ? "" : " ± $(round(Float64(error); sigdigits = 2))")
    end
    isnothing(f.limit) || print(io, " (the $(f.limit.law) law)")
end

"""
    fit_waits(w, law; from = 0, to = Inf)
    fit_waits(waits, law; from = 0, to = Inf, unfinished = ())

Fit a law to the waits between `from` and `to` by the greatest likelihood. Give
a [`WaitingTimes`](@ref) or a vector of waits. The densities are proportional to

- `exp(−t/τ)` for `:exponential`, the waits of a homogeneous Poisson process
  arising at high thresholds in
  [Leadbetter et al. (1983)](@cite:Leadbetter1983),
- `exp(−(t/τ)ᶜ)` for `:stretched`, studied for correlated return intervals by
  [Bunde et al. (2005)](@cite:Bunde2005) and
  [Altmann and Kantz (2005)](@cite:Altmann2005),
- `tᶜ⁻¹ exp(−(t/τ)ᶜ)` for `:weibull`, whose untruncated survival is
  `exp(−(t/τ)ᶜ)`, derived for long-memory returns by
  [Santhanam and Kantz (2008)](@cite:Santhanam2008),
- `(1 + (q − 1)βt)^(−1/(q − 1))` for `:qexponential`, with `1 < q ⩽ 2`,
  arising in superstatistics in [Beck and Cohen (2003)](@cite:Beck2003) and
  turbulence interoccurrence times in [Manshour et al. (2016)](@cite:Manshour2016),
- `t^(−γ)` for `:power`, which needs `from > 0`, accepts any real exponent on
  a finite interval and follows maximum-likelihood tail fitting as in
  [Clauset et al. (2009)](@cite:Clauset2009).

Each is normalized on the chosen range. The fit requires more complete waits
in range than parameters and at least two distinct complete durations.
With `to = Inf` an unfinished wait
longer than `from` contributes its survival probability. Give such times
as `unfinished` with a vector. A `WaitingTimes` supplies the time since the
last group began. With a finite upper cut only complete waits count.
The exponent `c`
is sought between 1/20 and 10, and a value at one of these ends says that the
law does not suit. The result is a [`WaitFit`](@ref). Its standard errors hold
for many independent waits at an interior optimum. On a finite range
`τ = Inf` gives a density proportional to `tᶜ⁻¹` for Weibull and uniform
for the other scale families. A boundary estimate can have `NaN` errors.

```jldoctest
julia> using WaveTurbulence

julia> f = fit_waits([0.5, 1.0, 1.5, 3.0, 4.0], :exponential);

julia> f.parameters.τ, round(f.errors.τ; digits = 3)
(2.0, 0.894)
```
"""
function fit_waits(waits, law::Symbol; from::Real = 0, to::Real = Inf, unfinished = ())
    haskey(LAWS, law) || throw(ArgumentError("choose one of the laws $(listed(keys(LAWS))) (got :$law)"))
    all_waits = record(waits, 2; name = "waits")
    T = eltype(all_waits)
    # Validate unfinished waits in input precision before any narrowing to Float32/Float64.
    raw_censor = censor_times(T, unfinished)
    # Shorter numbers would lose the small gains that tell two laws apart.
    if precision(T) < 53
        f64 = fit_waits(Float64.(all_waits), law; from = Float64(from), to = Float64(to), unfinished = Float64.(raw_censor))
        return converted(T, f64)
    end
    a, b = T(from), T(to)
    0 <= a < b && isfinite(a) || throw(ArgumentError("give a range with 0 ⩽ from < to (got $from and $to)"))
    law === :power && iszero(a) && throw(ArgumentError("a power law needs a shortest wait: give from > 0"))
    all(>(0), all_waits) || throw(ArgumentError("the waits must be positive"))
    t = filter(s -> a <= s <= b, all_waits)
    length(t) > length(LAWS[law]) ||
        throw(ArgumentError("the range from $from to $to holds $(length(t)) waits, too few for the $law law"))
    allequal(t) && throw(ArgumentError("the complete waits in range are all equal: give at least two distinct durations"))
    o = isinf(b) ? filter(>(a), raw_censor) : T[]
    # Overflow-safe mean complete wait; :power uses log ratios and :exponential uses shifted differences directly.
    if law === :power
        p = best_parameters(law, t, o, a, b)
    elseif law === :exponential
        # Shift by a before scaling so narrow intervals near huge a preserve exact midpoint symmetry.
        Δt = t .- a
        Δo = o .- a
        span = b - a
        top_e = maximum(Δt)
        unit_e = isfinite(span) ? span : top_e*(sum(s -> s/top_e, Δt)/length(Δt))
        r = best_rate((sum(Δt) + sum(Δo; init = zero(T)))/unit_e, length(t), isfinite(span) ? one(T) : T(Inf))
        p = (; τ = r > 0 ? unit_e/r : T(Inf))
    else
        top = maximum(t)
        unit = top*(sum(s -> s/top, t)/length(t))
        p = best_parameters(law, t ./ unit, o ./ unit, a/unit, b/unit)
        p = NamedTuple{keys(p)}(Tuple(name === :τ ? value*unit : name === :β ? value/unit : value for (name, value) in pairs(p)))
    end
    value = total_likelihood(law, p, t, o, a, b)
    if law === :stretched && isfinite(b)
        unif = -length(t)*log(b - a)
        # By Jensen's inequality, exp(−(t/τ)ᶜ) can never beat uniform when mean(tᶜ) ⩾ (b^(c+1) − a^(c+1))/((c+1)(b − a)).
        jensen_uniform = isfinite(p.τ) &&
            (sum(s -> (s/b)^p.c, t)/length(t) >= (1 - (a/b)^(p.c + 1))/((p.c + 1)*(1 - a/b)))
        if unif >= value - 64*eps(T)*max(one(T), abs(unif), length(t)) || jensen_uniform
            p = (; τ = T(Inf), c = one(T))
            value = unif
        end
    end
    # At the edge of its family a law becomes a simpler one, which then fits at least as well.
    limit = nothing
    if length(p) == 2
        for simpler in (:exponential, :power)
            simpler === :power && iszero(a) && continue
            simpler === :exponential && law !== :qexponential && continue
            s = fit_waits(all_waits, simpler; from, to, unfinished = o)
            if simpler === :power
                min_γ = law === :stretched ? zero(T) : one(T)
                if s.parameters.γ < min_γ
                    # On a finite range the constrained γ = 1 boundary (log-uniform density) remains valid for q-exponential.
                    if isfinite(b) && law === :qexponential
                        p_con = (; γ = one(T))
                        L_con = total_likelihood(:power, p_con, t, o, a, b)
                        s = WaitFit(:power, p_con, (; γ = T(NaN)), L_con, t, o, a, b, nothing)
                    else
                        continue
                    end
                end
            end
            s.loglikelihood >= value && (isnothing(limit) || s.loglikelihood > limit.loglikelihood) && (limit = s)
        end
    end
    isnothing(limit) && return WaitFit(law, p, standard_errors(law, p, t, o, a, b), value, t, o, a, b, nothing)
    x = first(limit.parameters)
    p = law !== :qexponential ? (; τ = zero(T), c = zero(T)) :
        limit.law === :power ? (; q = 1 + inv(x), β = T(Inf)) : (; q = one(T), β = inv(x))
    return WaitFit(law, p, map(_ -> T(NaN), p), limit.loglikelihood, t, o, a, b, limit)
end
fit_waits(w::WaitingTimes, law::Symbol; from::Real = 0, to::Real = Inf) =
    fit_waits(w.waits, law; from, to, unfinished = isnothing(w.after) ? () : (w.after,))

# The same fit in another type of number.
function converted(::Type{T}, f::WaitFit) where T
    pT = map(T, f.parameters)
    return WaitFit(f.law, pT, map(T, f.errors), T(f.loglikelihood), T.(f.waits), T.(f.unfinished), T(f.from), T(f.to),
                   isnothing(f.limit) ? nothing : converted(T, f.limit))
end

function law_on(f::WaitFit)
    isnothing(f.limit) || return law_on(f.limit)
    return law_on(f.law, f.parameters, f.from, f.to)
end

# Type-stable single-point evaluation kernels so fitted_density and fitted_survival infer concretely as T.
function eval_log_density(law::Symbol, p::NamedTuple, a::T, b::T, t::T)::T where T<:AbstractFloat
    density, _ = law_on(law, p, a, b)
    return T(density(t))
end
function eval_log_survival(law::Symbol, p::NamedTuple, a::T, b::T, t::T)::T where T<:AbstractFloat
    _, survival = law_on(law, p, a, b)
    return T(survival(t))
end

"""
    fitted_density(f, t)

Evaluate the density of a fitted law at the wait `t`, normalized on the range
of the fit and zero outside. Supported shapes follow the waiting-time families
in [Altmann and Kantz (2005)](@cite:Altmann2005),
[Santhanam and Kantz (2008)](@cite:Santhanam2008) and
[Manshour et al. (2016)](@cite:Manshour2016). To compare it with the density
of all waits, multiply it by the share of the waits in this range.

```jldoctest
julia> using WaveTurbulence

julia> f = fit_waits([1.0, 2.0, 3.0], :exponential);

julia> fitted_density(f, 0) ≈ 1/2
true
```
"""
function fitted_density(f::WaitFit{T}, t::Real)::T where T
    isnan(t) && throw(ArgumentError("t must not be NaN"))
    (t < f.from || t > f.to || isinf(t)) && return zero(T)
    tt = T(t)
    isfinite(tt) || return zero(T)
    g = isnothing(f.limit) ? f : f.limit
    val = exp(eval_log_density(g.law, g.parameters, g.from, g.to, tt))
    return isnan(val) ? zero(T) : val
end

"""
    fitted_survival(f, t)

Evaluate the probability that a wait in the range of a fitted law lasts longer
than `t`. Compare this parametric curve against the nonparametric estimator of
[Kaplan and Meier (1958)](@cite:Kaplan1958) from [`survival_curve`](@ref), or
against the return-interval laws of
[Santhanam and Kantz (2008)](@cite:Santhanam2008).

```jldoctest
julia> using WaveTurbulence

julia> f = fit_waits([1.0, 2.0, 3.0], :exponential);

julia> fitted_survival(f, 2) ≈ exp(-1)
true
```
"""
function fitted_survival(f::WaitFit{T}, t::Real)::T where T
    isnan(t) && throw(ArgumentError("t must not be NaN"))
    t <= f.from && return one(T)
    t >= f.to && return zero(T)
    tt = T(t)
    isinf(tt) && return zero(T)
    g = isnothing(f.limit) ? f : f.limit
    val = exp(eval_log_survival(g.law, g.parameters, g.from, g.to, tt))
    return isnan(val) ? zero(T) : val
end

"""
    random_waits(law, n; from = 0, to = Inf, rng = Random.default_rng(), parameters...)

Draw `n` independent waits from one of the laws of [`fit_waits`](@ref), on the
range from `from` to `to`. Supported return-time laws include the Weibull,
q-exponential and power-law families studied by
[Santhanam and Kantz (2008)](@cite:Santhanam2008),
[Manshour et al. (2016)](@cite:Manshour2016) and
[Clauset et al. (2009)](@cite:Clauset2009). With no upper cut the power law
needs `γ > 1` and the q-exponential needs `q < 2`. On a finite interval the
power may also be flat or rising. The stretched law uses a double-precision
draw from a truncated gamma distribution.

```jldoctest
julia> using WaveTurbulence

julia> t = random_waits(:qexponential, 1000; q = 1.3, β = 2.0);

julia> length(t), all(>(0), t)
(1000, true)
```
"""
function random_waits(law::Symbol, n::Integer; from::Real = 0, to::Real = Inf, rng::AbstractRNG = TaskLocalRNG(), parameters...)
    haskey(LAWS, law) || throw(ArgumentError("choose one of the laws $(listed(keys(LAWS))) (got :$law)"))
    whole("n", n)
    names = LAWS[law]
    Set(keys(parameters)) == Set(names) ||
        throw(ArgumentError("the $law law has the parameters $(join(names, " and ")): give $(join(("$x = …" for x in names), ", "))"))
    T = float(promote_type((typeof(parameters[x]) for x in names)...))
    p = NamedTuple{names}(Tuple(T(parameters[x]) for x in names))
    a, b = T(from), T(to)
    0 <= a < b && (law !== :power || a > 0) || throw(ArgumentError("give a range with 0 ⩽ from < to, and from > 0 for a power law"))
    all(x -> isfinite(x) && (law === :power || x > 0), p) && (law !== :qexponential || 1 < p.q <= 2) ||
        throw(ArgumentError("the parameters $p do not belong to the $law law"))
    # Uniform draw in [0, 1) so 1 − U lies strictly in (0, 1] and log1p(−U) never hits −Inf.
    unit_u() = rand(rng, T)
    if law === :stretched
        s, A, B = Float64(inv(p.c)), Float64((a/p.τ)^p.c), Float64((b/p.τ)^p.c)
        isfinite(s) && 0 < s && A < B ||
            throw(ArgumentError("the transformed range is too narrow or extreme to draw in double precision"))
        out = [clamp(p.τ*T(random_gamma(rng, s, A, B))^inv(p.c), a, b) for _ in 1:n]
        all(s -> isfinite(s) && s > 0, out) || throw(ArgumentError("the parameters $p produce unrepresentable draws in $T"))
        return out
    elseif law === :exponential
        out = Vector{T}(undef, n)
        for i in 1:n
            U = unit_u()
            x = isinf(b) ? a - p.τ*log1p(-U) : a - p.τ*log1p(U*expm1(-(b - a)/p.τ))
            (isfinite(x) && x > 0) || throw(ArgumentError("the parameters $p produce unrepresentable draws in $T"))
            out[i] = clamp(x, a, b)
        end
        return out
    elseif law === :power
        r = p.γ - 1
        V = isinf(b) ? b : log(b) - log(a)
        r > 0 || isfinite(V) || throw(ArgumentError("this law has no finite total on the range: give a finite `to`"))
        la = log(a)
        out = Vector{T}(undef, n)
        for i in 1:n
            U = unit_u()
            x = isinf(V) ? -log1p(-U)/r : iszero(r) ? U*V : (r < 0 ? V : zero(T)) - log1p(U*expm1(-abs(r)*V))/r
            val = exp(la + x)
            (isfinite(val) && val > 0) || throw(ArgumentError("the parameters $p produce unrepresentable draws in $T"))
            out[i] = clamp(val, a, b)
        end
        return out
    elseif law === :weibull
        out = Vector{T}(undef, n)
        c = p.c
        if isfinite(b)
            lb_t = c*(log(b) - log(p.τ))
            if lb_t < log(floatmin(T)) + 10
                # Zero-rate limit on [a, b]: density proportional to t^(c − 1).
                ratio_c = iszero(a) ? zero(T) : exp(c*(log(a) - log(b)))
                for i in 1:n
                    U = unit_u()
                    val = b*(ratio_c + U*(one(T) - ratio_c))^inv(c)
                    (isfinite(val) && val > 0) || throw(ArgumentError("the parameters $p produce unrepresentable draws in $T"))
                    out[i] = clamp(val, a, b)
                end
                return out
            end
            la_t = iszero(a) ? -T(Inf) : c*(log(a) - log(p.τ))
            if la_t > log(floatmax(T)) - 10
                # Extreme rate concentrated immediately above a: (t/τ)ᶜ − (a/τ)ᶜ = E.
                for i in 1:n
                    U = unit_u()
                    E = -log1p(-U)
                    y = log1p(E*exp(-la_t))/c
                    val = a*exp(y)
                    (isfinite(val) && val > 0) || throw(ArgumentError("the parameters $p produce unrepresentable draws in $T"))
                    out[i] = clamp(val, a, b)
                end
                return out
            end
        end
        v, _, r = variable(law, p, a)
        V = v(b)
        for i in 1:n
            U = unit_u()
            x = isinf(V) ? -log1p(-U) : -log1p(U*expm1(-V))
            # Solve (t/τ)ᶜ = x + (a/τ)ᶜ in log space to prevent overflow/underflow at tiny c.
            base = iszero(a) ? x : x + (a/p.τ)^c
            val = p.τ*exp(log(base)/c)
            (isfinite(val) && val > 0) || throw(ArgumentError("the parameters $p produce unrepresentable draws in $T"))
            out[i] = clamp(val, a, b)
        end
        return out
    end
    # :qexponential
    v, _, r = variable(law, p, a)
    V = v(b)
    r > 0 || isfinite(V) || throw(ArgumentError("this law has no finite total on the range: give a finite `to`"))
    scale_q = inv((p.q - 1)*p.β) + a
    out = Vector{T}(undef, n)
    for i in 1:n
        U = unit_u()
        x = isinf(V) ? -log1p(-U)/r : iszero(r) ? U*V : (r < 0 ? V : zero(T)) - log1p(U*expm1(-abs(r)*V))/r
        val = a + expm1(x)*scale_q
        (isfinite(val) && val > 0) || throw(ArgumentError("the parameters $p produce unrepresentable draws in $T"))
        out[i] = clamp(val, a, b)
    end
    return out
end

# One draw from the density v^(s−1) exp(−v) on [A, B].
function random_gamma(rng, s, A, B)
    if A > s + 1
        # In the tail the density stays below an exponential one, which is drawn and thinned out.
        r = s > 1 ? 1 - (s - 1)/A : one(s)
        while true
            x = -log1p(rand(rng)*expm1(-r*(B - A)))/r
            log(rand(rng)) <= (s - 1)*log1p(x/A) - (1 - r)*x && return A + x
        end
    end
    (p₁, q₁), (p₂, q₂) = map(x -> iszero(x) ? (0.0, 1.0) : isinf(x) ? (1.0, 0.0) : gamma_inc(s, x), (A, B))
    p₁ < p₂ || q₁ > q₂ || throw(ArgumentError("the range is too narrow to draw from"))
    # The smaller of the two probabilities decides, so that the draw keeps its digits in both tails.
    U = rand(rng)
    below, above = U*p₁ + (1 - U)*p₂, U*q₁ + (1 - U)*q₂
    return below < above ? gamma_inc_inv(s, below, 1 - below) : gamma_inc_inv(s, 1 - above, above)
end

"""
    compare_fits(f, g)

Compare two laws fitted to the same waits on the same range. The `gain` is the
log-likelihood of `f` minus that of `g`. The number `p` is the probability of a
gain at least as large by chance, for independent waits. When one law contains
the other, `test = :nested`, and `p` supposes the simpler law with one-sided
boundary calibration following [Self and Liang (1987)](@cite:Self1987).
Otherwise `test = :vuong`, and `p` uses the non-nested likelihood-ratio test of
[Vuong (1989)](@cite:Vuong1989), supposing equally close but distinct limiting
densities. Each unfinished wait contributes the log ratio of the survival
probabilities. The large-sample calibration assumes independent observations
and non-informative censoring. It is unavailable (`nothing`) for coincident
limits in a non-nested comparison, a boundary outside the assumed nesting,
or a fit that improves on the null at a different limiting law. For small
samples treat the probabilities as approximate.

```jldoctest
julia> using WaveTurbulence

julia> t = [0.1, 0.2, 0.4, 0.9, 2.5, 7.0];

julia> c = compare_fits(fit_waits(t, :weibull), fit_waits(t, :exponential));

julia> c.test, round(c.gain; digits = 3), round(c.p; digits = 2)
(:nested, 0.618, 0.27)
```
"""
function compare_fits(f::WaitFit, g::WaitFit)
    f.law === g.law && throw(ArgumentError("give the fits of two different laws"))
    f.waits == g.waits && f.unfinished == g.unfinished && f.from == g.from && f.to == g.to ||
        throw(ArgumentError("the two laws must be fitted to the same waits on the same range"))
    # The sum of the differences keeps digits that the difference of two long sums has lost.
    T = promote_type(typeof(f.loglikelihood), typeof(g.loglikelihood))
    S = promote_type(T, Float64)
    (df, sf), (dg, sg) = law_on(converted(S, f)), law_on(converted(S, g))
    d = [df(t) - dg(t) for t in S.(f.waits)]
    # The gain and its scatter must use the same observations.
    append!(d, (sf(S(t)) - sg(S(t)) for t in f.unfinished))
    gain = T(sum(d))
    simple = (:exponential, :power)
    # On a bounded interval powers can increase arbitrarily fast. They
    # no longer form a subfamily of any of the two-parameter fits.
    bounded_power = isfinite(f.to) && :power in (f.law, g.law)
    boundary = !all(isfinite, f.parameters) || !all(isfinite, g.parameters) ||
        (isnothing(f.limit) && active_box_boundary(f.law, f.parameters)) ||
        (isnothing(g.limit) && active_box_boundary(g.law, g.parameters))
    if !bounded_power && (f.law in simple) != (g.law in simple)
        larger = f.law in simple ? g : f
        inner = f.law in simple ? f.law : g.law
        boundary && isnothing(larger.limit) && return (; gain, p = nothing, test = :nested)
        x = larger === f ? gain : -gain
        # A law whose parameter ends at the simpler one gains nothing in half of all samples.
        half = inner === :power || larger.law === :qexponential
        x <= 0 && return (; gain, p = one(gain), test = :nested)
        isnothing(larger.limit) || return (; gain, p = nothing, test = :nested)
        p = erfc(sqrt(x))/(half ? 2 : 1)
        return (; gain, p, test = :nested)
    end
    (isnothing(f.limit) && isnothing(g.limit) && !boundary) || return (; gain, p = nothing, test = :vuong)
    m, n = sum(d)/length(d), length(d)
    s = sqrt(sum(abs2, d .- m)/n)
    return (; gain, p = iszero(s) ? nothing : T(erfc(abs(m)*sqrt(S(n)/2)/s)), test = :vuong)
end

# The largest distance between the steps of the observed distribution and the fitted one.
function largest_gap(f::WaitFit{T}) where T
    _, survival = law_on(f)
    t, n = sort(f.waits), length(f.waits)
    nT = T(n)
    return maximum(i -> (F = -expm1(survival(t[i])); max(T(i)/nT - F, F - T(i - 1)/nT)), 1:n)
end

"""
    goodness_of_fit(f; trials = 1000, rng = Random.default_rng())

Ask whether a fitted law could have produced its waits. The `distance` is the
largest gap between the observed and the fitted distribution. The law is then
drawn and fitted again `trials` times, and `p` is the share of the drawn sets
with a gap at least as large, the observed one included. A small `p` speaks
against the law. Standard Kolmogorov–Smirnov tables do not hold when parameters
are estimated from the same waits, as shown for exponential distributions by
[Lilliefors (1969)](@cite:Lilliefors1969), so each synthetic sample is refitted
as in [Clauset et al. (2009)](@cite:Clauset2009). Only uncensored fits (no
unfinished waits) are supported.

```jldoctest
julia> using WaveTurbulence

julia> f = fit_waits(collect(0.05:0.05:5), :exponential);

julia> goodness_of_fit(f; trials = 200).p < 0.05
true
```
"""
function goodness_of_fit(f::WaitFit{T}; trials::Integer = 1000, rng::AbstractRNG = TaskLocalRNG()) where T
    whole("trials", trials)
    isempty(f.unfinished) ||
        throw(ArgumentError("goodness_of_fit supports uncensored fits only (got $(length(f.unfinished)) unfinished waits)"))
    distance, used = largest_gap(f), isnothing(f.limit) ? f : f.limit
    boundary = haskey(used.parameters, :τ) && isinf(used.parameters.τ) && isfinite(f.to)
    larger = count(1:trials) do _
        if boundary
            c = used.law === :weibull ? used.parameters.c : one(T)
            A = (f.from/f.to)^c
            t = [f.to*(A + (1 - A)*rand(rng, T))^inv(c) for _ in eachindex(f.waits)]
        else
            t = random_waits(used.law, length(f.waits); from = f.from, to = f.to, rng, used.parameters...)
        end
        allequal(t) && throw(ArgumentError("the fitted range is too narrow to draw distinct bootstrap waits in $T"))
        largest_gap(fit_waits(t, f.law; from = f.from, to = f.to)) >= distance
    end
    return (; distance = T(distance), p = (larger + 1)/(trials + 1), trials)
end
