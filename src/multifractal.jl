# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Fit the logarithms after centring both coordinates. The slope of a column
# against itself is one even if only two lags are available.
function similarity_fit(x, y, shift_x = zero(eltype(x)), shift_y = zero(eltype(y)))
    T, n = eltype(x), length(x)
    mx, my = sum(x)/n, sum(y)/n
    dx, dy = x .- mx, y .- my
    slope = line_slope(dx, dy, ones(T, n))
    rss = sum(abs2, dy .- slope .* dx)
    error = n > 2 ? sqrt(rss/((n-2)*sum(abs2, dx))) : T(NaN)
    return (; slope, intercept = (shift_y + my) - slope*(shift_x + mx), error)
end

function similarity_orders(orders, reference)
    p = collect(orders)
    !isempty(p) && all(q -> q isa Real && isfinite(q) && q > -1, p) ||
        throw(ArgumentError("give finite orders above −1"))
    reference isa Real && isfinite(reference) && reference > -1 && !iszero(reference) ||
        throw(ArgumentError("give a finite nonzero reference order above −1"))
    return p
end

function relative_exponents(logs, shifts, p, reference, r, left_out = nothing)
    T = eltype(logs)
    x = @view logs[:, r]
    allequal(x) && throw(ArgumentError("the reference moment never changes across the lags"))
    fits = [similarity_fit(x, @view(logs[:, j]), shifts[r], shifts[j]) for j in eachindex(p)]
    exponents = getproperty.(fits, :slope)
    intercepts = getproperty.(fits, :intercept)
    errors = getproperty.(fits, :error)
    if !isnothing(left_out)
        for j in eachindex(p)
            slopes = map(axes(left_out, 3)) do b
                u, v = @view(left_out[:, r, b]), @view(left_out[:, j, b])
                allequal(u) || !all(isfinite, u) || !all(isfinite, v) ? T(NaN) : similarity_fit(u, v).slope
            end
            errors[j] = jackknife(slopes)
        end
    end
    return (; orders = p, reference, exponents, departure = exponents .- T.(p) ./ T(reference), intercepts, errors)
end

"""
    extended_self_similarity(sf; reference = 2)
    extended_self_similarity(x, lags; orders = [1, 2, 3, 4], reference = 2, parts = 16)

Measure relative scaling even when the range of scales is short. Following
[Benzi et al. (1993)](@cite:Benzi1993), fit a straight line to `log S_p`
against `log S_reference` with equal weight per lag. The `exponents` estimate
`ζ(p)/ζ(reference)`, the `intercepts` use natural logarithms and `departure`
subtracts `p/reference`. A negative departure at high orders indicates that
large increments grow more slowly with lag than simple scaling predicts.

Give the result `sf` of [`structure_functions`](@ref) including the reference
order. Its `errors` here measure regression scatter alone, with `NaN` for two
lags. Given a record `x` and lags in samples, the errors instead come from
omitting one of the `parts` at a time in both coordinates. They are `NaN`
where an omission makes a fit undefined. Use parts longer than the memory
of the increments.

```jldoctest
julia> using WaveTurbulence

julia> f = extended_self_similarity(1:200, [1, 2, 4]; orders = [2, 4]);

julia> f.exponents ≈ [1, 2]
true
```
"""
function extended_self_similarity(sf::NamedTuple; reference = 2)
    haskey(sf, :moments) && haskey(sf, :orders) ||
        throw(ArgumentError("give the orders and moments from structure_functions"))
    p = similarity_orders(sf.orders, reference)
    r = findfirst(==(reference), p)
    isnothing(r) && throw(ArgumentError("include the reference order $reference in the structure functions"))
    m = sf.moments
    m isa AbstractMatrix{<:Real} && size(m, 2) == length(p) && size(m, 1) >= 2 ||
        throw(ArgumentError("give at least two lags and one column of moments per order"))
    all(t -> isfinite(t) && t > 0, m) || throw(ArgumentError("the moments must be positive and finite"))
    mf = float.(m)
    T = eltype(mf)
    L, P = size(mf)
    logs = Matrix{T}(undef, L, P)
    shifts = Vector{T}(undef, P)
    # Anchor each column at its minimum with log1p so tight spreads at huge
    # magnitudes keep full relative precision.
    for j in 1:P
        base = minimum(@view mf[:, j])
        s0 = log(base)
        shifts[j] = s0
        for i in 1:L
            val = mf[i, j]
            logs[i, j] = val/base < T(2) ? log1p((val - base)/base) : log(val) - s0
        end
    end
    return relative_exponents(logs, shifts, p, reference, r)
end

function extended_self_similarity(x, lags; orders = [1, 2, 3, 4], reference = 2, parts = 16)
    parts = whole("parts", parts, 2)
    v = record(x, 3)
    T, n = eltype(v), length(v)
    ℓ = sizes("lags", lags, 1, n - parts)
    p = similarity_orders(orders, reference)
    q = reference in p ? p : [p; reference]
    L, P = length(ℓ), length(q)
    logs, omitted = zeros(T, L, P), zeros(T, L, P, parts)
    shifts = zeros(T, P)
    # Take differences before normalizing to retain fluctuations on a large
    # background. Halve only if opposite extremes could overflow.
    factor = isfinite(maximum(v) - minimum(v)) ? one(T) : T(2)
    v ./= factor
    units = Vector{T}(undef, L)
    raw_m = Matrix{T}(undef, L, P)
    raw_o = Array{T,3}(undef, L, P, parts)
    for (i, k) in enumerate(ℓ)
        d = abs.(@view(v[k+1:n]) .- @view(v[1:n-k]))
        unit = largest(d)
        units[i] = unit
        d ./= unit
        for (j, order) in enumerate(q)
            order < 0 && any(iszero, d) &&
                throw(ArgumentError("the increment vanishes at lag $k: choose nonnegative orders"))
            totals, numbers = part_totals(a -> d[a]^T(order), n - k, parts)
            m = sum(totals)/(n - k)
            isfinite(m) && m > 0 || throw(ArgumentError("the moment of order $order at lag $k must be positive and finite"))
            raw_m[i, j] = m
            raw_o[i, j, :] = means_without(totals, numbers)
        end
    end
    u0 = first(units)
    lu0 = log(u0)
    log_u = [T(0.5) < u/u0 < T(2) ? log1p((u - u0)/u0) : log(u) - lu0 for u in units]
    lfac = log(factor)
    for (j, order) in enumerate(q)
        m0 = raw_m[1, j]
        lm0 = log(m0)
        shifts[j] = lm0 + T(order)*(lu0 + lfac)
        for i in 1:L
            val = raw_m[i, j]
            dm = T(0.5) < val/m0 < T(2) ? log1p((val - m0)/m0) : log(val) - lm0
            logs[i, j] = dm + T(order)*log_u[i]
            for b in 1:parts
                ov = raw_o[i, j, b]
                do_m = ov > 0 && T(0.5) < ov/m0 < T(2) ? log1p((ov - m0)/m0) : log(ov) - lm0
                omitted[i, j, b] = do_m + T(order)*log_u[i]
            end
        end
    end
    return relative_exponents(logs, shifts, p, reference, findfirst(==(reference), q), omitted)
end

"""
    multifractal_spectrum(orders, exponents; dimension = 1, h_grid = nothing)
    multifractal_spectrum(sf::NamedTuple; dimension = 1, h_grid = nothing)

Find the singularity spectrum supported by the measured scaling exponents
of [`structure_functions`](@ref). For each `h` take the least value of
`p h + dimension − ζ(p)` over the supplied orders, following
[Frisch (1995)](@cite:Frisch1995), equation (8.47), and
[Kantelhardt et al. (2002)](@cite:Kantelhardt2002). Include order zero with
exponent zero to impose the ambient dimension as an upper bound.

The default `h` are the slopes of the least concave majorant of the data,
in increasing order. The flag `concave` says whether the input was concave
to rounding accuracy. Supply `h_grid` to choose other evaluation points.
The field `D` is the finite-order infimum, piecewise linear even for data
sampled from a parabola. The `width` spans the returned grid and `peak_h`
is its first point of maximum dimension.

```jldoctest
julia> using WaveTurbulence

julia> f = multifractal_spectrum(0:4, (0:4) ./ 2);

julia> f.h, f.D, f.width
([0.5], [1.0], 0.0)
```
"""
function multifractal_spectrum(orders, exponents; dimension = 1, h_grid = nothing)
    z0 = record(exponents, 2; name = "exponents")
    T = eltype(z0)
    d = positive(T, "dimension", dimension)
    orders isa AbstractVector{<:Real} && length(orders) == length(z0) ||
        throw(ArgumentError("give one order for each exponent"))
    p0 = record(T.(orders); name = "orders")
    perm = sortperm(p0)
    p, z = p0[perm], z0[perm]
    all(>(0), diff(p)) || throw(ArgumentError("give distinct orders"))
    hull, concave = Int[], true
    for j in eachindex(p)
        while length(hull) >= 2
            a, b = hull[end-1], hull[end]
            left = (z[b] - z[a])/(p[b] - p[a])
            right = (z[j] - z[b])/(p[j] - p[b])
            scale_l = max(abs(left), (abs(z[a]) + abs(z[b]))/(p[b] - p[a]))
            scale_r = max(abs(right), (abs(z[b]) + abs(z[j]))/(p[j] - p[b]))
            tol = 16eps(T)*max(scale_l, scale_r)
            left > right + tol && break
            right > left + tol && (concave = false)
            pop!(hull)
        end
        push!(hull, j)
    end
    h = isnothing(h_grid) ?
        T[(z[hull[j]] - z[hull[j-1]])/(p[hull[j]] - p[hull[j-1]]) for j in length(hull):-1:2] :
        record(T.(h_grid); name = "h_grid")
    D = T[d + minimum(j -> p[j]*u - z[j], eachindex(p)) for u in h]
    return (; h, D, width = maximum(h) - minimum(h), peak_h = h[argmax(D)], concave)
end

function multifractal_spectrum(sf::NamedTuple; options...)
    haskey(sf, :orders) && haskey(sf, :exponents) ||
        throw(ArgumentError("give the orders and exponents from structure_functions"))
    return multifractal_spectrum(sf.orders, sf.exponents; options...)
end

# Evaluate the difference of Gaussians without subtracting nearly equal numbers near zero.
function morlet_response(u, ω)
    u > 0 && return -exp(-(u - ω)^2/2)*expm1(-u*ω)
    return exp(-(u^2 + ω^2)/2)*expm1(u*ω)
end

"""
    wavelet_intermittency(x, scales; dt = 1, ω0 = 6.0)

Locate short bursts in a periodic real record. Each row of `W` is the
continuous Morlet transform at one scale `s` in samples. Its nominal angular
frequency is `ω0/(s dt)`. The Fourier multiplier at signed angular frequency
`ω` in radians per sample is `√s π^(−1/4)` times
`exp(−(sω − ω0)²/2) − exp(−ω0²/2) exp(−(sω)²/2)`. This correction removes
the mean exactly. Both frequency signs are kept, with a positive Nyquist
frequency for even lengths.

The `local_intermittency` of [Farge (1992)](@cite:Farge1992), equation (59),
divides each squared modulus by its row mean. Its mean is one and its
second moment is the `flatness`, near one for a resolved tone at the centre
of the band and near two for a circular Gaussian coefficient. Each `max_lim`
occurs first at the corresponding time in `peak_times`, measured from zero.
A scale without resolved power has no such statistics. Inspect the ends for
jumps before interpreting bursts there.

```jldoctest
julia> using WaveTurbulence

julia> x = cospi.((0:127) ./ 8);

julia> w = wavelet_intermittency(x, [48/π]);

julia> w.flatness[1] ≈ 1
true
```
"""
function wavelet_intermittency(x, scales; dt = 1, ω0 = 6.0)
    v = record(x, 3)
    T, n = eltype(v), length(v)
    step, ω = positive(T, "dt", dt), positive(T, "ω0", ω0)
    widths = [positive(T, "scales", s) for s in scales]
    isempty(widths) && throw(ArgumentError("give at least one wavelet scale"))
    allequal(v) && throw(ArgumentError("a constant record has no wavelet power"))
    transforms(T)
    # A constant is in the kernel. Remove the background before the FFT
    # and put the physical amplitude back only in the returned coefficients.
    v .-= minimum(v)/2 + maximum(v)/2
    amplitude = largest(v)
    c = fft(complex(v ./ amplitude))
    angles = [2T(π)*(j <= n÷2 ? j : j - n)/n for j in 0:n-1]
    W = Matrix{Complex{T}}(undef, length(widths), n)
    local_intermittency = zeros(T, length(widths), n)
    flatness, peak_times, max_lim = similar(widths), similar(widths), similar(widths)
    for (i, s) in enumerate(widths)
        response = morlet_response.(s .* angles, ω)
        row = ifft(c .* response) .* (sqrt(s)/sqrt(sqrt(T(π))))
        W[i, :] = amplitude .* row
        all(isfinite, @view W[i, :]) || throw(ArgumentError("rescale the record to represent the wavelet coefficients"))
        unit = maximum(abs, row)
        isfinite(unit) && unit > 0 || throw(ArgumentError("no resolved wavelet power at scale $s"))
        power = abs2.(row ./ unit)
        lim = power ./ (sum(power)/n)
        local_intermittency[i, :] = lim
        flatness[i] = sum(abs2, lim)/n
        max_lim[i], j = findmax(lim)
        peak_times[i] = (j - 1)*step
    end
    frequencies = (ω ./ widths) ./ step
    all(f -> isfinite(f) && f > 0, frequencies) ||
        throw(ArgumentError("dt and scales give out-of-range frequencies in $T"))
    all(isfinite, peak_times) ||
        throw(ArgumentError("dt overflows peak times in $T"))
    return (; scales = widths, frequencies, W, local_intermittency,
            flatness, peak_times, max_lim)
end
