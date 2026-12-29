# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The beginnings of segments of m samples that overlap at least by the given share and use the whole record.
function beginnings(n, m, overlap)
    0 <= overlap < 1 || throw(ArgumentError("overlap is a share of the segment, 0 ⩽ overlap < 1 (got $overlap)"))
    m <= n || throw(ArgumentError("the segment of $m samples is longer than the record of $n: give a shorter one"))
    more = ceil(Int, (n - m)/max(1, floor((1 - overlap)*m)))
    return [1 + (more == 0 ? 0 : round(Int, (n - m)*(i/more))) for i in 0:more]
end
# About 8√n samples in a segment, a number that suits the fast transforms.
segment_length(::Nothing, n) = min(n, nextprod((2, 3, 5), 8*isqrt(n)))
segment_length(m, n) = whole("segment", m, 4)
function weights(::Type{T}, taper, m) where T
    w = T[taper(T(j)/m) for j in 0:m-1]
    all(isfinite, w) && any(!iszero, w) || throw(ArgumentError("the taper must be finite and not zero everywhere"))
    count(!iszero, w) >= 2 || throw(ArgumentError("the taper must be nonzero on at least two samples"))
    # The amplitude of a taper cancels. Keep even its fourth powers in range.
    return w ./ maximum(abs, w)
end
# A nearly cancelling taper cannot define a stable weighted mean.
weighted_mean(w) = abs(sum(w)) > sum(abs, w)/1000
# The variance of the mean periodogram of a Gaussian record, over the square of a flat density (Welch 1967, p. 71).
function mean_variance(w, starts)
    Wtype = promote_type(eltype(w), Float64)
    ww = Wtype.(w)
    m, W = length(ww), sum(abs2, ww)
    share(d) = abs2(sum(ww[k]*ww[k+d] for k in 1:m-d)/W)
    known = Dict{Int,Wtype}()
    total = zero(Wtype)
    for i in eachindex(starts)
        for j in i:length(starts)
            d = starts[j] - starts[i]
            d >= m && break
            total += (i == j ? 1 : 2)*get!(() -> share(d), known, d)
        end
    end
    return clamp(total/Wtype(length(starts))^2, zero(Wtype), one(Wtype))
end
# A taper ties each frequency to its neighbours. The variance of a mean over many of them grows by the inverse of this.
function independent_share(w)
    c = abs2.(half_transform(w .^ 2))
    m = length(w)
    return c[1]/(c[1] + 2sum(@view c[2:end]) - (iseven(m) ? c[end] : zero(c[1])))
end

"""
    spectrum(x; dt = 1, segment = nothing, overlap = 2/3, taper = t -> sinpi(t)^2)

Estimate how the variance of a record is spread over the angular frequencies
`ω > 0`. The record is cut into overlapping segments, each multiplied by a
taper that fades at both ends, and the squared Fourier moduli are averaged as
proposed by [Welch (1967)](@cite:Welch1967) and analysed with data tapering by
[Percival and Walden (2020)](@cite:Percival2020a). Weight the last bin by one
half for even segment lengths. The integral gives the average tapered mean
square after centring, with the zero frequency omitted. This generally differs
from the variance of the entire record. If the taper nearly sums to zero,
centring uses the ordinary mean in place of the taper-weighted mean.

A `segment` of `m` samples tells apart frequencies about `4π/(m*dt)` from each
other for the default Hann taper. By default `m` is near `8√n` for `n` samples.
The `taper` is a function on the segment `0 ⩽ t < 1`, by default that of Hann,
and must be nonzero on at least two samples.

The `error` is the standard error of the density. Under a locally flat Gaussian
spectrum away from the band edges, it corresponds to a chi-square variable with
`freedom` degrees, recalibrated from the observed scatter among segments across
interior frequencies when the segments are not nearly identical. At the Nyquist
frequency the coefficient is real and the error uses half as many degrees.
Identical segment powers may give zero scatter and infinite `freedom`. The
number `independent` is the approximate share of independent values among
neighbouring frequencies for a locally flat spectrum.

```jldoctest
julia> using WaveTurbulence

julia> s = spectrum(cos.(0.5 .* (0:4095)); segment = 512);

julia> round(s.frequencies[argmax(s.density)]; digits = 2)
0.5

julia> round(sum(s.density)*s.frequencies[1]; digits = 3)    # the mean of cos² is 1/2
0.5
```
"""
function spectrum(x; dt::Real = 1, segment = nothing, overlap::Real = 2//3, taper = t -> sinpi(t)^2)
    v = record(x, 4)
    T, n = eltype(v), length(v)
    W = promote_type(T, Float64)
    step, m = positive(T, "dt", dt), segment_length(segment, n)
    Δω = (2T(π)/T(m))/step
    isfinite(Δω) && Δω > 0 || throw(ArgumentError("dt is too large to represent frequencies in $T"))
    starts, w = beginnings(n, m, overlap), weights(T, taper, m)
    K, total, weighted = length(starts), sum(w), weighted_mean(w)
    # Scale by a safe power of two before anchoring so opposite-sign extremes never overflow.
    pre = safe_anchor_scale(v)
    v_scaled = isone(pre) ? v : v ./ pre
    v_anchored = v_scaled .- v_scaled[1]
    unit = largest(v_anchored)
    mean_p = zeros(W, m÷2)
    m2_p = zeros(W, m÷2)
    for (idx, s) in enumerate(starts)
        part = v_anchored[s:s+m-1] ./ unit
        # With this mean nothing is left at zero frequency. A taper without a sum of its own keeps the plain one.
        part .-= weighted ? sum(w .* part)/total : sum(part)/m
        p = abs2.(@view half_transform(w .* part)[2:end])
        # Welford online mean and sum of squared deviations in W eliminate catastrophic cancellation.
        for j in eachindex(mean_p)
            pj = W(p[j])
            δ = pj - mean_p[j]
            mean_p[j] += δ/idx
            m2_p[j] += δ*(pj - mean_p[j])
        end
    end
    F0 = mean_variance(w, starts)
    F = F0
    if K > 1 && one(W) - F0 > sqrt(eps(W))
        # For K independent exponential values the mean of the sample variance over the squared mean is (K − 1)/(K + 1).
        # The real Nyquist coefficient has a different distribution.
        # Frequencies that hold nothing but rounding do not count.
        noise = eps(W)*maximum(mean_p)
        seen = [(m2_p[j]/K)/mean_p[j]^2 for j in 1:((m - 1)÷2) if mean_p[j] > noise]
        isempty(seen) || (F *= max(sum(seen)/length(seen), zero(W))*(one(W) + F0)/(one(W) - F0))
    end
    FT = T(F)
    w_norm = T(sum(abs2, w))
    density = T.(mean_p)
    scale_positive!(density, pre, unit, step/(T(π)*w_norm))
    error = density .* sqrt(FT)
    iseven(m) && (error[end] *= sqrt(T(2)))
    return (; frequencies = Δω .* (1:m÷2), density, error, freedom = T(2/F),
            independent = independent_share(w))
end

# A checked field with the points in rows and the snapshots in columns.
function snapshots(field, least = 1)
    field isa AbstractVecOrMat{<:Number} || throw(ArgumentError("give the field as a vector, or as a matrix with a snapshot in each column"))
    size(field, 1) >= 3 && size(field, 2) >= least ||
        throw(ArgumentError("give at least 3 points and $least snapshots (got $(size(field, 1)) and $(size(field, 2)))"))
    u = collect(float(eltype(field)), reshape(field, size(field, 1), size(field, 2)))
    all(isfinite, u) || throw(ArgumentError("NaN or Inf stands in the field: cut the gaps out or fill them first"))
    return u
end
# Signed Fourier numbers from the most negative one on, and their places in the transform.
signed(n) = (j = -(n÷2):(n-1)÷2; (j, mod.(j, n) .+ 1))

"""
    wavenumber_spectrum(field; length = 2π, parts = 16)

Average the squared Fourier moduli of the snapshots of a wave field that
repeats itself after the `length`. Give one snapshot as a vector or several as
the columns of a matrix, with equal steps in space. The spatial spectral
conventions follow [Longuet-Higgins (1957)](@cite:Longuet-Higgins1957),
[Holthuijsen (2007)](@cite:Holthuijsen2007) and
[Percival and Walden (2020)](@cite:Percival2020a).

For real values the `density` belongs to the `wavenumbers` `k > 0`, and its
integral is the average spatial variance. Give the last bin half weight for
an even number of points. For complex values it belongs to both signs of `k`,
and its integral is the mean of `|u|²`. The `error` is a standard error from
the scatter of the averages over `parts` successive groups of snapshots, `NaN`
for one snapshot. Each group should last longer than the memory of the waves.

```jldoctest
julia> using WaveTurbulence

julia> x = 2π .* (0:63) ./ 64;

julia> s = wavenumber_spectrum(3 .* cis.(5 .* x));

julia> s.wavenumbers[argmax(s.density)], round(maximum(s.density); digits = 9)
(5.0, 9.0)
```
"""
function wavenumber_spectrum(field; length = nothing, parts::Integer = 16)
    whole("parts", parts, 2)
    u = snapshots(field)
    T, (n, K) = real(eltype(u)), size(u)
    transforms(T)
    L = isnothing(length) ? 2T(π) : positive(T, "length", length)
    Δk = isnothing(length) ? one(T) : 2T(π)/L
    isfinite(Δk) && Δk > 0 || throw(ArgumentError("length is too extreme to represent wavenumbers in $T"))
    real_field = eltype(u) <: Real
    pre = safe_anchor_scale(u)
    u_s = isone(pre) ? u : u ./ pre
    if real_field
        j, place, sides = 1:n÷2, 2:n÷2+1, 2
        # Removing per-snapshot anchors preserves every k > 0 mode while eliminating large constant offsets.
        work = [c .- c[1] for c in eachcol(u_s)]
        unit = maximum(c -> maximum(abs, c), work)
        iszero(unit) && (unit = one(T))
        each = reduce(hcat, (sides .* abs2.(fft(complex.(c ./ unit))[place])) ./ T(n)^2 for c in work)
    else
        (j, place), sides = signed(n), 1
        unit = largest(u_s)
        each = reduce(hcat, (sides .* abs2.(fft(complex(c) ./ unit)[place])) ./ T(n)^2 for c in eachcol(u_s))
    end
    groups = min(parts, K)
    edges = [K*b ÷ groups for b in 0:groups]
    density = vec(sum(each; dims = 2)) ./ K
    means = [vec(sum(@view(each[:, edges[b]+1:edges[b+1]]); dims = 2)) ./ (edges[b+1] - edges[b]) for b in 1:groups]
    # Weight each group by the number of snapshots it represents.
    counts = diff(edges)
    error = groups == 1 ? fill(T(NaN), size(density)) :
        sqrt.(sum(counts[b] .* abs2.(means[b] .- density) for b in 1:groups) ./ (K*(groups - 1)))
    scale_positive!(density, pre, unit, inv(Δk))
    groups > 1 && scale_positive!(error, pre, unit, inv(Δk))
    return (; wavenumbers = j .* Δk, density, error)
end

"""
    space_time_spectrum(field; length = 2π, dt = 1, segment = nothing,
                        overlap = 2/3, taper = t -> sinpi(t)^2)

Spread the variance of a wave field over wavenumbers and angular frequencies.
The columns of the matrix `field` are snapshots a time `dt` apart, and the
field repeats itself in space after the `length`. In time the segments and
their `taper` are those of [`spectrum`](@ref). Separating propagation
directions and dispersion branches in space–time Fourier spectra follows
[Longuet-Higgins (1957)](@cite:Longuet-Higgins1957),
[Cobelli et al. (2009)](@cite:Cobelli2009a) and
[Herbert et al. (2010)](@cite:Herbert2010), with sampling and aliasing limits
governed by the Nyquist relations in
[Percival and Walden (2020)](@cite:Percival2020a).

The wave `cos(kx − ωt)` appears at the wavenumber `k` and the frequency `ω`,
and at a negative `k` when it runs to the left. The matrix `density` has a row
for each of the `wavenumbers`, of both signs, and a column for each of the
`frequencies`. For real values these are positive and the time segments
are centred as in [`spectrum`](@ref). Give the last frequency half weight
for even segment lengths. For complex values both signs of `ω` appear
and the integral is the mean of `|u|²` weighted by the squared taper.

```jldoctest
julia> using WaveTurbulence

julia> u = [cos(3x - 2t) for x in 2π .* (0:15) ./ 16, t in 0:0.1:102.3];

julia> s = space_time_spectrum(u; dt = 0.1, segment = 512);

julia> k, ω = Tuple(argmax(s.density));

julia> s.wavenumbers[k], round(s.frequencies[ω]; digits = 1)
(3.0, 2.0)
```
"""
function space_time_spectrum(field; length = nothing, dt::Real = 1, segment = nothing, overlap::Real = 2//3,
                             taper = t -> sinpi(t)^2)
    u = snapshots(field, 4)
    T, (n, K) = real(eltype(u)), size(u)
    transforms(T)
    L = isnothing(length) ? 2T(π) : positive(T, "length", length)
    Δk = isnothing(length) ? one(T) : 2T(π)/L
    step, m = positive(T, "dt", dt), segment_length(segment, K)
    Δω = (2T(π)/T(m))/step
    isfinite(Δk) && Δk > 0 || throw(ArgumentError("length is too extreme to represent wavenumbers in $T"))
    isfinite(Δω) && Δω > 0 || throw(ArgumentError("dt is too large to represent frequencies in $T"))
    starts, w = beginnings(K, m, overlap), weights(T, taper, m)
    j, row = signed(n)
    real_field = eltype(u) <: Real
    centre = weighted_mean(w) ? w ./ sum(w) : fill(inv(T(m)), m)
    # The transform in time is taken with the opposite sign, so that exp(i(kx − ωt)) stands at +ω.
    i = real_field ? (1:m÷2) : first(signed(m))
    column = mod.(-i, m) .+ 1
    # Scale by a safe power of two before anchoring so opposite-sign extremes never overflow.
    pre = safe_anchor_scale(u)
    u_s = isone(pre) ? u : u ./ pre
    work = real_field ? (u_s .- u_s[1, 1]) : u_s
    unit = largest(work)
    û = fft(complex(work) ./ unit, 1) ./ T(n)
    density = zeros(T, n, Base.length(i))
    for s in starts
        part = û[:, s:s+m-1]
        real_field && (part .-= part*centre)
        density .+= abs2.(@view fft(part .* transpose(w), 2)[row, column])
    end
    factor = ((real_field ? 2 : 1)*step/(2T(π)*sum(abs2, w)*Base.length(starts))) / Δk
    scale_positive!(density, pre, unit, factor)
    return (; wavenumbers = j .* Δk, frequencies = i .* Δω, density, nyquist = real_field && iseven(m))
end

# On each side of the geometric centre, sum |l| y exp(−e l) in log space.
# The second result is minus the derivative of the log sum with respect to e.
function side_moment(l, logweight, indices, e)
    scale = maximum(i -> logweight[i] - e*l[i], indices)
    total = moment = zero(e)
    for i in indices
        w = exp((logweight[i] - e*l[i]) - scale)
        total += w
        moment += w*l[i]
    end
    return scale + log(total), moment/total
end

# Profile out the amplitude. The log ratio of the two moments decreases
# strictly. Its derivative lies between minus the largest and smallest
# separations of a pair across the centre, giving a bracket from e = 0.
function likelihood_slope(l::Vector{T}, logs) where T
    left = [i for i in eachindex(l) if l[i] < 0 && isfinite(logs[i])]
    right = [i for i in eachindex(l) if l[i] > 0 && isfinite(logs[i])]
    !isempty(left) && !isempty(right) ||
        throw(ArgumentError("too many values y are zero: no power law fits them best"))
    logweight = logs .+ log.(abs.(l))
    function score(e)
        x, a = side_moment(l, logweight, left, e)
        y, b = side_moment(l, logweight, right, e)
        return y-x, b-a
    end
    value, gap = score(zero(T))
    L, R = extrema(view(l, left)), extrema(view(l, right))
    lo, hi = minmax(value/(R[2]-L[1]), value/(R[1]-L[2]))
    e = clamp(value/gap, lo, hi)
    while lo < hi
        value, gap = score(e)
        iszero(value) && break
        value > 0 ? (lo = e) : (hi = e)
        trial = e + value/gap
        abs(trial-e) <= 4eps(T)*max(one(T), abs(e)) && break
        e = lo < trial < hi ? trial : (lo+hi)/2
        lo < e < hi || break
    end
    return e
end

"""
    power_law(s; from = 0, to = Inf, method = :likelihood)
    power_law(x, y; from = 0, to = Inf, method = :likelihood, independent = 1)

Fit `y ≈ A x^e` to the points between `from` and `to`. Give two vectors, or
the answer `s` of [`spectrum`](@ref) or [`wavenumber_spectrum`](@ref), from
which the positive frequencies or wavenumbers are taken.

With `:likelihood` the values `y` scatter about the law like chi-square
variables of the same freedom, as spectral densities do. With `:logarithms` a
straight line is fitted to the logarithms by least squares, whose intercept
bias follows [Percival and Walden (2020)](@cite:Percival2020a). Neither needs
to know the scatter. The fields are the `exponent` with its standard `error`,
the `amplitude`, the relative `scatter` of the points about the law and their
number `points`. The error counts an effective fraction `0 < independent ⩽ 1`
of the points. For a temporal spectrum this fraction accounts for the ties
between neighbours introduced by the taper. If a power law holds, the scatter
of a spectrum is close to `√(2/freedom)`. Interpreting a fitted wave spectrum
requires separating weak-turbulence cascades such as
[Zakharov and Filonenko (1967)](@cite:Zakharov1967) and
[Zakharov et al. (1992)](@cite:Zakharov1992) from equilibrium-range spectra
such as [Phillips (1958)](@cite:Phillips1958).

For a self-similar path with stationary increments, a level spectrum
`ω^e` with `−3 < e < −1` suggests `H = (−e − 1)/2`. For its increment
spectrum with `−1 < e < 1` the corresponding relation is `H = (1 − e)/2`.

```jldoctest
julia> using WaveTurbulence

julia> f = power_law(1:10, 3 .* (1:10) .^ -2.5);

julia> f.exponent ≈ -2.5, f.amplitude ≈ 3
(true, true)
```
"""
function power_law(x, y; from::Real = 0, to::Real = Inf, method::Symbol = :likelihood, independent::Real = 1)
    method in (:likelihood, :logarithms) || throw(ArgumentError("method is :likelihood or :logarithms (got :$method)"))
    length(x) == length(y) || throw(ArgumentError("give as many values y as x (got $(length(y)) and $(length(x)))"))
    0 <= from < to || throw(ArgumentError("give a range with 0 ⩽ from < to (got $from and $to)"))
    xv, yv = collect(x), collect(y)
    all(v -> v isa Real && isfinite(v), xv) ||
        throw(ArgumentError("NaN or Inf stands in x: cut the gaps out or fill them first"))
    all(v -> v isa Real && isfinite(v), yv) ||
        throw(ArgumentError("NaN or Inf stands in y: cut the gaps out or fill them first"))
    keep = [i for i in eachindex(xv, yv) if from <= xv[i] <= to && xv[i] > 0]
    length(keep) >= 3 || throw(ArgumentError("the range from $from to $to holds $(length(keep)) points, and 3 are needed"))
    X, Y = record(xv[keep]; name = "x"), record(yv[keep]; name = "y")
    T, n = promote_type(eltype(X), eltype(Y)), length(keep)
    W = promote_type(T, Float64)
    all(>=(0), Y) && any(>(0), Y) || throw(ArgumentError("the values y must not be negative, nor all zero"))
    method === :logarithms && any(iszero, Y) &&
        throw(ArgumentError("a value y is zero and has no logarithm: use method = :likelihood"))
    0 < W(independent) <= 1 || throw(ArgumentError("independent must be a fraction above zero and at most one"))
    allequal(X) && throw(ArgumentError("the points x are all equal"))
    # Use log1p-relative coordinates in W so closely spaced large abscissae keep their separation.
    X0 = W(X[1])
    l_rel = [log1p((W(xi) - X0)/X0) for xi in X]
    centre_rel = sum(l_rel)/n
    l = l_rel .- centre_rel
    centre = log(X0) + centre_rel
    logs = log.(W.(Y))
    if method === :likelihood
        e = likelihood_slope(l, logs)
        offsets = logs .- e .* l
        top = maximum(offsets)
        wvals = exp.(offsets .- top)
        m = sum(wvals)/n
        a, rest = top + log(m), wvals ./ m .- 1
    else
        a = sum(logs)/n
        # Centre logs as well so equal ordinates yield an exact zero slope even on tight abscissae.
        dlogs = logs .- a
        e = sum(l .* dlogs)/sum(abs2, l)
        rest = dlogs .- e .* l
    end
    scatter = sqrt(sum(abs2, rest)/(n - 2))
    err = scatter/sqrt(sum(abs2, l)*W(independent))
    return (; exponent = T(e), error = T(err), amplitude = T(exp(a - e*centre)), scatter = T(scatter), points = n)
end
function power_law(s::NamedTuple; options...)
    haskey(s, :density) && haskey(s, :frequencies) != haskey(s, :wavenumbers) ||
        throw(ArgumentError("give the answer of spectrum or of wavenumber_spectrum, or two vectors x and y"))
    x = haskey(s, :frequencies) ? s.frequencies : s.wavenumbers
    return power_law(x, s.density; independent = get(s, :independent, 1), options...)
end
