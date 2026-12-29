# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The zero mode will be discarded. Subtract the value closest to zero
# before scaling, so a large offset costs no digits and the range cannot grow.
function remove_offset!(v)
    lo, hi = extrema(v)
    v .-= clamp(zero(eltype(v)), lo, hi)
    return v
end

# Each column holds the same Fourier mode over all realisations. Keep per-realisation
# scales so one huge DC snapshot cannot erase a resolved AC mode in another snapshot.
function coupling_modes(x; dt, segment, overlap, taper)
    v = remove_offset!(record(x, 4))
    T, n = eltype(v), length(v)
    step, m = positive(T, "dt", dt), segment_length(segment, n)
    Δω = (2T(π)/m)/step
    Δω > 0 && isfinite(Δω*(m÷2)) || throw(ArgumentError("dt gives unrepresentable frequencies in $T"))
    starts, w = beginnings(n, m, overlap), weights(T, taper, m)
    M, total, weighted = length(starts), sum(w), weighted_mean(w)
    X = Matrix{Complex{T}}(undef, M, m÷2)
    units = Vector{T}(undef, M)
    for (r, s) in enumerate(starts)
        seg = v[s:s+m-1]
        pre = safe_anchor_scale(seg)
        ps = isone(pre) ? seg : seg ./ pre
        ps .-= ps[1]
        u_r = largest(ps)
        part = ps ./ u_r
        part .-= weighted ? sum(w .* part)/total : sum(part)/m
        X[r, :] .= @view(half_transform(w .* part)[2:end]) ./ m
        units[r] = pre*u_r
    end
    return (; X, units, unit = maximum(units), first_mode = 1, step = Δω)
end

function coupling_modes(field::AbstractMatrix; length)
    u = snapshots(field)
    T, (n, M) = real(eltype(u)), size(u)
    step = isnothing(length) ? one(T) : 2T(π)/positive(T, "length", length)
    step > 0 && isfinite(step*(n÷2)) || throw(ArgumentError("length gives unrepresentable wavenumbers in $T"))
    units = Vector{T}(undef, M)
    if eltype(u) <: Real
        X = Matrix{Complex{T}}(undef, M, n÷2)
        for (r, col) in enumerate(eachcol(u))
            pre = safe_anchor_scale(col)
            cs = isone(pre) ? copy(col) : col ./ pre
            remove_offset!(cs)
            u_r = largest(cs)
            X[r, :] .= @view(half_transform(cs ./ u_r)[2:end]) ./ n
            units[r] = pre*u_r
        end
        return (; X, units, unit = maximum(units), first_mode = 1, step)
    end
    transforms(T)
    j, row = signed(n)
    X = Matrix{Complex{T}}(undef, M, n)
    for (r, col) in enumerate(eachcol(u))
        u_r = largest(col)
        X[r, :] .= fft(col ./ u_r)[row] ./ n
        units[r] = u_r
    end
    return (; X, units, unit = maximum(units), first_mode = first(j), step)
end

# Scale each mode pair independently in log-magnitude so huge unrelated snapshots
# cannot underflow resolved modes or distort squared coherence.
function coupling(X::Matrix{Complex{T}}, units::Vector{T}, i, j, l, h = nothing) where T
    R = promote_type(T, Float64)
    M = size(X, 1)
    tri = !isnothing(h)
    ma = -R(Inf)
    mb = -R(Inf)
    for r in 1:M
        ar = abs(R(abs(X[r, i]))) * abs(R(abs(X[r, j])))
        br = tri ? abs(R(abs(X[r, l]))) * abs(R(abs(X[r, h]))) : abs(R(abs(X[r, l])))
        lu = log(R(units[r]))
        ar > 0 && (ma = max(ma, log(ar) + 2lu))
        br > 0 && (mb = max(mb, log(br) + (tri ? 2lu : lu)))
    end
    (isinf(ma) || isinf(mb)) && return zero(T), zero(T), zero(Complex{R}), R(-Inf)
    z, p, q = zero(Complex{R}), zero(R), zero(R)
    for r in 1:M
        lu = log(R(units[r]))
        sa = exp(2lu - ma)
        sb = exp((tri ? 2lu : lu) - mb)
        a = (Complex{R}(X[r, i])*Complex{R}(X[r, j]))*sa
        b = (tri ? Complex{R}(X[r, l])*Complex{R}(X[r, h]) : Complex{R}(X[r, l]))*sb
        z += tri ? conj(a)*b : a*conj(b)
        p += abs2(a)
        q += abs2(b)
    end
    score = iszero(p) || iszero(q) ? zero(T) : T(min(one(R), abs2(z/sqrt(p)/sqrt(q))))
    return score, iszero(z) ? zero(T) : T(angle(z)), z/M, ma + mb
end

function restore_moment(::Type{MT}, z::Complex{R}, log_scale::R) where {MT,R}
    (iszero(z) || !isfinite(log_scale)) && return zero(Complex{MT})
    if MT === BigFloat
        return Complex{BigFloat}(z) * exp(BigFloat(log_scale))
    end
    az = abs(z)
    lm = log(az) + log_scale
    if lm > log(floatmax(MT))
        return Complex{MT}(z / az) * MT(Inf)
    elseif lm < log(floatmin(MT)) - 60
        return zero(Complex{MT})
    end
    return Complex{MT}(z * exp(log_scale))
end

# The physical moment may itself lie outside the input type's exponent range
# even though its normalised modulus and phase are well represented.
function moment_type(unit::T, order) where T
    if T === Float32
        return (floatmin(T) <= Float64(unit)^order <= floatmax(T)) ? T : Float64
    elseif T !== BigFloat && unit > 0
        lu = order*log(Float64(unit))
        if lu > log(floatmax(Float64)) - 12 || lu < log(floatmin(Float64)) + 12
            return BigFloat
        end
    end
    return T
end

function triads(modes, temporal)
    (; X, units, unit, first_mode, step) = modes
    T, (M, n) = typeof(unit), size(X)
    grid = T[T(first_mode + idx - 1)*step for idx in 1:n]
    squared, biphase = zeros(T, n, n), zeros(T, n, n)
    MT = moment_type(unit, 3)
    bispectrum, valid = zeros(Complex{MT}, n, n), falses(n, n)
    for j in 1:n, i in 1:j
        l = i + j + first_mode - 1
        1 <= l <= n || continue
        score, phase, z, log_s = coupling(X, units, i, j, l)
        valid[i, j] = valid[j, i] = true
        squared[i, j] = squared[j, i] = score
        biphase[i, j] = biphase[j, i] = phase
        bispectrum[i, j] = bispectrum[j, i] = restore_moment(MT, z, log_s)
    end
    axis = temporal ? (; frequencies = grid) : (; wavenumbers = grid)
    return (; axis..., squared, biphase, bispectrum, valid, segments = M,
            noise_floor = inv(T(M)), threshold_95 = T(3)/M)
end

"""
    bicoherence(x; dt = 1, segment = nothing, overlap = 2//3, taper = t -> sinpi(t)^2)
    bicoherence(field::AbstractMatrix; length = 2π)

Measure phase locking of pairs of Fourier modes with their sum. Give a real
time record as in [`spectrum`](@ref), or snapshots of a periodic field in
columns. The angular `frequencies` or `wavenumbers` index both dimensions
of the result. Real data use positive modes, complex fields both signs and
zero. Entries outside the resolved triangle have `valid = false` and zero
values. No sum wraps around the grid.

The `bispectrum` is the mean of `X₁ X₂ conj(X₃)` at `ω₃ = ω₁ + ω₂`.
Each coefficient is the forward transform divided by the sample count,
after centring and tapering for [Welch (1967)](@cite:Welch1967) segments.
The taper is scaled to unit maximum modulus. When the physical bispectrum
or trispectrum lies outside the input floating-point exponent range, the
raw moment widens automatically (`Float64` for extreme `Float32`, `BigFloat`
for extreme `Float64`) while `squared` and `biphase` keep the input type.
The `biphase` is its argument in radians. The `squared` bicoherence divides
its squared modulus by the product of the mean powers of `X₁ X₂` and `X₃`,
as in [Kim and Powers (1979)](@cite:Kim1979), page 123, equation (19).
A vanishing denominator gives zero coherence and phase.

For `M = segments` independent realisations with exchangeable amplitude
profiles the nominal squared-coherence background `noise_floor` is `1/M`
(a mean background, not a variance). The heuristic `threshold_95 = 3/M`
uses twice that count as degrees of freedom following
[Elgar and Guza (1985)](@cite:Elgar1985), equations (2.9) to (2.13), and
cannot serve as an attainable strict rejection threshold when `M < 4`.
Overlap and tapering can invalidate the independence assumption. One
segment alone cannot distinguish locking from chance.

```jldoctest
julia> using WaveTurbulence

julia> x = [cospi(t/8) + cospi(t/4) for t in 0:127];

julia> b = bicoherence(x; segment = 16, overlap = 0, taper = t -> 1);

julia> b.squared[1, 1] ≈ 1, b.noise_floor
(true, 0.125)
```
"""
function bicoherence(x; dt = 1, segment = nothing, overlap = 2//3, taper = t -> sinpi(t)^2)
    return triads(coupling_modes(x; dt, segment, overlap, taper), true)
end
function bicoherence(field::AbstractMatrix; length = nothing)
    return triads(coupling_modes(field; length), false)
end

# Coordinates are angular frequencies or wavenumbers, never array indices.
function coupling_index(grid, step, value)
    value isa Real && isfinite(value) && first(grid) - step/2 <= value <= last(grid) + step/2 ||
        throw(ArgumentError("the mode $value lies outside the resolved band $(extrema(grid))"))
    return clamp(1 + round(Int, (value - first(grid))/step), 1, length(grid))
end

function four_modes(modes, temporal, quartets, fixed)
    (; X, units, unit, first_mode, step) = modes
    T, (M, n) = typeof(unit), size(X)
    grid = T[T(first_mode + idx - 1)*step for idx in 1:n]
    axis = temporal ? (; frequencies = grid) : (; wavenumbers = grid)
    slice = isnothing(quartets)
    slice != isnothing(fixed) ||
        throw(ArgumentError("give either quartets or a fixed third mode ($(temporal ? "ω3" : "k3"))"))
    index(x) = coupling_index(grid, step, x)
    if slice
        l = index(fixed)
        shape = (n, n)
        selection = temporal ? (; ω3 = grid[l]) : (; k3 = grid[l])
    else
        quartets isa AbstractVector && !isempty(quartets) ||
            throw(ArgumentError("give quartets as a nonempty vector of triples"))
        shape = (length(quartets),)
        selection = (; quartets = Vector{NTuple{4,T}}(undef, shape))
    end
    squared, triphase = zeros(T, shape), zeros(T, shape)
    MT = moment_type(unit, 4)
    trispectrum, valid = zeros(Complex{MT}, shape), falses(shape)
    for r in CartesianIndices(squared)
        if slice
            i, j = Tuple(r)
        else
            triple = quartets[r[1]]
            triple isa Tuple && length(triple) == 3 ||
                throw(ArgumentError("each quartet needs a tuple of three modes (got $triple)"))
            i, j, l = index.(triple)
        end
        h = i + j - l
        if !(1 <= h <= n)
            slice && continue
            throw(ArgumentError("the fourth mode lies outside the resolved band $(extrema(grid))"))
        end
        slice || (selection.quartets[r] = (grid[i], grid[j], grid[l], grid[h]))
        squared[r], triphase[r], z, log_s = coupling(X, units, i, j, l, h)
        trispectrum[r] = restore_moment(MT, z, log_s)
        valid[r] = true
    end
    return (; axis..., selection..., squared, triphase, trispectrum, valid,
            segments = M, noise_floor = inv(T(M)))
end

"""
    tricoherence(x; dt = 1, segment = nothing, overlap = 2//3, taper = t -> sinpi(t)^2,
                 quartets = nothing, ω3 = nothing)
    tricoherence(field::AbstractMatrix; length = 2π, quartets = nothing, k3 = nothing)

Measure four-wave phase locking with the sampling conventions of
[`bicoherence`](@ref). Give `quartets` as a vector of triples of angular
frequencies or wavenumbers. Each is rounded to the nearest resolved mode.
The returned tuples include the fourth mode `ω₄ = ω₁ + ω₂ − ω₃`.
Alternatively fix `ω3` or `k3` for a matrix indexed by the first two modes.
Unresolved fourth modes give zeros with `valid = false` in a slice and an
error in an explicit list.

The `trispectrum` averages `conj(X₁ X₂) X₃ X₄` and `triphase` is its
argument in radians. The `squared` tricoherence uses the mean powers of the
two products for normalisation, following equation (11) of
[Aubourg et al. (2017)](@cite:Aubourg2017) and section 8 of
[Falcon and Mordant (2022)](@cite:Falcon2022). Zero power gives zero
coherence and phase. The nominal squared-coherence background
`noise_floor = 1/segments` concerns independent realisations with
exchangeable amplitude profiles and distinct random phases. Exchanging the
same two modes gives a trivial unit correlation even in a linear sea.

```jldoctest
julia> using WaveTurbulence

julia> u = [sum(cospi(k*j/8) for k in 1:4) for j in 0:15, r in 1:6];

julia> tricoherence(u; quartets = [(1, 4, 2)]).squared[1] ≈ 1
true
```
"""
function tricoherence(x; dt = 1, segment = nothing, overlap = 2//3, taper = t -> sinpi(t)^2,
                      quartets = nothing, ω3 = nothing)
    return four_modes(coupling_modes(x; dt, segment, overlap, taper), true, quartets, ω3)
end
function tricoherence(field::AbstractMatrix; length = nothing, quartets = nothing, k3 = nothing)
    return four_modes(coupling_modes(field; length), false, quartets, k3)
end
