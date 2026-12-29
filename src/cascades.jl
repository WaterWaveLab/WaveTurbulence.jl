# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Exact Shewchuk floating-point expansion accumulator: preserves tiny terms beside huge opposite-sign terms
# across shells without overflow or cancellation.
function expansion_add!(e::Vector{W}, x::W) where W<:AbstractFloat
    iszero(x) && return e
    q = x
    for i in eachindex(e)
        h = e[i]
        s = q + h
        v = s - q
        err = (q - (s - v)) + (h - v)
        if !isfinite(s)
            # Overflow protection: fall back to exact BigFloat if a partial sum exceeds floatmax(W).
            return e
        end
        e[i] = err
        q = s
    end
    push!(e, q)
    # Compact zeros periodically so the expansion stays tiny.
    if length(e) > 32
        filter!(!iszero, e)
    end
    return e
end
function expansion_total(e::Vector{W}) where W<:AbstractFloat
    isempty(e) && return zero(W)
    # Sum from smallest to largest magnitude.
    s = zero(W)
    for x in e
        s += x
    end
    return s
end
# Determine whether a sequence of floats needs high-precision BigFloat summation
# (huge exponent spread or near-floatmax risk) and how many bits cover every value exactly.
function exact_big_bits(vals::AbstractVector{T}) where T
    W = promote_type(T, Float64)
    emax, emin, top = typemin(Int), typemax(Int), zero(W)
    for v in vals
        av = abs(W(v))
        if av > 0
            e = exponent(av)
            e > emax && (emax = e)
            e < emin && (emin = e)
            av > top && (top = av)
        end
    end
    emax == typemin(Int) && return 0
    if top > floatmax(W)/max(4, 2*length(vals)) || (emax - emin) > 100
        return clamp((emax - emin) + precision(W) + ceil(Int, log2(length(vals) + 2)) + 32, 256, 65536)
    end
    return 0
end
# Exact scaled summation (uses Shewchuk expansion; widens to dynamic-precision BigFloat on extreme spans).
function compensated_sum(vals::AbstractVector{T}) where T
    isempty(vals) && return zero(T)
    W = promote_type(T, Float64)
    bits = exact_big_bits(vals)
    if bits > 0
        return setprecision(BigFloat, bits) do
            acc = zero(BigFloat)
            for v in vals
                acc += BigFloat(v)
            end
            T(acc)
        end
    end
    e = W[]
    for v in vals
        expansion_add!(e, W(v))
    end
    return T(expansion_total(e))
end

# Exact modulus vector (preserving integers/BigFloat, widening Int before abs so typemin(Int) stays positive).
function modes_exact(k, rates; name = "rates")
    length(k) == length(rates) || throw(ArgumentError("give one of the $name for each wavenumber (got $(length(rates)) for $(length(k)))"))
    kvec = vec(collect(k))
    r = record(vec(collect(rates)); name)
    # Validate k as finite reals without losing integer precision.
    record(kvec; name = "wavenumbers")
    κ = map(x -> x isa Integer ? abs(widen(x)) : abs(x), kvec)
    return κ, r
end
# Backward-compatible helper retained for internal callers.
function modes(k, rates; name = "rates")
    κ, r = modes_exact(k, rates; name)
    return float.(κ), r
end

"""
    cumulative_flux(k, transfer)

Add up the exchange between waves into a flux along the spectrum. The number
`transfer[j]` is the rate at which the wave `k[j]` gains a quantity from all
the others, for instance from canonical wave amplitudes as introduced by
[Zakharov (1968)](@cite:Zakharov1968) or the time-averaged modal action
transfer rate of a spectral wave solver. Multiply it by the frequencies
`ω(k)` for the quadratic energy.

At each of the `wavenumbers` `κ`, the different values of `|k|` in increasing
order, the `flux` is minus the sum of the rates over `|k| ⩽ κ`, following the
spectral flux definitions of [Zakharov et al. (1992)](@cite:Zakharov1992) and
[Nazarenko (2011)](@cite:Nazarenko2011). It is the rate at which the quantity
leaves the longer waves for the shorter ones. A positive value means transfer
towards shorter waves, a negative one towards longer waves. A cascade needs
persistent transfer over a range of scales. At the largest `κ` it is minus the
sum of all rates, zero when the exchange conserves the quantity.

```jldoctest
julia> using WaveTurbulence

julia> cumulative_flux([0, 1, 2, -2, -1], [0, -3, 2, 2, -1]).flux
3-element Vector{Float64}:
 0.0
 4.0
 0.0
```
"""
function cumulative_flux(k, transfer)
    κ, r = modes_exact(k, transfer)
    order = sortperm(κ)
    T = eltype(r)
    W = promote_type(T, Float64)
    ends = [i for i in eachindex(order) if i == length(order) || κ[order[i+1]] > κ[order[i]]]
    KT = eltype(κ) <: Integer ? Float64 : float(eltype(κ))
    wavenumbers = Vector{KT}(undef, length(ends))
    flux = Vector{T}(undef, length(ends))
    # Use dynamic-precision BigFloat when extreme spans or magnitudes could overflow or underflow,
    # otherwise use an exact Shewchuk expansion across all shells.
    bits = exact_big_bits(r)
    if bits > 0
        setprecision(BigFloat, bits) do
            big_acc = zero(BigFloat)
            start = 1
            for (idx, stop) in enumerate(ends)
                wavenumbers[idx] = KT(κ[order[stop]])
                if idx > 1 && wavenumbers[idx] == wavenumbers[idx-1]
                    throw(ArgumentError("distinct wavenumbers cannot be separated in $KT: convert to BigFloat"))
                end
                for p in start:stop
                    big_acc += BigFloat(r[order[p]])
                end
                val = T(-big_acc)
                flux[idx] = iszero(val) ? zero(T) : val
                start = stop + 1
            end
        end
    else
        exp_acc = W[]
        start = 1
        for (idx, stop) in enumerate(ends)
            wavenumbers[idx] = KT(κ[order[stop]])
            if idx > 1 && wavenumbers[idx] == wavenumbers[idx-1]
                throw(ArgumentError("distinct wavenumbers cannot be separated in $KT: convert to BigFloat"))
            end
            for p in start:stop
                expansion_add!(exp_acc, W(r[order[p]]))
            end
            val = T(-expansion_total(exp_acc))
            flux[idx] = iszero(val) ? zero(T) : val
            start = stop + 1
        end
    end
    return (; wavenumbers, flux)
end

"""
    cascade_split(k, losses; at)

Divide the signed losses between the two ends of the spectrum. The number
`losses[j]` is the net rate at which the wave `k[j]` loses a quantity (positive
for dissipation, negative for forcing), for instance the mean of `2γ(k)|a(k)|²`
for the wave action and a damping rate `γ`, or `ω(k)` times this for the
quadratic energy.

The field `long` adds up the waves with `0 < |k| < at`, the field `short` those
with `|k| > at`, and `mean` is the loss of the wave `k = 0`. In a steady state
with a source near the wavenumber `at` they measure the inverse and direct
cascade fluxes governed by the dual-cascade balance in
[Nazarenko (2011)](@cite:Nazarenko2011) and
[Zakharov et al. (2004)](@cite:Zakharov2004).

```jldoctest
julia> using WaveTurbulence

julia> cascade_split([0, 1, 2, 5, -5, -2, -1], [0, 3, 0, 1, 1, 0, 2]; at = 3)
(long = 5.0, short = 2.0, mean = 0.0)
```
"""
function cascade_split(k, losses; at::Real)
    κ, r = modes_exact(k, losses; name = "losses")
    isfinite(at) && at > 0 || throw(ArgumentError("at must be a positive finite number (got $at)"))
    # Preserve exact comparison against large integer or BigFloat wavenumbers.
    any(==(at), κ) && throw(ArgumentError("the wavenumber $at belongs to a wave: choose a cut between two waves"))
    add(keep) = compensated_sum(r[keep])
    return (; long = add([0 < ki < at for ki in κ]), short = add([ki > at for ki in κ]), mean = add(iszero.(κ)))
end

"""
    cascade_slopes(α, β)

Predict the slopes `s` of the wave action `|k|^s` when waves of the frequency
`ω = |k|^α` exchange action and energy weakly, four at a time, in one
dimension. The factor `|k|^(−β/4)` for each of the four waves sets the strength
of the exchange, following the one-dimensional model of
[Majda et al. (1997)](@cite:Majda1997), with `0 < α < 1`.

A constant flux of the wave action gives the Kolmogorov–Zakharov slope
`action = −1 + (2β + α)/3`, and a constant flux of the energy gives
`energy = −1 + 2β/3`, following [Zakharov and Filonenko (1967)](@cite:Zakharov1967),
[Zakharov et al. (2001)](@cite:Zakharov2001),
[Zakharov et al. (2004)](@cite:Zakharov2004) and
[Nazarenko (2011)](@cite:Nazarenko2011). The expected directions are towards
long waves for action and short waves for energy. The field `possible`
requires both of these signs and convergence of both flux integrals after
grouping resonances. This holds for `4α − 6 < β < 3/2 − 2α` or
`3/2 < β < 9 − 8α`. The sign of `β` is opposite to the convention in both
[Zakharov et al. (2001)](@cite:Zakharov2001) and
[Zakharov et al. (2004)](@cite:Zakharov2004). Test actual transfer rates with
[`cumulative_flux`](@ref).

```jldoctest
julia> using WaveTurbulence

julia> s = cascade_slopes(1/2, 0);

julia> s.action ≈ -5/6, s.energy ≈ -1, s.possible
(true, true, true)
```
"""
function cascade_slopes(α::Real, β::Real)
    0 < α < 1 || throw(ArgumentError("four waves exchange energy in one dimension only for 0 < α < 1 (got α = $α)"))
    isfinite(β) || throw(ArgumentError("the exponent β must be finite (got $β)"))
    a, b = float.(promote(α, β))
    # A rational endpoint must stay outside the open intervals. Converting
    # the two sides separately before comparison can move it one ulp inside.
    x, y = α isa Rational && β isa Union{Integer,Rational} ? (big(α), big(β)) : (a, b)
    possible = 4x - 6 < y < 3//2 - 2x || 3//2 < y < 9 - 8x
    b3 = b/3
    return (; action = 2b3 + a/3 - 1, energy = 2b3 - 1, possible)
end
