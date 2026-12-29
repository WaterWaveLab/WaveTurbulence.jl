# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    kz_slopes(regime::Symbol; gravity = 9.80665, surface_tension = 0.0728, density = 1000)
    kz_slopes(; N, b, cascade = :direct)

Predict two-dimensional Kolmogorov–Zakharov slopes for `:gravity_direct`,
`:gravity_inverse` or `:capillary_direct`. The exponents `E_k`, `S_k` and
`S_ω` describe radial energy, radial elevation variance and angular frequency
elevation variance. Each law has a factor `flux^flux_exponent`, with energy
flux for the direct cascade and action flux for the inverse. The remaining
dimensional factors are `parameter` raised to each of `parameter_exponents`.
The parameter is gravity or the ratio of surface tension to density. The
direct energy constant `C0` is an estimate and is absent for the inverse
cascade. The fields `breaking_flux` and `crossover_wavenumber` give
`(σg/ρ)^(3/4)` and `√(ρg/σ)` in SI units.

For a homogeneous law `ω = a k^b` and `N` interacting waves the second
form gives powers of `a` in `a_exponents`. Rational `b` preserves exact
slopes. The conversion uses `S_k ∝ k E_k / ω²` and `S_ω dω = S_k dk`.
These dimensional predictions require a single power law and do not
establish a cascade or its locality. See [Zakharov and Filonenko (1967)](@cite:Zakharov1967)
for capillary waves, [Nazarenko (2011)](@cite:Nazarenko2011), chapter 9,
and [Falcon and Mordant (2022)](@cite:Falcon2022), equations (7) to (11).

```jldoctest
julia> using WaveTurbulence

julia> g = kz_slopes(:gravity_direct);

julia> g.E_k == -5//2, g.S_ω == -4, g.flux_exponent == 1//3
(true, true, true)
```
"""
function kz_slopes(; N, b, cascade = :direct)
    n = whole("N", N, 3)
    b isa Real && isfinite(b) && b > 0 || throw(ArgumentError("give a positive finite exponent b"))
    cascade in (:direct, :inverse) || throw(ArgumentError("cascade is :direct or :inverse"))
    cascade === :inverse && isodd(n) &&
        throw(ArgumentError("an inverse action cascade requires even N"))
    # Promote huge fixed-width integers or rationals so exact arithmetic never overflows.
    bw = b isa Integer && abs(b) > typemax(Int) ÷ 16 ? BigInt(b) : b
    p = bw isa BigInt ? BigInt(1)//BigInt(n - 1) : 1//(n - 1)
    m = cascade === :direct ? 3 : 2
    ξ = 2 - m*p
    E_k = 2bw - 4 + (3 - m*bw)*p
    S_k = E_k + 1 - 2bw
    S_ω = (S_k + 1)/bw - 1
    a_exponents = (; E_k = ξ, S_k = ξ - 2, S_ω = ξ - 2 - (S_k + 1)/bw)
    return (; N = n, b = bw, cascade, flux_exponent = p, E_k, S_k, S_ω, a_exponents)
end
function kz_slopes(regime::Symbol; gravity = 196133//20000, surface_tension = 91//1250, density = 1000)
    regime in (:gravity_direct, :gravity_inverse, :capillary_direct) ||
        throw(ArgumentError("regime is :gravity_direct, :gravity_inverse or :capillary_direct"))
    T = float(promote_type(typeof(gravity), typeof(surface_tension), typeof(density)))
    g = positive(T, "gravity", gravity)
    a = positive(T, "surface_tension", surface_tension)/positive(T, "density", density)
    capillary = regime === :capillary_direct
    inverse = regime === :gravity_inverse
    law = kz_slopes(; N = capillary ? 3 : 4, b = capillary ? 3//2 : 1//2,
                    cascade = inverse ? :inverse : :direct)
    parameter = capillary ? a : g
    parameter_exponents = map(x -> x/2, law.a_exponents)
    C0 = inverse ? nothing : capillary ? T(697//100) : T(11//4)
    return (; regime, law..., parameter, parameter_exponents, C0,
            breaking_flux = exp((3*(log(g) + log(a)))/4),
            crossover_wavenumber = exp((log(g) - log(a))/2))
end

# The diagnostic laws accept one abscissa or a vector with the same units.
function spectral_axis(x, variable)
    variable in (:frequency, :wavenumber) ||
        throw(ArgumentError("variable is :frequency or :wavenumber"))
    return record(x isa Real ? [x] : x; name = string(variable))
end

"""
    phillips_spectrum(x; variable = :frequency, α = 0.0081, gravity = 9.80665)

Evaluate the saturated gravity-wave elevation spectrum of
[Phillips (1958)](@cite:Phillips1958), equation (5), at positive angular
frequencies or wavenumbers. The frequency law `α g² ω^(−5)` becomes
`(α/2) k^(−3)` per unit radial wavenumber by `ω = √(gk)` and conservation
of variance. The adjustable `α` defaults to the value for a fully developed
sea in [Holthuijsen (2007)](@cite:Holthuijsen2007), page 162. Return
`values`, the power-law `exponent` and `α`, preserving scalar input.

```jldoctest
julia> using WaveTurbulence

julia> p = phillips_spectrum([1, 2]; variable = :wavenumber);

julia> p.exponent, p.values[1]/p.values[2]
(-3, 8.0)
```
"""
function phillips_spectrum(x; variable = :frequency, α = 81//10000, gravity = 196133//20000)
    v = spectral_axis(x, variable)
    T = eltype(v)
    all(>(0), v) || throw(ArgumentError("give strictly positive values of $variable"))
    coefficient, g = positive(T, "α", α), positive(T, "gravity", gravity)
    exponent = variable === :frequency ? -5 : -3
    values = if variable === :frequency
        lc, lg = log(coefficient), log(g)
        map(v) do y
            val = (coefficient*g^2)/y^5
            isfinite(val) && val > 0 ? val : exp(lc + 2lg - 5*log(y))
        end
    else
        lc = log(coefficient/2)
        map(v) do y
            val = (coefficient/2)/y^3
            isfinite(val) && val > 0 ? val : exp(lc - 3*log(y))
        end
    end
    return (; values = x isa Real ? only(values) : values, exponent, α = coefficient)
end

"""
    thermal_equilibrium(x; temperature = 1, chemical_potential = 0, mode = :action,
                        surface_tension = 0.0728, variable = :frequency, dispersion = ω_lin)

Evaluate the Rayleigh–Jeans law for a scalar or vector. Take `temperature`
in energy units, including the Boltzmann factor. The action per mode is
`T/(ω + μ)` with positive denominator and no mean drift. For wavenumbers
`dispersion` supplies the angular frequency. The mode `:energy` gives the
equipartition value `T`. See [Nazarenko (2011)](@cite:Nazarenko2011),
equation (9.3), and [Zakharov et al. (1992)](@cite:Zakharov1992),
equation (2.2.12b).

For `:capillary` the elevation benchmarks are `T/(2πσk)` per radial
wavenumber and `2T/(3σω)` for angular frequency, as quoted separately by
[Falcon and Mordant (2022)](@cite:Falcon2022), section 4.3. Their
normalisations differ by a factor of `2π` after the change of variables
`ω ∝ k^(3/2)`. Compare slopes or use one convention consistently.
The field `values` follows the shape of the input.

```jldoctest
julia> using WaveTurbulence

julia> thermal_equilibrium([1, 3]; temperature = 2, chemical_potential = 1).values == [1, 0.5]
true
```
"""
function thermal_equilibrium(x; temperature = 1, chemical_potential = 0, mode = :action,
                             surface_tension = 91//1250, variable = :frequency, dispersion = ω_lin)
    v = spectral_axis(x, variable)
    T = eltype(v)
    all(>=(0), v) || throw(ArgumentError("give nonnegative values of $variable"))
    θ = positive(T, "temperature", temperature)
    mode in (:action, :energy, :capillary) ||
        throw(ArgumentError("mode is :action, :energy or :capillary"))
    if mode === :action
        chemical_potential isa Real && isfinite(T(chemical_potential)) ||
            throw(ArgumentError("chemical_potential must be finite"))
        μ = T(chemical_potential)
        if variable === :wavenumber
            v = dispersion === ω_lin ? [ω_lin(k; surface_tension) for k in v] :
                [frequency_at(dispersion, k) for k in v]
        end
        # Scale ω and μ before adding so θ/(ω + μ) stays finite at 1e308.
        values = map(v) do ωi
            s = max(abs(ωi), abs(μ))
            iszero(s) && throw(ArgumentError("ω + chemical_potential must be strictly positive"))
            den = ωi/s + μ/s
            den > 0 || throw(ArgumentError("ω + chemical_potential must be strictly positive"))
            (θ/s)/den
        end
    elseif mode === :energy
        values = fill(θ, size(v))
    else
        all(>(0), v) || throw(ArgumentError("capillary equilibrium requires strictly positive $variable"))
        σ = positive(T, "surface_tension", surface_tension)
        lfac = variable === :frequency ? log(2θ) - log(3σ) : log(θ) - log(2T(π)) - log(σ)
        values = [exp(lfac - log(y)) for y in v]
    end
    return (; values = x isa Real ? only(values) : values, mode, variable, temperature = θ)
end

function first_breakdown(k, ratio)
    order = sortperm(k)
    for (j, i) in enumerate(order)
        ratio[i] == 1 && return k[i]
        j == 1 && continue
        l = order[j-1]
        if (ratio[l] < 1) != (ratio[i] < 1)
            return k[l] + (k[i] - k[l])*((1 - ratio[l])/(ratio[i] - ratio[l]))
        end
    end
    return nothing
end

"""
    nonlinearity_ratio(k; broadening = nothing, energy_flux = nothing,
                       action_flux = nothing, spectrum = nothing, regime = :gravity,
                       dispersion = ω_lin, gravity = 9.80665, surface_tension = 0.0728,
                       density = 1000, depth = Inf)

Estimate the strength of interactions at positive angular wavenumbers.
Give exactly one source. The angular `broadening` gives `δω/ω` with the
same dispersion options as [`turbulence_timescales`](@ref). The elevation
`spectrum` gives the steepness `√(k³ S_k)`, a distinct proxy for weakness.
Either input can be a scalar, a function or a vector. A spectrum with
`wavenumbers` and `density` may also be passed on the same grid.

For a direct energy flux `P`, the pure gravity and capillary predictions
are `P^(2/3) k/g` and `P^(1/2) (kσ/ρ)^(−3/4)`. For inverse gravity action
flux `Q` the prediction is `(Q/g)^(2/3) k^(4/3)`. See
[Falcon and Mordant (2022)](@cite:Falcon2022), sections 2 and 5.1.
The vector `weak` tests `ratio < 1`. The `breakdown_wavenumber` solves
`ratio = 1` analytically for a flux or by linear interpolation at the
first measured crossing in increasing wavenumber. Without a measured
crossing it is `nothing`.

```jldoctest
julia> using WaveTurbulence

julia> r = nonlinearity_ratio([1, 2, 3]; energy_flux = 1, gravity = 2);

julia> r.breakdown_wavenumber, r.weak == [true, false, false]
(2.0, true)
```
"""
function nonlinearity_ratio(k; broadening = nothing, energy_flux = nothing, action_flux = nothing,
                            spectrum = nothing, regime = :gravity, dispersion = ω_lin,
                            gravity = 196133//20000, surface_tension = 91//1250, density = 1000, depth = Inf)
    count(!isnothing, (broadening, energy_flux, action_flux, spectrum)) == 1 ||
        throw(ArgumentError("give exactly one of broadening, energy_flux, action_flux or spectrum"))
    q = wave_scales(k)
    T, n = eltype(q), length(q)
    g, a, d = water_parameters(T, gravity, surface_tension, density, depth)
    ratio = similar(q)
    if !isnothing(energy_flux) || !isnothing(action_flux)
        law = flux_law(regime, energy_flux, action_flux, g, a)
        breakdown = law.breakdown
        lbr = law.log_breakdown
        direct_br = isfinite(breakdown) && breakdown > 0
        for (i, x) in enumerate(q)
            val = if direct_br
                y = x/breakdown
                law.kind === :gravity ? y : law.kind === :inverse ? y^(T(4)/3) : y^(-T(3)/4)
            else
                T(NaN)
            end
            if isfinite(val) && val > 0
                ratio[i] = val
            else
                ly = log(x) - lbr
                ratio[i] = law.kind === :gravity ? exp(ly) :
                    law.kind === :inverse ? exp((4ly)/3) : exp((-3ly)/4)
            end
        end
    else
        if spectrum isa NamedTuple
            haskey(spectrum, :wavenumbers) && haskey(spectrum, :density) && spectrum.wavenumbers == q ||
                throw(ArgumentError("give a spectrum on the same wavenumber grid"))
            spectrum = spectrum.density
        end
        for (i, x) in enumerate(q)
            if isnothing(spectrum)
                width = nonnegative(T, "broadening", local_scale(broadening, "broadening", x, i, n))
                if dispersion === ω_lin
                    lω = log_water_frequency(x, g, a, d)
                    ratio[i] = iszero(width) ? zero(T) : exp(log(width) - lω)
                else
                    ω = positive(T, "dispersion", frequency_at(dispersion, x))
                    ratio[i] = width/ω
                end
            else
                power = nonnegative(T, "spectrum", local_scale(spectrum, "spectrum", x, i, n))
                ratio[i] = iszero(power) ? zero(T) : exp((3*log(x) + log(power))/2)
            end
        end
        breakdown = first_breakdown(q, ratio)
    end
    return (; wavenumbers = q, ratio, weak = ratio .< 1, breakdown_wavenumber = breakdown)
end
