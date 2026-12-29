# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function nonnegative(::Type{T}, name, value) where T
    value isa Real && isfinite(value) && value >= 0 && isfinite(T(value)) ||
        throw(ArgumentError("$name must be finite and nonnegative (got $value)"))
    return T(value)
end

# The physical constants are given as ratios to retain the digits of the data.
function water_parameters(T, gravity, surface_tension, density, depth)
    g = nonnegative(T, "gravity", gravity)
    a = nonnegative(T, "surface_tension", surface_tension)/positive(T, "density", density)
    g + a > 0 || throw(ArgumentError("give positive gravity or surface tension"))
    d = depth == Inf ? T(Inf) : positive(T, "depth", depth)
    return g, a, d
end

function ω_lin(k; gravity = 196133//20000, surface_tension = 91//1250, density = 1000, depth = Inf)
    T = float(typeof(k))
    g, a, d = water_parameters(T, gravity, surface_tension, density, depth)
    return water_frequency(abs(T(k)), g, a, d)
end

# Log-domain gravity-capillary angular frequency so extreme k (1e-150 or 1e150) never overflows k^3.
function log_water_frequency(k::T, g::T, a::T, d::T) where T
    iszero(k) && return -T(Inf)
    lk = log(k)
    th = isinf(d) ? one(T) : (kd = k*d; isinf(kd) ? one(T) : tanh(kd))
    lth = log(th)
    if iszero(g)
        return (log(a) + 3lk + lth)/2
    elseif iszero(a)
        return (log(g) + lk + lth)/2
    else
        lg = log(g) + lk
        la = log(a) + 3lk
        m = max(lg, la)
        return (m + log(exp(lg - m) + exp(la - m)) + lth)/2
    end
end

function water_frequency(k::T, g::T, a::T, d::T) where T
    iszero(k) && return zero(T)
    return exp(log_water_frequency(k, g, a, d))
end

# Logarithmic differentiation gives k c_g / ω without overflowing a k².
function log_water_group_speed(k::T, lω::T, g::T, a::T, d::T) where T
    x = 2k*d
    correction = isinf(x) ? zero(T) : iszero(x) ? one(T) : x/sinh(x)
    cap_share = iszero(g) ? one(T) : iszero(a) ? zero(T) : begin
        diff = log(g) - log(a) - 2log(k)
        diff > 80 ? zero(T) : diff < -80 ? one(T) : inv(one(T) + exp(diff))
    end
    return lω - log(T(2)) - log(k) + log(one(T) + 2cap_share + correction)
end

water_group_speed(k::T, ω::T, g::T, a::T, d::T) where T =
    iszero(k) ? zero(T) : exp(log_water_group_speed(k, log(ω), g, a, d))

function frequency_at(dispersion, k::T) where T
    applicable(dispersion, k) || throw(ArgumentError("give dispersion as a function of the wavenumber"))
    return nonnegative(T, "dispersion at $k", dispersion(k))
end

# A scale may be constant, tabulated on the wavenumber grid, or a function.
function local_scale(value, name, k, i, n)
    if value isa AbstractVector
        length(value) == n || throw(ArgumentError("give one $name for each wavenumber"))
        return value[i]
    end
    return applicable(value, k) ? value(k) : value
end

function fourier_spacing(x::Vector{T}, name) where T
    length(x) == 1 && return one(T)
    # Use first adjacent step so symmetric extreme grids like [-1e308, 0, 1e308] do not overflow last − first.
    step = x[2] - x[1]
    tolerance = 8eps(T)*largest(x)
    isfinite(step) && step > 0 && all(j -> x[j+1] > x[j] && abs((x[j+1] - x[j]) - step) <= tolerance, 1:length(x)-1) ||
        throw(ArgumentError("give increasing, equally spaced $name"))
    return step
end

function dispersion_data(s, dispersion)
    s isa NamedTuple && all(name -> haskey(s, name), (:wavenumbers, :frequencies, :density)) ||
        throw(ArgumentError("give a space-time spectrum with wavenumbers, frequencies and density"))
    k = record(s.wavenumbers; name = "wavenumbers")
    ω = record(s.frequencies; name = "frequencies")
    S = s.density
    S isa AbstractMatrix{<:Real} && size(S) == (length(k), length(ω)) ||
        throw(ArgumentError("give the density with one row per wavenumber and one column per frequency"))
    all(x -> isfinite(x) && x >= 0, S) ||
        throw(ArgumentError("the spectral density must be finite and nonnegative"))
    T = promote_type(eltype(k), eltype(ω), float(eltype(S)))
    k, ω = T.(k), T.(ω)
    Δω = fourier_spacing(ω, "frequencies")
    linear = [frequency_at(dispersion, abs(q)) for q in k]
    return (; k, ω, S = S isa Matrix{T} ? S : T.(S), Δω, linear)
end

function ridge_band(data, window, i)
    (; k, ω, linear) = data
    isnothing(window) && return eachindex(ω)
    h = local_scale(window, "window", abs(k[i]), i, length(k))
    if h isa Tuple && length(h) == 2
        lo, hi = h
        lo isa Real && hi isa Real && lo <= hi ||
            throw(ArgumentError("give the window as an ordered frequency interval"))
    else
        width = nonnegative(eltype(ω), "window", h)
        lo, hi = linear[i] - width, linear[i] + width
    end
    return searchsortedfirst(ω, lo):searchsortedlast(ω, hi)
end

# Work in units of the maximum to avoid overflowing even for tall peaks; test raw positivity for logs.
function ridge_peak(ω, row, band, method, minimum_power)
    T = eltype(ω)
    isempty(band) && return 0, T(NaN), zero(T)
    j = first(band) - 1 + argmax(view(row, band))
    power = row[j]
    (iszero(power) || power < minimum_power) && return 0, T(NaN), power
    if method === :bin || j == first(band) || j == last(band)
        return j, ω[j], power
    end
    step_avg = (ω[j] - ω[j-1])/2 + (ω[j+1] - ω[j])/2
    if method === :centroid
        a, b = row[j-1]/power, row[j+1]/power
        offset = (b - a)/(a + 1 + b)
    else
        logarithms = method === :logparabolic && row[j-1] > 0 && row[j+1] > 0
        if logarithms
            lp = log(power)
            left, right = log(row[j-1]) - lp, log(row[j+1]) - lp
        else
            left, right = row[j-1]/power - 1, row[j+1]/power - 1
        end
        curvature = left + right
        iszero(curvature) && return j, ω[j], power
        offset = (left - right)/(2curvature)
        height = -curvature*offset^2/2
        power = logarithms ? exp(log(power) + height) : power*(1 + height)
    end
    return j, ω[j] + offset*step_avg, power
end

"""
    dispersion_ridge(s; dispersion = ω_lin, window = nothing, method = :parabolic,
                     min_power = 0)

Locate the spectral peak in each row of [`space_time_spectrum`](@ref) or
[`space_time_spectrum_2d`](@ref). The default curve is the deep-water
gravity-capillary dispersion relation of [Herbert et al. (2010)](@cite:Herbert2010)
and [Falcon and Mordant (2022)](@cite:Falcon2022). Supply `dispersion(k)`
for another law, for example `k -> sqrt(9.81k*tanh(2k))` in two metres of
water. The argument is always the wavenumber magnitude.

Search the whole row, a fixed interval `window = (lo, hi)`, or within an
angular half-width of the linear frequency. A half-width can be a number,
a vector or a function of `|k|`. Choose the highest `:bin`, a three-point
`:centroid`, or a three-point fit to power (`:parabolic`) or its logarithm
(`:logparabolic`, falling back to power beside zeros). At either edge use
the bin itself. The field `peak_density` gives the fitted height or the
largest sample for a centroid. A row without power reaching `min_power`
gives `NaN` for `peak` and `shift = peak − linear`. A zero linear frequency
also leaves `relative_shift` undefined.

```jldoctest
julia> using WaveTurbulence

julia> s = (wavenumbers = [1.0], frequencies = 1:3, density = [1 4 1]);

julia> only(dispersion_ridge(s; dispersion = k -> 1.5k).shift)
0.5
```
"""
function dispersion_ridge(s; dispersion = ω_lin, window = nothing, method = :parabolic, min_power = 0)
    method in (:bin, :parabolic, :logparabolic, :centroid) ||
        throw(ArgumentError("method is :bin, :parabolic, :logparabolic or :centroid"))
    data = dispersion_data(s, dispersion)
    (; k, ω, S, linear) = data
    T = eltype(ω)
    cutoff = nonnegative(T, "min_power", min_power)
    peak, peak_density = similar(k), similar(k)
    for i in eachindex(k)
        band = ridge_band(data, window, i)
        _, peak[i], peak_density[i] = ridge_peak(ω, view(S, i, :), band, method, cutoff)
    end
    shift = peak .- linear
    relative_shift = [iszero(linear[i]) ? T(NaN) : shift[i]/linear[i] for i in eachindex(k)]
    return (; wavenumbers = k, peak, linear, shift, relative_shift, peak_density)
end

# Follow the connected peak to its first half-height crossing on each side in normalised units.
function half_crossing(ω, row, band, j, direction)
    T = eltype(ω)
    peak = row[j]
    half = T(1)/2
    r_prev = one(T)
    while j + direction in band
        l = j + direction
        r_curr = row[l]/peak
        if r_curr <= half
            return ω[j] + (ω[l] - ω[j])*((r_prev - half)/(r_prev - r_curr))
        end
        j, r_prev = l, r_curr
    end
    return T(NaN)
end

"""
    spectral_broadening(s; dispersion = ω_lin, method = :fwhm, window = nothing,
                        nyquist = get(s, :nyquist, false))

Measure the angular frequency width around the parabolic ridge of
[`dispersion_ridge`](@ref), using the same search window and dispersion
law. The full width `:fwhm` interpolates the two nearest crossings of
half the largest sampled power. A missing crossing gives `NaN`. The
alternative `:rms` takes the square root of the power-weighted second
moment about the refined `center` over the selected band, giving the top
frequency bin half weight when `nyquist = true` (read automatically from
`s.nyquist` when present).

As a fixed-wavenumber frequency-domain analogue of the fixed-frequency
spatial scans in [Herbert et al. (2010)](@cite:Herbert2010) and section 5.1
of [Falcon and Mordant (2022)](@cite:Falcon2022), `nonlinear_time = 1/width`
is a scale estimate. The taper, finite observation time and damping can
also broaden the peak. A zero width gives infinite time.

```jldoctest
julia> using WaveTurbulence

julia> s = (wavenumbers = [2], frequencies = 1:5, density = [0 2 4 2 0]);

julia> only(spectral_broadening(s).nonlinear_time)
0.5
```
"""
function spectral_broadening(s; dispersion = ω_lin, method = :fwhm, window = nothing,
                             nyquist = get(s, :nyquist, false))
    method in (:fwhm, :rms) || throw(ArgumentError("method is :fwhm or :rms"))
    nyquist isa Bool || throw(ArgumentError("nyquist must be true or false"))
    data = dispersion_data(s, dispersion)
    (; k, ω, S) = data
    T = eltype(k)
    width, center = fill(T(NaN), length(k)), similar(k)
    for i in eachindex(k)
        band, row = ridge_band(data, window, i), view(S, i, :)
        j, center[i], _ = ridge_peak(ω, row, band, :parabolic, zero(T))
        j == 0 && continue
        if method === :fwhm
            width[i] = half_crossing(ω, row, band, j, 1) - half_crossing(ω, row, band, j, -1)
        else
            p = row[band] ./ row[j]
            nyquist && last(band) == length(ω) && (p[end] /= 2)
            # Scale frequency offsets before squaring so extreme grids (1e160 or 1e-170) never overflow/underflow.
            dω = ω[band] .- center[i]
            scale = largest(dω)
            width[i] = scale*sqrt(sum(p .* abs2.(dω ./ scale))/sum(p))
        end
    end
    return (; wavenumbers = k, width, center, nonlinear_time = inv.(width))
end

"""
    bound_free_split(s; dispersion = ω_lin, width = nothing, harmonics = 2:3,
                     carrier = nothing, nyquist = get(s, :nyquist, false))

Integrate a space-time spectrum in three disjoint regions. Give a half-width
in angular frequency units as a number, vector or function of `|k|`. The
default is one frequency step. The free band around `dispersion(abs(k))`
takes precedence, then the union of the harmonic bands centred on
`n*dispersion(abs(k)/n)`, then the residual. A signed carrier speed replaces
all harmonics by the line `ω = carrier*k`. These branches follow
[Herbert et al. (2010)](@cite:Herbert2010) and section 8 of
[Falcon and Mordant (2022)](@cite:Falcon2022).

The fields `free`, `bound` and `residual` give integrated powers in the
units of the input spectrum. Their shares are in `fractions`. The vectors
in `per_wavenumber` include both cell widths and sum to the totals.
A singleton axis has unit spacing unless `s.Δk` specifies a shell width.
Both [`space_time_spectrum`](@ref) and [`space_time_spectrum_2d`](@ref)
report the `nyquist` flag automatically so even-segment real spectra give
their top frequency bin half weight. Zero total power has no fractions.

```jldoctest
julia> using WaveTurbulence

julia> s = (wavenumbers = [1], frequencies = 1:3, density = [2 1 1]);

julia> bound_free_split(s; dispersion = identity, width = 0, carrier = 2).fractions
(free = 0.5, bound = 0.25, residual = 0.25)
```
"""
function bound_free_split(s; dispersion = ω_lin, width = nothing, harmonics = 2:3,
                          carrier = nothing, nyquist = get(s, :nyquist, false))
    (; k, ω, S, Δω, linear) = dispersion_data(s, dispersion)
    T = eltype(k)
    Δk = haskey(s, :Δk) ? positive(T, "Δk", s.Δk) : fourier_spacing(k, "wavenumbers")
    nyquist isa Bool || throw(ArgumentError("nyquist must be true or false"))
    isnothing(carrier) || (carrier isa Real && isfinite(T(carrier))) ||
        throw(ArgumentError("give a finite carrier speed"))
    orders = isnothing(carrier) ? [whole("harmonic order", n, 2) for n in harmonics] : Int[]
    f_raw, b_raw, r_raw = zeros(T, length(k)), zeros(T, length(k)), zeros(T, length(k))
    S_max = maximum(S)
    S_max > 0 || throw(ArgumentError("the total spectral power must be positive and finite"))
    for i in eachindex(k)
        q = abs(k[i])
        h = isnothing(width) ? Δω : nonnegative(T, "width", local_scale(width, "width", q, i, length(k)))
        branches = isnothing(carrier) ? [n*frequency_at(dispersion, q/n) for n in orders] : T[carrier*k[i]]
        for j in eachindex(ω)
            cell = S[i, j]/S_max
            nyquist && j == lastindex(ω) && (cell /= 2)
            if abs(ω[j] - linear[i]) <= h
                f_raw[i] += cell
            elseif any(a -> abs(ω[j] - a) <= h, branches)
                b_raw[i] += cell
            else
                r_raw[i] += cell
            end
        end
    end
    W = promote_type(T, Float64)
    cell_mult = S_max*Δω*Δk
    direct_cell = isfinite(cell_mult) && cell_mult > 0
    log_cell = log(W(S_max)) + log(W(Δω)) + log(W(Δk))
    scale_cell(x) = iszero(x) ? zero(T) :
        (direct_cell && isfinite(x*cell_mult) && x*cell_mult > 0 ? x*cell_mult : T(exp(log(W(x)) + log_cell)))
    f, b, r = scale_cell.(f_raw), scale_cell.(b_raw), scale_cell.(r_raw)
    raw_f, raw_b, raw_r = sum(f_raw), sum(b_raw), sum(r_raw)
    raw_total = raw_f + raw_b + raw_r
    free, bound, residual = scale_cell(raw_f), scale_cell(raw_b), scale_cell(raw_r)
    total = free + bound + residual
    isfinite(total) && total > 0 || throw(ArgumentError("the total spectral power must be positive and finite"))
    # Form all three ratios directly so tiny representable shares survive, correcting only the largest
    # for rounding so sum(fractions) == 1 exactly.
    ff, bf, rf = T(raw_f/raw_total), T(raw_b/raw_total), T(raw_r/raw_total)
    if ff >= bf && ff >= rf
        ff = one(T) - (bf + rf)
    elseif bf >= ff && bf >= rf
        bf = one(T) - (ff + rf)
    else
        rf = one(T) - (ff + bf)
    end
    fractions = (; free = ff, bound = bf, residual = rf)
    per_wavenumber = (; free = f, bound = b, residual = r)
    return (; wavenumbers = k, free, bound, residual, fractions, per_wavenumber)
end

# Both diagnostics use the same three pure power laws. Keep log-scale breakdown to avoid intermediate overflow.
function flux_law(regime, energy_flux, action_flux, g::T, a) where T
    regime in (:gravity, :gravity_direct, :gravity_inverse, :inverse, :capillary, :capillary_direct) ||
        throw(ArgumentError("give a gravity, inverse gravity or capillary regime"))
    if !isnothing(action_flux)
        regime in (:gravity, :gravity_inverse, :inverse) ||
            throw(ArgumentError("an action_flux requires an inverse gravity cascade"))
        g > 0 || throw(ArgumentError("an inverse cascade requires positive gravity"))
        Q = positive(T, "action_flux", action_flux)
        lbr = (log(g) - log(Q))/2
        br = sqrt(g/Q)
        breakdown = isfinite(br) && br > 0 ? br : exp(lbr)
        return (; kind = :inverse, flux = Q, log_breakdown = lbr, breakdown)
    end
    regime in (:gravity_inverse, :inverse) &&
        throw(ArgumentError("an inverse cascade requires action_flux"))
    P = positive(T, "energy_flux", energy_flux)
    if regime in (:capillary, :capillary_direct)
        a > 0 || throw(ArgumentError("capillary waves require positive surface_tension"))
        lbr = (2*log(P))/3 - log(a)
        br = cbrt(P)^2/a
        breakdown = isfinite(br) && br > 0 ? br : exp(lbr)
        return (; kind = :capillary, flux = P, log_breakdown = lbr, breakdown)
    end
    g > 0 || throw(ArgumentError("a gravity cascade requires positive gravity"))
    lbr = log(g) - (2*log(P))/3
    br = g/cbrt(P)^2
    breakdown = isfinite(br) && br > 0 ? br : exp(lbr)
    return (; kind = :gravity, flux = P, log_breakdown = lbr, breakdown)
end

function log_kinetic_time(k::T, law, g::T, a::T) where T
    (; kind, flux) = law
    lk, lf = log(k), log(flux)
    kind === :gravity && return (log(g) - 3lk)/2 - (2lf)/3
    kind === :capillary && return (log(a) - 3lk)/4 - lf/2
    return (log(g) + lk)/6 - (2lf)/3 - 2lk
end
kinetic_time(k::T, law, g, a) where T = exp(log_kinetic_time(k, law, g, a))

function wave_scales(k)
    v = record(k isa Real ? [k] : k; name = "wavenumbers")
    all(>(0), v) || throw(ArgumentError("give strictly positive wavenumbers"))
    return v
end

function time_regime(strength, loss, spacing)
    (isnan(strength) || isnan(loss) || isnan(spacing)) &&
        throw(ArgumentError("timescale ratios are undefined for the supplied parameters"))
    strength >= 1 && return :strongly_nonlinear
    loss >= 1 && return :dissipative
    spacing > 2 && return :discrete
    spacing >= 1//2 && return :mesoscopic
    return :kinetic
end

"""
    turbulence_timescales(k; dispersion = ω_lin, nonlinear_time = nothing,
                          broadening = nothing, energy_flux = nothing, action_flux = nothing,
                          viscosity = 1e-6, surface_film = false, box_length = nothing,
                          gravity = 9.80665, surface_tension = 0.0728, density = 1000,
                          depth = Inf, regime = :gravity)

Compare wave periods divided by `2π`, interaction times, damping times and
mode spacing for positive angular wavenumbers. Give a scalar or vector in
inverse metres. The returned vectors use SI units. Give exactly one estimate
of the interaction time. Supply `nonlinear_time` or the angular `broadening`
as a scalar, a vector or a function of `k`. Alternatively give a positive
`energy_flux` for `:gravity` or `:capillary`, or `action_flux` for the inverse
gravity cascade. The flux estimates use the pure deep-water scalings of
[Falcon and Mordant (2022)](@cite:Falcon2022), section 5.1, with unit
prefactors even when another linear law is supplied.

The gravity-capillary law of [Holthuijsen (2007)](@cite:Holthuijsen2007),
equation (5.4.40), includes `tanh(k*depth)` in the squared frequency.
The default uses its exact group velocity. A custom
`dispersion(k)` is differentiated by centred differences. The bulk damping
time is `1/(2νk²)`. An inextensible surface film gives `2√2/(k√(νω))`.
The discreteness time is `box_length/(π|c_g|)` for a closed reflecting
basin of side `box_length` (a periodic domain has spacing `2π/box_length`,
giving half that time), and infinite without a box. The mesoscopic band
`1/2 ⩽ τ_NL/(2 τ_disc) ⩽ 2` is a factor-of-two library convention.
For the physical comparisons see sections 5.2 and 5.3 of the same review
and [Pan and Yue (2017)](@cite:Pan2017).

The ratios are `linear_time/nonlinear_time`, `nonlinear_time/dissipation_time`
and `nonlinear_time/(2discreteness_time)`. A first or second ratio reaching
unity flags strong nonlinearity or dissipation, in that order. For the
third ratio the label `:mesoscopic` uses an indicative factor of two around
unity. Smaller values give `:kinetic` and larger ones `:discrete`. Inspect
the ratios themselves to judge whether the scales are well separated.

```jldoctest
julia> using WaveTurbulence

julia> t = turbulence_timescales([1, 4]; gravity = 1, surface_tension = 0, broadening = 0.1);

julia> t.linear_time == [1, 0.5], all(==(:kinetic), t.regime)
(true, true)
```
"""
function turbulence_timescales(k; dispersion = ω_lin, nonlinear_time = nothing, broadening = nothing,
                               energy_flux = nothing, action_flux = nothing, viscosity = 1//1000000,
                               surface_film = false, box_length = nothing, gravity = 196133//20000,
                               surface_tension = 91//1250, density = 1000, depth = Inf, regime = :gravity)
    count(!isnothing, (nonlinear_time, broadening, energy_flux, action_flux)) == 1 ||
        throw(ArgumentError("give exactly one of nonlinear_time, broadening, energy_flux or action_flux"))
    q = wave_scales(k)
    T, n = eltype(q), length(q)
    g, a, d = water_parameters(T, gravity, surface_tension, density, depth)
    ν = nonnegative(T, "viscosity", viscosity)
    L = isnothing(box_length) ? T(Inf) : positive(T, "box_length", box_length)
    surface_film isa Bool || throw(ArgumentError("surface_film must be true or false"))
    law = isnothing(energy_flux) && isnothing(action_flux) ? nothing :
        flux_law(regime, energy_flux, action_flux, g, a)
    ω, speed, interaction = similar(q), similar(q), similar(q)
    linear, damping, spacing = similar(q), similar(q), similar(q)
    strength, loss, resolution = similar(q), similar(q), similar(q)
    for (i, x) in enumerate(q)
        if dispersion === ω_lin
            lω = log_water_frequency(x, g, a, d)
            ω[i] = exp(lω)
            lcg = log_water_group_speed(x, lω, g, a, d)
            speed[i] = exp(lcg)
        else
            ω[i] = positive(T, "dispersion", frequency_at(dispersion, x))
            lω = log(ω[i])
            h = cbrt(eps(T))*x
            speed[i] = (frequency_at(dispersion, x+h) - frequency_at(dispersion, x-h))/(2h)
            lcg = iszero(speed[i]) ? -T(Inf) : log(abs(speed[i]))
        end
        l_lin = -lω
        linear[i] = exp(l_lin)
        if !isnothing(law)
            l_int = log_kinetic_time(x, law, g, a)
            interaction[i] = exp(l_int)
        elseif !isnothing(broadening)
            width = nonnegative(T, "broadening", local_scale(broadening, "broadening", x, i, n))
            l_int = iszero(width) ? T(Inf) : -log(width)
            interaction[i] = iszero(width) ? T(Inf) : inv(width)
        else
            time = local_scale(nonlinear_time, "nonlinear_time", x, i, n)
            interaction[i] = time == Inf ? T(Inf) : positive(T, "nonlinear_time", time)
            l_int = isinf(interaction[i]) ? T(Inf) : log(interaction[i])
        end
        if iszero(ν)
            l_damp = T(Inf)
            damping[i] = T(Inf)
        elseif surface_film
            l_damp = (3*log(T(2)))/2 - log(x) - (log(ν) + lω)/2
            damping[i] = exp(l_damp)
        else
            l_damp = -log(T(2)) - log(ν) - 2*log(x)
            damping[i] = exp(l_damp)
        end
        if isinf(L) || isinf(lcg)
            l_sp = T(Inf)
            spacing[i] = T(Inf)
        else
            l_sp = log(L) - log(T(π)) - lcg
            spacing[i] = exp(l_sp)
        end
        strength[i] = isinf(l_int) ? zero(T) : exp(l_lin - l_int)
        loss[i] = isinf(l_damp) ? zero(T) : isinf(l_int) ? T(Inf) : exp(l_int - l_damp)
        resolution[i] = isinf(l_sp) ? zero(T) : isinf(l_int) ? T(Inf) : exp(l_int - log(T(2)) - l_sp)
    end
    ratios = (; linear_nonlinear = strength, nonlinear_dissipation = loss, nonlinear_discreteness = resolution)
    return (; wavenumbers = q, frequencies = ω, group_velocity = speed, linear_time = linear,
            nonlinear_time = interaction, dissipation_time = damping, discreteness_time = spacing,
            ratios, regime = time_regime.(strength, loss, resolution))
end
