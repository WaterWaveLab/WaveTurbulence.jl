# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Place signed wavenumbers in transform order. The first point is the origin.
function spatial_modes(field, lengths; temporal = false)
    field isa AbstractArray{<:Number} && ndims(field) in (2, 3) ||
        throw(ArgumentError("give a field of size (nx, ny) or (nx, ny, nt)"))
    nx, ny, nt = size(field, 1), size(field, 2), size(field, 3)
    nx >= 2 && ny >= 2 && nt >= 1 ||
        throw(ArgumentError("give at least two points along each axis and one snapshot"))
    temporal && nt < 4 && throw(ArgumentError("give at least four snapshots for a space-time spectrum"))
    T = real(float(eltype(field)))
    transforms(T)
    if isnothing(lengths)
        dx = dy = one(T)
    else
        lengths isa Tuple && length(lengths) == 2 || throw(ArgumentError("give length as a pair (Lx, Ly)"))
        dx, dy = 2T(π)/positive(T, "Lx", lengths[1]), 2T(π)/positive(T, "Ly", lengths[2])
        min(dx, dy) > 0 && isfinite(hypot(dx*(nx÷2), dy*(ny÷2))) ||
            throw(ArgumentError("length gives unrepresentable wavenumbers in $T"))
    end
    u = collect(float(eltype(field)), reshape(field, nx, ny, nt))
    all(isfinite, u) || throw(ArgumentError("NaN or Inf stands in the field: cut the gaps out or fill them first"))
    real_field = eltype(u) <: Real
    # Keep per-snapshot scales for non-temporal calls so one huge snapshot cannot underflow a separate small shell.
    if temporal
        pre = safe_anchor_scale(u)
        isone(pre) || (u ./= pre)
        if real_field
            records = reshape(u, nx*ny, nt)
            foreach(remove_offset!, eachrow(records))
        end
        unit = largest(u)
        u ./= unit
        modes = reshape(fft(complex(u), (1, 2)), nx*ny, nt)
        modes ./= T(nx)*ny
        units = fill(pre*unit, nt)
    else
        modes = Matrix{Complex{T}}(undef, nx*ny, nt)
        units = Vector{T}(undef, nt)
        for r in 1:nt
            slice = @view u[:, :, r]
            pre = safe_anchor_scale(slice)
            s = isone(pre) ? copy(slice) : slice ./ pre
            real_field && remove_offset!(s)
            u_r = largest(s)
            modes[:, r] .= vec(fft(complex(s ./ u_r), (1, 2))) ./ (T(nx)*ny)
            units[r] = pre*u_r
        end
        unit = maximum(units)
        pre = one(T)
    end
    x, row = signed(nx)
    y, col = signed(ny)
    kx, ky = Vector{T}(undef, nx), Vector{T}(undef, ny)
    kx[row], ky[col] = dx .* x, dy .* y
    wave = vec(complex.(kx, transpose(ky)))
    return (; modes, units, unit, pre, real_field, wave, radius = abs.(wave), step = max(dx, dy))
end

# Default annuli are centred at multiples of the coarser mesh spacing.
# Explicit edges cover the entire grid, including the last corner.
function radial_shells(data, bins; omit_origin)
    (; radius, step) = data
    T = eltype(radius)
    if isnothing(bins)
        shell = [1 + floor(Int, r/step + T(0.5)) for r in radius]
        first_bin = omit_origin ? minimum(@view shell[2:end]) : 1
        wavenumbers = (first_bin-1:maximum(shell)-1) .* step
        shell .-= first_bin - 1
    else
        if bins isa Integer
            count = whole("bins", bins)
            step = maximum(radius)/count
        else
            edges = T.(record(bins, 2; name = "bins"))
            first(edges) == 0 && last(edges) >= maximum(radius) ||
                throw(ArgumentError("the bin edges must run from zero to at least the largest wavenumber"))
            count = length(edges) - 1
            step = fourier_spacing(edges, "bin edges")
        end
        wavenumbers = ((1:count) .- T(0.5)) .* step
        shell = [min(count, 1 + floor(Int, r/step)) for r in radius]
    end
    omit_origin && (shell[1] = 0)
    counts = zeros(Int, length(wavenumbers))
    for i in shell
        i > 0 && (counts[i] += 1)
    end
    return (; wavenumbers, Δk = step, shell, counts)
end

# Unequal group sizes enter the variance of the group means with their own weights.
function shell_error(powers, density, parts)
    T, (n, nt) = eltype(powers), size(powers)
    nt == 1 && return fill(T(NaN), n)
    groups = min(parts, nt)
    scatter = zeros(T, n)
    for b in 1:groups
        block = (b-1)*nt÷groups+1:b*nt÷groups
        average = vec(sum(view(powers, :, block); dims = 2)) ./ length(block)
        scatter .+= length(block) .* abs2.(average .- density)
    end
    return sqrt.(scatter ./ (nt*(groups-1)))
end

"""
    isotropic_spectrum(field; length = (2π, 2π), bins = nothing, parts = 16)

Sum two-dimensional spatial Fourier powers in concentric radial shells.
This computes the isotropic wavenumber spectrum following
[Herbert et al. (2010)](@cite:Herbert2010) and
[Falcon and Mordant (2022)](@cite:Falcon2022). Give one periodic snapshot
of size `(nx, ny)` or a stack `(nx, ny, nt)`. The integral
`sum(density)*Δk` gives the mean spatial variance for real data and the
mean squared modulus, including the mean mode, for complex data.

By default the radii round to multiples of the larger fundamental wavenumber.
Give `bins` as a number of uniform shells or as equally spaced edges from
zero covering every mode. The field `counts` counts Fourier modes per shell.
The directional `anisotropy` uses the second angular moment for real fields
and the first for complex fields, as in [`directional_distribution`](@ref).
A shell with no directional power gets zero. The `error` is a standard
error across `parts` successive groups of snapshots, or `NaN` for one
snapshot. Groups should outlast the correlation time.

```jldoctest
julia> using WaveTurbulence

julia> s = isotropic_spectrum([cospi(i/4) for i in 0:7, j in 0:7]);

julia> s.wavenumbers[argmax(s.density)], sum(s.density)*s.Δk ≈ 1/2
(1.0, true)
```
"""
function isotropic_spectrum(field; length = nothing, bins = nothing, parts = 16)
    whole("parts", parts, 2)
    data = spatial_modes(field, length)
    (; modes, units, real_field, wave, radius) = data
    (; wavenumbers, Δk, shell, counts) = radial_shells(data, bins; omit_origin = real_field)
    T, n, nt = eltype(units), Base.length(counts), size(modes, 2)
    W = promote_type(T, Float64)
    # Track per-shell maximum log-amplitude so a tiny shell in one snapshot is never erased by a huge shell in another.
    shell_lmax = fill(-W(Inf), n)
    for j in eachindex(shell)
        i = shell[j]
        i == 0 && continue
        for r in 1:nt
            a = abs(modes[j, r])
            a > 0 && (shell_lmax[i] = max(shell_lmax[i], log(W(a)) + log(W(units[r]))))
        end
    end
    powers = zeros(T, n, nt)
    moment, mass = zeros(Complex{T}, n), zeros(T, n)
    for j in eachindex(shell)
        i = shell[j]
        (i == 0 || isinf(shell_lmax[i])) && continue
        lm = shell_lmax[i]
        power = zero(T)
        for r in 1:nt
            a = abs(modes[j, r])
            iszero(a) && continue
            p = T(exp(2*(log(W(a)) + log(W(units[r])) - lm)))
            powers[i, r] += p
            power += p
        end
        iszero(radius[j]) && continue
        direction = wave[j]/radius[j]
        moment[i] += power*(real_field ? direction^2 : direction)
        mass[i] += power
    end
    anisotropy = [iszero(mass[i]) ? zero(T) : min(one(T), abs(moment[i])/mass[i]) for i in 1:n]
    density_s = vec(sum(powers; dims = 2)) ./ nt
    error_s = shell_error(powers, density_s, parts)
    density, error = zeros(T, n), fill(nt == 1 ? T(NaN) : zero(T), n)
    l_dk = log(W(Δk))
    for i in 1:n
        isinf(shell_lmax[i]) && continue
        shift = 2*shell_lmax[i] - l_dk
        density[i] = density_s[i] > 0 ? T(exp(log(W(density_s[i])) + shift)) : zero(T)
        if nt > 1
            error[i] = error_s[i] > 0 ? T(exp(log(W(error_s[i])) + shift)) : zero(T)
        end
    end
    return (; wavenumbers, density, error, counts, anisotropy, Δk)
end

"""
    directional_distribution(field; length = (2π, 2π), angles = 36, k_range = (0, Inf))

Measure the directional distribution of the nonzero modes with magnitudes
in `k_range`. The angles are measured counterclockwise in radians from
the positive first axis. The integral `sum(density)*Δθ` is one. The
circular moments `R1` and `R2` are the moduli of the power-weighted means
of `exp(iθ)` and `exp(2iθ)`, evaluated before binning. See
[Longuet-Higgins (1957)](@cite:Longuet-Higgins1957) and
[Holthuijsen (2007)](@cite:Holthuijsen2007), section 6.3.4.

A complex field has a directed `mean_direction` modulo `2π`, `anisotropy = R1`
and `spread = √(2(1 − R1))`. A real snapshot cannot distinguish opposite
directions. Its power is shared equally between opposite directions (which
imposes `R1 = 0`), and the same calculation on doubled angles gives the axis
modulo `π`, `anisotropy = R2` and half the doubled-angle spread. On an even
grid, self-conjugate Nyquist modes (such as a checkerboard mode) have
ambiguous opposite or diagonal orientations and contribute through their
signed DFT representative. A vanishing moment gives `NaN` for the direction.
The band must contain positive power.

```jldoctest
julia> using WaveTurbulence

julia> d = directional_distribution([cospi((i+j)/4) for i in 0:7, j in 0:7]);

julia> d.mean_direction ≈ π/4, d.R2 ≈ 1, sum(d.density)*d.Δθ ≈ 1
(true, true, true)
```
"""
function directional_distribution(field; length = nothing, angles = 36, k_range = (0, Inf))
    n = whole("angles", angles, 2)
    k_range isa Tuple && Base.length(k_range) == 2 && all(x -> x isa Real, k_range) &&
        0 <= k_range[1] <= k_range[2] || throw(ArgumentError("give k_range as (low, high) with 0 ⩽ low ⩽ high"))
    (; modes, units, real_field, wave, radius) = spatial_modes(field, length)
    T, nt = eltype(units), size(modes, 2)
    W = promote_type(T, Float64)
    # Determine maximum modal amplitude inside the selected k_range so out-of-band DC cannot suppress it.
    band_lmax = -W(Inf)
    for j in eachindex(wave)
        k = radius[j]
        !iszero(k) && k_range[1] <= k <= k_range[2] || continue
        for r in 1:nt
            a = abs(modes[j, r])
            a > 0 && (band_lmax = max(band_lmax, log(W(a)) + log(W(units[r]))))
        end
    end
    isfinite(band_lmax) || throw(ArgumentError("the selected band has no directional power"))
    Δθ = 2T(π)/n
    density = zeros(T, n)
    first_moment = second_moment = zero(Complex{T})
    mass = zero(T)
    bin(θ) = 1 + mod(floor(Int, θ/Δθ + T(0.5)), n)
    for j in eachindex(wave)
        k = radius[j]
        !iszero(k) && k_range[1] <= k <= k_range[2] || continue
        power = zero(T)
        for r in 1:nt
            a = abs(modes[j, r])
            iszero(a) && continue
            power += T(exp(2*(log(W(a)) + log(W(units[r])) - band_lmax)))
        end
        iszero(power) && continue
        direction = wave[j]/k
        mass += power
        second_moment += power*direction^2
        i = bin(angle(direction))
        if real_field
            opposite = iseven(n) ? mod1(i + n÷2, n) : bin(angle(-direction))
            density[i] += power/2
            density[opposite] += power/2
        else
            first_moment += power*direction
            density[i] += power
        end
    end
    mass > 0 || throw(ArgumentError("the selected band has no directional power"))
    density ./= sum(density)*Δθ
    R1, R2 = min(one(T), abs(first_moment)/mass), min(one(T), abs(second_moment)/mass)
    moment, order, anisotropy = real_field ? (second_moment, 2, R2) : (first_moment, 1, R1)
    mean_direction = anisotropy <= 16eps(T) ? T(NaN) : mod(angle(moment), 2T(π))/order
    spread = sqrt(2*(1 - anisotropy))/order
    return (; angles = (0:n-1) .* Δθ, density, Δθ, mean_direction, spread, anisotropy, R1, R2)
end

"""
    space_time_spectrum_2d(field; length = (2π, 2π), dt = 1, segment = nothing,
                           overlap = 2//3, taper = t -> sinpi(t)^2, bins = nothing)

Resolve the angular frequencies in each radial shell of a periodic movie
`field[x, y, t]`. The spatial shells are those of [`isotropic_spectrum`](@ref).
A spatially uniform oscillation contributes at zero radius. The time
transform has the opposite sign to the spatial one, so `exp(i(k⋅x − ωt))`
appears at `+ω`. The construction combines [Welch (1967)](@cite:Welch1967)
segments with the angular integration of
[Herbert et al. (2010)](@cite:Herbert2010).

Integrate `density` over `Δk` and the frequency step `2π/(segment*dt)`.
When `nyquist` is true give the last frequency half weight. Real data keep
positive frequencies after centring each segment. Complex data retain the
mean and both frequency signs. The integral gives the segment average of
the spatial mean square weighted by the squared taper, with zero temporal
frequency omitted for real data, as in [`space_time_spectrum`](@ref).

```jldoctest
julia> using WaveTurbulence

julia> u = [cispi((i + j - 2t)/4) for i in 0:7, j in 0:7, t in 0:15];

julia> s = space_time_spectrum_2d(u; taper = t -> 1);

julia> a, b = Tuple(argmax(s.density));

julia> s.wavenumbers[a], s.frequencies[b] ≈ π/2
(1.0, true)
```
"""
function space_time_spectrum_2d(field; length = nothing, dt = 1, segment = nothing,
                                overlap = 2//3, taper = t -> sinpi(t)^2, bins = nothing)
    data = spatial_modes(field, length; temporal = true)
    (; modes, unit, pre, real_field) = data
    (; wavenumbers, Δk, shell) = radial_shells(data, bins; omit_origin = false)
    T, nt = typeof(unit), size(modes, 2)
    W = promote_type(T, Float64)
    step, m = positive(T, "dt", dt), segment_length(segment, nt)
    starts, w = beginnings(nt, m, overlap), weights(T, taper, m)
    centre = weighted_mean(w) ? w ./ sum(w) : fill(inv(T(m)), m)
    j = real_field ? (1:m÷2) : first(signed(m))
    column = mod.(-j, m) .+ 1
    Δω = (2T(π)/m)/step
    Δω > 0 && isfinite(Δω*(m÷2)) || throw(ArgumentError("dt gives unrepresentable frequencies in $T"))
    density = zeros(T, Base.length(wavenumbers), Base.length(j))
    for start in starts
        part = modes[:, start:start+m-1]
        real_field && (part .-= part*centre)
        X = fft(part .* transpose(w), 2)
        for l in eachindex(column), i in eachindex(shell)
            density[shell[i], l] += abs2(X[i, column[l]])
        end
    end
    # Combine normalization factors in log space so extreme Δω (e.g. dt = 3e-308) never overflows denominator.
    log_norm = log(W(real_field ? 2 : 1)) + 2*(log(W(pre)) + log(W(unit))) -
        (log(W(m)) + log(W(sum(abs2, w))) + log(W(Base.length(starts))) + log(W(Δk)) + log(W(Δω)))
    for idx in eachindex(density)
        v = density[idx]
        density[idx] = v > 0 ? T(exp(log(W(v)) + log_norm)) : zero(T)
    end
    return (; wavenumbers, frequencies = j .* Δω, density, Δk, Δω, nyquist = real_field && iseven(m))
end

"""
    cumulative_flux_2d(kx, ky, transfer)

Add up the modal gains inside each circle in wavenumber space. Supply axes
and a matrix `transfer[i, j]` for the wave `(kx[i], ky[j])`, or three
equally long lists of coordinates and gains. A flattened grid is read in
Julia column order. Equal radii enter together. Positive `flux` means
outward transfer, and the last flux is zero for a conservative exchange.
The sign follows the continuity equations of
[Zakharov et al. (1992)](@cite:Zakharov1992), section 2.2.1, and the
cascade convention of [Nazarenko (2011)](@cite:Nazarenko2011).

```jldoctest
julia> using WaveTurbulence

julia> f = cumulative_flux_2d([0, 1], [0, 1], [-4 1; 1 2]);

julia> f.flux == [4, 2, 0]
true
```
"""
function cumulative_flux_2d(kx, ky, transfer)
    transfer isa AbstractVecOrMat{<:Real} ||
        throw(ArgumentError("give the modal transfer as a real matrix or vector"))
    if kx isa AbstractVector && ky isa AbstractVector &&
            (size(transfer) == (length(kx), length(ky)) ||
             transfer isa AbstractVector && length(transfer) == length(kx)*length(ky))
        x_raw, y_raw = vec(collect(kx)), vec(collect(ky))
        record(x_raw; name = "kx"); record(y_raw; name = "ky")
        if eltype(x_raw) <: Integer && eltype(y_raw) <: Integer
            # Exact integer squared radii avoid float coalescing (e.g. 2^53 vs 2^53+1).
            r2 = [BigInt(xi)^2 + BigInt(yj)^2 for xi in x_raw, yj in y_raw]
            f = cumulative_flux(r2, transfer)
            w = Float64.(sqrt.(BigFloat.(f.wavenumbers)))
            all(i -> w[i] > w[i-1], 2:length(w)) ||
                throw(ArgumentError("distinct radial shells cannot be separated in Float64: convert coordinates to BigFloat"))
            return (; wavenumbers = w, flux = f.flux)
        end
        x, y = float.(x_raw), float.(y_raw)
        radius = hypot.(x, transpose(y))
    elseif size(kx) == size(ky) == size(transfer)
        x_raw, y_raw = vec(collect(kx)), vec(collect(ky))
        record(x_raw; name = "kx"); record(y_raw; name = "ky")
        if eltype(x_raw) <: Integer && eltype(y_raw) <: Integer
            r2 = [BigInt(xi)^2 + BigInt(yj)^2 for (xi, yj) in zip(x_raw, y_raw)]
            f = cumulative_flux(r2, transfer)
            w = Float64.(sqrt.(BigFloat.(f.wavenumbers)))
            all(i -> w[i] > w[i-1], 2:length(w)) ||
                throw(ArgumentError("distinct radial shells cannot be separated in Float64: convert coordinates to BigFloat"))
            return (; wavenumbers = w, flux = f.flux)
        end
        x, y = float.(x_raw), float.(y_raw)
        radius = hypot.(x, y)
    else
        throw(ArgumentError("give one transfer per (kx, ky) pair or a matrix of size (length(kx), length(ky))"))
    end
    return cumulative_flux(radius, transfer)
end
