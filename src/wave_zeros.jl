# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Exact derivative of a complex matrix along axis 1 or axis 2:
# spectral Fourier differentiation on periodic axes, 4th-order centred finite differences
# (with 2nd-order boundary stencils) on non-periodic axes so non-periodic ends never wrap.
function diff_axis(z::Matrix{Complex{T}}, dim::Int, h::T, periodic::Bool;
                   order::Int = 1) where T<:AbstractFloat
    nx, ny = size(z)
    out = Matrix{Complex{T}}(undef, nx, ny)
    if periodic
        transforms(T)
        if dim == 1
            j, place = signed(nx)
            Δk = 2T(π)/(T(nx)*h)
            mult = zeros(Complex{T}, nx)
            for (idx, m) in zip(place, j)
                mult[idx] = order == 1 ? complex(zero(T), m*Δk) : Complex{T}(-(m*Δk)^2)
            end
            pre = safe_field_scale(z)
            zs = z ./ pre
            F = fft(zs, 1)
            F .*= mult
            out .= ifft(F, 1) .* pre
        else
            j, place = signed(ny)
            Δk = 2T(π)/(T(ny)*h)
            mult = zeros(Complex{T}, ny)
            for (idx, m) in zip(place, j)
                mult[idx] = order == 1 ? complex(zero(T), m*Δk) : Complex{T}(-(m*Δk)^2)
            end
            pre = safe_field_scale(z)
            zs = z ./ pre
            F = fft(zs, 2)
            F .*= transpose(mult)
            out .= ifft(F, 2) .* pre
        end
    else
        invh = inv(h)
        invh2 = invh * invh
        if dim == 1
            if order == 1
                for j in 1:ny
                    if nx == 2
                        d = (z[2, j] - z[1, j]) * invh
                        out[1, j] = d; out[2, j] = d
                    elseif nx == 3
                        out[1, j] = (3*(z[2, j] - z[1, j]) - (z[3, j] - z[2, j])) * (invh/2)
                        out[2, j] = (z[3, j] - z[1, j]) * (invh/2)
                        out[3, j] = (3*(z[3, j] - z[2, j]) - (z[2, j] - z[1, j])) * (invh/2)
                    else
                        out[1, j] = (3*(z[2, j] - z[1, j]) - (z[3, j] - z[2, j])) * (invh/2)
                        out[2, j] = (z[3, j] - z[1, j]) * (invh/2)
                        for i in 3:nx-2
                            out[i, j] = (8*(z[i+1, j] - z[i-1, j]) - (z[i+2, j] - z[i-2, j])) * (invh/12)
                        end
                        out[nx-1, j] = (z[nx, j] - z[nx-2, j]) * (invh/2)
                        out[nx, j] = (3*(z[nx, j] - z[nx-1, j]) - (z[nx-1, j] - z[nx-2, j])) * (invh/2)
                    end
                end
            else
                for j in 1:ny
                    if nx < 3
                        for i in 1:nx; out[i, j] = zero(Complex{T}); end
                    elseif nx <= 4
                        out[1, j] = (z[1, j] - 2*z[2, j] + z[3, j]) * invh2
                        for i in 2:nx-1
                            out[i, j] = (z[i-1, j] - 2*z[i, j] + z[i+1, j]) * invh2
                        end
                        out[nx, j] = (z[nx-2, j] - 2*z[nx-1, j] + z[nx, j]) * invh2
                    else
                        out[1, j] = (2*z[1, j] - 5*z[2, j] + 4*z[3, j] - z[4, j]) * invh2
                        out[2, j] = (z[1, j] - 2*z[2, j] + z[3, j]) * invh2
                        for i in 3:nx-2
                            out[i, j] = (-z[i-2, j] + 16*z[i-1, j] - 30*z[i, j] + 16*z[i+1, j] - z[i+2, j]) * (invh2/12)
                        end
                        out[nx-1, j] = (z[nx-2, j] - 2*z[nx-1, j] + z[nx, j]) * invh2
                        out[nx, j] = (-z[nx-3, j] + 4*z[nx-2, j] - 5*z[nx-1, j] + 2*z[nx, j]) * invh2
                    end
                end
            end
        else
            if order == 1
                for i in 1:nx
                    if ny == 2
                        d = (z[i, 2] - z[i, 1]) * invh
                        out[i, 1] = d; out[i, 2] = d
                    elseif ny == 3
                        out[i, 1] = (3*(z[i, 2] - z[i, 1]) - (z[i, 3] - z[i, 2])) * (invh/2)
                        out[i, 2] = (z[i, 3] - z[i, 1]) * (invh/2)
                        out[i, 3] = (3*(z[i, 3] - z[i, 2]) - (z[i, 2] - z[i, 1])) * (invh/2)
                    else
                        out[i, 1] = (3*(z[i, 2] - z[i, 1]) - (z[i, 3] - z[i, 2])) * (invh/2)
                        out[i, 2] = (z[i, 3] - z[i, 1]) * (invh/2)
                        for j in 3:ny-2
                            out[i, j] = (8*(z[i, j+1] - z[i, j-1]) - (z[i, j+2] - z[i, j-2])) * (invh/12)
                        end
                        out[i, ny-1] = (z[i, ny] - z[i, ny-2]) * (invh/2)
                        out[i, ny] = (3*(z[i, ny] - z[i, ny-1]) - (z[i, ny-1] - z[i, ny-2])) * (invh/2)
                    end
                end
            else
                for i in 1:nx
                    if ny < 3
                        for j in 1:ny; out[i, j] = zero(Complex{T}); end
                    elseif ny <= 4
                        out[i, 1] = (z[i, 1] - 2*z[i, 2] + z[i, 3]) * invh2
                        for j in 2:ny-1
                            out[i, j] = (z[i, j-1] - 2*z[i, j] + z[i, j+1]) * invh2
                        end
                        out[i, ny] = (z[i, ny-2] - 2*z[i, ny-1] + z[i, ny]) * invh2
                    else
                        out[i, 1] = (2*z[i, 1] - 5*z[i, 2] + 4*z[i, 3] - z[i, 4]) * invh2
                        out[i, 2] = (z[i, 1] - 2*z[i, 2] + z[i, 3]) * invh2
                        for j in 3:ny-2
                            out[i, j] = (-z[i, j-2] + 16*z[i, j-1] - 30*z[i, j] + 16*z[i, j+1] - z[i, j+2]) * (invh2/12)
                        end
                        out[i, ny-1] = (z[i, ny-2] - 2*z[i, ny-1] + z[i, ny]) * invh2
                        out[i, ny] = (-z[i, ny-3] + 4*z[i, ny-2] - 5*z[i, ny-1] + 2*z[i, ny]) * invh2
                    end
                end
            end
        end
    end
    return out
end

function parse_guard(guard, nx::Int, ny::Int, px::Bool, py::Bool)
    gx, gy = if guard isa Integer && !(guard isa Bool)
        g = whole("guard", guard, 0)
        (px ? 0 : g, py ? 0 : g)
    elseif guard isa Tuple{Integer, Integer} && !(guard[1] isa Bool) && !(guard[2] isa Bool)
        (whole("guard[1]", guard[1], 0), whole("guard[2]", guard[2], 0))
    else
        throw(ArgumentError("guard must be a nonnegative integer or a pair of nonnegative integers (got $guard)"))
    end
    2*gx < nx - 1 || throw(ArgumentError("guard along axis 1 ($gx) leaves too few points from $nx"))
    2*gy < ny - 1 || throw(ArgumentError("guard along axis 2 ($gy) leaves too few points from $ny"))
    return (gx, gy)
end

# Compute exact carrier m = (m1, m2) and centred 2x2 spectral covariance C from field & derivatives.
# Uses overflow-/underflow-free scaling and centred orthogonal residuals so det C suffers zero
# catastrophic cancellation even for extreme amplitudes (1e±170) or nearly collinear spectra.
function field_spectral_moments(z::AbstractMatrix{Complex{T}},
                                zx::AbstractMatrix{Complex{T}},
                                zy::AbstractMatrix{Complex{T}}) where T<:AbstractFloat
    sz = safe_field_scale(z)
    sg = max(safe_field_scale(zx), safe_field_scale(zy))
    n = T(Base.length(z))
    P = zero(T)
    j1 = zero(T); j2 = zero(T)
    inv_sz = inv(sz)
    inv_sg = inv(sg)
    @inbounds for idx in eachindex(z, zx, zy)
        u = z[idx] * inv_sz
        ux = zx[idx] * inv_sg
        uy = zy[idx] * inv_sg
        P += abs2(u)
        j1 += imag(conj(u)*ux)
        j2 += imag(conj(u)*uy)
    end
    P > 0 || throw(ArgumentError("the wave field is identically zero on the retained domain"))
    ratio = sg / sz
    m1_s = j1 / P
    m2_s = j2 / P
    m1 = m1_s * ratio
    m2 = m2_s * ratio

    # Centred derivatives (∂_i - i m_i) ψ scaled by 1/sg avoid c_ii = g_ii/P - m_i^2 cancellation.
    c11_s = zero(T); c22_s = zero(T); c12_s = zero(T)
    @inbounds for idx in eachindex(z, zx, zy)
        u = z[idx] * inv_sz
        dx = zx[idx] * inv_sg - complex(zero(T), m1_s)*u
        dy = zy[idx] * inv_sg - complex(zero(T), m2_s)*u
        c11_s += abs2(dx)
        c22_s += abs2(dy)
        c12_s += real(conj(dx)*dy)
    end
    c11_s /= P; c22_s /= P; c12_s /= P
    # Cancellation-free det C via nonnegative orthogonal regression residual.
    det_s = if c11_s > 0
        slope = c12_s / c11_s
        res_s = zero(T)
        @inbounds for idx in eachindex(z, zx, zy)
            u = z[idx] * inv_sz
            dx = zx[idx] * inv_sg - complex(zero(T), m1_s)*u
            dy = zy[idx] * inv_sg - complex(zero(T), m2_s)*u
            res_s += abs2(dy - slope*dx)
        end
        c11_s * (res_s / P)
    else
        zero(T)
    end
    r2 = ratio * ratio
    c11 = c11_s * r2
    c22 = c22_s * r2
    c12 = c12_s * r2
    detC = det_s * (r2 * r2)
    bw = sqrt(max(zero(T), det_s)) * r2
    quad_std = sz * sqrt(P / (2*n))
    return (; power = (sz*sz)*(P/n), quad_std, carrier = (m1, m2),
            covariance = T[c11 c12; c12 c22], bandwidth = bw, detC)
end

"""
    gaussian_complex_field(spectrum, nx, ny; length = nothing, dt = nothing,
                           rng = Random.default_rng())
    gaussian_complex_field(k, freq, powers, nx, ny; length = nothing,
                           dt = nothing, rng = Random.default_rng())

Synthesise a stationary proper complex Gaussian wave field of size `(nx, ny)`
with independent circularly symmetric normal Fourier coefficients
([Berry and Dennis (2000)](@cite:Berry2000);
[Adler and Taylor (2007)](@cite:Adler2007)).

- Continuous spectrum `spectrum(k, ω)` (when `dt` is supplied, space–time mode
  on `[0, L) × [0, ny*dt)` with modes `exp(i(k x − ω t))` and `L = 2π` by
  default) or `spectrum(kx, ky)` (when `dt === nothing`, two-dimensional spatial
  torus `[0, Lx) × [0, Ly)` with modes `exp(i(kx x + ky y))` and
  `length = (2π, 2π)` by default). Each mode draws variance `spectrum * Δk₁ Δk₂`.
- Discrete mode list `(k, freq, powers)`: sums `∑ a_m exp(i(k_m x − ω_m t))`
  (when `dt` is given) or `∑ a_m exp(i(k_m x + ky_m y))` (when `dt === nothing`)
  with independent proper complex normal amplitudes `E[|a_m|²] = powers[m]`,
  supporting arbitrary off-lattice wavenumbers and frequencies.

```jldoctest
julia> using WaveTurbulence, Random

julia> ψ = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/2), 32, 32;
                                  length = (8.0, 8.0), rng = Xoshiro(7));

julia> size(ψ), eltype(ψ)
((32, 32), ComplexF64)
```
"""
function gaussian_complex_field(spectrum::Function, nx::Integer, ny::Integer;
                                length = nothing, dt = nothing,
                                rng::AbstractRNG = TaskLocalRNG())
    whole("nx", nx, 3)
    whole("ny", ny, 3)
    spacetime = !isnothing(dt)
    T = if spacetime
        isnothing(length) ? float(typeof(dt)) : float(promote_type(typeof(length), typeof(dt)))
    else
        if isnothing(length)
            Float64
        elseif length isa Real
            float(typeof(length))
        elseif length isa Tuple && Base.length(length) == 2
            float(promote_type(typeof(length[1]), typeof(length[2])))
        else
            throw(ArgumentError("give length as a positive number or a pair (Lx, Ly)"))
        end
    end
    transforms(T)

    if spacetime
        L = isnothing(length) ? 2T(π) : positive(T, "length", length)
        step = positive(T, "dt", dt)
        Δk = 2T(π) / L
        Δω = 2T(π) / (T(ny)*step)
        jx, placex = signed(nx)
        jt, placet = signed(ny)
        c = zeros(Complex{T}, nx, ny)
        cell = Δk * Δω
        inv_sqrt2 = inv(sqrt(T(2)))
        for (col_idx, m) in zip(placet, jt), (row_idx, j) in zip(placex, jx)
            k_val = T(j) * Δk
            ω_val = T(m) * Δω
            S = spectrum(k_val, ω_val)
            S isa Real && isfinite(S) && S >= 0 ||
                throw(ArgumentError("the spectrum must be finite and nonnegative (got $S at ($k_val, $ω_val))"))
            iszero(S) && continue
            amp = sqrt(T(S) * cell) * inv_sqrt2
            c[row_idx, col_idx] = amp * complex(randn(rng, T), randn(rng, T))
        end
        # exp(i k x) along axis 1 (nx * ifft) and exp(-i ω t) along axis 2 (fft).
        return T(nx) .* ifft(fft(c, 2), 1)
    else
        Lx, Ly = if isnothing(length)
            (2T(π), 2T(π))
        elseif length isa Real
            v = positive(T, "length", length)
            (v, v)
        else
            (positive(T, "Lx", length[1]), positive(T, "Ly", length[2]))
        end
        Δkx = 2T(π) / Lx
        Δky = 2T(π) / Ly
        jx, placex = signed(nx)
        jy, placey = signed(ny)
        c = zeros(Complex{T}, nx, ny)
        cell = Δkx * Δky
        inv_sqrt2 = inv(sqrt(T(2)))
        for (col_idx, m) in zip(placey, jy), (row_idx, j) in zip(placex, jx)
            kx_val = T(j) * Δkx
            ky_val = T(m) * Δky
            S = spectrum(kx_val, ky_val)
            S isa Real && isfinite(S) && S >= 0 ||
                throw(ArgumentError("the spectrum must be finite and nonnegative (got $S at ($kx_val, $ky_val))"))
            iszero(S) && continue
            amp = sqrt(T(S) * cell) * inv_sqrt2
            c[row_idx, col_idx] = amp * complex(randn(rng, T), randn(rng, T))
        end
        # exp(i (kx x + ky y)) = nx * ny * ifft(c, (1, 2)).
        return (T(nx)*T(ny)) .* ifft(c, (1, 2))
    end
end

function gaussian_complex_field(k::AbstractVector{<:Real}, freq::AbstractVector{<:Real},
                                powers::AbstractVector{<:Real}, nx::Integer, ny::Integer;
                                length = nothing, dt = nothing,
                                rng::AbstractRNG = TaskLocalRNG())
    whole("nx", nx, 3)
    whole("ny", ny, 3)
    Base.length(k) == Base.length(freq) == Base.length(powers) && !isempty(k) ||
        throw(ArgumentError("give nonempty matching vectors of k, frequencies and powers"))
    spacetime = !isnothing(dt)
    T_len = isnothing(length) ? eltype(k) :
            length isa Real ? typeof(length) :
            (length isa Tuple && Base.length(length) == 2 ? promote_type(typeof(length[1]), typeof(length[2])) : eltype(k))
    T = float(promote_type(eltype(k), eltype(freq), eltype(powers), T_len,
                           spacetime ? typeof(dt) : eltype(k)))
    kv = T.(k); fv = T.(freq); pv = T.(powers)
    all(isfinite, kv) && all(isfinite, fv) || throw(ArgumentError("wavenumbers and frequencies must be finite"))
    all(x -> isfinite(x) && x >= 0, pv) && sum(pv) > 0 ||
        throw(ArgumentError("powers must be finite, nonnegative, and not all zero"))
    if spacetime
        L = isnothing(length) ? 2T(π) : positive(T, "length", length)
        step = positive(T, "dt", dt)
        xs = T[T(i - 1)*L/T(nx) for i in 1:nx]
        ts = T[T(j - 1)*step for j in 1:ny]
        sign2 = -one(T)
    else
        Lx, Ly = if isnothing(length)
            (2T(π), 2T(π))
        elseif length isa Real
            v = positive(T, "length", length); (v, v)
        elseif length isa Tuple && Base.length(length) == 2
            (positive(T, "Lx", length[1]), positive(T, "Ly", length[2]))
        else
            throw(ArgumentError("give length as a positive number or a pair (Lx, Ly)"))
        end
        xs = T[T(i - 1)*Lx/T(nx) for i in 1:nx]
        ts = T[T(j - 1)*Ly/T(ny) for j in 1:ny]
        sign2 = one(T)
    end
    inv_sqrt2 = inv(sqrt(T(2)))
    amps = [sqrt(pv[m])*inv_sqrt2*complex(randn(rng, T), randn(rng, T)) for m in eachindex(pv)]
    ψ = zeros(Complex{T}, nx, ny)
    for m in eachindex(pv)
        iszero(pv[m]) && continue
        am = amps[m]
        ex = [cis(kv[m]*x) for x in xs]
        et = [cis(sign2*fv[m]*t) for t in ts]
        @inbounds for j in 1:ny
            aj = am * et[j]
            for i in 1:nx
                ψ[i, j] += aj * ex[i]
            end
        end
    end
    return ψ
end

# Exact dispersion-curvature vs frequency-broadening variance split from a 2D spectrum matrix S(k, ω).
# Overflow-safe weight normalisation and cancellation-free nonnegative regression residual for det C.
function spectral_area_decomposition(k::Vector{T}, ω::Vector{T}, S::Matrix{T}) where T<:AbstractFloat
    top = maximum(S)
    top > 0 || throw(ArgumentError("spectral power must have a positive sum"))
    Ss = S ./ top
    P = Ss ./ sum(Ss)
    pk = vec(sum(P; dims = 2))
    pω = vec(sum(P; dims = 1))
    mk = sum(k .* pk)
    mω = sum(ω .* pω)
    var_k = sum(pk[i]*(k[i] - mk)^2 for i in eachindex(k))
    var_ω = sum(pω[j]*(ω[j] - mω)^2 for j in eachindex(ω))
    cov_kω = zero(T)
    for j in eachindex(ω), i in eachindex(k)
        cov_kω += P[i, j]*(k[i] - mk)*(ω[j] - mω)
    end
    # Conditional mean Ω(k) and conditional variance Γ_k² at each active wavenumber k.
    # Exact nonnegative sum det C = var_k * (branch_var + broad_var) avoids var_k*var_ω - cov_kω² cancellation.
    branch_var = zero(T)
    broad_var = zero(T)
    if var_k > 0
        slope = cov_kω / var_k
        for i in eachindex(k)
            pk[i] > 0 || continue
            Ωk = sum(P[i, j]*ω[j] for j in eachindex(ω)) / pk[i]
            Γk2 = sum(P[i, j]*(ω[j] - Ωk)^2 for j in eachindex(ω)) / pk[i]
            branch_var += pk[i]*(Ωk - mω - slope*(k[i] - mk))^2
            broad_var += pk[i]*Γk2
        end
        detC = var_k * (branch_var + broad_var)
    else
        broad_var = var_ω
        detC = zero(T)
    end
    denom = branch_var + broad_var
    disp_share = denom > 0 ? branch_var / denom : zero(T)
    broad_share = denom > 0 ? broad_var / denom : zero(T)
    return (; carrier = (mk, mω), covariance = T[var_k cov_kω; cov_kω var_ω],
            bandwidth = sqrt(detC), density = sqrt(detC)/(2T(π)),
            k_variance = var_k, branch_residual = branch_var,
            broadening_variance = broad_var,
            dispersion_share = disp_share, broadening_share = broad_share)
end

"""
    zero_density_gaussian(field; length = nothing, dx = nothing, dy = nothing,
                          dt = nothing, periodic = (true, false), guard = 0)
    zero_density_gaussian(k, ω, spectrum::AbstractMatrix; area = 1)
    zero_density_gaussian(k, ω, weights::AbstractVector; area = 1)

Compute the exact phase-singularity density `ρ_G = √(det C) / (2π)` of a
stationary proper complex Gaussian wave with centred spectral covariance `C`,
without assuming isotropy or carrier symmetry
([Berry (1978)](@cite:Berry1978); [Berry and Dennis (2000)](@cite:Berry2000);
[Adler and Taylor (2007)](@cite:Adler2007);
[Azaïs and Wschebor (2008)](@cite:Azais2008), Theorem 6.2).

- Given a complex field matrix `field`, evaluates exact spectral or fourth-order
  finite-difference derivatives on the interior retained after trimming `guard`
  slices from each non-periodic end (preventing periodic time-join inflation of
  the spectral covariance). Also decomposes `det C = Var(k) (σ²_branch + E[Γ_k²])`
  into dispersion-branch curvature (`dispersion_share`) and conditional
  frequency broadening (`broadening_share`).
- Given a two-dimensional spectral density matrix `spectrum[i, j]` on `(k, ω)`
  (such as from [`space_time_spectrum`](@ref)) or discrete mode triples
  `(k, ω, weights)`, computes the exact spectral covariance `C`, bandwidth
  `d = √(det C)`, areal `density = d / (2π)`, `expected_count = area * density`,
  and exact dispersion-versus-broadening shares.

```jldoctest
julia> using WaveTurbulence

julia> z = zero_density_gaussian([1.0, 4.0, 9.0], [-1.0, -2.0, -3.0], [0.5, 0.3, 0.2]);

julia> round(z.density; digits = 5), round(z.dispersion_share; digits = 4)
(0.05513, 1.0)
```
"""
function zero_density_gaussian(field::AbstractMatrix{<:Complex};
                               length = nothing, dx = nothing, dy = nothing, dt = nothing,
                               periodic = (true, false), guard = 0)
    z = complex_field_2d(field)
    T = real(eltype(z))
    nx, ny = size(z)
    geom = grid_geometry(T, nx, ny; length, dx, dy, dt, periodic)
    (; sx, sy, px, py) = geom
    gx, gy = parse_guard(guard, nx, ny, px, py)

    pre_z = safe_field_scale(z)
    z_sc = z ./ pre_z
    zx = diff_axis(z_sc, 1, sx, px)
    zy = diff_axis(z_sc, 2, sy, py)
    rx = (1 + gx):(nx - gx)
    ry = (1 + gy):(ny - gy)
    zv = @view z_sc[rx, ry]
    zxv = @view zx[rx, ry]
    zyv = @view zy[rx, ry]
    mom = field_spectral_moments(zv, zxv, zyv)

    # Retained domain area for expected_count.
    ncx_ret = (px && gx == 0) ? nx : (Base.length(rx) - 1)
    ncy_ret = (py && gy == 0) ? ny : (Base.length(ry) - 1)
    area_ret = T(ncx_ret)*sx * T(ncy_ret)*sy
    density = mom.bandwidth / (2T(π))

    # Compute dispersion vs broadening share consistently with mom.bandwidth:
    # if the field is degenerate (zero bandwidth or zero variance on either axis), the split vanishes.
    if iszero(mom.bandwidth) || iszero(mom.covariance[1, 1]) || iszero(mom.covariance[2, 2])
        disp_share = zero(T); broad_share = zero(T)
        branch_res = zero(T); broad_var = zero(T)
    else
        mx, my = Base.length(rx), Base.length(ry)
        transforms(T)
        pre = safe_field_scale(zv)
        z_sub = Matrix{Complex{T}}(zv ./ pre)
        wx = (px && gx == 0) ? ones(T, mx) : T[sinpi(T(i)/mx)^2 for i in 0:mx-1]
        wy = (py && gy == 0) ? ones(T, my) : T[sinpi(T(j)/my)^2 for j in 0:my-1]
        z_tap = z_sub .* (wx * transpose(wy))
        F = fft(z_tap, (1, 2))
        jx, placex = signed(mx)
        jy, placey = signed(my)
        kv = T.(jx) .* (2T(π)/(T(mx)*sx))
        νv = T.(jy) .* (2T(π)/(T(my)*sy))
        S = T[abs2(F[px_i, py_j]) for px_i in placex, py_j in placey]
        decomp = spectral_area_decomposition(kv, νv, S)
        disp_share = decomp.dispersion_share
        broad_share = decomp.broadening_share
        # Scale residual variances to match mom.detC / mom.covariance[1, 1] identically.
        total_res = mom.detC / mom.covariance[1, 1]
        branch_res = disp_share * total_res
        broad_var = broad_share * total_res
    end

    return (; density, bandwidth = mom.bandwidth, expected_count = area_ret * density,
            carrier = mom.carrier, covariance = mom.covariance,
            quadrature_std = pre_z * mom.quad_std, area = area_ret,
            k_variance = mom.covariance[1, 1],
            dispersion_share = disp_share,
            broadening_share = broad_share,
            branch_residual = branch_res,
            broadening_variance = broad_var)
end

function zero_density_gaussian(k::AbstractVector{<:Real}, ω::AbstractVector{<:Real},
                               spectrum::AbstractMatrix{<:Real}; area::Real = 1)
    size(spectrum) == (Base.length(k), Base.length(ω)) ||
        throw(ArgumentError("spectrum size $(size(spectrum)) must match lengths of k ($(Base.length(k))) and ω ($(Base.length(ω)))"))
    T = float(promote_type(eltype(k), eltype(ω), eltype(spectrum), typeof(area)))
    A = positive(T, "area", area)
    kv, ωv, S = T.(k), T.(ω), T.(spectrum)
    all(isfinite, kv) && all(isfinite, ωv) || throw(ArgumentError("k and ω must be finite"))
    all(x -> isfinite(x) && x >= 0, S) || throw(ArgumentError("spectrum entries must be finite and nonnegative"))
    d = spectral_area_decomposition(kv, ωv, S)
    return (; density = d.density, bandwidth = d.bandwidth, expected_count = A * d.density,
            carrier = d.carrier, covariance = d.covariance, area = A,
            k_variance = d.k_variance, dispersion_share = d.dispersion_share,
            broadening_share = d.broadening_share, branch_residual = d.branch_residual,
            broadening_variance = d.broadening_variance)
end

function zero_density_gaussian(k::AbstractVector{<:Real}, ω::AbstractVector{<:Real},
                               weights::AbstractVector{<:Real}; area::Real = 1)
    Base.length(k) == Base.length(ω) == Base.length(weights) && !isempty(k) ||
        throw(ArgumentError("give nonempty matching vectors of k, ω and weights"))
    T = float(promote_type(eltype(k), eltype(ω), eltype(weights), typeof(area)))
    A = positive(T, "area", area)
    kv, ωv, wv = T.(k), T.(ω), T.(weights)
    all(isfinite, kv) && all(isfinite, ωv) || throw(ArgumentError("k and ω must be finite"))
    p = normalize_weights(wv, "weights")
    mk = sum(kv .* p)
    mω = sum(ωv .* p)
    var_k = sum(p[i]*(kv[i] - mk)^2 for i in eachindex(kv))
    var_ω = sum(p[i]*(ωv[i] - mω)^2 for i in eachindex(ωv))
    cov_kω = sum(p[i]*(kv[i] - mk)*(ωv[i] - mω) for i in eachindex(kv))
    # Group equal k values for exact conditional branch/broadening split and cancellation-free det C.
    groups = Dict{T, Vector{Int}}()
    for i in eachindex(kv)
        p[i] > 0 && push!(get!(groups, kv[i], Int[]), i)
    end
    branch_var = zero(T)
    broad_var = zero(T)
    if var_k > 0
        slope = cov_kω / var_k
        for (ki, idxs) in groups
            pki = sum(p[i] for i in idxs)
            Ωk = sum(p[i]*ωv[i] for i in idxs) / pki
            Γk2 = sum(p[i]*(ωv[i] - Ωk)^2 for i in idxs) / pki
            branch_var += pki*(Ωk - mω - slope*(ki - mk))^2
            broad_var += pki*Γk2
        end
        detC = var_k * (branch_var + broad_var)
    else
        broad_var = var_ω
        detC = zero(T)
    end
    denom = branch_var + broad_var
    disp_share = denom > 0 ? branch_var / denom : zero(T)
    broad_share = denom > 0 ? broad_var / denom : zero(T)
    bw = sqrt(detC)
    dens = bw / (2T(π))
    return (; density = dens, bandwidth = bw, expected_count = A * dens,
            carrier = (mk, mω), covariance = T[var_k cov_kω; cov_kω var_ω], area = A,
            k_variance = var_k, dispersion_share = disp_share,
            broadening_share = broad_share, branch_residual = branch_var,
            broadening_variance = broad_var)
end

"""
    zero_density_cutoff(γ, α; ratio = 10, k0 = 1, c = 1,
                        sided = :both, lattice = false, n0 = 1)

Compute the exact Gaussian spectral area `d = √(det C)` and phase-singularity
density `ρ = d / (2π)` for a power-law wave-action spectrum `n(k) ∝ |k|^(−γ)`
on `k₀ ⩽ |k| ⩽ K` (`ratio = K / k₀ > 1`) with power-law dispersion
`ω(k) = c |k|^α` (`c > 0`, `α > 0`).

Set `sided = :both` for symmetric opposite-travelling waves or
`sided = :positive` for a unidirectional branch (where affine dispersion `α = 1`
gives zero spectral area identically). Set `lattice = true` to replace
continuum integrals by exact sums on the discrete integer lattice `n₀ ⩽ n ⩽ n₀ ratio`.

The density diverges with the upper cutoff `ratio` whenever
`γ ⩽ 1 + 2 max(1, α)` and converges to a finite infrared limit for
`γ > 1 + 2 max(1, α)`. For a unidirectional deep-water gravity elevation
spectrum (`γ = 5/2`, `α = 1/2`, `c = √g`), the continuum bandwidth scales as
`(3/2) √g k₀^(3/2) ratio^(1/4)`.

```jldoctest
julia> using WaveTurbulence

julia> z = zero_density_cutoff(2.5, 0.5; ratio = 1e8, sided = :positive);

julia> round(z.dimensionless_bandwidth / (1e8)^0.25; digits = 2)
1.48
```
"""
function zero_density_cutoff(γ::Real, α::Real; ratio::Real = 10, k0::Real = 1, c::Real = 1,
                             sided::Symbol = :both, lattice::Bool = false, n0::Integer = 1)
    sided in (:both, :positive) || throw(ArgumentError("sided is :both or :positive (got :$sided)"))
    n0_i = whole("n0", n0, 1)
    T = float(promote_type(typeof(γ), typeof(α), typeof(ratio), typeof(k0), typeof(c)))
    γT = T(γ)
    isfinite(γT) || throw(ArgumentError("γ must be finite (got $γ)"))
    αT = positive(T, "α", α)
    R = positive(T, "ratio", ratio)
    R > one(T) || throw(ArgumentError("ratio must exceed 1 (got $ratio)"))
    k0T = positive(T, "k0", k0)
    cT = positive(T, "c", c)
    ι = sided === :positive ? one(T) : zero(T)
    s0 = γT - one(T)
    logR = log(R)

    function moment_cont(v)
        e = v - s0
        return abs(e)*logR <= 16*eps(T) ? logR*(one(T) + e*logR/2) : expm1(e*logR)/e
    end

    if lattice
        # Evaluate n_max in full precision T (never downcast to Float64).
        n_max = floor(Int, T(n0_i) * R)
        n_max >= n0_i + 1 || throw(ArgumentError("lattice range n0..floor(n0*ratio) needs at least two modes"))
        ns = T.(n0_i:n_max) ./ T(n0_i)
        ws = ns .^ (-γT)
        p = normalize_weights(ws, "lattice weights")
        # Centred cancellation-free computation via nonnegative regression residual.
        if sided === :positive
            dk = ns .- one(T)
            dω = (ns .^ αT) .- one(T)
            mk = sum(p .* dk)
            mω = sum(p .* dω)
            vk = sum(p[i]*(dk[i] - mk)^2 for i in eachindex(ns))
            ckω = sum(p[i]*(dk[i] - mk)*(dω[i] - mω) for i in eachindex(ns))
            sl = vk > 0 ? ckω / vk : zero(T)
            rv = sum(p[i]*((dω[i] - mω) - sl*(dk[i] - mk))^2 for i in eachindex(ns))
            d2 = vk * rv
        else
            m2 = sum(p .* (ns .^ 2))
            dω = (ns .^ αT) .- one(T)
            mω = sum(p .* dω)
            vω = sum(p[i]*(dω[i] - mω)^2 for i in eachindex(ns))
            d2 = m2 * vω
        end
    elseif logR <= T(0.1)
        # Narrow continuum band [1, R]: compute centred variances and regression residual
        # via 16-point Gauss-Legendre in log-coordinate t ∈ [0, 1] using expm1, eliminating
        # O((R - 1)^6) catastrophic cancellation in M_2*M_{2α} - M_{1+α}^2.
        gx, gw = gauss_legendre_nodes(T, 16)
        ts = T[(gx[i] + one(T))/2 for i in 1:16]
        wts_raw = T[gw[i] * exp((one(T) - γT)*ts[i]*logR) for i in 1:16]
        p = normalize_weights(wts_raw, "quadrature weights")
        dk = T[expm1(ts[i]*logR) for i in 1:16]
        dω = T[expm1(αT*ts[i]*logR) for i in 1:16]
        if sided === :positive
            mk = sum(p .* dk)
            mω = sum(p .* dω)
            vk = sum(p[i]*(dk[i] - mk)^2 for i in 1:16)
            ckω = sum(p[i]*(dk[i] - mk)*(dω[i] - mω) for i in 1:16)
            sl = vk > 0 ? ckω / vk : zero(T)
            rv = sum(p[i]*((dω[i] - mω) - sl*(dk[i] - mk))^2 for i in 1:16)
            d2 = vk * rv
        else
            m2 = sum(p[i]*(one(T) + dk[i])^2 for i in 1:16)
            mω = sum(p .* dω)
            vω = sum(p[i]*(dω[i] - mω)^2 for i in 1:16)
            d2 = m2 * vω
        end
    else
        F0 = moment_cont(zero(T))
        M1 = moment_cont(one(T)) / F0
        M2 = moment_cont(T(2)) / F0
        Ma = moment_cont(αT) / F0
        M2a = moment_cont(2*αT) / F0
        M1a = moment_cont(one(T) + αT) / F0
        d2 = (M2 - ι*M1*M1)*(M2a - Ma*Ma) - ι*(M1a - M1*Ma)^2
    end
    d_star = sqrt(max(zero(T), d2))
    scale_unit = cT * k0T^(one(T) + αT)
    bandwidth = scale_unit * d_star
    density = bandwidth / (2T(π))

    # Exact continuum asymptotic regime, exponent, and leading equivalent (T16 Appendix C).
    p_exp, q_exp = one(T), αT
    hi_cut = one(T) + 2*max(p_exp, q_exp)
    if sided === :positive && abs(αT - one(T)) <= 64*eps(T)
        regime = :affine_degenerate
        scaling_exp = zero(T)
        asym_d = zero(T)
    else
        regime = γT < hi_cut - 64*eps(T) ? :ultraviolet_divergent :
                 abs(γT - hi_cut) <= 64*eps(T) ? :logarithmic_borderline : :ultraviolet_convergent
        if s0 < -64*eps(T)
            A_neg(v) = (-s0)/(v - s0)
            a2 = (A_neg(T(2)) - ι*A_neg(one(T))^2)*(A_neg(2*q_exp) - A_neg(q_exp)^2) -
                 ι*(A_neg(one(T) + q_exp) - A_neg(one(T))*A_neg(q_exp))^2
            scaling_exp = p_exp + q_exp
            asym_d = R^scaling_exp * sqrt(max(zero(T), a2))
        elseif abs(s0) <= 64*eps(T)
            scaling_exp = p_exp + q_exp
            asym_d = (R^scaling_exp / logR) * sqrt(max(zero(T), inv(4*p_exp*q_exp) - ι/(p_exp + q_exp)^2))
        elseif s0 > 2*max(p_exp, q_exp) + 64*eps(T)
            A_pos(v) = s0/(s0 - v)
            a2 = (A_pos(T(2)) - ι*A_pos(one(T))^2)*(A_pos(2*q_exp) - A_pos(q_exp)^2) -
                 ι*(A_pos(one(T) + q_exp) - A_pos(one(T))*A_pos(q_exp))^2
            scaling_exp = zero(T)
            asym_d = sqrt(max(zero(T), a2))
        else
            function B_term(v, e_sub)
                if 2*v > s0 + 64*eps(T)
                    return (s0*R^(2*v - s0)/(2*v - s0), 2*v - s0)
                elseif abs(2*v - s0) <= 64*eps(T)
                    return (s0*logR, zero(T))
                else
                    return (s0/(s0 - 2*v) - e_sub*(s0/(s0 - v))^2, zero(T))
                end
            end
            Bp, ep = B_term(p_exp, ι)
            Bq, eq = B_term(q_exp, one(T))
            corr = if s0 < 2*min(p_exp, q_exp) - 64*eps(T)
                sqrt(max(zero(T), one(T) - ι*(2*p_exp - s0)*(2*q_exp - s0)/(p_exp + q_exp - s0)^2))
            else
                one(T)
            end
            scaling_exp = (ep + eq) / 2
            asym_d = sqrt(max(zero(T), Bp*Bq)) * corr
        end
    end
    asym_density = scale_unit * asym_d / (2T(π))
    return (; density, bandwidth, dimensionless_bandwidth = d_star,
            asymptotic_density = asym_density, asymptotic_dimensionless = asym_d,
            scaling_exponent = scaling_exp, regime, sided, lattice)
end

"""
    gaussian_charge_correlation(f, df, d2f, radii)
    gaussian_charge_correlation(r, dr, d2r, shifts)

Compute the exact signed distinct-pair phase-singularity correlation `G(h)` for
a stationary proper complex Gaussian wave, supporting both real isotropic radial
correlations `f(s)` and general anisotropic complex correlations `r(h)`.

- Isotropic real radial correlation `f(s)` (with `f(0) = 1`, first derivative
  `df(s)`, and second derivative `d2f(s)`): evaluates the formula of
  [Berry and Dennis (2000)](@cite:Berry2000), Eqs. (2.23)–(2.24) and
  (4.46)–(4.47),
  `G(s) = (1 / (2 π² s)) (f'(s) f''(s)/(1 − f(s)²) + f(s) f'(s)³/(1 − f(s)²)²)`,
  together with the exact closed-form cumulative screening integral
  `∫₀^R 2π s G(s) ds = (1 / (2π)) (f'(R)² / (1 − f(R)²) − (−f''(0)))`, which
  approaches `−ρ` under topological charge screening.
- General anisotropic complex correlation `r(h)` (with gradient `dr(h) = (∂₁r, ∂₂r)`
  and 2 × 2 Hessian `d2r(h)` at two-component shifts `shifts`): evaluates the
  exact `4 × 4` conditional Schur-complement formula without assuming isotropy
  or symmetry about the carrier ([Dennis (2003)](@cite:Dennis2003);
  [Foltin (2003)](@cite:Foltin2003); [Wilkinson (2004)](@cite:Wilkinson2004)).

```jldoctest
julia> using WaveTurbulence

julia> f(s) = exp(-s^2/2); df(s) = -s*exp(-s^2/2); d2f(s) = (s^2 - 1)*exp(-s^2/2);

julia> c = gaussian_charge_correlation(f, df, d2f, [1.0, 2.0, 3.0]);

julia> round.(c.screening_integral; digits = 5)
3-element Vector{Float64}:
 -0.06653
 -0.14728
 -0.15898
```
"""
function gaussian_charge_correlation(f::Function, df::Function, d2f::Function,
                                     radii::AbstractVector{<:Real})
    isempty(radii) && throw(ArgumentError("give at least one positive radius"))
    T = float(eltype(radii))
    rs = T[positive(T, "radii", s) for s in radii]
    f0 = T(f(zero(T)))
    abs(f0 - one(T)) <= 100*eps(T) || throw(ArgumentError("radial correlation must satisfy f(0) = 1 (got $f0)"))
    c0 = -T(d2f(zero(T)))
    c0 > 0 && isfinite(c0) || throw(ArgumentError("require -f''(0) > 0 for positive spectral covariance (got $c0)"))
    ρ = c0 / (2T(π))
    G = Vector{T}(undef, Base.length(rs))
    scr = Vector{T}(undef, Base.length(rs))
    gl_x = T[]; gl_w = T[]
    for (i, s) in enumerate(rs)
        fs = T(f(s))
        dfs = T(df(s))
        d2fs = T(d2f(s))
        omf2_raw = one(T) - fs*fs
        if omf2_raw < T(0.05)
            # Cancellation-free 1 - f(s) = -∫_0^s f'(t) dt via 6-point Gauss-Legendre.
            if isempty(gl_x)
                gl_x, gl_w = gauss_legendre_nodes(T, 6)
            end
            d = zero(T)
            for k in 1:6
                d -= gl_w[k] * T(df(s*(gl_x[k] + one(T))/2))
            end
            d *= s / 2
            omf2 = d * (T(2) - d)
            omf2 > 0 || throw(ArgumentError("require |f(s)| < 1 at s = $s (got $fs)"))
            num = (2*d*d2fs + dfs*dfs) - d*(d*d2fs + dfs*dfs)
            G[i] = (dfs * num) / (2*T(π)^2*s*omf2*omf2)
            scr[i] = (dfs*dfs/omf2 - c0) / (2T(π))
        else
            omf2_raw > 0 || throw(ArgumentError("require |f(s)| < 1 at s = $s (got $fs)"))
            G[i] = (dfs*d2fs/omf2_raw + fs*(dfs^3)/(omf2_raw*omf2_raw)) / (2*T(π)^2*s)
            scr[i] = (dfs*dfs/omf2_raw - c0) / (2T(π))
        end
    end
    return (; radii = rs, G, g_charge = G ./ (ρ*ρ),
            screening_integral = scr, screening_ratio = -scr ./ ρ, density = ρ)
end

function gaussian_charge_correlation(r::Function, dr::Function, d2r::Function,
                                     shifts::AbstractVector{<:Tuple{Real, Real}})
    isempty(shifts) && throw(ArgumentError("give at least one nonzero shift (hx, hy)"))
    T = float(promote_type(typeof(shifts[1][1]), typeof(shifts[1][2])))
    z0 = (zero(T), zero(T))
    r0 = Complex{T}(r(z0))
    abs(r0 - one(T)) <= 100*eps(T) || throw(ArgumentError("correlation must satisfy r(0, 0) = 1 (got $r0)"))
    g0 = Complex{T}.(dr(z0))
    H0 = Complex{T}.(d2r(z0))
    size(H0) == (2, 2) || throw(ArgumentError("d2r must return a 2 × 2 Hessian matrix"))
    m1, m2 = imag(g0[1]), imag(g0[2])
    c11 = -real(H0[1, 1]) - m1*m1
    c22 = -real(H0[2, 2]) - m2*m2
    c12 = -real(H0[1, 2]) - m1*m2
    detC = c11*c22 - c12*c12
    detC > 0 || throw(ArgumentError("spectral covariance at the origin must be positive definite"))
    ρ = sqrt(detC) / (2T(π))

    # J0 = [0 -i/2; i/2 0]
    J0 = Complex{T}[0 -im/2; im/2 0]
    G = Vector{T}(undef, Base.length(shifts))
    gl_x = T[]; gl_w = T[]
    for (idx, sh) in enumerate(shifts)
        h = (T(sh[1]), T(sh[2]))
        rh = Complex{T}(r(h))
        omr2_raw = one(T) - abs2(rh)
        gh = Complex{T}.(dr(h))
        Hh = Complex{T}.(d2r(h))
        U = Matrix{Complex{T}}(undef, 4, 4)
        for j in 1:2, i in 1:2
            U[i, j]         = -H0[i, j]
            U[i + 2, j + 2] = -H0[i, j]
            U[i, j + 2]     = -conj(Hh[i, j])
            U[i + 2, j]     = -Hh[i, j]
        end
        if omr2_raw < T(0.05)
            # Cancellation-free small-shift Schur complement via 6-point Gauss-Legendre on
            # δ = 1 - r(h) and dg = dr(h) - dr(0), paired with 2x2 Cholesky of A.
            if isempty(gl_x)
                gl_x, gl_w = gauss_legendre_nodes(T, 6)
            end
            δ = zero(Complex{T})
            dg1 = zero(Complex{T})
            dg2 = zero(Complex{T})
            for k in 1:6
                tk = (gl_x[k] + one(T)) / 2
                pt = (tk*h[1], tk*h[2])
                gt = Complex{T}.(dr(pt))
                Ht = Complex{T}.(d2r(pt))
                δ -= gl_w[k] * (h[1]*gt[1] + h[2]*gt[2])
                dg1 += gl_w[k] * (Ht[1, 1]*h[1] + Ht[1, 2]*h[2])
                dg2 += gl_w[k] * (Ht[2, 1]*h[1] + Ht[2, 2]*h[2])
            end
            δ /= 2; dg1 /= 2; dg2 /= 2
            omr2 = 2*real(δ) - abs2(δ)
            omr2 > 0 || throw(ArgumentError("require |r(h)| < 1 at shift $h (got |r| = $(abs(rh)))"))
            gh_c = (g0[1] + dg1, g0[2] + dg2)
            b1 = Complex{T}[g0[1], g0[2], gh_c[1], gh_c[2]]
            v = Complex{T}[-(conj(dg1) + conj(g0[1]) + g0[1]) + conj(δ)*g0[1],
                           -(conj(dg2) + conj(g0[2]) + g0[2]) + conj(δ)*g0[2],
                           -dg1 + conj(δ)*gh_c[1],
                           -dg2 + conj(δ)*gh_c[2]]
            S = (U - b1 * b1') - (v * v') ./ omr2
        else
            omr2 = omr2_raw
            omr2 > 0 || throw(ArgumentError("require |r(h)| < 1 at shift $h (got |r| = $(abs(rh)))"))
            B = Matrix{Complex{T}}(undef, 4, 2)
            B[1, 1] = g0[1];      B[1, 2] = -conj(gh[1])
            B[2, 1] = g0[2];      B[2, 2] = -conj(gh[2])
            B[3, 1] = gh[1];      B[3, 2] = g0[1]
            B[4, 1] = gh[2];      B[4, 2] = g0[2]
            inv_om = inv(omr2)
            Ainv = Complex{T}[inv_om  -conj(rh)*inv_om; -rh*inv_om  inv_om]
            S = U - B * Ainv * B'
        end
        S00 = @view S[1:2, 1:2]
        S01 = @view S[1:2, 3:4]
        S10 = @view S[3:4, 1:2]
        S11 = @view S[3:4, 3:4]
        tr0 = J0[1, 2]*S00[2, 1] + J0[2, 1]*S00[1, 2]
        tr1 = J0[1, 2]*S11[2, 1] + J0[2, 1]*S11[1, 2]
        M1 = J0 * S01
        M2 = J0 * S10
        tr01 = M1[1, 1]*M2[1, 1] + M1[1, 2]*M2[2, 1] + M1[2, 1]*M2[1, 2] + M1[2, 2]*M2[2, 2]
        G[idx] = real(tr0*tr1 + tr01) / (T(π)^2 * omr2)
    end
    return (; shifts = [(T(s[1]), T(s[2])) for s in shifts], G, g_charge = G ./ (ρ*ρ), density = ρ)
end

"""
    singularity_correlations(sings, radii; periodic = (true, false),
                             lengths = nothing, area = nothing,
                             window_sizes = nothing)

Measure empirical pair correlations, topological charge screening, nearest-neighbour
charge pairing, and tiled-window net-charge variance from a catalogue of phase
singularities (such as the output of [`phase_singularities`](@ref)), testing the
screening sum rule `∫ G(h) dh = −ρ` and perimeter-law charge fluctuations of
[Berry and Dennis (2000a)](@cite:Berry2000),
[Berry and Dennis (2000b)](@cite:Berry2000a), and
[Wilkinson (2004)](@cite:Wilkinson2004).

Given strictly increasing positive `radii` `R₁ < R₂ < … < R_m`, evaluates the
cumulative signed distinct-pair integral `screening_integral[k]` up to `R_k`
(summing ordered pairs with `r ⩽ R_k`, excluding self-pairs, and dividing by
`area`), shell signed pair density `G`, shell unsigned radial distribution
function `g`, `opposite_neighbour_fraction`, `median_nn_distance`, and
`median_opposite_distance`. When `lengths = (Lx, Ly)` and `window_sizes` are
supplied, also computes tiled square-window charge variance `window_variance`.

```jldoctest
julia> using WaveTurbulence, Random

julia> ψ = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/2), 64, 64;
                                  length = (16.0, 16.0), rng = Xoshiro(9));

julia> s = phase_singularities(ψ; length = (16.0, 16.0), periodic = (true, true));

julia> sc = singularity_correlations(s, [1.0, 2.0, 3.0];
                                     periodic = (true, true), lengths = (16.0, 16.0));

julia> sc.screening_integral[end] < 0, sc.opposite_neighbour_fraction > 0.5
(true, true)
```
"""
function singularity_correlations(sings::NamedTuple, radii::AbstractVector{<:Real};
                                  periodic = (true, false), lengths = nothing,
                                  area = nothing, window_sizes = nothing)
    haskey(sings, :x) && haskey(sings, :y) && haskey(sings, :charge) ||
        throw(ArgumentError("give the output of phase_singularities or a NamedTuple with x, y and charge"))
    px, py = parse_periodic(periodic)
    T = float(promote_type(eltype(sings.x), eltype(sings.y), eltype(radii)))
    xs, ys = T.(sings.x), T.(sings.y)
    qs = Int.(sings.charge)
    n = Base.length(xs)
    Base.length(ys) == n && Base.length(qs) == n ||
        throw(ArgumentError("x, y and charge must have the same length"))
    isempty(radii) && throw(ArgumentError("give at least one positive radius"))
    rs = T[positive(T, "radii", r) for r in radii]
    all(i -> rs[i] < rs[i + 1], 1:Base.length(rs)-1) ||
        throw(ArgumentError("radii must be strictly increasing positive numbers"))

    if px || py
        !isnothing(lengths) && lengths isa Tuple && Base.length(lengths) == 2 ||
            throw(ArgumentError("give lengths = (Lx, Ly) when any axis is periodic"))
    end
    Lx, Ly = if isnothing(lengths)
        (zero(T), zero(T))
    else
        lengths isa Tuple && Base.length(lengths) == 2 ||
            throw(ArgumentError("give lengths as a pair (Lx, Ly)"))
        (positive(T, "Lx", lengths[1]), positive(T, "Ly", lengths[2]))
    end
    A = if !isnothing(area)
        positive(T, "area", area)
    elseif haskey(sings, :area)
        positive(T, "area", sings.area)
    elseif !isnothing(lengths)
        Lx * Ly
    else
        throw(ArgumentError("give area or lengths = (Lx, Ly)"))
    end

    m = Base.length(rs)
    ρ = T(n) / A
    shell_signed = zeros(T, m)
    shell_unsigned = zeros(T, m)
    nn_dist = fill(T(Inf), n)
    nn_opp = falses(n)
    opp_dist = fill(T(Inf), n)

    @inbounds for i in 1:n
        xi, yi, qi = xs[i], ys[i], qs[i]
        for j in i+1:n
            dx = min_image_diff(xi, xs[j], Lx, px)
            dy = min_image_diff(yi, ys[j], Ly, py)
            d = hypot(dx, dy)
            qp = qi * qs[j]
            if d < nn_dist[i]
                nn_dist[i] = d; nn_opp[i] = (qp < 0)
            end
            if d < nn_dist[j]
                nn_dist[j] = d; nn_opp[j] = (qp < 0)
            end
            if qp < 0
                d < opp_dist[i] && (opp_dist[i] = d)
                d < opp_dist[j] && (opp_dist[j] = d)
            end
            if d <= rs[m]
                bin = searchsortedfirst(rs, d)
                # Count both ordered pairs (i, j) and (j, i).
                shell_signed[bin] += T(2 * qp)
                shell_unsigned[bin] += T(2)
            end
        end
    end

    cum_signed = cumsum(shell_signed) ./ A
    G = Vector{T}(undef, m)
    g = Vector{T}(undef, m)
    for k in 1:m
        r_lo = k == 1 ? zero(T) : rs[k - 1]
        ring = T(π) * (rs[k]*rs[k] - r_lo*r_lo)
        G[k] = shell_signed[k] / (A * ring)
        g[k] = ρ > 0 ? shell_unsigned[k] / (A * ρ * ρ * ring) : T(NaN)
    end
    scr_ratio = ρ > 0 ? -cum_signed ./ ρ : fill(T(NaN), m)
    opp_frac = n >= 2 ? T(count(nn_opp)) / T(n) : T(NaN)
    med_nn = n >= 2 ? middle(nn_dist) : T(NaN)
    finite_opp = [d for d in opp_dist if isfinite(d)]
    med_opp = isempty(finite_opp) ? T(NaN) : middle(finite_opp)

    win_var = T[]
    if !isnothing(window_sizes)
        !isnothing(lengths) || throw(ArgumentError("give lengths = (Lx, Ly) when window_sizes is set"))
        ws = T[positive(T, "window_sizes", w) for w in window_sizes]
        win_var = Vector{T}(undef, Base.length(ws))
        for (idx, w) in enumerate(ws)
            bx = floor(Int, Lx / w)
            by = floor(Int, Ly / w)
            if bx < 1 || by < 1 || bx * by < 2
                win_var[idx] = T(NaN)
                continue
            end
            Q_box = zeros(Int, bx, by)
            for i in 1:n
                ix = floor(Int, xs[i] / w) + 1
                iy = floor(Int, ys[i] / w) + 1
                if 1 <= ix <= bx && 1 <= iy <= by
                    Q_box[ix, iy] += qs[i]
                end
            end
            nb = bx * by
            μ = T(sum(Q_box)) / T(nb)
            win_var[idx] = sum(q -> (T(q) - μ)^2, Q_box) / T(nb - 1)
        end
    end

    return (; radii = rs, G, g, screening_integral = cum_signed, screening_ratio = scr_ratio,
            density = ρ, opposite_neighbour_fraction = opp_frac,
            median_nn_distance = med_nn, median_opposite_distance = med_opp,
            window_variance = win_var)
end

"""
    local_spectral_decomposition(field; tiles = (4, 4), length = nothing,
                                 dx = nothing, dy = nothing, dt = nothing,
                                 periodic = (true, false), guard = 0)

Decompose the gap between the global Gaussian reference bandwidth `d(A + H)`
and the area-averaged local bandwidth `E[d(C_j)]` across equal-area rectangular
tiles into three exact physical contributions, following the slow-spectrum
theory motivated by [Beck and Cohen (2003)](@cite:Beck2003) and Minkowski's
determinant inequality ([Horn and Johnson (2012)](@cite:Horn2012), Theorem
7.8.21):

    d(A + H) − E[d(C_j)] = [d(A + H) − d(A)] + [d(A) − E[w_j d(C_j)]] + Cov(w_j, d(C_j)),

where `w_j = P_j / E[P_j]` is the relative power of tile `j`, `A = E[w_j C_j]`,
and `H = E[w_j (m_j − m)(m_j − m)ᵀ]`. The first two terms (`carrier_spread` and
`shape_mixing`) are strictly nonnegative; the third (`power_bandwidth_cov`) can
take either sign, allowing a locally narrower hot state to produce a true excess
of zeros above the pooled Gaussian reference (`local_density > global_density`).

```jldoctest
julia> using WaveTurbulence

julia> x = 2π .* (0:31) ./ 32; t = 2π .* (0:31) ./ 32;

julia> ψ = [cis(2xi - ti) + 0.7*cis(5xi - 2ti) + 0.5*cis(9xi - 3ti) for xi in x, ti in t];

julia> d = local_spectral_decomposition(ψ; tiles = (2, 2), periodic = (true, true));

julia> abs((d.global_bandwidth - d.area_bandwidth) -
           (d.carrier_spread + d.shape_mixing + d.power_bandwidth_cov)) < 1e-13
true
```
"""
function local_spectral_decomposition(field; tiles = (4, 4), length = nothing,
                                      dx = nothing, dy = nothing, dt = nothing,
                                      periodic = (true, false), guard = 0)
    z = complex_field_2d(field)
    T = real(eltype(z))
    nx, ny = size(z)
    geom = grid_geometry(T, nx, ny; length, dx, dy, dt, periodic)
    (; sx, sy, px, py) = geom
    gx, gy = parse_guard(guard, nx, ny, px, py)

    tiles isa Tuple{Integer, Integer} && !(tiles[1] isa Bool) && !(tiles[2] isa Bool) ||
        throw(ArgumentError("give tiles as a pair of positive integers (tx, ty)"))
    tx, ty = whole("tiles[1]", tiles[1], 1), whole("tiles[2]", tiles[2], 1)

    pre_z = safe_field_scale(z)
    z_sc = z ./ pre_z
    zx = diff_axis(z_sc, 1, sx, px)
    zy = diff_axis(z_sc, 2, sy, py)
    mx = nx - 2*gx
    my = ny - 2*gy
    bx = mx ÷ tx
    by = my ÷ ty
    bx >= 1 && by >= 1 || throw(ArgumentError("too many tiles ($tx, $ty) for retained size ($mx, $my)"))

    # Retain exact equal-area grid block (tx*bx, ty*by) centred in the guarded region.
    ox = gx + (mx - tx*bx) ÷ 2
    oy = gy + (my - ty*by) ÷ 2

    ntiles = tx * ty
    tile_P = Vector{T}(undef, ntiles)
    tile_m = Vector{Tuple{T,T}}(undef, ntiles)
    tile_C = Vector{Matrix{T}}(undef, ntiles)
    tile_d = Vector{T}(undef, ntiles)
    idx = 0
    for jy in 1:ty, jx in 1:tx
        idx += 1
        rx = (ox + (jx - 1)*bx + 1):(ox + jx*bx)
        ry = (oy + (jy - 1)*by + 1):(oy + jy*by)
        mom = field_spectral_moments(@view(z_sc[rx, ry]), @view(zx[rx, ry]), @view(zy[rx, ry]))
        tile_P[idx] = mom.power
        tile_m[idx] = mom.carrier
        tile_C[idx] = mom.covariance
        tile_d[idx] = mom.bandwidth
    end

    mean_P = sum(tile_P) / T(ntiles)
    w = tile_P ./ mean_P
    m1 = sum(w[i]*tile_m[i][1] for i in 1:ntiles) / T(ntiles)
    m2 = sum(w[i]*tile_m[i][2] for i in 1:ntiles) / T(ntiles)

    A = zeros(T, 2, 2)
    H = zeros(T, 2, 2)
    for i in 1:ntiles
        A .+= (w[i] / T(ntiles)) .* tile_C[i]
        dm1 = tile_m[i][1] - m1
        dm2 = tile_m[i][2] - m2
        wt = w[i] / T(ntiles)
        H[1, 1] += wt * dm1 * dm1
        H[1, 2] += wt * dm1 * dm2
        H[2, 1] += wt * dm1 * dm2
        H[2, 2] += wt * dm2 * dm2
    end
    C_glob = A .+ H
    d_glob = sqrt(max(zero(T), C_glob[1, 1]*C_glob[2, 2] - C_glob[1, 2]^2))
    d_A = sqrt(max(zero(T), A[1, 1]*A[2, 2] - A[1, 2]^2))
    power_bw = sum(w[i]*tile_d[i] for i in 1:ntiles) / T(ntiles)
    area_bw = sum(tile_d) / T(ntiles)

    carrier_spread = d_glob - d_A
    shape_mixing = d_A - power_bw
    power_bandwidth_cov = power_bw - area_bw

    return (; global_bandwidth = d_glob, area_bandwidth = area_bw,
            power_bandwidth = power_bw,
            global_density = d_glob/(2T(π)), local_density = area_bw/(2T(π)),
            ratio = d_glob > 0 ? area_bw / d_glob : T(NaN),
            carrier_spread, shape_mixing, power_bandwidth_cov,
            global_covariance = C_glob, mean_local_covariance = A, carrier_covariance = H,
            tile_weights = reshape(w, tx, ty), tile_bandwidths = reshape(tile_d, tx, ty),
            tiles = (tx, ty))
end

# Generic-precision modified Bessel functions exp(-x)*I_0(x) and exp(-x)*I_1(x) for x ⩾ 0.
# Crossover x_cut scales dynamically with -log(eps(T))/2 so Float32, Float64, Double64, and
# BigFloat all reach full machine precision across the entire nonnegative real line.
function bessel_i0_i1_scaled(x::T) where T<:AbstractFloat
    x_cut = max(T(14), -log(eps(T)) / 2 + T(4))
    if x <= x_cut
        # Direct power series in (x/2)^2, scaled by exp(-x).
        y = (x / 2)^2
        s0 = one(T); t0 = one(T)
        s1 = x / 2;  t1 = x / 2
        k = 1
        while k <= 5000
            t0 *= y / T(k * k)
            t1 *= y / T(k * (k + 1))
            s0 += t0
            s1 += t1
            !(abs(t0) > eps(T)*abs(s0) || abs(t1) > eps(T)*max(abs(s1), one(T))) && break
            k += 1
        end
        ex = exp(-x)
        return s0*ex, s1*ex
    else
        # Asymptotic Hankel expansion (Abramowitz & Stegun 9.7.1):
        # term k multiplies by ((2k - 1)^2 - 4 ν^2) / (8 k x).
        inv8x = inv(8*x)
        s0 = one(T); t0 = one(T)
        s1 = one(T); t1 = one(T)
        max_k = max(40, ceil(Int, Float64(2*x_cut)) + 20)
        for k in 1:max_k
            m = T(2k - 1)
            t0_new = t0 * (m*m) * inv8x / T(k)
            t1_new = t1 * (m*m - T(4)) * inv8x / T(k)
            if (abs(t0_new) > abs(t0) || abs(t1_new) > abs(t1)) && k > 4
                break
            end
            t0 = t0_new; t1 = t1_new
            s0 += t0; s1 += t1
            !(abs(t0) > eps(T)*abs(s0) || abs(t1) > eps(T)*abs(s1)) && break
        end
        pref = inv(sqrt(2*T(π)*x))
        return pref*s0, pref*s1
    end
end

# Exact generic-precision Marcum Q-function Q_1(h, u) = P(|G + h e^{i Θ}| ⩾ u)
# via Poisson-weighted upper regularized gamma series centred at the Poisson mode λ = h²/2.
function marcum_q1(h::T, u::T) where T<:AbstractFloat
    iszero(u) && return one(T)
    if iszero(h)
        arg = (u / sqrt(T(2)))^2
        return (!isfinite(arg) || arg > -log(floatmin(T)) + T(10)) ? zero(T) : exp(-arg)
    end
    # Extreme-tail guard against overflow of h^2 or u^2.
    tail_lim = sqrt(-2*log(floatmin(T))) + T(8)
    u > h + tail_lim && return zero(T)
    h > u + tail_lim && return one(T)
    λ = (h * h) / 2
    y = (u * u) / 2
    if !isfinite(λ) || !isfinite(y)
        return h >= u ? one(T) : zero(T)
    end
    # Start at mode k0 = floor(λ) where Poisson weight p_k = exp(-λ) λ^k / k! is largest.
    k0 = floor(Int, Float64(λ))
    log_p0 = -λ + T(k0)*log(λ) - T(loggamma(T(k0 + 1)))
    p0 = exp(log_p0)
    _, q0 = gamma_shares(T(k0 + 1), y)
    # Upper gamma recurrence: Q(k+1, y) = Q(k, y) + exp(-y) y^k / k!.
    log_r0 = -y + T(k0)*log(y) - T(loggamma(T(k0 + 1)))
    r0 = exp(log_r0)
    total = p0 * q0
    # Upward sum k = k0 + 1, k0 + 2, ...
    pk = p0; qk = q0; rk = r0
    k = k0
    while k < k0 + 50_000
        k += 1
        pk *= λ / T(k)
        rk *= y / T(k)
        qk = min(one(T), qk + rk)
        term = pk * qk
        total += term
        !(term > eps(T)*max(total, one(T))) && !(pk > eps(T)*max(total, one(T))) && break
    end
    # Downward sum k = k0 - 1, k0 - 2, ..., 0
    pk = p0; qk = q0; rk = r0
    k = k0
    while k > 0
        qk = max(zero(T), qk - rk)
        pk *= T(k) / λ
        rk *= T(k) / y
        k -= 1
        term = pk * qk
        total += term
        !(pk > eps(T)*max(total, one(T))) && break
    end
    return clamp(total, zero(T), one(T))
end

"""
    euler_characteristic_curve(field, levels; length = nothing, dx = nothing,
                               dy = nothing, dt = nothing,
                               periodic = (true, false), normalize = true,
                               boundary_correction = true, offset = 0)

Compute the amplitude excursion Euler characteristic curve `χ(A_Q)` and bright
component count `β₀(A_Q)` across thresholds `Q ∈ levels` for
`A_Q = {|ψ| ⩾ Q s}`, together with the exact anisotropic Gaussian kinematic
reference curves of [Adler (1981)](@cite:Adler1981), Theorem 7.3.1 (corrected
for general anisotropic `√(det C)`), [Worsley (1994)](@cite:Worsley1994),
Corollary 3.6, [Adler and Taylor (2007)](@cite:Adler2007), pp. 427–428, and
[Fedele et al. (2012)](@cite:Fedele2012e).

The empirical curve is evaluated on the triangulated upper-excursion simplicial
complex (`V − E + F`). With `boundary_correction = true`, half of the boundary
Euler characteristic is subtracted on non-periodic ends so that for thresholds
`Q` above the grid-sampling amplitude around off-grid zeros and below the lowest
saddle passes, the curve equals minus the interior phase-singularity count and
connects smoothly to bright extreme islands at `Q ⩾ 3` (below the smallest
grid-vertex amplitude near every zero, all vertices activate and `χ` returns to
the domain's Euler characteristic). Passing a positive coherent carrier amplitude
`offset = h` (in quadrature units) evaluates the exact noncentral-`χ²` Gaussian
kinematic formula of [Taylor (2006)](@cite:Taylor2006a), Lemma 5.1.

```jldoctest
julia> using WaveTurbulence

julia> x = 2π .* (0:31) ./ 32; t = 2π .* (0:31) ./ 32;

julia> ψ = [1.0 + 0.8*cis(xi) + 0.6*cis(ti) for xi in x, ti in t];

julia> ec = euler_characteristic_curve(ψ, [0.1, 1.0, 2.0]; periodic = (true, true));

julia> ec.euler[1], ec.betti0[end]
(-2.0, 1)
```
"""
function euler_characteristic_curve(field, levels::AbstractVector{<:Real};
                                    length = nothing, dx = nothing, dy = nothing, dt = nothing,
                                    periodic = (true, false), normalize::Bool = true,
                                    boundary_correction::Bool = true, offset::Real = 0)
    z = complex_field_2d(field)
    T = float(promote_type(real(eltype(z)), eltype(levels), typeof(offset)))
    zT = Complex{T}.(z)
    nx, ny = size(zT)
    geom = grid_geometry(T, nx, ny; length, dx, dy, dt, periodic)
    (; sx, sy, Lx, Ly, area, ncx, ncy, px, py) = geom
    isempty(levels) && throw(ArgumentError("give at least one threshold level"))
    lv = T.(levels)
    all(x -> isfinite(x) && x >= 0, lv) || throw(ArgumentError("levels must be finite and nonnegative"))
    h_off = T(offset)
    isfinite(h_off) && h_off >= 0 || throw(ArgumentError("offset must be finite and nonnegative"))

    pre = safe_field_scale(zT)
    z_unit = zT ./ pre
    s_unit = sqrt(sum(abs2, z_unit) / (2 * T(Base.length(zT))))
    s_unit > 0 || throw(ArgumentError("the wave field is identically zero"))
    s_field = pre * s_unit
    scale = normalize ? s_field : one(T)
    amp = normalize ? (abs.(z_unit) ./ s_unit) : abs.(zT)

    # Spectral covariance on scaled unit field (invariant to extreme 1e±170 amplitudes).
    zx = diff_axis(z_unit, 1, sx, px)
    zy = diff_axis(z_unit, 2, sy, py)
    mom = field_spectral_moments(z_unit, zx, zy)
    bw = mom.bandwidth
    c11 = mom.covariance[1, 1]
    c22 = mom.covariance[2, 2]

    n_lv = Base.length(lv)
    euler_full = Vector{T}(undef, n_lv)
    euler_out = Vector{T}(undef, n_lv)
    betti0 = Vector{Int}(undef, n_lv)

    # Active mask and union-find buffer for connected components β₀.
    active = falses(nx, ny)
    uf_parent = Vector{Int}(undef, nx * ny)
    @inline lin(i, j) = (j - 1)*nx + i
    function uf_find(a::Int)
        while uf_parent[a] != a
            uf_parent[a] = uf_parent[uf_parent[a]]
            a = uf_parent[a]
        end
        return a
    end
    @inline function uf_union!(a::Int, b::Int, comps::Int)
        ra, rb = uf_find(a), uf_find(b)
        if ra != rb
            uf_parent[rb] = ra
            return comps - 1
        end
        return comps
    end

    for (li, Q) in enumerate(lv)
        V = 0
        @inbounds for j in 1:ny, i in 1:nx
            a = amp[i, j] >= Q
            active[i, j] = a
            idx = lin(i, j)
            uf_parent[idx] = idx
            a && (V += 1)
        end
        comps = V
        E = 0
        F = 0
        # Horizontal edges (i, j) -- (i2, j) for i in 1:ncx, j in 1:ny.
        @inbounds for j in 1:ny, i in 1:ncx
            i2 = i == nx ? 1 : i + 1
            if active[i, j] && active[i2, j]
                E += 1
                comps = uf_union!(lin(i, j), lin(i2, j), comps)
            end
        end
        # Vertical edges (i, j) -- (i, j2) for i in 1:nx, j in 1:ncy.
        @inbounds for j in 1:ncy, i in 1:nx
            j2 = j == ny ? 1 : j + 1
            if active[i, j] && active[i, j2]
                E += 1
                comps = uf_union!(lin(i, j), lin(i, j2), comps)
            end
        end
        # Diagonal edges (i, j) -- (i2, j2) and two triangles per cell.
        @inbounds for j in 1:ncy, i in 1:ncx
            i2 = i == nx ? 1 : i + 1
            j2 = j == ny ? 1 : j + 1
            a00 = active[i, j]; a10 = active[i2, j]
            a11 = active[i2, j2]; a01 = active[i, j2]
            if a00 && a11
                E += 1
                comps = uf_union!(lin(i, j), lin(i2, j2), comps)
                a10 && (F += 1)
                a01 && (F += 1)
            end
        end

        χ_f = T(V - E + F)
        euler_full[li] = χ_f
        betti0[li] = comps

        if boundary_correction && !(px && py)
            # Subtract half the 1D Euler characteristic of non-periodic edges (plus corner adjustment).
            χ_bdry = zero(T)
            if !py
                # Bottom edge j = 1 and top edge j = ny.
                for j in (1, ny)
                    vb = count(i -> active[i, j], 1:nx)
                    eb = count(i -> active[i, j] && active[i == nx ? 1 : i + 1, j], 1:ncx)
                    χ_bdry += T(vb - eb) / 2
                end
            end
            if !px
                # Left edge i = 1 and right edge i = nx.
                for i in (1, nx)
                    vb = count(j -> active[i, j], 1:ny)
                    eb = count(j -> active[i, j] && active[i, j == ny ? 1 : j + 1], 1:ncy)
                    χ_bdry += T(vb - eb) / 2
                end
            end
            if !px && !py
                # Each active corner vertex was counted in both edges (1/2 + 1/2 = 1 instead of 3/4):
                # exact interior-plus-half-edge-minus-quarter-corner Euler balance restores +1/4 per active corner.
                corners = Int(active[1, 1]) + Int(active[nx, 1]) + Int(active[1, ny]) + Int(active[nx, ny])
                χ_bdry -= T(corners) / 4
            end
            euler_out[li] = χ_f - χ_bdry
        else
            euler_out[li] = χ_f
        end
    end

    # Exact Gaussian kinematic curve (Adler & Taylor 2007; T16 Eq. 7; Taylor 2006 for offset > 0).
    # Always evaluate in standardised quadrature units Q_std = normalize ? Q : Q / s_field.
    χ_M = T((px ? 0 : 1) * (py ? 0 : 1))
    ℓ_C = (!py ? Lx*sqrt(c11) : zero(T)) + (!px ? Ly*sqrt(c22) : zero(T))
    g_dens = Vector{T}(undef, n_lv)
    g_bulk = Vector{T}(undef, n_lv)
    g_full = Vector{T}(undef, n_lv)
    pref = bw / (2T(π))
    inv_s2pi = inv(sqrt(2T(π)))
    exp_cut = -log(floatmin(T)) + T(20)
    for (li, Q) in enumerate(lv)
        Qs = normalize ? Q : (Q / s_field)
        if iszero(h_off)
            q2h = isfinite(Qs) ? (Qs / sqrt(T(2)))^2 : T(Inf)
            if !isfinite(q2h) || q2h > exp_cut
                g_dens[li] = zero(T)
                g_bulk[li] = zero(T)
                g_full[li] = zero(T)
            else
                eQ = exp(-q2h)
                gd = pref * (Qs*Qs - one(T)) * eQ
                g_dens[li] = gd
                g_bulk[li] = area * gd
                g_full[li] = (iszero(χ_M) ? zero(T) : χ_M*eQ) +
                             (iszero(ℓ_C) ? zero(T) : ℓ_C*Qs*eQ*inv_s2pi) + area*gd
            end
        else
            # Coherent offset G + h exp(i Θ): u = Qs √(1 + h²/2), overflow-safe via hypot.
            u = Qs * hypot(one(T), h_off / sqrt(T(2)))
            diff_uh = u - h_off
            arg_uh = isfinite(diff_uh) ? (diff_uh / sqrt(T(2)))^2 : T(Inf)
            if !isfinite(u) || !isfinite(arg_uh) || arg_uh > exp_cut
                g_dens[li] = zero(T)
                g_bulk[li] = zero(T)
                g_full[li] = iszero(χ_M) ? zero(T) : χ_M * marcum_q1(h_off, u)
            else
                prod_uh = u * h_off
                if isfinite(prod_uh)
                    i0s, i1s = bessel_i0_i1_scaled(prod_uh)
                    ef = exp(-arg_uh)
                    gd = pref * ef * ((u*u - one(T))*i0s - prod_uh*i1s)
                    bdry_term = iszero(ℓ_C) ? zero(T) : ℓ_C * u * ef * i0s * inv_s2pi
                else
                    # Asymptotic limit as u*h -> Inf with finite u - h:
                    # (u^2 - 1) I_0 - u h I_1 ~ (u(u - h) - 1/2) / sqrt(2π u h).
                    ef = exp(-arg_uh)
                    inv_r = inv(sqrt(2*T(π))) / sqrt(u) / sqrt(h_off)
                    gd = pref * ef * (u * diff_uh - T(0.5)) * inv_r
                    bdry_term = iszero(ℓ_C) ? zero(T) : ℓ_C * u * ef * inv_r * inv_s2pi
                end
                g_dens[li] = gd
                g_bulk[li] = area * gd
                g_full[li] = area*gd + bdry_term +
                             (iszero(χ_M) ? zero(T) : χ_M * marcum_q1(h_off, u))
            end
        end
    end

    return (; levels = lv, euler = euler_out, euler_full, density = euler_out ./ area,
            betti0, gaussian_density = g_dens, gaussian_bulk = g_bulk, gaussian_full = g_full,
            scale, area, bandwidth = bw)
end

# Probabilists' Hermite polynomial H_n(x) for n = 0..4.
@inline function hermite_prob(n::Int, x::T) where T<:AbstractFloat
    n == 0 && return one(T)
    n == 1 && return x
    n == 2 && return x*x - one(T)
    n == 3 && return x*(x*x - T(3))
    n == 4 && return (x*x - T(6))*x*x + T(3)
    throw(ArgumentError("unsupported Hermite degree $n"))
end

# Fourth-order cumulant tensor of 6 centred unit-variance variables X = (X_1..X_6),
# returning κ_{ijkl} = E[X_i X_j X_k X_l] − (Σ_{ij} Σ_{kl} + Σ_{ik} Σ_{jl} + Σ_{il} Σ_{jk})
# using the exact empirical covariance Σ of X so finite-sample Gaussian fluctuations cancel cleanly.
function fourth_cumulant_6(X::Matrix{T}) where T<:AbstractFloat
    # X has size (6, N), rows are the 6 variables.
    N = size(X, 2)
    invN = inv(T(N))
    μ = [sum(@view(X[i, :])) * invN for i in 1:6]
    # Empirical covariance Σ_{ij}.
    Σ = zeros(T, 6, 6)
    @inbounds for k in 1:N
        x1 = X[1, k] - μ[1]; x2 = X[2, k] - μ[2]; x3 = X[3, k] - μ[3]
        x4 = X[4, k] - μ[4]; x5 = X[5, k] - μ[5]; x6 = X[6, k] - μ[6]
        xs = (x1, x2, x3, x4, x5, x6)
        for j in 1:6, i in j:6
            Σ[i, j] += xs[i]*xs[j]
        end
    end
    for j in 1:6, i in j:6
        Σ[i, j] *= invN
        Σ[j, i] = Σ[i, j]
    end
    # Exact 4th central moments M4[i, j, k, l] for i <= j <= k <= l (126 entries).
    M4 = zeros(T, 6, 6, 6, 6)
    @inbounds for s in 1:N
        x1 = X[1, s] - μ[1]; x2 = X[2, s] - μ[2]; x3 = X[3, s] - μ[3]
        x4 = X[4, s] - μ[4]; x5 = X[5, s] - μ[5]; x6 = X[6, s] - μ[6]
        xs = (x1, x2, x3, x4, x5, x6)
        for i in 1:6
            xi = xs[i]
            for j in i:6
                xij = xi * xs[j]
                for k in j:6
                    xijk = xij * xs[k]
                    for l in k:6
                        M4[i, j, k, l] += xijk * xs[l]
                    end
                end
            end
        end
    end
    κ = zeros(T, 6, 6, 6, 6)
    for i in 1:6, j in i:6, k in j:6, l in k:6
        val = M4[i, j, k, l]*invN - (Σ[i, j]*Σ[k, l] + Σ[i, k]*Σ[j, l] + Σ[i, l]*Σ[j, k])
        # Fill symmetric tensor for O(1) lookup.
        for (a, b, c, d) in (
            (i,j,k,l),(i,j,l,k),(i,k,j,l),(i,k,l,j),(i,l,j,k),(i,l,k,j),
            (j,i,k,l),(j,i,l,k),(j,k,i,l),(j,k,l,i),(j,l,i,k),(j,l,k,i),
            (k,i,j,l),(k,i,l,j),(k,j,i,l),(k,j,l,i),(k,l,i,j),(k,l,j,i),
            (l,i,j,k),(l,i,k,j),(l,j,i,k),(l,j,k,i),(l,k,i,j),(l,k,j,i))
            κ[a, b, c, d] = val
        end
    end
    return κ, Σ
end

"""
    fourth_order_topology(field; levels = nothing, length = nothing,
                          dx = nothing, dy = nothing, dt = nothing,
                          periodic = (true, false), guard = 0,
                          disc_radius = 0.25)

Compute the fourth-cumulant non-Gaussian prediction for both the relative
phase-singularity density `ρ / ρ_G` and the full amplitude excursion Euler
characteristic density `e₄(Q)` of a stationary phase-invariant complex wave
field, extending [Matsubara (1994)](@cite:Matsubara1994),
[Matsubara (2003)](@cite:Matsubara2003),
[Matsubara (2010)](@cite:Matsubara2010),
[Pogosyan et al. (2009)](@cite:Pogosyan2009),
[Pogosyan et al. (2010)](@cite:Pogosyan2010), and
[Gay et al. (2012)](@cite:Gay2012) to anisotropic complex envelopes.

Demodulating by the mean carrier and whitening into oriented coordinates where
the spectral covariance is `I`, the zero density relative to the matched
Gaussian reference separates into four distinct fourth-cumulant contributions:

    ρ / ρ_G = 1 + [|z|⁴/8 − |z|² ‖M‖_F²/8 − ‖M‖_F⁴/64 + 3 (det M)²/16]₄.

Here `intensity_term = (F − 2)/2` captures one-point flatness `F`, `mixed_term`
captures amplitude–slope correlation, `gradient_norm_term` captures gradient
kurtosis, and `jacobian_term` captures gradient-area fluctuations. Global phase
invariance is enforced exactly over the six sixth-roots of unity
`k π / 3` (`k = 0, …, 5`).
At `Q = 0`, `−euler_density(0) / gaussian_density` agrees identically with
`zero_ratio`.

Also estimates the small-disc Rice factorization (`rice_density_factor` and
`rice_jacobian_factor`) inside `|Z| < disc_radius`, both equal to `1` in
expectation for any stationary proper Gaussian wave.

```jldoctest
julia> using WaveTurbulence, Random

julia> ψ = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/2), 64, 64;
                                  length = (16.0, 16.0), rng = Xoshiro(11));

julia> r = fourth_order_topology(ψ; levels = [0.0, 1.0, 2.0],
                                 length = (16.0, 16.0), periodic = (true, true));

julia> abs(-r.euler_density[1]/r.gaussian_density - r.zero_ratio) < 1e-11
true
```
"""
function fourth_order_topology(field; levels = nothing, length = nothing,
                               dx = nothing, dy = nothing, dt = nothing,
                               periodic = (true, false), guard = 0,
                               disc_radius::Real = 1//4)
    z = complex_field_2d(field)
    T = float(promote_type(real(eltype(z)),
                           isnothing(levels) ? real(eltype(z)) : eltype(levels),
                           typeof(disc_radius)))
    zT = Complex{T}.(z)
    nx, ny = size(zT)
    geom = grid_geometry(T, nx, ny; length, dx, dy, dt, periodic)
    (; sx, sy, px, py) = geom
    gx, gy = parse_guard(guard, nx, ny, px, py)
    r_disc = positive(T, "disc_radius", disc_radius)
    lv = isnothing(levels) ? collect(range(zero(T), T(4); length = 17)) :
        (levels isa AbstractVector{<:Real} ? T.(levels) :
         throw(ArgumentError("give levels as a vector of nonnegative real numbers")))
    isempty(lv) && throw(ArgumentError("give at least one threshold level"))
    all(x -> isfinite(x) && x >= 0, lv) || throw(ArgumentError("levels must be finite and nonnegative"))

    # Pre-scale zT by safe_field_scale so 1e±170 amplitudes never overflow or underflow.
    pre_z = safe_field_scale(zT)
    z_scaled = zT ./ pre_z

    # Compute first derivatives and axis-1 second derivative on the scaled field before trimming guard.
    zx = diff_axis(z_scaled, 1, sx, px; order = 1)
    zy = diff_axis(z_scaled, 2, sy, py; order = 1)
    zxx = diff_axis(z_scaled, 1, sx, px; order = 2)

    rx = (1 + gx):(nx - gx)
    ry = (1 + gy):(ny - gy)
    zv = @view z_scaled[rx, ry]
    zxv = @view zx[rx, ry]
    zyv = @view zy[rx, ry]
    zxxv = @view zxx[rx, ry]

    mom = field_spectral_moments(zv, zxv, zyv)
    m1, m2 = mom.carrier
    c11 = mom.covariance[1, 1]
    c12 = mom.covariance[1, 2]
    d = mom.bandwidth
    d > 0 && c11 > 0 ||
        throw(ArgumentError("spectral covariance is singular: fourth_order_topology requires positive definite C"))
    s = mom.quad_std
    ρ_G = d / (2T(π))

    # Demodulated normalized jet Z = ψ / s (with exp(-i m · p) removed in derivatives):
    # (∂_1 - i m_1) ψ, (∂_2 - i m_2) ψ, (∂_1 - i m_1)^2 ψ.
    # Oriented triangular whitening S = [1/√c11  -c12/(d √c11); 0  √c11/d] satisfies S^T C S = I, det S = 1/d > 0.
    invs = inv(s)
    sc11 = sqrt(c11)
    s11 = inv(sc11)
    s12 = -c12 / (d * sc11)
    s22 = sc11 / d
    invc11 = inv(c11)

    npts = Base.length(zv)
    Z_arr = Vector{Complex{T}}(undef, npts)
    U_arr = Vector{Complex{T}}(undef, npts)
    T_arr = Vector{Complex{T}}(undef, npts)
    K_arr = Vector{Complex{T}}(undef, npts)

    @inbounds for (idx, ci) in enumerate(eachindex(zv))
        ψ0 = zv[ci] * invs
        d1 = (zxv[ci] * invs) - complex(zero(T), m1)*ψ0
        d2 = (zyv[ci] * invs) - complex(zero(T), m2)*ψ0
        d11 = (zxxv[ci] * invs) - complex(zero(T), 2*m1)*(zxv[ci]*invs) - (m1*m1)*ψ0
        Z_arr[idx] = ψ0
        U_arr[idx] = s11 * d1
        T_arr[idx] = s12 * d1 + s22 * d2
        K_arr[idx] = invc11 * d11
    end

    # Compute exact spectral skewness c = -E_P[β^3] = Cov(Re K, Im U) and residual variance v^2 = Var(Re K) - 1 - c^2
    # using the phase-invariant complex correlations Re⟨K̄ Z⟩ = -2, Im⟨Ū K⟩ = -2 c, ⟨|K|²⟩ = 2(1 + c² + v²).
    # Note: for Z = e^{i β y_1}, U = i β Z, K = -β² Z => conj(U) K = (-i β)(-β²) |Z|² = +i β³ |Z|²,
    # so Im⟨conj(U) K⟩ / 2 = E_P[β³] = -c => c = -Im⟨conj(U) K⟩ / (2 N).
    inv2N = inv(2 * T(npts))
    c_skew = zero(T)
    m4_beta = zero(T)
    mean_I = zero(T)
    mean_I2 = zero(T)
    @inbounds for i in 1:npts
        c_skew -= imag(conj(U_arr[i]) * K_arr[i])
        m4_beta += abs2(K_arr[i])
        I_i = abs2(Z_arr[i])
        mean_I += I_i
        mean_I2 += I_i * I_i
    end
    c_skew *= inv2N
    m4_beta *= inv2N
    v2 = m4_beta - one(T) - c_skew*c_skew
    has_v = v2 > 16*eps(T)
    v_curv = has_v ? sqrt(v2) : zero(T)
    mean_I /= T(npts)
    mean_I2 /= T(npts)
    flatness = mean_I2 / (mean_I * mean_I)

    # Exact global phase averaging over the 6 sixth-roots of unity k*π/3 (k = 0..5)
    # annihilates every non-invariant harmonic m = 1, 2, 3, 4, 5 identically so all
    # odd moments vanish and every quadratic and quartic polynomial is strictly U(1)-invariant.
    rotations = ntuple(k -> cis(T(k - 1)*T(π)/3), 6)
    N3 = 6 * npts
    # Jet 1 for zero density: (Re Z, Im Z, Re U, Im U, Re T, Im T).
    X_zero = Matrix{T}(undef, 6, N3)
    # Jet 2 for full Euler curve: (Re Z, Im Z, Re U, Im U, Re T, L) where L = Re(K + Z + i c U)/v.
    X_ec = Matrix{T}(undef, 6, N3)
    col = 0
    @inbounds for rot in rotations
        for i in 1:npts
            col += 1
            zr = rot * Z_arr[i]
            ur = rot * U_arr[i]
            tr = rot * T_arr[i]
            kr = rot * K_arr[i]
            X_zero[1, col] = real(zr); X_zero[2, col] = imag(zr)
            X_zero[3, col] = real(ur); X_zero[4, col] = imag(ur)
            X_zero[5, col] = real(tr); X_zero[6, col] = imag(tr)

            X_ec[1, col] = real(zr); X_ec[2, col] = imag(zr)
            X_ec[3, col] = real(ur); X_ec[4, col] = imag(ur)
            X_ec[5, col] = real(tr)
            X_ec[6, col] = has_v ? (real(kr) + real(zr) - c_skew*imag(ur)) / v_curv : zero(T)
        end
    end

    κz, _ = fourth_cumulant_6(X_zero)
    # Evaluate exact four-term zero-density polynomial (T17 Theorem th:zero4, Eq. 6):
    # |z|^4 = (z1^2 + z2^2)^2 = z1^4 + 2 z1^2 z2^2 + z2^4
    c_z4 = κz[1,1,1,1] + 2*κz[1,1,2,2] + κz[2,2,2,2]
    intensity_term = c_z4 / 8

    # |z|^2 ||M||_F^2 = (z1^2 + z2^2) * (m3^2 + m4^2 + m5^2 + m6^2)
    c_zm = zero(T)
    for zi in (1, 2), mi in (3, 4, 5, 6)
        c_zm += κz[zi, zi, mi, mi]
    end
    mixed_term = -c_zm / 8

    # ||M||_F^4 = (sum_{m=3}^6 M_m^2)^2
    c_m4 = zero(T)
    for mi in 3:6, mj in 3:6
        c_m4 += κz[mi, mi, mj, mj]
    end
    gradient_norm_term = -c_m4 / 64

    # (det M)^2 = (M_{11} M_{22} - M_{21} M_{12})^2 = (x3 x6 - x4 x5)^2
    # = x3^2 x6^2 - 2 x3 x4 x5 x6 + x4^2 x5^2.
    c_det2 = κz[3,3,6,6] - 2*κz[3,4,5,6] + κz[4,4,5,5]
    jacobian_term = (T(3)/16) * c_det2

    zero_ratio = one(T) + intensity_term + mixed_term + gradient_norm_term + jacobian_term
    zero_density = zero_ratio * ρ_G

    # Evaluate full 4th-order Euler characteristic density curve e_4(Q) (T17 Theorem th:ec4, Eq. 8).
    κe, _ = fourth_cumulant_6(X_ec)
    # Collect all multi-indices α = (a, b, u, j, t, l) with |α| = 4 and nonzero weights:
    # H_b(0) != 0 => b even; H_u(0) != 0 => u even; μ_t = (1, 0, 1, 0, -1) => t even;
    # B_{jl}(Q) != 0 => (l == 0 && j in (0, 1, 2)) || (l == 1 && j == 0).
    μ_vec = (one(T), zero(T), one(T), zero(T), -one(T))
    h0_vec = (one(T), zero(T), -one(T), zero(T), T(3))
    fact_vec = (1, 1, 2, 6, 24)

    # Pre-extract contributing terms (a, j, l, coeff_const) where contribution to bracket at Q is
    # coeff_const * H_a(Q) * B_{jl}(Q).
    terms = Tuple{Int, Int, Int, T}[]
    idx_buf = Vector{Int}(undef, 4)
    for a in 0:4, b in 0:2:4-a, u in 0:2:4-a-b, j in 0:min(2, 4-a-b-u), t in 0:2:4-a-b-u-j
        l = 4 - a - b - u - j - t
        (l == 0 || (l == 1 && j == 0 && has_v)) || continue
        # Build the 4 sorted indices into κe.
        pos = 0
        for _ in 1:a; pos += 1; idx_buf[pos] = 1; end
        for _ in 1:b; pos += 1; idx_buf[pos] = 2; end
        for _ in 1:u; pos += 1; idx_buf[pos] = 3; end
        for _ in 1:j; pos += 1; idx_buf[pos] = 4; end
        for _ in 1:t; pos += 1; idx_buf[pos] = 5; end
        for _ in 1:l; pos += 1; idx_buf[pos] = 6; end
        kap = κe[idx_buf[1], idx_buf[2], idx_buf[3], idx_buf[4]]
        iszero(kap) && continue
        denom = T(fact_vec[a+1] * fact_vec[b+1] * fact_vec[u+1] *
                  fact_vec[j+1] * fact_vec[t+1] * fact_vec[l+1])
        w_const = (kap / denom) * h0_vec[b+1] * h0_vec[u+1] * μ_vec[t+1]
        push!(terms, (a, j, l, w_const))
    end

    e4 = Vector{T}(undef, Base.length(lv))
    eg = Vector{T}(undef, Base.length(lv))
    exp_cut = -log(floatmin(T)) + T(20)
    for (li, Q) in enumerate(lv)
        q2h = isfinite(Q) ? (Q / sqrt(T(2)))^2 : T(Inf)
        if !isfinite(q2h) || q2h > exp_cut
            eg[li] = zero(T)
            e4[li] = zero(T)
            continue
        end
        base_f = Q*Q - one(T)
        corr = zero(T)
        for (a, j, l, w_const) in terms
            Bjl = if l == 0
                j == 0 ? base_f : j == 1 ? -Q*c_skew : -T(2)
            else
                # l == 1 && j == 0
                -Q * v_curv
            end
            corr += w_const * hermite_prob(a, Q) * Bjl
        end
        pref_Q = ρ_G * exp(-q2h)
        eg[li] = pref_Q * base_f
        e4[li] = pref_Q * (base_f + corr)
    end

    # Small-disc Rice factorization in whitened quadrature units (exact = 1 for Gaussian at any r_disc > 0).
    # Compare abs(Z) < r_disc directly so tiny r_disc (e.g. 1e-200) never underflows r_disc^2 to 0.
    disc_count = 0
    jac_sum = zero(T)
    @inbounds for i in 1:npts
        if abs(Z_arr[i]) < r_disc
            disc_count += 1
            jac_sum += abs(imag(conj(U_arr[i]) * T_arr[i]))
        end
    end
    r2_half = (r_disc / sqrt(T(2)))^2
    p_gauss_disc = iszero(r2_half) ? zero(T) : -expm1(-r2_half)
    rice_density_factor = if disc_count == 0
        zero(T)
    elseif p_gauss_disc > 0
        (T(disc_count) / T(npts)) / p_gauss_disc
    else
        ((T(disc_count) / T(npts)) / r_disc) * (T(2) / r_disc)
    end
    rice_jacobian_factor = disc_count > 0 ? jac_sum / T(disc_count) : T(NaN)

    return (; zero_ratio, zero_density, gaussian_density = ρ_G,
            intensity_term, mixed_term, gradient_norm_term, jacobian_term,
            flatness, levels = lv, euler_density = e4, gaussian_euler = eg,
            skewness_c = c_skew, curvature_v = v_curv,
            rice_density_factor, rice_jacobian_factor)
end
