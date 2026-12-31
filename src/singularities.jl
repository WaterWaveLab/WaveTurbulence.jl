# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Twice the signed area of the triangle (0, a, b) in the complex plane.
@inline cross2(a::Complex, b::Complex) = real(a)*imag(b) - imag(a)*real(b)

# Overflow- and underflow-free amplitude scale for any complex array: returns maximum |z|
# (or 1 if identically zero) so dividing by it places max |z/scale| == 1 across Float32..BigFloat.
function safe_field_scale(v::AbstractArray{Complex{T}}) where T<:AbstractFloat
    top = zero(T)
    @inbounds for x in v
        a = abs(x)
        a > top && (top = a)
    end
    return iszero(top) ? one(T) : top
end

# Overflow- and underflow-free nonnegative weight normalisation summing to 1.
function normalize_weights(w_raw::Vector{T}, name::String = "weights") where T<:AbstractFloat
    all(x -> isfinite(x) && x >= 0, w_raw) ||
        throw(ArgumentError("$name must be finite and nonnegative"))
    top = maximum(w_raw)
    top > 0 || throw(ArgumentError("$name must have a positive sum"))
    ws = w_raw ./ top
    return ws ./ sum(ws)
end

# Symbolic perturbation z -> z - ε v (ε ↓ 0⁺) with irrational slope v = 1 + i (√5 − 1)/2
# assigns any simple zero lying on a grid vertex or edge to one unique triangle without
# altering generic cells and while preserving exact boundary degree.
@inline function cross2_perturbed(a::Complex{T}, b::Complex{T}) where T<:AbstractFloat
    c = cross2(a, b)
    !iszero(c) && return c
    ϕ = (sqrt(T(5)) - one(T)) / 2
    d = b - a
    # -cross2(1 + i ϕ, d) = -(imag(d) - ϕ * real(d)) = ϕ * real(d) - imag(d)
    return ϕ*real(d) - imag(d)
end

# Exact distance from the origin to the complex line segment joining a and b,
# pre-scaled against overflow and underflow in Float32 and Float64.
function segment_origin_distance(a::Complex{T}, b::Complex{T}) where T<:AbstractFloat
    s = max(abs(a), abs(b))
    iszero(s) && return zero(T)
    a1, b1 = a/s, b/s
    d = b1 - a1
    d2 = abs2(d)
    iszero(d2) && return s*abs(a1)
    t = clamp(-(real(d)*real(a1) + imag(d)*imag(a1))/d2, zero(T), one(T))
    return s*abs(a1 + t*d)
end

# Checked copy of a complex 2D wave field.
function complex_field_2d(field; min_x = 2, min_y = 2, name = "field")
    if field isa AbstractMatrix{<:Real}
        throw(ArgumentError("give a complex $name: lift a real field with analytic_field first"))
    end
    field isa AbstractMatrix{<:Complex} ||
        throw(ArgumentError("give the $name as a matrix of complex numbers"))
    nx, ny = size(field)
    nx >= min_x && ny >= min_y ||
        throw(ArgumentError("give at least $min_x rows and $min_y columns in the $name (got $nx and $ny)"))
    T = real(float(eltype(field)))
    z = Matrix{Complex{T}}(undef, nx, ny)
    @inbounds for j in 1:ny, i in 1:nx
        v = Complex{T}(field[i, j])
        isfinite(v) || throw(ArgumentError("NaN or Inf stands in the $name: cut the gaps out or fill them first"))
        z[i, j] = v
    end
    return z
end

# Checked copy of a complex 3D evolving wave field (nx, ny, nt).
function complex_field_3d(field; min_x = 2, min_y = 2, min_t = 2, name = "field")
    if field isa AbstractArray{<:Real, 3}
        throw(ArgumentError("give a complex $name: lift a real field with analytic_field first"))
    end
    field isa AbstractArray{<:Complex, 3} ||
        throw(ArgumentError("give the $name as a three-dimensional array (nx, ny, nt) of complex numbers"))
    nx, ny, nt = size(field)
    nx >= min_x && ny >= min_y && nt >= min_t ||
        throw(ArgumentError("give at least ($min_x, $min_y, $min_t) entries in the $name (got ($nx, $ny, $nt))"))
    T = real(float(eltype(field)))
    z = Array{Complex{T}, 3}(undef, nx, ny, nt)
    @inbounds for k in 1:nt, j in 1:ny, i in 1:nx
        v = Complex{T}(field[i, j, k])
        isfinite(v) || throw(ArgumentError("NaN or Inf stands in the $name: cut the gaps out or fill them first"))
        z[i, j, k] = v
    end
    return z
end

function parse_periodic(periodic)
    periodic isa Bool && return (periodic, periodic)
    periodic isa Tuple{Bool, Bool} && return periodic
    throw(ArgumentError("periodic must be a Bool or a pair (Bool, Bool) (got $periodic)"))
end

# Resolve grid spacings (sx, sy) and domain extents (Lx, Ly) for a 2D array (nx, ny).
function grid_geometry(::Type{T}, nx::Int, ny::Int;
                       length = nothing, dx = nothing, dy = nothing, dt = nothing,
                       periodic = (true, false)) where T<:AbstractFloat
    px, py = parse_periodic(periodic)
    nx >= (px ? 3 : 2) || throw(ArgumentError("give at least $(px ? 3 : 2) grid points along axis 1 (got $nx)"))
    ny >= (py ? 3 : 2) || throw(ArgumentError("give at least $(py ? 3 : 2) grid points along axis 2 (got $ny)"))
    !isnothing(dy) && !isnothing(dt) &&
        throw(ArgumentError("give either dy or dt for axis 2 spacing, not both"))
    step2 = isnothing(dt) ? dy : dt
    step2_name = isnothing(dt) ? "dy" : "dt"
    ncx = px ? nx : nx - 1
    ncy = py ? ny : ny - 1
    if isnothing(length)
        sx = isnothing(dx) ? one(T) : positive(T, "dx", dx)
        sy = isnothing(step2) ? one(T) : positive(T, step2_name, step2)
    elseif length isa Real
        !isnothing(dx) && throw(ArgumentError("give either length or dx for axis 1, not both"))
        Lx_in = positive(T, "length", length)
        sx = Lx_in / T(ncx)
        sy = isnothing(step2) ? one(T) : positive(T, step2_name, step2)
    elseif length isa Tuple && Base.length(length) == 2
        !isnothing(dx) && throw(ArgumentError("give either length or dx for axis 1, not both"))
        !isnothing(step2) && throw(ArgumentError("give either a two-element length or $step2_name for axis 2, not both"))
        sx = positive(T, "Lx", length[1]) / T(ncx)
        sy = positive(T, "Ly", length[2]) / T(ncy)
    else
        throw(ArgumentError("give length as a positive number or a pair (Lx, Ly)"))
    end
    Lx = sx * T(ncx)
    Ly = sy * T(ncy)
    area = Lx * Ly
    isfinite(area) && area > 0 || throw(ArgumentError("grid spacing gives an unrepresentable domain area in $T"))
    return (; sx, sy, Lx, Ly, area, ncx, ncy, px, py)
end

# Exact triangle charge and barycentric zero coordinates for the piecewise affine interpolant.
function triangle_zero(a::Complex{T}, b::Complex{T}, c::Complex{T}) where T<:AbstractFloat
    s = max(abs(a), abs(b), abs(c))
    iszero(s) && return (0, zero(T), zero(T), zero(T), zero(T))
    a1, b1, c1 = a/s, b/s, c/s
    u = cross2_perturbed(a1, b1)
    v = cross2_perturbed(b1, c1)
    w = cross2_perturbed(c1, a1)
    q = (u > 0 && v > 0 && w > 0) ? 1 : (u < 0 && v < 0 && w < 0) ? -1 : 0
    q == 0 && return (0, zero(T), zero(T), zero(T), zero(T))
    # True (unperturbed) barycentric weights sum to cross2(a1,b1)+cross2(b1,c1)+cross2(c1,a1) = cross2(b1-a1, c1-a1).
    u0, v0, w0 = cross2(a1, b1), cross2(b1, c1), cross2(c1, a1)
    denom = u0 + v0 + w0
    if iszero(denom)
        # Degenerate collinear image; fall back to triangle centroid.
        return (q, T(1)/3, T(1)/3, T(1)/3, zero(T))
    end
    # Barycentric coordinates of origin: λ_a * a1 + λ_b * b1 + λ_c * c1 = 0.
    λa = clamp(v0/denom, zero(T), one(T))
    λb = clamp(w0/denom, zero(T), one(T))
    λc = clamp(u0/denom, zero(T), one(T))
    tot = λa + λb + λc
    λa, λb, λc = λa/tot, λb/tot, λc/tot
    # Scaled Jacobian det(b - a, c - a) = s^2 * cross2(b1 - a1, c1 - a1) = s^2 * denom.
    J_cell = (s * s) * denom
    return (q, λa, λb, λc, J_cell)
end

# Exact phase increment along edge z1 -> z2 in (-π, π], overflow-safe.
@inline function edge_angle(a::Complex{T}, b::Complex{T}) where T<:AbstractFloat
    ra, rb = abs(a), abs(b)
    (iszero(ra) || iszero(rb)) && return T(NaN)
    ua, ub = a/ra, b/rb
    return atan(cross2(ua, ub), real(ua)*real(ub) + imag(ua)*imag(ub))
end

# Exact bilinear zero solver on the unit cell [0, 1]^2 for corners (a, b, c, d)
# in counterclockwise order: (0,0)->a, (1,0)->b, (1,1)->c, (0,1)->d.
# Returns vector of (u, v, q, J_cell) inside [0, 1]^2 (both u- and v-quadratics checked
# so roots on degenerate lines q + r*u == 0 or p + r*v == 0 and close opposite-sign dipoles
# are never missed even in Float32).
function bilinear_cell_zeros(a::Complex{T}, b::Complex{T}, c::Complex{T}, d::Complex{T}) where T<:AbstractFloat
    s = max(abs(a), abs(b), abs(c), abs(d))
    out = Tuple{T,T,Int,T}[]
    iszero(s) && return out
    a1, b1, c1, d1 = a/s, b/s, c/s, d/s
    p = b1 - a1
    q = d1 - a1
    r = a1 - b1 + c1 - d1
    tol_f = 256*eps(T)
    tol_uv = 64*eps(T)

    out_res = T[]
    function push_root!(u_c::T, v_c::T)
        res = abs(a1 + p*u_c + q*v_c + r*(u_c*v_c))
        res <= tol_f || return
        J1 = cross2(p + r*v_c, q + r*u_c)
        sgn = J1 > 0 ? 1 : J1 < 0 ? -1 : 0
        sgn == 0 && return
        # A bilinear map on [0, 1]^2 has Bézout degree ⩽ 2 and opposite Jacobian signs at any
        # pair of distinct simple zeros, so two candidates of the same sign are the same root:
        # keep the one with smaller residual. Opposite-sign roots stay distinct even in Float32.
        for k in eachindex(out)
            uo, vo, qo, _ = out[k]
            if qo == sgn
                if res < out_res[k]
                    out[k] = (u_c, v_c, sgn, (s*s)*J1)
                    out_res[k] = res
                end
                return
            elseif hypot(u_c - uo, v_c - vo) <= 4*eps(T)
                return
            end
        end
        push!(out, (u_c, v_c, sgn, (s*s)*J1))
        push!(out_res, res)
    end

    # Quadratic in u: cross2(q + r u, a1 + p u) = 0.
    A = cross2(r, p)
    B = cross2(r, a1) + cross2(q, p)
    C = cross2(q, a1)
    u_candidates = T[]
    if abs(A) <= 16*eps(T)*(abs(B) + abs(C) + one(T))
        if abs(B) > 16*eps(T)*(abs(C) + one(T))
            push!(u_candidates, -C/B)
        end
    else
        disc = B*B - 4*A*C
        if disc >= -16*eps(T)*max(B*B, abs(4*A*C))
            sd = sqrt(max(disc, zero(T)))
            if iszero(B)
                push!(u_candidates, sd/(2*A), -sd/(2*A))
            else
                t = -(B + copysign(sd, B)) / 2
                push!(u_candidates, t/A)
                !iszero(t) && push!(u_candidates, C/t)
            end
        end
    end
    for u in u_candidates
        (-tol_uv <= u <= one(T) + tol_uv) || continue
        u_c = clamp(u, zero(T), one(T))
        denom_v = q + r*u_c
        d2 = abs2(denom_v)
        d2 <= 16*eps(T)^2 && continue
        num_v = a1 + p*u_c
        v = -(real(denom_v)*real(num_v) + imag(denom_v)*imag(num_v))/d2
        (-tol_uv <= v <= one(T) + tol_uv) || continue
        push_root!(u_c, clamp(v, zero(T), one(T)))
    end

    # Always also check the symmetric quadratic in v (catches roots with q + r*u ≈ 0
    # and sharpens roots where the u-quadratic is nearly degenerate).
    Av = cross2(r, q)
    Bv = cross2(r, a1) + cross2(p, q)
    Cv = cross2(p, a1)
    v_candidates = T[]
    if abs(Av) <= 16*eps(T)*(abs(Bv) + abs(Cv) + one(T))
        abs(Bv) > 16*eps(T)*(abs(Cv) + one(T)) && push!(v_candidates, -Cv/Bv)
    else
        disc = Bv*Bv - 4*Av*Cv
        if disc >= -16*eps(T)*max(Bv*Bv, abs(4*Av*Cv))
            sd = sqrt(max(disc, zero(T)))
            if iszero(Bv)
                push!(v_candidates, sd/(2*Av), -sd/(2*Av))
            else
                t = -(Bv + copysign(sd, Bv)) / 2
                push!(v_candidates, t/Av)
                !iszero(t) && push!(v_candidates, Cv/t)
            end
        end
    end
    for v in v_candidates
        (-tol_uv <= v <= one(T) + tol_uv) || continue
        v_c = clamp(v, zero(T), one(T))
        denom_u = p + r*v_c
        d2 = abs2(denom_u)
        d2 <= 16*eps(T)^2 && continue
        num_u = a1 + q*v_c
        u = -(real(denom_u)*real(num_u) + imag(denom_u)*imag(num_u))/d2
        (-tol_uv <= u <= one(T) + tol_uv) || continue
        push_root!(clamp(u, zero(T), one(T)), v_c)
    end
    return out
end

"""
    analytic_field(field; dim = 1)

Lift a real wave record or wave field to its discrete complex analytic wave
along dimension `dim` via the FFT Hilbert transform of
[Marple (1999)](@cite:Marple1999) and
[Percival and Walden (2020)](@cite:Percival2020a), page 562.

Along axis `dim` of length `n ⩾ 2`, the Fourier multiplier is `1` at zero and
even Nyquist frequency, `2` at positive frequencies, and `0` at negative
frequencies. The real part reproduces `field` identically at every sample. For
a real space–time wave `η(x, t)` with space along rows and time along columns,
`dim = 1` constructs the spatial analytic signal removing negative wavenumbers
(turning `cos(kx − ωt)` with `k > 0` into `exp(i(kx − ωt))`), while `dim = 2`
constructs the temporal analytic signal along each gauge trace. For arbitrary
precision beyond `Float64`, load `GenericFFT`.

```jldoctest
julia> using WaveTurbulence

julia> x = 2π .* (0:15) ./ 16; t = 0:0.25:3.75;

julia> η = [cos(2xi - ti) for xi in x, ti in t];

julia> ψ = analytic_field(η; dim = 1);

julia> maximum(abs.(ψ .- [cis(2xi - ti) for xi in x, ti in t])) < 1e-14
true
```
"""
function analytic_field(field; dim::Integer = 1)
    field isa AbstractArray{<:Real} || throw(ArgumentError("give a real array to lift with analytic_field"))
    1 <= dim <= ndims(field) ||
        throw(ArgumentError("dim must lie between 1 and $(ndims(field)) (got $dim)"))
    n = size(field, dim)
    n >= 2 || throw(ArgumentError("need at least 2 samples along dimension $dim (got $n)"))
    T = float(eltype(field))
    T <: Short || transforms(T)
    u = Array{T}(field)
    all(isfinite, u) || throw(ArgumentError("NaN or Inf stands in the field: cut the gaps out or fill them first"))
    out = Array{Complex{T}}(undef, size(u))
    # Iterate over all 1D slices along axis `dim`.
    before = CartesianIndices(size(u)[1:dim-1])
    after = CartesianIndices(size(u)[dim+1:end])
    slice = Vector{T}(undef, n)
    for Ia in after, Ib in before
        @inbounds for j in 1:n
            slice[j] = u[Ib, j, Ia]
        end
        pre = safe_anchor_scale(slice)
        s = isone(pre) ? slice : slice ./ pre
        offset = minimum(s)/2 + maximum(s)/2
        centred = s .- offset
        unit = largest(centred)
        c = half_transform(centred ./ unit)
        c[1] = zero(Complex{T})
        iseven(n) && (c[end] = zero(Complex{T}))
        quad = from_half((-im) .* c, n) .* (pre * unit)
        @inbounds for j in 1:n
            out[Ib, j, Ia] = complex(slice[j], quad[j])
        end
    end
    return out
end

"""
    phase_singularities(field; length = nothing, dx = nothing, dy = nothing,
                        dt = nothing, periodic = (true, false),
                        method = :bilinear)

Locate isolated zeros (phase singularities or wavefront dislocations) and their
topological charges `q ∈ {+1, −1}` in a two-dimensional complex wave field
`field`, following [Nye and Berry (1974)](@cite:Nye1974),
[Freund and Shvartsman (1994)](@cite:Freund1994a) and
[Berry and Dennis (2000)](@cite:Berry2000).

Axis 1 is treated as coordinate `x` (spacing `dx`, or `length / nx` when
periodic) and axis 2 as coordinate `y` (spacing `dy` or `dt`, representing time
in a 1D space–time cylinder `(x, t)` or transverse position in a 2D spatial
snapshot `(x, y)`). Set `periodic = (true, false)` for a space–time cylinder,
`(true, true)` for a doubly periodic spatial torus, or `(false, false)` for an
open rectangle.

Three detection methods are supported:
- `:bilinear` (default): solves the exact bilinear interpolant inside every
  grid cell, catching both single zeros and opposite-charge pairs residing
  inside the same grid cell while preserving exact cell boundary winding;
- `:triangulation`: splits each cell along its lower-left to upper-right
  diagonal and locates exact zeros of the piecewise affine interpolant, matching
  [`charged_persistence`](@ref) and [`protected_zeros`](@ref) one-to-one;
- `:plaquette`: computes the four-corner phase winding per cell, locating at
  most one net zero per cell (useful to contrast against `:bilinear` when
  opposite-sign pairs share one coarse cell).

The returned named tuple carries coordinates `x` and `y`, integer topological
charges `charge` (`sign(Im(conj(ψ_x) ψ_y))`), local real Jacobians `jacobian`,
total `count`, signed counts `positive`, `negative`, `net_charge`, areal
`density = count / area`, domain `area`, one-based cell indices `cell_x`,
`cell_y`, and `method`.

```jldoctest
julia> using WaveTurbulence

julia> x = range(-1.0, 1.0; length = 21); y = range(-1.0, 1.0; length = 21);

julia> ψ = [complex(xi, yi) for xi in x, yi in y];

julia> s = phase_singularities(ψ; dx = 0.1, dy = 0.1, periodic = false);

julia> s.count, s.charge, round.(s.x; digits = 4), round.(s.y; digits = 4)
(1, [1], [1.0], [1.0])
```
"""
function phase_singularities(field; length = nothing, dx = nothing, dy = nothing, dt = nothing,
                             periodic = (true, false), method::Symbol = :bilinear)
    method in (:bilinear, :triangulation, :plaquette) ||
        throw(ArgumentError("method is :bilinear, :triangulation or :plaquette (got :$method)"))
    z = complex_field_2d(field)
    T = real(eltype(z))
    nx, ny = size(z)
    geom = grid_geometry(T, nx, ny; length, dx, dy, dt, periodic)
    (; sx, sy, area, ncx, ncy, px, py) = geom
    inv_cell_area = inv(sx * sy)

    xs = T[]
    ys = T[]
    charges = Int[]
    jacs = T[]
    cx = Int[]
    cy = Int[]

    for iy in 1:ncy, ix in 1:ncx
        ix2 = ix == nx ? 1 : ix + 1
        iy2 = iy == ny ? 1 : iy + 1
        a, b, c, d = z[ix, iy], z[ix2, iy], z[ix2, iy2], z[ix, iy2]
        x0 = T(ix - 1) * sx
        y0 = T(iy - 1) * sy

        if method === :triangulation
            q1, λa, λb, λc, J1 = triangle_zero(a, b, c)
            if q1 != 0
                u = λb + λc
                v = λc
                push!(xs, x0 + u*sx); push!(ys, y0 + v*sy)
                push!(charges, q1); push!(jacs, J1*inv_cell_area)
                push!(cx, ix); push!(cy, iy)
            end
            q2, μa, μc, μd, J2 = triangle_zero(a, c, d)
            if q2 != 0
                u = μc
                v = μc + μd
                push!(xs, x0 + u*sx); push!(ys, y0 + v*sy)
                push!(charges, q2); push!(jacs, J2*inv_cell_area)
                push!(cx, ix); push!(cy, iy)
            end
        elseif method === :bilinear
            # Solve the exact bilinear system directly on every cell, assigning shared-edge and
            # shared-vertex zeros uniquely via half-open cell ownership [0, 1) x [0, 1)
            # (closed at u = 1 / v = 1 only on outer non-periodic boundaries).
            s_cell = max(abs(a), abs(b), abs(c), abs(d))
            iszero(s_cell) && continue
            edge_min = min(segment_origin_distance(a, b), segment_origin_distance(b, c),
                           segment_origin_distance(c, d), segment_origin_distance(d, a))
            on_edge = edge_min <= 64*eps(T)*s_cell
            roots = bilinear_cell_zeros(a, b, c, d)
            tol_own = 64*eps(T)
            own_right = !px && ix == ncx
            own_top = !py && iy == ncy
            if on_edge
                for (u, v, q, Jc) in roots
                    u_ok = own_right ? true : (u < one(T) - tol_own)
                    v_ok = own_top ? true : (v < one(T) - tol_own)
                    if u_ok && v_ok
                        push!(xs, x0 + u*sx); push!(ys, y0 + v*sy)
                        push!(charges, q); push!(jacs, Jc*inv_cell_area)
                        push!(cx, ix); push!(cy, iy)
                    end
                end
            else
                ang = edge_angle(a, b) + edge_angle(b, c) + edge_angle(c, d) + edge_angle(d, a)
                w = round(Int, ang / (2T(π)))
                net_r = sum(r -> r[3], roots; init = 0)
                if net_r == w && !isempty(roots)
                    for (u, v, q, Jc) in roots
                        push!(xs, x0 + u*sx); push!(ys, y0 + v*sy)
                        push!(charges, q); push!(jacs, Jc*inv_cell_area)
                        push!(cx, ix); push!(cy, iy)
                    end
                elseif w != 0
                    q1, λa, λb, λc, J1 = triangle_zero(a, b, c)
                    q2, μa, μc, μd, J2 = triangle_zero(a, c, d)
                    if q1 != 0
                        push!(xs, x0 + (λb + λc)*sx); push!(ys, y0 + λc*sy)
                        push!(charges, q1); push!(jacs, J1*inv_cell_area)
                        push!(cx, ix); push!(cy, iy)
                    end
                    if q2 != 0
                        push!(xs, x0 + μc*sx); push!(ys, y0 + (μc + μd)*sy)
                        push!(charges, q2); push!(jacs, J2*inv_cell_area)
                        push!(cx, ix); push!(cy, iy)
                    end
                end
            end
        else
            # :plaquette — four-corner winding, falling back to symbolic triangulation on edge hits.
            s_cell = max(abs(a), abs(b), abs(c), abs(d))
            iszero(s_cell) && continue
            edge_min = min(segment_origin_distance(a, b), segment_origin_distance(b, c),
                           segment_origin_distance(c, d), segment_origin_distance(d, a))
            on_edge = edge_min <= 64*eps(T)*s_cell
            if on_edge
                q1, λa, λb, λc, J1 = triangle_zero(a, b, c)
                q2, μa, μc, μd, J2 = triangle_zero(a, c, d)
                w = q1 + q2
                if w != 0
                    if q1 == w && q2 == 0
                        push!(xs, x0 + (λb + λc)*sx); push!(ys, y0 + λc*sy)
                        push!(charges, w); push!(jacs, J1*inv_cell_area)
                    elseif q2 == w && q1 == 0
                        push!(xs, x0 + μc*sx); push!(ys, y0 + (μc + μd)*sy)
                        push!(charges, w); push!(jacs, J2*inv_cell_area)
                    else
                        push!(xs, x0 + sx/2); push!(ys, y0 + sy/2)
                        push!(charges, w); push!(jacs, (J1 + J2)*inv_cell_area/2)
                    end
                    push!(cx, ix); push!(cy, iy)
                end
            else
                ang = edge_angle(a, b) + edge_angle(b, c) + edge_angle(c, d) + edge_angle(d, a)
                w = round(Int, ang / (2T(π)))
                w == 0 && continue
                roots = bilinear_cell_zeros(a, b, c, d)
                if Base.length(roots) == 1 && roots[1][3] == w
                    u, v, q, Jc = roots[1]
                    push!(xs, x0 + u*sx); push!(ys, y0 + v*sy)
                    push!(charges, q); push!(jacs, Jc*inv_cell_area)
                else
                    J_est = (cross2(b - a, d - a) + cross2(c - d, c - b)) / 2
                    push!(xs, x0 + sx/2); push!(ys, y0 + sy/2)
                    push!(charges, w); push!(jacs, J_est*inv_cell_area)
                end
                push!(cx, ix); push!(cy, iy)
            end
        end
    end

    pos = count(>(0), charges)
    neg = count(<(0), charges)
    tot = Base.length(charges)
    return (; x = xs, y = ys, charge = charges, jacobian = jacs,
            count = tot, positive = pos, negative = neg, net_charge = pos - neg,
            density = T(tot)/area, area, cell_x = cx, cell_y = cy, method)
end

# Minimum-image displacement on a periodic or open axis.
@inline function min_image_diff(a::T, b::T, L::T, per::Bool) where T<:AbstractFloat
    d = b - a
    if per
        d -= L * round(d / L)
    end
    return d
end

# Exact O(n^3) Hungarian algorithm (Jonker–Volgenant / Kuhn–Munkres) for square cost matrix
# C of size n × n in generic floating-point precision T. Returns assignment vector p[i] = j.
function hungarian_assign(C::Matrix{T}) where T<:AbstractFloat
    n = size(C, 1)
    n == 0 && return Int[]
    u = zeros(T, n + 1)
    v = zeros(T, n + 1)
    p = zeros(Int, n + 1)
    way = zeros(Int, n + 1)
    for i in 1:n
        p[1] = i
        j0 = 1
        minv = fill(T(Inf), n + 1)
        used = falses(n + 1)
        while true
            used[j0] = true
            i0 = p[j0]
            delta = T(Inf)
            j1 = 0
            for j in 2:n+1
                if !used[j]
                    cur = C[i0, j - 1] - u[i0] - v[j]
                    if cur < minv[j]
                        minv[j] = cur
                        way[j] = j0
                    end
                    if minv[j] < delta
                        delta = minv[j]
                        j1 = j
                    end
                end
            end
            for j in 1:n+1
                if used[j]
                    u[p[j]] += delta
                    v[j] -= delta
                else
                    minv[j] -= delta
                end
            end
            j0 = j1
            p[j0] == 0 && break
        end
        while true
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            j0 == 1 && break
        end
    end
    assign = zeros(Int, n)
    for j in 2:n+1
        assign[p[j]] = j - 1
    end
    return assign
end

# Optimal gated minimum-squared-distance assignment between prev points and curr points.
# Compares hypot(dx, dy) directly against cutoff and scales costs by cutoff so extreme
# scales (1e-200 or 1e+200) never underflow or overflow.
function match_points(x1::Vector{T}, y1::Vector{T}, x2::Vector{T}, y2::Vector{T},
                      Lx::T, Ly::T, px::Bool, py::Bool, cutoff::T) where T<:AbstractFloat
    n1, n2 = Base.length(x1), Base.length(x2)
    (n1 == 0 || n2 == 0) && return Tuple{Int,Int}[]
    m = n1 + n2
    big_cost = T(5)
    C = fill(zero(T), m, m)
    allowed = falses(n1, n2)
    for a in 1:n1
        for b in 1:n2
            dx = min_image_diff(x1[a], x2[b], Lx, px)
            dy = min_image_diff(y1[a], y2[b], Ly, py)
            d = hypot(dx, dy)
            if d <= cutoff
                s = d / cutoff
                C[a, b] = s * s
                allowed[a, b] = true
            else
                C[a, b] = big_cost
            end
        end
        # Unmatched penalty for leaving a in set 1 unpaired (scaled to 1 = (cutoff/cutoff)^2).
        for b in n2+1:m
            C[a, b] = one(T)
        end
    end
    assign = hungarian_assign(C)
    pairs = Tuple{Int,Int}[]
    for a in 1:n1
        b = assign[a]
        if b <= n2 && allowed[a, b]
            push!(pairs, (a, b))
        end
    end
    return pairs
end

"""
    track_singularities(field; length = (2π, 2π), dx = nothing, dy = nothing,
                        dt = 1, periodic = (true, true), max_distance = nothing,
                        method = :bilinear)

Track moving phase singularities across a three-dimensional evolving complex
wave field `field` of size `(nx, ny, nt)`, linking identical topological charges
between successive snapshots by optimal minimum-squared-displacement assignment
and identifying opposite-charge pair creation and annihilation events
([Nye and Berry (1974)](@cite:Nye1974);
[Freund and Shvartsman (1994)](@cite:Freund1994a);
[Berry and Dennis (2000)](@cite:Berry2000)).

By default the spatial plane is periodic with dimensions `length = (2π, 2π)`
and snapshots are spaced by `dt = 1`. Candidates further apart than
`max_distance` (default one quarter of the shorter domain side) are never
linked; unmatched opposite-charge pairs within `2 * max_distance` are paired
into creation or annihilation events.

The returned named tuple provides `tracks` (each with `id`, `charge`, `frames`,
`times`, `x`, `y`, `vx`, `vy`, `speed`, `lifetime`, `born_by`, and `died_by`),
`creations`, `annihilations`, frame `times`, per-frame `counts`,
`positive_counts`, `negative_counts`, `net_charge`, `charge_conserved`,
`mean_speed`, `mean_lifetime`, and spatial `area`.

```jldoctest
julia> using WaveTurbulence

julia> xg = range(0.0, 2π; length = 33)[1:32];

julia> f = [cis(x - 0.1*k) + 0.8*cis(y) + 0.8*cis(-x - y)
            for x in xg, y in xg, k in 0:4];

julia> tr = track_singularities(f; length = (2π, 2π), dt = 0.2);

julia> tr.charge_conserved, all(==(0), tr.net_charge)
(true, true)
```
"""
function track_singularities(field; length = nothing, dx = nothing, dy = nothing, dt = 1,
                             periodic = (true, true), max_distance = nothing,
                             method::Symbol = :bilinear)
    z = complex_field_3d(field)
    T = real(eltype(z))
    nx, ny, nt = size(z)
    step_t = positive(T, "dt", dt)
    eff_length = isnothing(length) && isnothing(dx) && isnothing(dy) ? (2T(π), 2T(π)) : length
    geom = grid_geometry(T, nx, ny; length = eff_length, dx, dy, dt = nothing, periodic)
    (; sx, sy, Lx, Ly, area, px, py) = geom
    cutoff = isnothing(max_distance) ? min(Lx, Ly)/4 : positive(T, "max_distance", max_distance)

    times = T[T(k - 1)*step_t for k in 1:nt]
    sings = [phase_singularities(@view(z[:, :, k]); dx = sx, dy = sy,
                                 periodic = (px, py), method) for k in 1:nt]
    counts = [s.count for s in sings]
    pos_counts = [s.positive for s in sings]
    neg_counts = [s.negative for s in sings]
    net_charge = [s.net_charge for s in sings]
    charge_conserved = allequal(net_charge) && (!(px && py) || all(iszero, net_charge))

    # Mutable trajectory storage during tracking.
    tr_charge = Int[]
    tr_frames = Vector{Int}[]
    tr_x = Vector{T}[]
    tr_y = Vector{T}[]
    tr_born = Symbol[]
    tr_died = Symbol[]

    function new_track(q::Int, frame::Int, x, y, born::Symbol)
        push!(tr_charge, q)
        push!(tr_frames, [frame])
        push!(tr_x, [x])
        push!(tr_y, [y])
        push!(tr_born, born)
        push!(tr_died, :active)
        return Base.length(tr_charge)
    end

    # Active track IDs at the current frame, indexed by singularity order in sings[k].
    active_ids = [new_track(sings[1].charge[i], 1, sings[1].x[i], sings[1].y[i], :initial)
                  for i in 1:sings[1].count]

    creations = NamedTuple{(:frame, :time, :x, :y, :positive_id, :negative_id, :separation),
                           Tuple{Int,T,T,T,Int,Int,T}}[]
    annihilations = NamedTuple{(:frame, :time, :x, :y, :positive_id, :negative_id, :separation),
                               Tuple{Int,T,T,T,Int,Int,T}}[]

    near_boundary(x, y) = (!px && (x <= cutoff || Lx - x <= cutoff)) ||
                          (!py && (y <= cutoff || Ly - y <= cutoff))

    for k in 1:nt-1
        s1, s2 = sings[k], sings[k + 1]
        next_ids = zeros(Int, s2.count)
        died_pos_idx = Int[]
        died_neg_idx = Int[]
        born_pos_idx = Int[]
        born_neg_idx = Int[]

        for q in (1, -1)
            idx1 = findall(==(q), s1.charge)
            idx2 = findall(==(q), s2.charge)
            pairs = match_points(s1.x[idx1], s1.y[idx1], s2.x[idx2], s2.y[idx2],
                                 Lx, Ly, px, py, cutoff)
            matched1 = falses(Base.length(idx1))
            matched2 = falses(Base.length(idx2))
            for (a, b) in pairs
                matched1[a] = true
                matched2[b] = true
                tid = active_ids[idx1[a]]
                next_ids[idx2[b]] = tid
                push!(tr_frames[tid], k + 1)
                push!(tr_x[tid], s2.x[idx2[b]])
                push!(tr_y[tid], s2.y[idx2[b]])
            end
            for a in eachindex(idx1)
                matched1[a] && continue
                push!(q == 1 ? died_pos_idx : died_neg_idx, idx1[a])
            end
            for b in eachindex(idx2)
                matched2[b] && continue
                push!(q == 1 ? born_pos_idx : born_neg_idx, idx2[b])
            end
        end

        # Pair disappearing opposite-charge singularities into annihilation events.
        ann_pairs = match_points(s1.x[died_pos_idx], s1.y[died_pos_idx],
                                 s1.x[died_neg_idx], s1.y[died_neg_idx],
                                 Lx, Ly, px, py, 2*cutoff)
        ann_p_used = falses(Base.length(died_pos_idx))
        ann_n_used = falses(Base.length(died_neg_idx))
        t_mid = (times[k] + times[k + 1]) / 2
        for (a, b) in ann_pairs
            ann_p_used[a] = true
            ann_n_used[b] = true
            ip, ineg = died_pos_idx[a], died_neg_idx[b]
            pid, nid = active_ids[ip], active_ids[ineg]
            tr_died[pid] = :annihilation
            tr_died[nid] = :annihilation
            dx_pn = min_image_diff(s1.x[ip], s1.x[ineg], Lx, px)
            dy_pn = min_image_diff(s1.y[ip], s1.y[ineg], Ly, py)
            xm = px ? mod(s1.x[ip] + dx_pn/2, Lx) : s1.x[ip] + dx_pn/2
            ym = py ? mod(s1.y[ip] + dy_pn/2, Ly) : s1.y[ip] + dy_pn/2
            push!(annihilations, (; frame = k, time = t_mid, x = xm, y = ym,
                                    positive_id = pid, negative_id = nid,
                                    separation = hypot(dx_pn, dy_pn)))
        end
        for (used, pool) in ((ann_p_used, died_pos_idx), (ann_n_used, died_neg_idx))
            for a in eachindex(pool)
                used[a] && continue
                idx = pool[a]
                tid = active_ids[idx]
                tr_died[tid] = near_boundary(s1.x[idx], s1.y[idx]) ? :boundary : :unmatched
            end
        end

        # Start new tracks for unmatched singularities in frame k + 1, pairing opposite births.
        cre_pairs = match_points(s2.x[born_pos_idx], s2.y[born_pos_idx],
                                 s2.x[born_neg_idx], s2.y[born_neg_idx],
                                 Lx, Ly, px, py, 2*cutoff)
        cre_p_used = falses(Base.length(born_pos_idx))
        cre_n_used = falses(Base.length(born_neg_idx))
        for (a, b) in cre_pairs
            cre_p_used[a] = true
            cre_n_used[b] = true
            ip, ineg = born_pos_idx[a], born_neg_idx[b]
            pid = new_track(1, k + 1, s2.x[ip], s2.y[ip], :creation)
            nid = new_track(-1, k + 1, s2.x[ineg], s2.y[ineg], :creation)
            next_ids[ip] = pid
            next_ids[ineg] = nid
            dx_pn = min_image_diff(s2.x[ip], s2.x[ineg], Lx, px)
            dy_pn = min_image_diff(s2.y[ip], s2.y[ineg], Ly, py)
            xm = px ? mod(s2.x[ip] + dx_pn/2, Lx) : s2.x[ip] + dx_pn/2
            ym = py ? mod(s2.y[ip] + dy_pn/2, Ly) : s2.y[ip] + dy_pn/2
            push!(creations, (; frame = k + 1, time = t_mid, x = xm, y = ym,
                                positive_id = pid, negative_id = nid,
                                separation = hypot(dx_pn, dy_pn)))
        end
        for (used, pool, q) in ((cre_p_used, born_pos_idx, 1), (cre_n_used, born_neg_idx, -1))
            for a in eachindex(pool)
                used[a] && continue
                idx = pool[a]
                cause = near_boundary(s2.x[idx], s2.y[idx]) ? :boundary : :unmatched
                next_ids[idx] = new_track(q, k + 1, s2.x[idx], s2.y[idx], cause)
            end
        end
        active_ids = next_ids
    end
    for tid in active_ids
        tr_died[tid] = :final
    end

    # Assemble immutable track records with unwrapped periodic velocities.
    tracks = map(eachindex(tr_charge)) do id
        fr = tr_frames[id]
        xs = tr_x[id]
        ys = tr_y[id]
        ts = times[fr]
        m = Base.length(fr)
        vx = Vector{T}(undef, m)
        vy = Vector{T}(undef, m)
        if m == 1
            vx[1] = T(NaN); vy[1] = T(NaN)
        else
            dx_step = [min_image_diff(xs[j], xs[j + 1], Lx, px)/step_t for j in 1:m-1]
            dy_step = [min_image_diff(ys[j], ys[j + 1], Ly, py)/step_t for j in 1:m-1]
            vx[1], vy[1] = dx_step[1], dy_step[1]
            vx[end], vy[end] = dx_step[end], dy_step[end]
            for j in 2:m-1
                vx[j] = (dx_step[j - 1] + dx_step[j])/2
                vy[j] = (dy_step[j - 1] + dy_step[j])/2
            end
        end
        spd = hypot.(vx, vy)
        life = T(fr[end] - fr[1]) * step_t
        (; id, charge = tr_charge[id], frames = fr, times = ts,
           x = xs, y = ys, vx, vy, speed = spd, lifetime = life,
           born_by = tr_born[id], died_by = tr_died[id])
    end

    all_speeds = T[s for tr in tracks for s in tr.speed if isfinite(s)]
    mean_speed = isempty(all_speeds) ? T(NaN) : sum(all_speeds)/Base.length(all_speeds)
    mean_lifetime = isempty(tracks) ? T(NaN) : sum(tr -> tr.lifetime, tracks)/Base.length(tracks)

    return (; tracks, creations, annihilations, times, counts,
            positive_counts = pos_counts, negative_counts = neg_counts,
            net_charge, charge_conserved, mean_speed, mean_lifetime, area)
end

"""
    winding_number(field; periodic = true)

Compute the phase winding number (in full turns) of a complex wave along a
one-dimensional slice or across every snapshot column of a space–time matrix,
implementing the integral cohomology class of the phase map
([Hatcher (2002)](@cite:Hatcher2002), Theorem 4.57;
[Nye and Berry (1974)](@cite:Nye1974), Eq. (40);
[Whitham (1974)](@cite:Whitham1974), Eq. (11.38);
[Tulin and Waseda (1999)](@cite:Tulin1999)).

For a periodic complex vector (`periodic = true`, at least 3 samples), the
winding number `W = (1 / 2π) ∑ arg(ψ_{j+1} conj(ψ_j))` is an exact integer
counting signed crests around the spatial circle. For an open path
(`periodic = false`, at least 2 samples, such as a fixed-point temporal probe),
`winding` returns the continuous unwrapped turn count `Δ / (2π)` together with
the `unwrapped_phase` in radians.

For a space–time matrix `ψ(x, t)` with space along rows and time along columns,
`winding_number` returns the time series `winding`, step-to-step `jumps`, and
`net_change = W(t_end) − W(t_start)`. Whenever every edge resolves the phase
without aliasing, `W(t₂) − W(t₁) = −∑ q_z` equals minus the net topological
charge of all interior singularities detected by [`phase_singularities`](@ref).

```jldoctest
julia> using WaveTurbulence

julia> x = 2π .* (0:31) ./ 32;

julia> winding_number(cis.(3 .* x)).winding
3
```
"""
function winding_number(field; periodic::Bool = true)
    if field isa AbstractVector{<:Real} || field isa AbstractMatrix{<:Real}
        throw(ArgumentError("give a complex wave vector or matrix: lift a real field with analytic_field or hilbert_envelope first"))
    end
    if field isa AbstractVector{<:Complex}
        n = Base.length(field)
        min_n = periodic ? 3 : 2
        n >= min_n || throw(ArgumentError("give at least $min_n samples for winding_number (got $n)"))
        T = real(float(eltype(field)))
        z = Complex{T}.(field)
        all(isfinite, z) || throw(ArgumentError("NaN or Inf stands in the wave: cut the gaps out or fill them first"))
        min_amp = minimum(abs, z)
        min_amp > 0 || throw(ArgumentError("the wave vanishes at a sample, where its phase is undefined"))
        steps = periodic ? n : n - 1
        unwrapped = Vector{T}(undef, n)
        θ_prev = angle(z[1])
        unwrapped[1] = θ_prev
        # Neumaier compensated summation eliminates Float32 drift on long records;
        # periodic winding additionally counts exact integer branch-cut crossings.
        total = zero(T)
        comp = zero(T)
        w_int = 0
        inv2pi = inv(2T(π))
        for j in 1:steps
            j2 = j == n ? 1 : j + 1
            δ = edge_angle(z[j], z[j2])
            θ_next = angle(z[j2])
            w_int += round(Int, (δ - (θ_next - θ_prev)) * inv2pi)
            θ_prev = θ_next
            t = total + δ
            comp += abs(total) >= abs(δ) ? (total - t) + δ : (δ - t) + total
            total = t
            j < n && (unwrapped[j + 1] = unwrapped[1] + (total + comp))
        end
        turns = periodic ? T(w_int) : (total + comp) * inv2pi
        w = periodic ? w_int : turns
        return (; winding = w, turns, unwrapped_phase = unwrapped, min_amplitude = min_amp)
    elseif field isa AbstractMatrix{<:Complex}
        z = complex_field_2d(field; min_x = periodic ? 3 : 2, min_y = 1)
        T = real(eltype(z))
        nx, nt = size(z)
        min_amp = minimum(abs, z)
        min_amp > 0 || throw(ArgumentError("the wave vanishes at a sample, where its phase is undefined"))
        inv2pi = inv(2T(π))
        if periodic
            ws = Vector{Int}(undef, nt)
            for k in 1:nt
                w_int = 0
                θ_prev = angle(z[1, k])
                for j in 1:nx
                    j2 = j == nx ? 1 : j + 1
                    δ = edge_angle(z[j, k], z[j2, k])
                    θ_next = angle(z[j2, k])
                    w_int += round(Int, (δ - (θ_next - θ_prev)) * inv2pi)
                    θ_prev = θ_next
                end
                ws[k] = w_int
            end
            return (; winding = ws, jumps = diff(ws),
                    net_change = ws[end] - ws[1], min_amplitude = min_amp)
        else
            ws = Vector{T}(undef, nt)
            for k in 1:nt
                total = zero(T)
                comp = zero(T)
                for j in 1:nx-1
                    δ = edge_angle(z[j, k], z[j + 1, k])
                    t = total + δ
                    comp += abs(total) >= abs(δ) ? (total - t) + δ : (δ - t) + total
                    total = t
                end
                ws[k] = (total + comp) * inv2pi
            end
            return (; winding = ws, jumps = diff(ws),
                    net_change = ws[end] - ws[1], min_amplitude = min_amp)
        end
    else
        throw(ArgumentError("give a complex vector or matrix for winding_number"))
    end
end

# Generic-precision dilogarithm Li_2(y) for 0 ⩽ y ⩽ 1/2 via power series (finite-guarded).
function dilog_small(y::T) where T<:AbstractFloat
    isfinite(y) || throw(ArgumentError("dilog argument must be finite (got $y)"))
    iszero(y) && return zero(T)
    total = y
    yp = y
    k = 2
    while k <= 10_000
        yp *= y
        term = yp / T(k * k)
        total += term
        !(abs(term) > eps(T)*abs(total)) && break
        k += 1
    end
    return total
end

# Cancellation-free Li_2(1) − Li_2(1 − a) directly from the defect a = 1 − |r(T)|² ∈ [0, 1].
# For small a < 1/2, Euler's reflection identity gives log(1 − a) log(a) + Li_2(a) with zero
# cancellation even when a ~ 1e-100.
function dilog_gap_from_defect(a::T) where T<:AbstractFloat
    isfinite(a) || throw(ArgumentError("correlation defect 1 - |r(T)|^2 must be finite (got $a)"))
    a_c = clamp(a, zero(T), one(T))
    iszero(a_c) && return zero(T)
    a_c == one(T) && return (T(π)^2)/6
    if a_c < T(0.5)
        return log1p(-a_c)*log(a_c) + dilog_small(a_c)
    else
        return (T(π)^2)/6 - dilog_small(one(T) - a_c)
    end
end

# Integrate a nonnegative peak-near-zero probe kernel over [0, T] using geometric scale
# breakpoints at powers of 4 in correlation-length units 1/s so narrow peaks near h ~ 1/s
# are never missed even at T = 1e6 / s.
function integrate_probe_kernel(f, horizon::T, s2::T, tol::T) where T<:AbstractFloat
    s = sqrt(max(zero(T), s2))
    if iszero(s) || horizon * s <= T(4)
        return adaptive_quad(f, zero(T), horizon; rtol = tol)
    end
    pts = T[zero(T)]
    step_len = inv(s)
    while step_len < horizon
        push!(pts, step_len)
        step_len *= T(4)
    end
    push!(pts, horizon)
    total = zero(T)
    for i in 1:Base.length(pts)-1
        total += adaptive_quad(f, pts[i], pts[i + 1]; rtol = tol)
    end
    return total
end

# 15-point Gauss–Kronrod adaptive quadrature in generic precision T (zero external deps).
# Nodes and weights on [-1, 1] computed via exact high-precision constants for Float32/Float64,
# and Golub–Welsch / composite Gauss–Legendre for arbitrary precision.
const GK15_X = (
    0.0,
    0.207784955007898467600689403773245,
    0.405845151377397166906606412076961,
    0.586087235467691130294144838258730,
    0.741531185599394439863864773280788,
    0.864864423359769072789712788640926,
    0.949107912342758524526189684047851,
    0.991455371120812639206854697526329,
)
const GK15_WK = (
    0.209482141084727828012999174891714,
    0.204432940075298892414161999234649,
    0.190350578064785409913256402421014,
    0.169004726639267902826583426598550,
    0.140653259715525918745189590510238,
    0.104790010322250183839876322541518,
    0.063092092629978553290700663189204,
    0.022935322010529224963732008058970,
)
const GK15_WG = (
    0.417959183673469387755102040816327,
    0.381830050505118944950369775488975,
    0.279705391489276667901467771423780,
    0.129484966168869693270611432679082,
)

function gk15_panel(f, a::T, b::T) where T<:AbstractFloat
    c = (a + b)/2
    h = (b - a)/2
    fc = f(c)
    rk = T(GK15_WK[1]) * fc
    rg = T(GK15_WG[1]) * fc
    for k in 2:8
        dx = h * T(GK15_X[k])
        fsum = f(c - dx) + f(c + dx)
        rk += T(GK15_WK[k]) * fsum
        if isodd(k)
            rg += T(GK15_WG[(k + 1) ÷ 2]) * fsum
        end
    end
    return h*rk, abs(h*(rk - rg))
end

# Adaptive quadrature: uses GK15 in Float32/Float64 and composite Gauss-Legendre in wide precision.
function adaptive_quad(f, a::T, b::T; rtol::T = sqrt(eps(T)), atol::T = zero(T),
                       max_depth::Int = 16) where T<:AbstractFloat
    a == b && return zero(T)
    if T <: Short
        function recurse(lo::T, hi::T, depth::Int)
            val, err = gk15_panel(f, lo, hi)
            tol = max(atol, rtol*abs(val))
            if err <= tol || depth >= max_depth
                return val
            end
            mid = (lo + hi)/2
            return recurse(lo, mid, depth + 1) + recurse(mid, hi, depth + 1)
        end
        return recurse(a, b, 0)
    else
        # 8-point Gauss–Legendre panel computed dynamically in precision T (Legendre roots via Newton).
        n_gl = 8
        xs, ws = gauss_legendre_nodes(T, n_gl)
        function gl_panel(lo::T, hi::T)
            c, h = (lo + hi)/2, (hi - lo)/2
            s = zero(T)
            for i in 1:n_gl
                s += ws[i]*f(c + h*xs[i])
            end
            return h*s
        end
        function recurse_w(lo::T, hi::T, depth::Int)
            mid = (lo + hi)/2
            v1 = gl_panel(lo, hi)
            v2 = gl_panel(lo, mid) + gl_panel(mid, hi)
            tol = max(atol, rtol*abs(v2))
            if abs(v2 - v1) <= tol || depth >= max_depth
                return v2
            end
            return recurse_w(lo, mid, depth + 1) + recurse_w(mid, hi, depth + 1)
        end
        return recurse_w(a, b, 0)
    end
end

function gauss_legendre_nodes(::Type{T}, n::Int) where T<:AbstractFloat
    xs = Vector{T}(undef, n)
    ws = Vector{T}(undef, n)
    m = (n + 1) ÷ 2
    for i in 1:m
        x = cos(T(π)*(T(i) - T(1)/4)/(T(n) + T(1)/2))
        for _ in 1:40
            p0, p1 = one(T), x
            for k in 2:n
                p0, p1 = p1, ((2k - 1)*x*p1 - (k - 1)*p0)/k
            end
            dp = n*(x*p1 - p0)/(x*x - one(T))
            dx = p1/dp
            x -= dx
            abs(dx) <= 4*eps(T) && break
        end
        p0, p1 = one(T), x
        for k in 2:n
            p0, p1 = p1, ((2k - 1)*x*p1 - (k - 1)*p0)/k
        end
        dp = n*(x*p1 - p0)/(x*x - one(T))
        w = 2 / ((one(T) - x*x)*dp*dp)
        xs[i] = -x; xs[n + 1 - i] = x
        ws[i] = w; ws[n + 1 - i] = w
    end
    return xs, ws
end

# Exact cancellation-free 1 − |∑ p_j exp(i k_j u)|² = 4 ∑_{j<l} p_j p_l sin²((k_j − k_l) u / 2).
function one_minus_abs2_trig(freqs::Vector{T}, p::Vector{T}, u::T) where T<:AbstractFloat
    s = zero(T)
    m = Base.length(freqs)
    @inbounds for j in 1:m-1
        pj, fj = p[j], freqs[j]
        for l in j+1:m
            sn = sin((fj - freqs[l])*u/2)
            s += pj*p[l]*(sn*sn)
        end
    end
    return 4*s
end

"""
    winding_statistics(modes, weights; quad_points = 512)
    winding_statistics(frequencies, weights, times; rtol = nothing)
    winding_statistics(r, dr, times; carrier = 0, spectral_variance = nothing, rtol = nothing)

Exact mean and variance of the phase winding of a stationary proper complex
Gaussian wave, following [Buckley and Feldheim (2017)](@cite:Buckley2017),
Theorems 1–4 and Proposition 4.1 (incorporating the exact removable limit
`H(0) = s²` and short-time equivalent `s² T² log(1/T)`).

- Spatial circle (`modes::AbstractVector{<:Integer}`, `weights`): for integer
  modes `k_j` with spectral weights `w_j ⩾ 0`, returns the expected winding
  `mean = b = ∑ k_j p_j` (in turns), the exact winding `variance`
  `(1/2π) ∫₀^{2π} |r_x'(u) − i b r_x(u)|² / (1 − |r_x(u)|²) du`, the centred
  `spectral_variance = Var_P(k)`, and the lattice step `multiplicity = gcd(k_j − k_1)`
  governing simultaneous spatial replica jumps.
- Temporal probe from a discrete spectrum (`frequencies`, `weights`, `times`):
  evaluates the exact unwrapped phase increment `Δ(T)` in radians for
  `r(h) = ∑ p_j exp(i ν_j h)`, returning `mean = b_t T`, exact `variance =
  2 ∫₀^T (T − h) H(h) dh + (Li₂(1) − Li₂(|r(T)|²))/2`, and its separate
  `integral_part` and `endpoint_part`.
- Temporal probe from a general correlation function (`r`, `dr`, `times`):
  takes callables `r(h)` (normalised complex correlation with `r(0) = 1`) and
  its derivative `dr(h)`, with mean frequency `carrier = Im(dr(0))` and
  optional `spectral_variance = s²`.

```jldoctest
julia> using WaveTurbulence

julia> w = winding_statistics([-2, -1, 0, 2, 3], [0.1, 0.2, 0.3, 0.25, 0.15]);

julia> round(w.mean; digits = 4), round(w.variance; digits = 5), w.multiplicity
(0.55, 0.85736, 1)
```
"""
function winding_statistics(modes::AbstractVector{<:Integer}, weights::AbstractVector{<:Real};
                            quad_points::Integer = 512)
    Base.length(modes) == Base.length(weights) && !isempty(modes) ||
        throw(ArgumentError("give nonempty matching vectors of integer modes and nonnegative weights"))
    nq = whole("quad_points", quad_points, 16)
    T = float(eltype(weights))
    w_raw = T.(weights)
    p_all = normalize_weights(w_raw, "weights")
    # Merge duplicate integer modes cleanly (preserving exact integer differences before converting to T).
    acc = Dict{Int, T}()
    for (k, pw) in zip(modes, p_all)
        pw > 0 && (acc[Int(k)] = get(acc, Int(k), zero(T)) + pw)
    end
    ks = sort!(collect(keys(acc)))
    p = T[acc[k] for k in ks]
    p ./= sum(p)
    # Shift integer modes by k0 in exact Int so large offsets (e.g. 2^24 in Float32) never lose spacing.
    k0 = ks[1]
    dk_int = [k - k0 for k in ks]
    dk = T.(dk_int)
    b_rel = sum(dk .* p)
    b = T(k0) + b_rel
    s2 = sum(p[j]*(dk[j] - b_rel)^2 for j in eachindex(ks))
    if Base.length(ks) == 1 || iszero(s2)
        return (; mean = b, variance = zero(T), spectral_variance = zero(T), multiplicity = 0)
    end
    g = reduce(gcd, dk_int[2:end])
    # H(u) is smooth, even, and (2π/g)-periodic; trapezoidal rule on [0, 2π/g] converges exponentially.
    period = 2T(π) / T(g)
    h_step = period / T(nq)
    # Include u = 0 with its exact removable limit H(0) = s2.
    total_H = s2
    for j in 1:nq-1
        u = T(j)*h_step
        den = one_minus_abs2_trig(dk, p, u)
        if den <= 64*eps(T)
            total_H += s2
        else
            num_re = zero(T); num_im = zero(T)
            @inbounds for l in eachindex(dk)
                s_ang, c_ang = sincos(dk[l]*u)
                coef = (dk[l] - b_rel)*p[l]
                num_re -= coef*s_ang
                num_im += coef*c_ang
            end
            total_H += (num_re*num_re + num_im*num_im) / den
        end
    end
    variance = total_H / T(nq)
    return (; mean = b, variance, spectral_variance = s2, multiplicity = g)
end

function winding_statistics(frequencies::AbstractVector{<:Real}, weights::AbstractVector{<:Real},
                            times; rtol = nothing)
    Base.length(frequencies) == Base.length(weights) && !isempty(frequencies) ||
        throw(ArgumentError("give nonempty matching vectors of frequencies and nonnegative weights"))
    T = float(promote_type(eltype(frequencies), eltype(weights),
                           times isa Real ? typeof(times) : eltype(times)))
    ν = T.(frequencies)
    all(isfinite, ν) || throw(ArgumentError("frequencies must be finite"))
    w_raw = T.(weights)
    p = normalize_weights(w_raw, "weights")
    b = sum(ν .* p)
    s2 = sum(p[j]*(ν[j] - b)^2 for j in eachindex(ν))

    scalar_input = times isa Real
    ts = scalar_input ? T[positive(T, "time", times)] : T[positive(T, "times", t) for t in times]
    isempty(ts) && throw(ArgumentError("give at least one positive horizon time"))
    tol = isnothing(rtol) ? sqrt(eps(T)) : positive(T, "rtol", rtol)

    function H_val(h)
        den = one_minus_abs2_trig(ν, p, h)
        if den <= 64*eps(T)
            return s2
        end
        num_re = zero(T); num_im = zero(T)
        @inbounds for l in eachindex(ν)
            s_ang, c_ang = sincos(ν[l]*h)
            coef = (ν[l] - b)*p[l]
            num_re -= coef*s_ang
            num_im += coef*c_ang
        end
        return (num_re*num_re + num_im*num_im) / den
    end

    means = b .* ts
    int_parts = Vector{T}(undef, Base.length(ts))
    end_parts = Vector{T}(undef, Base.length(ts))
    vars = Vector{T}(undef, Base.length(ts))
    for (idx, horizon) in enumerate(ts)
        if iszero(s2)
            int_parts[idx] = zero(T)
            end_parts[idx] = zero(T)
            vars[idx] = zero(T)
        else
            # Cancellation-free defect a = 1 − |r(T)|² passed directly to Euler-reflected dilogarithm.
            defect = one_minus_abs2_trig(ν, p, horizon)
            ep = dilog_gap_from_defect(defect) / 2
            ip = 2*integrate_probe_kernel(h -> (horizon - h)*H_val(h), horizon, s2, tol)
            int_parts[idx] = ip
            end_parts[idx] = ep
            vars[idx] = ip + ep
        end
    end
    if scalar_input
        return (; time = ts[1], mean = means[1], variance = vars[1],
                integral_part = int_parts[1], endpoint_part = end_parts[1],
                carrier = b, spectral_variance = s2)
    end
    return (; times = ts, mean = means, variance = vars,
            integral_part = int_parts, endpoint_part = end_parts,
            carrier = b, spectral_variance = s2)
end

function winding_statistics(r::Function, dr::Function, times;
                            carrier = nothing, spectral_variance = nothing, rtol = nothing)
    scalar_input = times isa Real
    T = scalar_input ? float(typeof(times)) : float(eltype(times))
    ts = scalar_input ? T[positive(T, "time", times)] : T[positive(T, "times", t) for t in times]
    isempty(ts) && throw(ArgumentError("give at least one positive horizon time"))
    tol = isnothing(rtol) ? sqrt(eps(T)) : positive(T, "rtol", rtol)

    r0 = Complex{T}(r(zero(T)))
    isfinite(r0) && abs(r0 - one(T)) <= 100*eps(T) ||
        throw(ArgumentError("normalised correlation must satisfy r(0) = 1 (got $r0)"))
    dr0 = Complex{T}(dr(zero(T)))
    isfinite(dr0) || throw(ArgumentError("dr(0) must be finite (got $dr0)"))
    b = isnothing(carrier) ? imag(dr0) : T(carrier)
    isfinite(b) || throw(ArgumentError("carrier must be finite"))
    # Infer s^2 = H(0) from finite-difference second derivative if not supplied.
    s2 = if isnothing(spectral_variance)
        δ = cbrt(eps(T))
        dp, dm = Complex{T}(dr(δ)), Complex{T}(dr(-δ))
        isfinite(dp) && isfinite(dm) || throw(ArgumentError("dr returned a non-finite value near 0"))
        v = (dp - dm) / (2*δ)
        max(zero(T), -real(v) - b*b)
    else
        v = T(spectral_variance)
        isfinite(v) && v >= 0 || throw(ArgumentError("spectral_variance must be finite and nonnegative"))
        v
    end

    function H_fn(h)
        rh = Complex{T}(r(h))
        drh = Complex{T}(dr(h))
        isfinite(rh) && isfinite(drh) ||
            throw(ArgumentError("correlation r(h) or dr(h) returned a non-finite value at h = $h"))
        den = one(T) - abs2(rh)
        if den <= 64*eps(T)
            return s2
        end
        d = drh - complex(zero(T), b)*rh
        return abs2(d) / den
    end

    means = b .* ts
    int_parts = Vector{T}(undef, Base.length(ts))
    end_parts = Vector{T}(undef, Base.length(ts))
    vars = Vector{T}(undef, Base.length(ts))
    for (idx, horizon) in enumerate(ts)
        rh = Complex{T}(r(horizon))
        isfinite(rh) || throw(ArgumentError("correlation r(T) returned a non-finite value at T = $horizon"))
        defect = one(T) - abs2(rh)
        # If horizon is tiny and |r(T)|^2 rounded to 1, recover 1 - |r(T)|^2 ≈ s^2 T^2 cleanly.
        if defect <= 64*eps(T) && s2 > 0 && horizon * sqrt(s2) < T(1e-3)
            # 4-point Gauss-Legendre on 1 - r(T) = -∫_0^T dr(t) dt avoids 1 - |r|^2 cancellation.
            gx, gw = gauss_legendre_nodes(T, 4)
            δr = zero(Complex{T})
            for k in 1:4
                tk = horizon*(gx[k] + one(T))/2
                drk = Complex{T}(dr(tk))
                isfinite(drk) || throw(ArgumentError("dr returned a non-finite value at t = $tk"))
                δr -= gw[k] * drk
            end
            δr *= horizon / 2
            defect = max(zero(T), 2*real(δr) - abs2(δr))
        end
        ep = dilog_gap_from_defect(defect) / 2
        ip = 2*integrate_probe_kernel(h -> (horizon - h)*H_fn(h), horizon, s2, tol)
        int_parts[idx] = ip
        end_parts[idx] = ep
        vars[idx] = ip + ep
    end
    if scalar_input
        return (; time = ts[1], mean = means[1], variance = vars[1],
                integral_part = int_parts[1], endpoint_part = end_parts[1],
                carrier = b, spectral_variance = s2)
    end
    return (; times = ts, mean = means, variance = vars,
            integral_part = int_parts, endpoint_part = end_parts,
            carrier = b, spectral_variance = s2)
end

# Build the exact triangulated dual graph of a complex 2D field: each cell (ix, iy) splits
# along its lower-left to upper-right diagonal into two triangles, with shared edges weighted
# by minimum amplitude along the complex segment and open-boundary edges recorded in end_height.
function triangulated_dark_graph(z::Matrix{Complex{T}}, geom, normalize::Bool) where T<:AbstractFloat
    (; sx, sy, ncx, ncy, px, py) = geom
    nx, ny = size(z)
    scale = if normalize
        # Overflow- and underflow-safe quadrature standard deviation s = √(mean(|z|²)/2).
        pre = safe_field_scale(z)
        zs = z ./ pre
        s = pre * sqrt(sum(abs2, zs) / (2 * T(Base.length(z))))
        s > 0 || throw(ArgumentError("the wave field is identically zero"))
        s
    else
        one(T)
    end
    f = isone(scale) ? z : z ./ scale

    ntri = 2 * ncx * ncy
    q_tri = zeros(Int, ntri)
    end_height = fill(T(Inf), ntri)
    u_edge = Int[]
    v_edge = Int[]
    h_edge = T[]
    sizehint!(u_edge, 3 * ncx * ncy)
    sizehint!(v_edge, 3 * ncx * ncy)
    sizehint!(h_edge, 3 * ncx * ncy)

    zero_tri = Int[]
    zero_x = T[]
    zero_y = T[]
    zero_q = Int[]

    @inline function add_edge(i::Int, j::Int, h::T)
        push!(u_edge, i); push!(v_edge, j); push!(h_edge, h)
    end

    for iy in 1:ncy, ix in 1:ncx
        ix2 = ix == nx ? 1 : ix + 1
        iy2 = iy == ny ? 1 : iy + 1
        a, b, c, d = f[ix, iy], f[ix2, iy], f[ix2, iy2], f[ix, iy2]
        t1 = 2*((iy - 1)*ncx + ix) - 1
        t2 = t1 + 1
        x0 = T(ix - 1)*sx
        y0 = T(iy - 1)*sy

        q1, λa, λb, λc, _ = triangle_zero(a, b, c)
        q2, μa, μc, μd, _ = triangle_zero(a, c, d)
        q_tri[t1] = q1
        q_tri[t2] = q2
        if q1 != 0
            push!(zero_tri, t1); push!(zero_x, x0 + (λb + λc)*sx)
            push!(zero_y, y0 + λc*sy); push!(zero_q, q1)
        end
        if q2 != 0
            push!(zero_tri, t2); push!(zero_x, x0 + μc*sx)
            push!(zero_y, y0 + (μc + μd)*sy); push!(zero_q, q2)
        end

        # Interior diagonal (a, c) joins t1 and t2.
        add_edge(t1, t2, segment_origin_distance(a, c))

        # Right edge (b, c): joins t1 to t2 of next x-cell, or meets right boundary.
        h_right = segment_origin_distance(b, c)
        if ix < ncx
            add_edge(t1, 2*((iy - 1)*ncx + (ix + 1)), h_right)
        elseif px
            add_edge(t1, 2*((iy - 1)*ncx + 1), h_right)
        else
            end_height[t1] = min(end_height[t1], h_right)
        end

        # Left edge (d, a): boundary only when non-periodic at ix == 1.
        if !px && ix == 1
            end_height[t2] = min(end_height[t2], segment_origin_distance(d, a))
        end

        # Bottom edge (a, b): joins t1 to t2 of previous y-cell, or meets bottom boundary.
        h_bot = segment_origin_distance(a, b)
        if iy > 1
            add_edge(t1, 2*((iy - 2)*ncx + ix), h_bot)
        elseif py
            add_edge(t1, 2*((ncy - 1)*ncx + ix), h_bot)
        else
            end_height[t1] = min(end_height[t1], h_bot)
        end

        # Top edge (c, d): boundary only when non-periodic at iy == ncy.
        if !py && iy == ncy
            end_height[t2] = min(end_height[t2], segment_origin_distance(c, d))
        end
    end

    return (; ntri, q_tri, end_height, u_edge, v_edge, h_edge,
            zero_tri, zero_x, zero_y, zero_q, scale)
end

# Exact topological protection sweep with simultaneous-tie grouping (order-independent).
function sweep_protection(q_tri::Vector{Int}, end_height::Vector{T},
                          u_edge::Vector{Int}, v_edge::Vector{Int},
                          h_edge::Vector{T}, tol::T) where T<:AbstractFloat
    n = Base.length(q_tri)
    ends = findall(isfinite, end_height)
    ne = Base.length(u_edge)
    nb = Base.length(ends)
    u = Vector{Int}(undef, ne + nb)
    v = Vector{Int}(undef, ne + nb)
    h = Vector{T}(undef, ne + nb)
    @inbounds for i in 1:ne
        u[i] = u_edge[i]; v[i] = v_edge[i]; h[i] = h_edge[i]
    end
    @inbounds for j in 1:nb
        u[ne + j] = ends[j]; v[ne + j] = n + 1; h[ne + j] = end_height[ends[j]]
    end

    perm = sortperm(h)
    parent = collect(1:n + 1)
    sz = ones(Int, n + 1)
    q = Vector{Int}(undef, n + 1)
    @inbounds for i in 1:n
        q[i] = q_tri[i]
    end
    q[n + 1] = 0

    function find_root(x::Int)
        while parent[x] != x
            parent[x] = parent[parent[x]]
            x = parent[x]
        end
        return x
    end

    losses = T[]
    sizehint!(losses, sum(abs, q_tri))
    m = Base.length(perm)
    pos = 1
    while pos <= m
        h_val = h[perm[pos]]
        stop = pos
        while stop < m && h[perm[stop + 1]] - h_val <= tol
            stop += 1
        end
        # Group all merges at this level (within tol) so losses are strictly order-independent.
        touched_before = Int[]
        for k in pos:stop
            idx = perm[k]
            rx, ry = find_root(u[idx]), find_root(v[idx])
            rx == ry && continue
            push!(touched_before, rx, ry)
        end
        if !isempty(touched_before)
            unique!(touched_before)
            before_abs = sum(r -> r == n + 1 ? 0 : abs(q[r]), touched_before)
            for k in pos:stop
                idx = perm[k]
                rx, ry = find_root(u[idx]), find_root(v[idx])
                rx == ry && continue
                if ry == n + 1 || (rx != n + 1 && sz[rx] < sz[ry])
                    rx, ry = ry, rx
                end
                q[rx] = rx == n + 1 ? 0 : q[rx] + q[ry]
                parent[ry] = rx
                sz[rx] += sz[ry]
            end
            touched_after = unique!([find_root(r) for r in touched_before])
            after_abs = sum(r -> r == n + 1 ? 0 : abs(q[r]), touched_after)
            lost = before_abs - after_abs
            for _ in 1:lost
                push!(losses, h_val)
            end
        end
        pos = stop + 1
    end
    # Return descending costs b_1 ⩾ b_2 ⩾ … ⩾ b_N matching b_j(f) = inf_{N(g) < j} ‖g − f‖_∞.
    reverse!(losses)
    return losses
end

"""
    charged_persistence(field; length = nothing, dx = nothing, dy = nothing,
                        dt = nothing, periodic = (true, false),
                        normalize = true, tolerance = nothing, levels = nothing)

Construct the exact degree-labelled merge tree (charged persistence) of the
dark amplitude sublevel sets `D_Q = {|ψ| ⩽ Q s}` for the piecewise affine
interpolant on the triangulated grid, following
[Edelsbrunner and Harer (2010)](@cite:Edelsbrunner2010), Section VII.1, and
[Wang et al. (2013)](@cite:Wang2013i), Sections 2–3.

Each dark connected component `U` carries its net topological charge
`q(U) = ∑_{z ∈ U} q(z)`, which equals the boundary phase winding around `U` and
adds strictly at every merger. For each detected zero `z`, the function records:
- `screening_level` `Q_z`: the lowest level at which the interior dark component
  of `z` first becomes neutral (`q(U) = 0`), or `Inf` if never neutral on the
  observed strip;
- `boundary_level` `B_z`: the lowest level at which the component of `z` first
  meets a non-periodic boundary edge (`Inf` on a doubly periodic torus);
- `certain`: whether `Q_z < B_z`, guaranteeing that `Q_z` is strictly invariant
  to any continuation of the wave outside the observation window.

When `normalize = true` (default), levels are expressed in units of the
quadrature standard deviation `s = √(⟨|ψ|²⟩/2)`. The result also contains the
ordered perturbation `costs` used by [`protected_zeros`](@ref), the `mergers`
changing nonzero charges, and optional `neutral_fraction` evaluated at `levels`
over bounded occupied dark components.

```jldoctest
julia> using WaveTurbulence

julia> x = 2π .* (0:31) ./ 32; t = 2π .* (0:31) ./ 32;

julia> ψ = [1.0 + 0.8*cis(xi) + 0.6*cis(ti) for xi in x, ti in t];

julia> cp = charged_persistence(ψ; periodic = (true, true));

julia> cp.count, round(cp.screening_level[1]; digits = 2)
(2, 0.4)
```
"""
function charged_persistence(field; length = nothing, dx = nothing, dy = nothing, dt = nothing,
                             periodic = (true, false), normalize::Bool = true,
                             tolerance = nothing, levels = nothing)
    z = complex_field_2d(field)
    T = real(eltype(z))
    nx, ny = size(z)
    geom = grid_geometry(T, nx, ny; length, dx, dy, dt, periodic)
    amp_scale = normalize ? one(T) : safe_field_scale(z)
    tol = isnothing(tolerance) ? amp_scale * max(T(1e-11), 64*eps(T)) :
          (tolerance isa Real && isfinite(tolerance) && tolerance >= 0 ? T(tolerance) :
           throw(ArgumentError("tolerance must be finite and nonnegative (got $tolerance)")))

    g = triangulated_dark_graph(z, geom, normalize)
    (; ntri, q_tri, end_height, u_edge, v_edge, h_edge,
       zero_tri, zero_x, zero_y, zero_q, scale) = g
    nzeros = Base.length(zero_tri)

    # Interior merge-tree sweep (without boundary absorption) to find exact Q_z and B_z.
    screening_level = fill(T(Inf), nzeros)
    boundary_level = fill(T(Inf), nzeros)

    # Small-to-large member lists per union-find root for O(N log N) exact updates.
    parent = collect(1:ntri)
    q_comp = copy(q_tri)
    comp_end = copy(end_height)
    members = [Int[] for _ in 1:ntri]
    for (zi, ti) in enumerate(zero_tri)
        push!(members[ti], zi)
    end

    function find_root(x::Int)
        while parent[x] != x
            parent[x] = parent[parent[x]]
            x = parent[x]
        end
        return x
    end

    # Track interior events (edges + boundary contact events) in ascending order.
    ends = findall(isfinite, end_height)
    ne = Base.length(u_edge)
    nb = Base.length(ends)
    ev_u = Vector{Int}(undef, ne + nb)
    ev_v = Vector{Int}(undef, ne + nb)  # 0 marks a boundary contact event
    ev_h = Vector{T}(undef, ne + nb)
    @inbounds for i in 1:ne
        ev_u[i] = u_edge[i]; ev_v[i] = v_edge[i]; ev_h[i] = h_edge[i]
    end
    @inbounds for j in 1:nb
        ev_u[ne + j] = ends[j]; ev_v[ne + j] = 0; ev_h[ne + j] = end_height[ends[j]]
    end
    perm = sortperm(ev_h)

    # Optional neutral-fraction evaluation across bounded occupied components at sorted levels.
    eval_levels = isnothing(levels) ? T[] :
        (levels isa AbstractVector{<:Real} ? T.(levels) :
         throw(ArgumentError("give levels as a vector of nonnegative real numbers")))
    if !isempty(eval_levels)
        all(x -> isfinite(x) && x >= 0, eval_levels) ||
            throw(ArgumentError("levels must be finite and nonnegative"))
    end
    lv_order = sortperm(eval_levels)
    neutral_frac = fill(T(NaN), Base.length(eval_levels))
    bounded_occupied = nzeros
    bounded_neutral = 0
    # Track per-component status: all boundary contacts (including h = 0) are processed uniformly
    # through the sorted event queue so boundary_level[zi] == 0 is recorded for boundary zeros.
    is_bounded = trues(ntri)

    lv_ptr = 1
    function snapshot_levels_before(next_h)
        while lv_ptr <= Base.length(lv_order) && eval_levels[lv_order[lv_ptr]] < next_h
            idx = lv_order[lv_ptr]
            neutral_frac[idx] = bounded_occupied > 0 ? T(bounded_neutral)/T(bounded_occupied) : T(NaN)
            lv_ptr += 1
        end
    end

    mergers = NamedTuple{(:level, :charge_a, :charge_b, :charge_after), Tuple{T,Int,Int,Int}}[]
    m = Base.length(perm)
    pos = 1
    while pos <= m
        h_val = ev_h[perm[pos]]
        snapshot_levels_before(h_val)
        stop = pos
        while stop < m && ev_h[perm[stop + 1]] - h_val <= tol
            stop += 1
        end
        # Order ties canonically by (boundary first, smaller triangle index, larger triangle index)
        # so merger records are strictly independent of floating-point tie ordering across precisions.
        if stop > pos
            sort!(@view(perm[pos:stop]); by = idx -> (ev_v[idx] == 0 ? 0 : 1,
                                                      min(ev_u[idx], ev_v[idx]),
                                                      max(ev_u[idx], ev_v[idx])))
        end
        # Apply all interior edges and boundary contacts at this level.
        touched_roots = Int[]
        for k in pos:stop
            idx = perm[k]
            u0, v0 = ev_u[idx], ev_v[idx]
            if v0 == 0
                ru = find_root(u0)
                if is_bounded[ru]
                    if !isempty(members[ru])
                        bounded_occupied -= 1
                        q_comp[ru] == 0 && (bounded_neutral -= 1)
                    end
                    is_bounded[ru] = false
                    for zi in members[ru]
                        isinf(boundary_level[zi]) && (boundary_level[zi] = h_val)
                    end
                end
            else
                rx, ry = find_root(u0), find_root(v0)
                rx == ry && continue
                if Base.length(members[rx]) < Base.length(members[ry])
                    rx, ry = ry, rx
                end
                qa, qb = q_comp[rx], q_comp[ry]
                occ_x = !isempty(members[rx])
                occ_y = !isempty(members[ry])
                if occ_x && is_bounded[rx]
                    bounded_occupied -= 1
                    qa == 0 && (bounded_neutral -= 1)
                end
                if occ_y && is_bounded[ry]
                    bounded_occupied -= 1
                    qb == 0 && (bounded_neutral -= 1)
                end

                # Merge ry into rx.
                parent[ry] = rx
                q_comp[rx] = qa + qb
                if !is_bounded[rx] && is_bounded[ry]
                    for zi in members[ry]
                        isinf(boundary_level[zi]) && (boundary_level[zi] = h_val)
                    end
                elseif is_bounded[rx] && !is_bounded[ry]
                    is_bounded[rx] = false
                    for zi in members[rx]
                        isinf(boundary_level[zi]) && (boundary_level[zi] = h_val)
                    end
                end
                append!(members[rx], members[ry])
                empty!(members[ry])
                if !isempty(members[rx]) && is_bounded[rx]
                    bounded_occupied += 1
                    q_comp[rx] == 0 && (bounded_neutral += 1)
                end
                if qa != 0 && qb != 0
                    push!(mergers, (; level = h_val, charge_a = qa, charge_b = qb,
                                      charge_after = q_comp[rx]))
                end
                push!(touched_roots, rx)
            end
        end
        # Check neutrality AFTER all simultaneous edges at h_val have merged.
        if !isempty(touched_roots)
            for r in unique!([find_root(r0) for r0 in touched_roots])
                if q_comp[r] == 0 && !isempty(members[r])
                    for zi in members[r]
                        isinf(screening_level[zi]) && (screening_level[zi] = h_val)
                    end
                end
            end
        end
        pos = stop + 1
    end
    snapshot_levels_before(T(Inf))

    certain = [screening_level[i] < boundary_level[i] for i in 1:nzeros]
    costs = sweep_protection(q_tri, end_height, u_edge, v_edge, h_edge, tol)
    finite_screen = [q for q in screening_level if isfinite(q)]
    median_screen = isempty(finite_screen) ? T(NaN) : middle(finite_screen)

    return (; x = zero_x, y = zero_y, charge = zero_q, count = nzeros,
            screening_level, boundary_level, certain, median_screening = median_screen,
            mergers, costs, levels = eval_levels, neutral_fraction = neutral_frac,
            scale, area = geom.area)
end

"""
    protected_zeros(field; levels = nothing, periodic = (true, false),
                    normalize = true, tolerance = nothing)
    protected_zeros(cp::NamedTuple; levels = nothing)

Compute the exact right-continuous topological protection curve
`R_f(Q) = ∑_{U ∩ ∂Ω = ∅} |q(U)| = #{j : b_j(f) > Q}` over closed dark sublevel
sets `D_Q = {|f| ⩽ Q}` (in units of `s = √(⟨|ψ|²⟩/2)` when `normalize = true`),
together with the ordered loss thresholds
`b₁(f) ⩾ b₂(f) ⩾ … ⩾ b_N(f) > 0`, where `b_j(f) = inf_{N(g) < j} ‖g − f‖_∞`
with `N(g)` denoting the zero count of `g`.
At every continuity level `Q > 0`, `R_f(Q)` is the least number of zeros
guaranteed to survive every uniform perturbation `‖g − f‖_∞ ⩽ Q`, while at a
jump `Q = b_j(f)` the lower count is attained with arbitrarily small extra
tolerance `Q + ε`.

An interior merger of dark components with charges `u, v` removes
`|u| + |v| − |u + v|` protected units, and contact with a non-periodic boundary
removes all remaining units in that component. The curve satisfies exact
uniform stability `|b_j(f) − b_j(g)| ⩽ ‖f − g‖_∞` and
`R_f(Q + δ) ⩽ R_g(Q) ⩽ R_f(Q − δ)` whenever `‖f − g‖_∞ ⩽ δ` and `Q ⩾ δ`.
Also reports `integrated_protection = ∑ b_j = ∫₀^∞ R_f(Q) dQ` and
`mean_protection = integrated_protection / N`. You may pass either a complex
field matrix or the output of [`charged_persistence`](@ref).

```jldoctest
julia> using WaveTurbulence

julia> f = [complex(x, t) for x in (1.0, 0.5, -1.0, -0.5), t in (-0.5, 0.5)];

julia> pz = protected_zeros(f; levels = [0.0, 0.25, 0.6], normalize = false);

julia> pz.costs, pz.counts
([0.5, 0.5], [2, 2, 0])
```
"""
function protected_zeros(field::AbstractMatrix; levels = nothing,
                         periodic = (true, false), normalize::Bool = true,
                         tolerance = nothing)
    z = complex_field_2d(field)
    T = real(eltype(z))
    nx, ny = size(z)
    geom = grid_geometry(T, nx, ny; length = nothing, dx = nothing, dy = nothing, dt = nothing, periodic)
    amp_scale = normalize ? one(T) : safe_field_scale(z)
    tol = isnothing(tolerance) ? amp_scale * max(T(1e-11), 64*eps(T)) :
          (tolerance isa Real && isfinite(tolerance) && tolerance >= 0 ? T(tolerance) :
           throw(ArgumentError("tolerance must be finite and nonnegative (got $tolerance)")))
    g = triangulated_dark_graph(z, geom, normalize)
    costs = sweep_protection(g.q_tri, g.end_height, g.u_edge, g.v_edge, g.h_edge, tol)
    return protected_summary(costs, g.scale, levels)
end

function protected_zeros(cp::NamedTuple; levels = nothing)
    haskey(cp, :costs) && haskey(cp, :scale) ||
        throw(ArgumentError("give a complex wave field or the result of charged_persistence"))
    return protected_summary(cp.costs, cp.scale, levels)
end

function protected_summary(costs::Vector{T}, scale::T, levels) where T<:AbstractFloat
    total = Base.length(costs)
    lv = if isnothing(levels)
        isempty(costs) ? T[zero(T)] : collect(range(zero(T), costs[1]; length = 21))
    else
        levels isa AbstractVector{<:Real} ||
            throw(ArgumentError("give levels as a vector of nonnegative real numbers"))
        v = T.(levels)
        all(x -> isfinite(x) && x >= 0, v) ||
            throw(ArgumentError("levels must be finite and nonnegative"))
        v
    end
    # Costs are sorted descending; R_f(Q) = #{j : b_j > Q}.
    counts = [count(>(q), costs) for q in lv]
    integrated = isempty(costs) ? zero(T) : sum(costs)
    mean_prot = total == 0 ? zero(T) : integrated / T(total)
    return (; costs, levels = lv, counts, total,
            mean_protection = mean_prot, integrated_protection = integrated, scale)
end
