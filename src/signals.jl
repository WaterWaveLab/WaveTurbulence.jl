# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A checked copy of a record in a floating point type.
function record(x, least = 1; name = "record")
    x isa AbstractVector{<:Real} || throw(ArgumentError("give the $name as a vector of real numbers"))
    length(x) >= least || throw(ArgumentError("give at least $least values in the $name (got $(length(x)))"))
    v = collect(float(eltype(x)), x)
    all(isfinite, v) || throw(ArgumentError("NaN or Inf stands in the $name: cut the gaps out or fill them first"))
    return v
end
function positive(::Type{T}, name, value) where T
    value isa Real && isfinite(value) && value > 0 && isfinite(T(value)) && T(value) > 0 ||
        throw(ArgumentError("$name must be a positive finite number (got $value)"))
    return T(value)
end
function whole(name, value, least = 1)
    value isa Integer && !(value isa Bool) && value >= least ||
        throw(ArgumentError("$name must be a whole number of at least $least (got $value)"))
    return Int(value)
end

# The largest modulus of a record, or one for a record of zeros.
largest(v) = (m = maximum(abs, v); iszero(m) ? one(m) : m)

# Power-of-two pre-scaling (1 unless |max| > floatmax/4) so anchoring and differences never overflow.
function safe_anchor_scale(v::AbstractArray{T}) where T<:AbstractFloat
    top = maximum(abs, v)
    return top > floatmax(T)/4 ? ldexp(one(T), exponent(top)) : one(T)
end
function safe_anchor_scale(v::AbstractArray{Complex{T}}) where T<:AbstractFloat
    top = maximum(abs, v)
    return top > floatmax(T)/4 ? ldexp(one(T), exponent(top)) : one(T)
end

# Overflow-safe scaling of positive arrays by pre² * unit² * factor.
function scale_positive!(dest::AbstractArray{T}, pre::T, unit::T, factor::T) where T<:AbstractFloat
    W = promote_type(T, Float64)
    log_s = 2*(log(W(pre)) + log(W(unit))) + log(W(factor))
    if abs(log_s) < 200 && isfinite(pre*unit) && isfinite((pre*unit)^2*factor)
        mult = (pre*unit)^2*factor
        dest .*= mult
    else
        for idx in eachindex(dest)
            val = dest[idx]
            dest[idx] = val > 0 ? T(exp(log(W(val)) + log_s)) : zero(T)
        end
    end
    return dest
end

# The middle of a symmetric law, which outliers do not move, without overflow.
function middle(v)
    s, n = sort(v), length(v)
    a, b = s[(n+1)÷2], s[n÷2+1]
    return a/2 + b/2
end

# The Fourier coefficients of a real record at the frequencies 0, …, n÷2, and the way back.
# FFTW has the short transforms of real numbers in two precisions, all others go through complex numbers.
const Short = Union{Float32,Float64}
half_transform(v::Vector{<:Short}) = rfft(v)
half_transform(v::Vector) = transforms(eltype(v)) && fft(complex(v))[1:length(v)÷2+1]
from_half(c::Vector{<:Complex{<:Short}}, n) = irfft(c, n)
from_half(c::Vector, n) = transforms(real(eltype(c))) && real.(ifft([c; conj.(@view c[n - n÷2:-1:2])]))
transforms(::Type{T}) where T = applicable(plan_fft, Complex{T}[], 1:1) ||
    throw(ArgumentError("load GenericFFT to work with numbers of the type $T"))

"""
    gaussian_signal(spectrum, n; dt = 1, rng = Random.default_rng())

Draw `n` samples of a linear random sea, a step `dt` apart. The function
`spectrum(ω)` gives the density of the variance per unit of the angular
frequency `ω > 0`. The synthesis superimposes independent normal Fourier
components following [Rice (1944)](@cite:Rice1944),
[Longuet-Higgins (1957)](@cite:Longuet-Higgins1957) and
[Holthuijsen (2007)](@cite:Holthuijsen2007). The sum of density times cell
width on the resolved band gives the expected variance. Give the last bin half
weight for even `n`. Each draw has mean zero and repeats itself after the time
`n*dt`.

```jldoctest
julia> using WaveTurbulence

julia> x = gaussian_signal(ω -> 0.8 < ω < 1.2 ? 2.5 : 0.0, 4096; dt = 0.5);

julia> length(x), abs(sum(x)) < 1e-9
(4096, true)
```
"""
function gaussian_signal(spectrum, n::Integer; dt = 1, rng::AbstractRNG = TaskLocalRNG())
    whole("n", n, 3)
    T = float(typeof(dt))
    step = positive(T, "dt", dt)
    Δω = (2T(π)/T(n))/step
    isfinite(Δω) && Δω > 0 || throw(ArgumentError("the grid spacing is too extreme to represent frequencies in $T"))
    sΔω = sqrt(Δω)
    sΔω2 = sqrt(Δω/2)
    c = zeros(Complex{T}, n÷2 + 1)
    for j in 1:n÷2
        ω = j*Δω
        isfinite(ω) || throw(ArgumentError("the grid spacing is too extreme to represent frequencies in $T"))
        raw = spectrum(ω)
        raw isa Real && isfinite(raw) && raw >= 0 ||
            throw(ArgumentError("the spectrum must be finite and never negative (got $raw at ω = $ω)"))
        G = T(raw)
        isfinite(G) || throw(ArgumentError("the spectrum overflows $T at ω = $ω"))
        sG = sqrt(G)
        # The highest frequency of an even number of points has a cosine alone and half a cell.
        amp = 2j == n ? (sG*sΔω2)*T(n) : (sG*sΔω)*(T(n)/2)
        isfinite(amp) || throw(ArgumentError("the spectral amplitude overflows $T at ω = $ω"))
        c[j+1] = 2j == n ? amp*randn(rng, T) : amp*complex(randn(rng, T), randn(rng, T))
    end
    y = from_half(c, n)
    all(isfinite, y) || throw(ArgumentError("the synthesised signal overflows $T"))
    return y
end

# The covariance of two unit increments k steps apart. The series spares the difference of nearly equal powers.
function increment_covariance(k, H::T) where T
    k == 0 && return one(T)
    a = 2H
    k < 8 && return (T(k + 1)^a - 2T(k)^a + T(k - 1)^a)/2
    term = a*(a - 1)/2/T(k)^2
    total, j = term, 2
    while abs(term) > eps(T)*abs(total)
        term *= (a - 2j + 2)*(a - 2j + 1)/((2j - 1)*2j*T(k)^2)
        total += term
        j += 1
    end
    return T(k)^a*total
end

# γ(k) − 1 without cancelling the constant 1 as H → 1.
function increment_covariance_minus_one(k, H::T) where T
    k == 0 && return zero(T)
    δ = 2*(one(T) - H)
    if k < 8
        t1 = T(k + 1)^2 * expm1(-δ*log(T(k + 1)))
        t2 = k > 1 ? T(k)^2 * expm1(-δ*log(T(k))) : zero(T)
        t3 = k > 2 ? T(k - 1)^2 * expm1(-δ*log(T(k - 1))) : zero(T)
        return (t1 - 2t2 + t3)/2
    end
    a = 2H
    lk = log(T(k))
    # k^(2−δ) * (a(a−1)/(2k²) + Σ_{j⩾2} binom(a, 2j)/k^(2j)) − 1
    # = expm1(−δ log k) + exp(−δ log k) * (−3δ/2 + δ²/2 + Σ_{j⩾2} binom(a, 2j)/k^(2j−2))
    rest = (-3δ/2 + δ^2/2)
    term = a*(a - 1)/2
    j = 2
    while true
        term *= (a - 2j + 2)*(a - 2j + 1)/((2j - 1)*2j*T(k)^2)
        rest += term
        abs(term) <= eps(T)*max(abs(rest), δ) && break
        j += 1
    end
    return expm1(-δ*lk) + exp(-δ*lk)*rest
end

"""
    fractional_noise(H, n; rng = Random.default_rng())

Draw `n` values of Gaussian noise with variance one and Hurst exponent
`0 < H < 1`. Values `H > 1/2` produce long-range positive dependence, `H = 1/2`
gives independent values, and `H < 1/2` gives summable negative correlations.
The running sum `cumsum(x)` is fractional Brownian motion as defined by
[Mandelbrot and Van Ness (1968)](@cite:Mandelbrot1968), rescaled so that
increments over `ℓ` steps have the variance `ℓ^(2H)`. Samples are drawn in
floating-point arithmetic by the circulant embedding method of
[Davies and Harte (1987)](@cite:DAVIES1987) and
[Percival and Walden (2020)](@cite:Percival2020a).

```jldoctest
julia> using WaveTurbulence

julia> length(fractional_noise(0.7, 1000))
1000
```
"""
function fractional_noise(H, n::Integer; rng::AbstractRNG = TaskLocalRNG())
    whole("n", n)
    T = float(typeof(H))
    0 < H < 1 || throw(ArgumentError("H must lie between 0 and 1 (got $H)"))
    n == 1 && return randn(rng, T, 1)
    h = nextpow(2, n - 1)
    # Work in at least Float64 and transform γ(k) − 1 so the constant 1 cancels before the FFT near H = 1.
    W = promote_type(T, Float64)
    Hw = W(H)
    diff_row = [increment_covariance_minus_one(k, Hw) for k in 0:h]
    append!(diff_row, diff_row[h:-1:2])
    D = real.(half_transform(diff_row))
    λ = similar(D, T)
    λ[1] = T(max(2W(h) + D[1], zero(W)))
    for j in 2:length(D)
        λ[j] = T(max(D[j], zero(W)))
    end
    c = [sqrt(2h*λ[j]) * (j == 1 || j == h + 1 ? complex(randn(rng, T)) :
                          complex(randn(rng, T), randn(rng, T))/sqrt(T(2))) for j in eachindex(λ)]
    return from_half(c, 2h)[1:n]
end
