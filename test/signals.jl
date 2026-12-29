# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The mean product of values k steps apart in a periodic sea is the sum of the cosines of its waves.
for n in (11, 12)
    dt, N, rng = 0.5, 40_000, StableRNG(1)
    Δω = 2π/(n*dt)
    density(ω) = 1 + 2sin(ω)^2
    # The highest frequency of an even number of points has half a cell.
    exact(k) = sum((2j == n ? 1/2 : 1)*density(j*Δω)*Δω*cos(j*Δω*k*dt) for j in 1:n÷2)
    sums, largest = zeros(n), 0.0
    for _ in 1:N
        x = gaussian_signal(density, n; dt, rng)
        largest = max(largest, abs(sum(x)))
        for k in 0:n-1
            sums[k+1] += dot(x, circshift(x, k))/n
        end
    end
    @test largest < 1e-12
    for k in 0:n-1
        # The variance of the mean product of a Gaussian record on a circle (Isserlis).
        variance = sum(exact(d)^2 + exact(d + k)*exact(d - k) for d in 0:n-1)/n
        @test abs(sums[k+1]/N - exact(k)) < 5sqrt(variance/N)
    end
end
@test all(iszero, gaussian_signal(ω -> 0.0, 16))

# The covariance of fractional noise, against differences of powers with 256 bits.
for H in (0.05, 0.3, 0.5, 0.75, 0.95), k in (0, 1, 2, 7, 8, 9, 100, 10^6)
    a = 2BigFloat(H)
    exact = k == 0 ? big(1.0) : (big(k + 1)^a - 2big(k)^a + big(k - 1)^a)/2
    @test abs(WT.increment_covariance(k, H) - exact) < 1e-12*abs(exact) + (H == 0.5 ? 1e-15 : 0)
end
# The circle that carries the noise has no negative variance, for any length and any memory.
for H in 0.05:0.05:0.95, h in (1, 2, 64, 1024)
    row = [WT.increment_covariance(k, H) for k in 0:h]
    append!(row, row[h:-1:2])
    @test minimum(sum(row[m+1]*cospi(j*m/h) for m in 0:2h-1) for j in 0:h÷min(h, 16):h) > 0
end
for H in (0.2, 0.8)
    rng, N, n = StableRNG(2), 40_000, 6
    X = reduce(hcat, fractional_noise(H, n; rng) for _ in 1:N)
    for i in 1:n, j in i:n
        ρ = Float64(((big(j - i + 1.0))^(2H) - 2big(j - i + 0.0)^(2H) + abs(big(j - i - 1.0))^(2H))/2)
        # The product of two normal variables of covariance ρ has the variance 1 + ρ².
        @test abs(dot(X[i, :], X[j, :])/N - ρ) < 5sqrt((1 + ρ^2)/N)
    end
    # The running sum of n values has the variance n^(2H), and its square is chi-square with one degree of freedom.
    squares = [sum(fractional_noise(H, 700; rng))^2/700.0^(2H) for _ in 1:1000]
    @test abs(mean(squares) - 1) < 5sqrt(2/1000)
end
@test length(fractional_noise(0.3, 1)) == 1
@test fractional_noise(0.3, 50; rng = StableRNG(3)) == fractional_noise(0.3, 50; rng = StableRNG(3))

# FFTW has two precisions. Others ask for the package that brings them, unless a test has loaded it already.
if !any(p -> p.name == "GenericFFT", keys(Base.loaded_modules))
    words, v = "load GenericFFT to work with numbers of the type BigFloat", big.(1.0:8)
    for call in (() -> fractional_noise(big(0.3), 9), () -> spectrum(v), () -> surrogate(v), () -> correlation_time(v),
                 () -> wavenumber_spectrum(v), () -> space_time_spectrum(reshape(v, 2, 4)[[1, 2, 1], :]))
        @test_throws words call()
    end
end
# Regression checks: extreme grids, negative spectrum in Float64, and near-H = 1 fractional noise.
@test all(isfinite, gaussian_signal(ω -> 1.0, 8; dt = 1e305, rng = StableRNG(7)))
@test_throws ArgumentError gaussian_signal(ω -> -1e-200, 8; dt = 1.0f0)
@test all(isfinite, fractional_noise(1 - 1e-12, 64; rng = StableRNG(7)))
