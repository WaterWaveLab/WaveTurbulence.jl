# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "Relative scaling and the two kinds of uncertainty" begin
    # Exact Gaussian absolute moments of a fractional Brownian path.
    H, lags, orders = 0.7, [1, 2, 4, 8, 16, 32], [1, 2, 3, 4]
    moments = [2^(p/2)*gamma((p+1)/2)/sqrt(π)*k^(H*p) for k in lags, p in orders]
    f = extended_self_similarity((; orders, moments))
    @test f.exponents ≈ orders ./ 2
    @test maximum(abs, f.departure) < 2e-15
    @test maximum(f.errors) < 2e-15
    @test f.intercepts ≈ log.(moments[1,:])

    x = cumsum(fractional_noise(H, 32768; rng = StableRNG(891)))
    g = extended_self_similarity(x, lags)
    @test maximum(abs, g.departure) < 0.06
    @test all(>=(0), g.errors) && g.errors[4] > 0
    sf = structure_functions(x, lags)
    fit = extended_self_similarity(sf)
    @test fit.exponents ≈ g.exponents
    @test fit.intercepts ≈ g.intercepts
    @test extended_self_similarity(x, lags; orders = [4]).exponents[1] ≈ g.exponents[4]
    u, v = log.(sf.moments[:,2]), log.(sf.moments[:,4])
    β = cov(u, v)/var(u)
    @test fit.exponents[4] ≈ β
    @test fit.errors[4] ≈ sqrt(var(v .- β .* u)/(length(u)-2)/var(u))

    # Omit contiguous parts of the individual increment vectors in both coordinates.
    slopes = map(1:16) do b
        m = map(lags) do k
            d = x[k+1:end] .- x[1:end-k]
            deleteat!(d, ((b-1)*length(d)÷16+1):(b*length(d)÷16))
            log(mean(abs2, d)), log(mean(t -> t^4, d))
        end
        cov(first.(m), last.(m))/var(first.(m))
    end
    @test g.errors[4] ≈ sqrt(15/16*sum(abs2, slopes .- mean(slopes)))

    # Integrate the weights of a two-branch multiplicative cascade.
    mass = [1.0]
    for _ in 1:13
        mass = [q*m for m in mass for q in (0.25, 0.75)]
    end
    cascade = extended_self_similarity(cumsum([0; mass]), lags)
    @test cascade.departure[4] < -0.15
    @test cascade.departure[3] < 0
end

@testset "Concave majorant and finite Legendre transform" begin
    p, H, μ = collect(-8:8), 0.5, 1/16
    ζ = @. p*H - μ*p*(p-1)/2
    # The minimizer of the continuous parabola is sampled exactly at these h.
    grid = @. H + μ/2 - μ*p
    f = multifractal_spectrum(p, ζ; h_grid = grid)
    @test f.concave && f.peak_h == H + μ/2
    @test f.D == @. 1 - (grid - (H + μ/2))^2/(2μ)
    g = multifractal_spectrum((; orders = reverse(p), exponents = reverse(ζ)))
    @test g.h == sort(diff(ζ))
    @test g.width == 15μ
    @test g.D == [minimum(1 .+ p .* h .- ζ) for h in g.h]
    # At a secant slope the continuous minimizer lies halfway between orders.
    @test g.D == @. 1 - (g.h - (H + μ/2))^2/(2μ) + μ/8
    f = multifractal_spectrum(0:3, [0, 0, 2, 2]; dimension = 2)
    @test !f.concave && f.h == [0, 1] && f.D == [0, 2]
    @test iszero(multifractal_spectrum(0:4, (0:4) .* 0.3).width)
end

@testset "Morlet coefficients, scale by scale" begin
    # Compare every coefficient to a direct sum with both signs, including DC.
    for n in (9, 10)
        x, ω = sin.(1:n) .+ 2, 1.75
        f = wavelet_intermittency(x, [1.5, 2.5]; ω0 = ω, dt = 0.25)
        for (j, s) in enumerate(f.scales)
            function direct(t)
                return sum(-(cld(n, 2)-1):n÷2) do k
                    a = 2π*k/n
                    hat = sum(x[l+1]*cis(-l*a) for l in 0:n-1)/n
                    hat*cis(t*a)*sqrt(s)*π^(-1/4)*(exp(-(s*a-ω)^2/2)-exp(-(ω^2+(s*a)^2)/2))
                end
            end
            @test f.W[j,:] ≈ direct.(0:n-1)
            @test f.frequencies[j] ≈ ω/(s*0.25)
            @test mean(f.local_intermittency[j,:]) ≈ 1
            @test f.flatness[j] ≈ mean(abs2, f.local_intermittency[j,:])
        end
    end
    x = zeros(256)
    x[101] = 2
    event = wavelet_intermittency(x, [4, 8, 16]; dt = 0.2)
    @test event.peak_times == fill(20, 3)
    @test event.max_lim == vec(maximum(event.local_intermittency; dims = 2))
    noise = wavelet_intermittency(randn(StableRNG(72), 32768), [3, 6, 12])
    @test maximum(abs, noise.flatness .- 2) < 0.2
    for T in (Float32, Float64)
        carrier = repeat(T[1, 0, -1, 0], 8) .* (floatmax(T)/4)
        @test only(wavelet_intermittency(carrier, [4]).flatness) ≈ 1
        path = T.(1:64) .+ inv(eps(T))/2
        @test extended_self_similarity(path, [1, 2, 4, 8]; parts = 4).exponents ≈ T.(1:4) ./ 2
    end
end

for T in (Float32, Float64, Double64, BigFloat)
    x = T.(1:64)
    f = extended_self_similarity(x, [1, 2, 4, 8]; parts = 4)
    @test eltype(f.exponents) == T && f.exponents ≈ T.(1:4) ./ 2
    @test eltype(f.errors) == T && eltype(f.departure) == T
    g = multifractal_spectrum(0:2, T[0, 0.5, 0.75])
    @test eltype(g.h) == T && g.D == T[0.75, 1]
    y = cospi.(x ./ 4)
    f = wavelet_intermittency(y, [24/T(π)])
    @test eltype(f.W) == Complex{T} && eltype(f.flatness) == T
    @test abs(f.flatness[1] - 1) < max(100eps(T), T(1e-28))
end

@test_throws "reference" extended_self_similarity((; orders = [3], moments = ones(2,1)))
@test_throws "reference" extended_self_similarity(1:100, [1, 2]; reference = 0)
@test_throws "positive" extended_self_similarity(ones(100), [1, 3])
@test_throws "distinct" multifractal_spectrum([1, 1], [1, 2])
@test_throws "dimension" multifractal_spectrum(1:3, 1:3; dimension = 0)
@test_throws "one order" multifractal_spectrum(1:3, 1:4)
@test_throws "constant" wavelet_intermittency(zeros(32), [4])
@test_throws "scales" wavelet_intermittency(1:32, [0, 1])
@test_throws "ω0" wavelet_intermittency(1:32, [2]; ω0 = -1)
@test_throws "dt" wavelet_intermittency(1:32, [2]; dt = Inf)

@testset "Tight log coordinates, small-scale concavity and extreme dt" begin
    u_hi = 1e150 .+ (0:5) .* eps(1e150)
    @test extended_self_similarity((; orders = [1, 2], moments = hcat(u_hi, u_hi))).exponents ≈ [1.0, 1.0]
    @test multifractal_spectrum(0:2, [0.0, 2e-16, 3e-16]).width ≈ 1e-16 rtol = 1e-12
    @test (@inferred multifractal_spectrum(0:2, [0.0, 1.0, 1.0])).width == 1.0
    @test wavelet_intermittency([0.0, 1.0, 0.0], [2.0]; dt = 1e308).frequencies ≈ [3e-308] rtol = 1e-12
end
