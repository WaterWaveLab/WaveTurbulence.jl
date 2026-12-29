# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DoubleFloats

@testset "Exponential intensity and complete empirical steps" begin
    rng = StableRNG(871)
    a = complex.(randn(rng, 50000), randn(rng, 50000))
    f = mode_amplitude_pdf(a; bins = 19)
    @test f.mean_intensity ≈ mean(abs2, a)
    @test f.s ≈ abs2.(a) ./ f.mean_intensity
    @test sum(f.counts) == length(a)
    @test sum(diff(f.edges) .* f.density) ≈ 1
    @test f.survival == [count(>(c), f.s)/length(a) for c in f.centres]
    @test f.rpa_survival == f.rpa_density == exp.(-f.centres)
    @test f.p === nothing
    @test f.distance ≈ distance(f.s, x -> 1 - exp(-x))
    @test f.distance < farthest(length(a))
    for p in f.orders
        @test f.moments[p] ≈ mean(abs2.(a).^p)/(factorial(p)*mean(abs2, a)^p)
        @test abs(f.moments[p] - 1) < 5sqrt((binomial(2p, p)-1)/length(a))
    end
    @test abs(mode_cumulants(a).c4) < 5/sqrt(length(a))
    @test mode_cumulants([ones(99); 50]; intensities = true).moments[4] > 100

    # Refit the same independent draws by hand, including the observation once.
    f = mode_amplitude_pdf(a[1:60]; trials = 63, rng = StableRNG(13))
    rng = StableRNG(13)
    high = count(1:63) do _
        v = random_waits(:exponential, 60; τ = 1.0, rng)
        distance(v, x -> 1 - exp(-x/mean(v))) >= f.distance
    end
    @test f.p == (high + 1)/64
    @test mode_amplitude_pdf(ones(60); intensities = true, trials = 31, rng).p == 1/32
    for T in (Float32, Float64)
        a = [complex(2sqrt(floatmax(T))); zeros(Complex{T}, 9)]
        rare = mode_cumulants(a)
        @test rare.mean_intensity ≈ floatmax(T)*T(0.4)
        @test rare.c4 ≈ 4
    end
end

@testset "Central cumulants through degree six" begin
    for T in (Float32, Float64, Double64, BigFloat)
        I = T[0, 1, 1, 2, 4, 16]
        f = mode_cumulants(I; intensities = true)
        μ(r) = mean((I ./ mean(I) .- 1).^r)
        reference = T[1, μ(2), μ(3), μ(4)-3μ(2)^2, μ(5)-10μ(3)*μ(2),
                      μ(6)-15μ(4)*μ(2)-10μ(3)^2+30μ(2)^3]
        @test f.cumulants ≈ reference ./ factorial.(0:5)
        @test f.excess == f.moments .- 1
        @test f.c4 ≈ f.excess[2]
        @test mode_cumulants(I; orders = [6, 1], intensities = true).cumulants == f.cumulants[[6,1]]
        g = mode_amplitude_pdf(complex.(sqrt.(I)); orders = 1:6)
        @test g.moments ≈ f.moments
        @test g.mean_intensity isa T && g.distance isa T && eltype(f.cumulants) == T
        @test mode_amplitude_pdf(I; intensities = true, trials = 2, rng = StableRNG(41)).p isa T
        u = phase_uniformity(T[0, 1, 2, 3, 4, 5]; phases = true)
        @test u.p_kuiper isa T && u.p_rayleigh isa T && u.R isa T
    end
end

@testset "Rotation and phase locking" begin
    uniform = phase_uniformity(cispi.((0:127) ./ 64))
    @test uniform.p_rayleigh > 0.1 && uniform.p_kuiper > 0.1
    @test uniform.V ≈ 1/128
    locked = phase_uniformity([0im; fill(1im, 128)])
    @test locked.n == 128 && locked.zero_count == 1
    @test locked.p_rayleigh < 1e-4 && locked.p_kuiper < 1e-4
    opposite = phase_uniformity(repeat([0.0, π], 128); phases = true)
    @test opposite.p_rayleigh > 0.99 && opposite.p_kuiper < 1e-4
    @test opposite.V ≈ 1/2 && iszero(opposite.zero_count)
    rng = StableRNG(553)
    # Uniform proposals accepted in proportion to the von Mises density.
    φ = [θ for θ in 2π .* rand(rng, 1000) if rand(rng) < exp(3(cos(θ)-1))]
    f = phase_uniformity(φ; phases = true)
    g = phase_uniformity(cis.(φ .- 4))
    @test f.p_rayleigh < 1e-4 && f.p_kuiper < 1e-4
    @test f.R ≈ g.R && f.V ≈ g.V && f.Vstar ≈ g.Vstar
    @test f.Z ≈ abs2(sum(cis, φ))/length(φ)
    for v in (0.59, 0.85, 1.4, 2.2)
        @test WT.kuiper_tail(v) ≈ 2sum((4j^2*v^2-1)*exp(-2j^2*v^2) for j in 1:50)
    end
end

@test_throws "nonnegative" mode_amplitude_pdf([-1, 1]; intensities = true)
@test_throws "positive" mode_amplitude_pdf([0im, 0im])
@test_throws "complex" mode_amplitude_pdf([1, 2])
@test_throws "bins" mode_amplitude_pdf([1im]; bins = 0)
@test_throws "trials" mode_amplitude_pdf([1im]; trials = -1)
@test_throws "NaN" phase_uniformity([1, NaN]; phases = true)
@test_throws "nonzero" phase_uniformity([0im])
@test_throws "orders" mode_cumulants([1im]; orders = 7:8)
@test_throws "at least one" mode_cumulants([1im]; orders = Int[])

@testset "High orders, tight cumulants and phase reduction" begin
    m2000 = only(mode_amplitude_pdf([1000.0; zeros(999)]; orders = [2000], intensities = true).moments)
    @test m2000 ≈ exp(2000log(1000.0) - loggamma(2001.0) - log(1000.0)) rtol = 1e-10
    u_n = nextfloat(1.0)
    @test mode_cumulants([1.0, u_n]; intensities = true).cumulants[2]/((u_n - 1)/(u_n + 1))^2 ≈ 1 rtol = 1e-12
    φ_big = [0.0, 1e150, -1e150, 1e100]
    @test phase_uniformity(φ_big; phases = true).p_kuiper == phase_uniformity(cis.(φ_big)).p_kuiper
    p1 = phase_uniformity([1.0]; phases = true)
    @test p1.p_rayleigh == 1 && p1.p_kuiper == 1
end
