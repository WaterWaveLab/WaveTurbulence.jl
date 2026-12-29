# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "The signs and magnitudes of the two complex moments" begin
    rng = StableRNG(308)
    # A triad at 1 + 2 = 3 and a quartet at 1 + 4 = 2 + 3.
    a, b = 2π .* rand(rng, 40), 2π .* rand(rng, 40)
    c = a .+ b .- 0.7
    d = b .+ c .- a .+ 0.4
    u = [5 + cos(x + a[r]) + 2cos(2x + b[r]) + 3cos(3x + c[r]) + 4cos(4x + d[r])
         for x in 2π .* (0:31) ./ 32, r in eachindex(a)]
    options = (; dt = π/16, segment = 32, overlap = 0, taper = t -> 1)
    for s in (bicoherence(u), bicoherence(vec(u); options...))
        @test s.squared[1, 2] ≈ 1
        @test s.biphase[2, 1] ≈ 0.7
        @test s.bispectrum[1, 2] ≈ 3cis(0.7)/4
        @test s.segments == 40 && s.noise_floor == 1/40 && s.threshold_95 == 3/40
        @test s.squared == transpose(s.squared) && all(0 .<= s.squared .<= 1)
        @test s.valid[1, 15] && !s.valid[1, 16] && iszero(s.squared[1, 16])
    end
    q = [(1, 4, 2), (2, 3, 4)]
    for s in (tricoherence(u; quartets = q), tricoherence(vec(u); options..., quartets = q))
        @test s.quartets[1] == (1, 4, 2, 3)
        @test s.squared ≈ ones(2)
        @test s.triphase ≈ [-0.4, 0.4]
        @test s.trispectrum ≈ 1.5 .* cis.([-0.4, 0.4])
        @test s.segments == 40 && s.noise_floor == 1/40
    end
    for s in (tricoherence(u; k3 = 2), tricoherence(vec(u); options..., ω3 = 2))
        @test s.squared[1, 4] ≈ 1 && s.triphase[1, 4] ≈ -0.4
        @test !s.valid[1, 1] && !s.valid[end, end]
        @test all(0 .<= s.squared .<= 1)
    end
    # Signed modes of a complex field include zero. No alias of the sum is allowed.
    v = [cispi(-2j/15) + cispi(4j/15) + im*cispi(2j/15) for j in 0:14, r in 1:3]
    s = bicoherence(v; length = π)
    @test s.wavenumbers ≈ -14:2:14
    @test s.bispectrum[7, 10] ≈ -im
    @test tricoherence(v; quartets = [(-2, 4, 4)], length = π).squared[1] ≈ 1
end

@testset "Welch coefficients from their defining sums" begin
    x = randn(StableRNG(929), 35)
    for taper in (t -> sinpi(t)^2, t -> sinpi(2t))
        w = taper.((0:14) ./ 15)
        w ./= maximum(abs, w)
        parts = [x[s:s+14] for s in 1:5:21]
        y = [w .* (v .- (abs(sum(w)) < 1e-5 ? mean(v) : dot(v, w)/sum(w))) for v in parts]
        X(j) = [sum(v[t+1]*cispi(-2j*t/15) for t in 0:14)/15 for v in y]
        A, B, C = X(2) .* X(4), X(6), X(1) .* X(5)
        s = bicoherence(x; segment = 15, taper)
        t = tricoherence(x; segment = 15, taper, ω3 = 2π/15)
        @test s.frequencies ≈ (1:7) .* (2π/15)
        @test s.bispectrum[2, 4] ≈ dot(B, A)/5
        @test s.squared[2, 4] ≈ abs2(dot(B, A))/(sum(abs2, A)*sum(abs2, B))
        @test t.trispectrum[2, 4] ≈ dot(A, C)/5
        @test t.squared[2, 4] ≈ abs2(dot(A, C))/(sum(abs2, A)*sum(abs2, C))
    end
end

@testset "Independent phases have mean squared coherence 1/M" begin
    rng, M = StableRNG(732), 32
    # Each trial is a fresh linear sea. The standard deviation of either
    # score for fixed moduli is sqrt(M-1)/M^(3/2).
    scores = map(1:192) do _
        phases = 2π .* rand(rng, 4, M)
        u = [sum(cospi(j*k/8 + phases[k, r]/π) for k in 1:4) for j in 0:15, r in 1:M]
        b = bicoherence(u)
        t = tricoherence(u; quartets = [(1, 4, 2)])
        (b.squared[1, 2], only(t.squared))
    end
    for j in 1:2
        @test abs(mean(s[j] for s in scores) - 1/M) < 5sqrt((M-1)/(M^3*length(scores)))
    end
end

@testset "Precision, vanishing power and invalid modes" begin
    for T in (Float32, Float64, Double64, BigFloat)
        v = T[cospi(j/8) + cospi(j/4) + cospi(3j/8) + cospi(j/2) for j in 0:15, r in 1:3]
        for factor in (T(1), T(1e-17), T(1e17))
            u = factor .* v
            b = bicoherence(u)
            t = tricoherence(vec(u); dt = T(π)/8, segment = 16, overlap = 0,
                             taper = x -> 1, quartets = [(1, 4, 2)])
            @test eltype(b.squared) == eltype(t.triphase) == T
            @test b.squared[1, 2] ≈ 1 && t.squared[1] ≈ 1
            @test real(b.bispectrum[1, 2])/Float64(factor)^3 ≈ 1/8 rtol = 1e-5
            @test real(t.trispectrum[1])/Float64(factor)^4 ≈ 1/16 rtol = 1e-5
        end
        @test all(iszero, bicoherence(zeros(T, 16)).squared)
        @test all(iszero, tricoherence(zeros(T, 16, 2); k3 = 2).triphase)
        @test bicoherence(v).wavenumbers == T.(1:8)
    end
    v = Float32.(rand(StableRNG(22), -10:10, 16, 12))
    shifted = v .+ 10_000_000f0
    fixed = copy(shifted)
    @test bicoherence(shifted).bispectrum ≈ bicoherence(v).bispectrum rtol = 1e-5
    @test tricoherence(vec(shifted); segment = 16, ω3 = π/4).trispectrum ≈
          tricoherence(vec(v); segment = 16, ω3 = π/4).trispectrum rtol = 1e-5
    @test shifted == fixed
    @test_throws "length" bicoherence(v; length = nextfloat(0f0))
    @test_throws "dt" bicoherence(vec(v); dt = nextfloat(0f0))
    @test_throws "dt" bicoherence(ones(8); dt = 0)
    @test_throws "NaN" bicoherence([NaN 0; 1 2; 2 3])
    @test_throws "taper" tricoherence(ones(8); taper = t -> 0, ω3 = 1)
    @test_throws "either quartets" tricoherence(ones(8))
    @test_throws "either quartets" tricoherence(ones(8, 1); k3 = 1, quartets = [(1, 2, 3)])
    @test_throws "three modes" tricoherence(ones(8, 1); quartets = [(1, 2)])
    @test_throws "resolved band" tricoherence(ones(8, 1); k3 = 12)
    @test_throws "fourth mode" tricoherence(ones(8, 1); quartets = [(4, 4, 2)])
    # Independent mode scaling across disparate snapshots, extreme raw-moment widening, and tiny length grids.
    U = complex.([fill(1e100, 4) [1.0, 0, 0, 0]])
    b_u = bicoherence(U)
    q_u = tricoherence(U; quartets = [(1, 1, 1)])
    @test b_u.squared[2, 2] ≈ 1 && b_u.bispectrum[2, 2] ≈ 1/128
    @test q_u.squared[1] ≈ 1 && q_u.trispectrum[1] ≈ 1/512
    X_sc = repeat([1.0, 0, 0, 0], 1, 2)
    for c in (1e-150, 1e150)
        bc = bicoherence(c * X_sc)
        tc = tricoherence(c * X_sc; k3 = 1)
        @test bc.squared[1, 1] ≈ 1 && tc.squared[1, 1] ≈ 1
        @test real(bc.bispectrum[1, 1]) ≈ BigFloat(c)^3 / 64 rtol = 1e-10
        @test real(tc.trispectrum[1, 1]) ≈ BigFloat(c)^4 / 256 rtol = 1e-10
    end
    @test all(isfinite, bicoherence(reshape(ComplexF64[1, 0, 0, 0], 4, 1); length = 8e-308).wavenumbers)
end
