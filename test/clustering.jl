# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "Regular, Poisson and clustered events" begin
    regular = burstiness(fill(3, 30))
    @test regular.B == regular.B_n == -1
    @test isnan(regular.M)
    waits = [1.0, 2, 1, 5, 2, 9, 10]
    f = burstiness(waits)
    r, n = std(waits; corrected = false)/mean(waits), length(waits)
    @test f.B ≈ (r-1)/(r+1)
    @test f.B_n ≈ (sqrt(n+1)*r-sqrt(n-1))/((sqrt(n+1)-2)*r+sqrt(n-1))
    @test f.M ≈ cor(waits[1:end-1], waits[2:end])
    @test burstiness([ones(500); 100; 300; 1000]).B > 0.8
    w = waiting_times(repeat([0, 3, 0, 0, 3], 100), 1; event = :sample)
    @test burstiness(w) == burstiness(w.waits)
    @test burstiness(w).M ≈ -1
    @test fano_factor(w, [5, 20]) == fano_factor(w.times, [5, 20]; duration = w.duration)
    @test fano_factor(w, [5]).fano == [0]
    @test all(iszero, fano_factor(1:1000, [1, 2, 5, 10]).fano)
    @test fano_factor([0.1, 0.2, 0.3], [0.1]).n_windows == [3]
    @test fano_factor([0.1, 0.2, 0.3], [0.1]).fano == [0]
    crowded = [fill(1f0, 10000); fill(2f0, 10001)]
    @test only(fano_factor(crowded, [1]).fano) ≈ 1f0/20001
    @test fano_factor([0.1, 0.1, 1.5, 1.7, 3.1], [1]; duration = 3.3).counts_mean == [4/3]
    @test isnan(only(fano_factor(Float64[], [5]; duration = 100).fano))

    rng = StableRNG(6151)
    v = randexp(rng, 60000)
    f = burstiness(v)
    @test abs(f.B) < 0.02 && abs(f.B_n) < 0.02 && abs(f.M) < 0.02
    arrivals = cumsum(v)
    g = fano_factor(filter(<=(50000), arrivals), [1, 4, 12]; duration = 50000)
    @test maximum(abs, g.fano .- 1) < 0.12
    @test g.n_windows == [50000, 12500, 4166]
    clusters = [a + d for a in arrivals for d in (0.0, 0.01, 0.02, 0.03)]
    @test all(>(3), fano_factor(clusters, [1, 4, 12]).fano)
end

@testset "The analytic signal, odd and even" begin
    rng = StableRNG(721)
    for n in (2, 9, 10, 25, 32)
        x = randn(rng, n)
        z = hilbert_envelope(x)
        c = [sum(x[j+1]*cispi(-2k*j/n) for j in 0:n-1) for k in 0:n÷2]
        c[2:1+(n-1)÷2] .*= 2
        direct = [sum(c[k+1]*cispi(2k*j/n) for k in 0:n÷2)/n for j in 0:n-1]
        @test z.analytic ≈ direct
        @test real.(z.analytic) == x
        @test z.phase == angle.(z.analytic)
        @test z.envelope == abs.(z.analytic)
    end
    @test all(isnan, hilbert_envelope(zeros(8)).instantaneous_frequency)
    for T in (Float32, Float64)
        carrier = repeat(T[1, 0, -1, 0], 8) .* (floatmax(T)/4)
        @test all(a -> a ≈ floatmax(T)/4, hilbert_envelope(carrier).envelope)
    end
    @test all(iszero, imag.(hilbert_envelope(2 .+ (-1).^(1:16)).analytic))
    for n in (99, 100)
        step, ω = 0.3, 2π*29/(n*0.3)
        t = (0:n-1) .* step
        a = hilbert_envelope(3.5cos.(ω .* t .+ 1.8); dt = step)
        @test maximum(abs, a.envelope .- 3.5) < 2e-13
        @test maximum(abs, a.instantaneous_frequency .- ω) < 5e-13
    end
end

@testset "A prescribed envelope and a Gaussian sea" begin
    # Both sidebands of the modulated carrier lie strictly inside the positive band.
    θ = (0:255) .* (2π/256)
    A = 2 .+ cos.(2θ)
    x = A .* cos.(20θ)
    f = groupiness_factor(x; dt = 0.1, level = 2.01, smooth = 7)
    E = [mean(abs2, A[j:j+6]) for j in 1:250]
    @test f.gf ≈ std(E; corrected = false)/mean(E)
    @test f.gf_amplitude ≈ 1/sqrt(8)
    @test f.run_lengths == [32, 63, 31]
    @test f.mean_run_length == 42 && f.mean_run_time ≈ 4.2
    @test isempty(groupiness_factor(x; level = 4).run_lengths)
    @test iszero(groupiness_factor(x; smooth = length(x)).gf)
    wave = gaussian_signal(ω -> 0.9 < ω < 1.1 ? 5 : 0, 65536; rng = StableRNG(88))
    g = groupiness_factor(wave)
    @test abs(g.gf - 1) < 0.1
    @test abs(g.gf_amplitude - sqrt(4/π - 1)) < 0.05
end

@testset "Collapse of complete waits including ties" begin
    x = repeat([0, 2, 0, 4], 100)
    f = rescaled_waits(x, [1, 3]; event = :sample)
    @test f.collapse_distance == 0
    @test getproperty.(f.results, :mean_wait) == [2, 4]
    @test all(r -> r.times == [1] && r.survival == [0], f.results)
    x = randn(StableRNG(95), 4096)
    levels = [-0.5, 0.25, 1.4]
    g = rescaled_waits(x, levels; bins = 7, together = 0.5, dt = 0.2)
    for r in g.results
        w = waiting_times(x, r.level; together = 0.5, dt = 0.2)
        @test r.mean_wait ≈ mean(w.waits)
        @test r.waits ≈ w.waits ./ mean(w.waits)
        @test sum(r.counts) == length(w.waits)
        @test sum(r.density .* diff(r.edges)) ≈ 1
        @test r.survival ≈ [count(>(u), r.waits)/length(r.waits) for u in r.times]
    end
    cdf(r, u) = count(<=(u), r.waits)/length(r.waits)
    values = reduce(vcat, getproperty.(g.results, :waits))
    @test g.collapse_distance ≈ maximum(maximum(r -> cdf(r, u), g.results) -
                                       minimum(r -> cdf(r, u), g.results) for u in values)
    @test WT.wait_distance([1.0, 1, 2], [1.0, 2, 2]) ≈ 1/3
end

for T in (Float32, Float64, Double64, BigFloat)
    v = T[1, 2, 1, 2, 1]
    f = burstiness(v)
    @test f.M isa T && f.B_n isa T && f.M ≈ -1
    g = fano_factor(T.(1:32), [1, 4])
    @test eltype(g.fano) == T && all(iszero, g.fano)
    y = repeat(T[2, 0, -2, 0], 8)
    z = hilbert_envelope(y; dt = T(1)/2)
    @test eltype(z.analytic) == Complex{T} && real.(z.analytic) == y
    @test maximum(abs, z.instantaneous_frequency .- T(π)) < 1000eps(T)
    h = groupiness_factor(y; level = 1)
    @test h.gf isa T && h.gf < 1000eps(T) && h.run_lengths == [32]
    c = rescaled_waits(y, T[0, 1]; event = :sample)
    @test c.collapse_distance isa T && c.collapse_distance == 0
end

@test_throws "positive" burstiness([1, 0, 1])
@test_throws "at least 2" burstiness([1])
@test_throws "duration" fano_factor([0, 2, 4], [1]; duration = 3)
@test_throws "windows" fano_factor([0, 2, 4], [0])
@test_throws "dt" hilbert_envelope([1, 2, 1]; dt = -1)
@test_throws "NaN" groupiness_factor([0.0, NaN, 1])
@test_throws "smooth" groupiness_factor([1, 2, 1]; smooth = 4)
@test_throws "positive" groupiness_factor(zeros(4))
@test_throws "two event groups" rescaled_waits([0, 1, 0], [0.5, 0.75])
@test_throws "levels" rescaled_waits([0, 1, 0], [0.5])
@test_throws "bins" rescaled_waits([0, 1, 0], [1, 2]; bins = 0)

@testset "Lag memory precision, hard Fano edges and overflow guards" begin
    @test burstiness([1.0, 1.0, nextfloat(1.0), 1.0]).M ≈ -0.5 rtol = 1e-12
    @test burstiness([1e-300, 2e-300, 3e-300, 1.0]).M ≈ sqrt(3)/2 rtol = 1e-12
    @test fano_factor([1.0, nextfloat(1.0)], [1.0]; duration = 2).fano == [0.0]
    @test_throws ArgumentError groupiness_factor([1.0, 1.0, 1.0]; dt = 1e308, level = 0)
    m = 2^53
    @test rescaled_waits(repeat([m, m + 1, m, m + 2], 3), [m, m + 1]).collapse_distance == 0.0
end
