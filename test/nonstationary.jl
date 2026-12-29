# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DoubleFloats

@testset "Power, exponential and shifted decay" begin
    t = collect(-3:40)
    E = [u > 0 ? 7u^(-1.25) : 50.0 for u in t]
    E[end] = 0
    f = decay_exponent(t, E)
    @test f.preferred === :power_law
    @test f.power_law.exponent ≈ 1.25 && f.power_law.amplitude ≈ 7
    @test iszero(f.power_law.t0) && f.power_law.error < 1e-14
    f = decay_exponent(t, 4exp.(-0.26 .* t); from = 1, to = 32)
    @test f.preferred === :exponential
    @test f.exponential.rate ≈ 0.13 && f.exponential.amplitude ≈ 4
    @test f.exponential.dissipation_time ≈ 1/0.26
    @test f.exponential.rss < 1e-26 && f.exponential.error < 1e-14
    for origin in (4.75, 23.5, -0.8)
        keep = t .> -origin
        x = t[keep]
        f = decay_exponent(x, 2.75 ./ (x .+ origin).^1.45; virtual_origin = true)
        @test f.preferred === :power_law
        @test f.power_law.t0 ≈ origin rtol = 1e-6
        @test f.power_law.exponent ≈ 1.45 rtol = 1e-6
        @test f.power_law.amplitude ≈ 2.75 rtol = 1e-6
        @test f.power_law.error < 1e-6
    end
    # Compare the log residuals with a separate straight-line fit over the
    # selected range. Nonpositive energies must drop out of both fits.
    x = collect(1:20)
    e = exp.(-0.19 .* x .+ 0.02 .* sin.(x))
    e[9] = -1
    f = decay_exponent(x, e; from = 3, to = 17)
    indices = setdiff(3:17, 9)
    y = log.(e[indices])
    for (v, fit) in ((log.(x[indices]), f.power_law), (x[indices], f.exponential))
        X = [ones(length(y)) v]
        residual = y - X*(X \ y)
        @test fit.rss ≈ sum(abs2, residual)
        @test fit.aicc ≈ 14log(fit.rss/14) + 6 + 24/10
    end
    @test f.exponential.error ≈ sqrt(f.exponential.rss/12/sum(abs2, indices .- mean(indices)))/2
end

@testset "Three definitions of a cascade front" begin
    k, t = collect(0.1:0.1:24), collect(1:12)
    S = [exp(-q/(2sqrt(s))) for q in k, s in t]
    f = cascade_front(k, S, t; level = exp(-1), absolute = true)
    @test f.front ≈ 2sqrt.(t)
    @test f.exponent ≈ 0.5 && f.error < 1e-14
    @test cascade_front(k, S, t; level = exp(-1)).front ≈ 0.1 .+ 2sqrt.(t)
    @test cascade_front(k, S, t; level = 1e-15).front == fill(last(k), length(t))
    @test only(cascade_front(1:5, reshape([4, 1, 0, 4, 0], :, 1), [1]; level = 0.5).front) == 4.5

    k = [1.0, 1.2, 3.7, 5.0, 8.0]
    S = [q*s for q in k, s in t]
    g = cascade_front(k, S, t; method = :quantile, level = 0.25)
    @test g.front ≈ fill(sqrt(1 + 0.75*63), length(t))
    @test abs(g.exponent) < 1e-14
    trapezoids(u) = sum((u[i]+u[i+1])*(k[i+1]-k[i])/2 for i in 1:length(k)-1)
    h = cascade_front(k, S, t .- 11; method = :moment, order = 2)
    @test h.front ≈ fill(trapezoids(k.^4)/trapezoids(k.^3), length(t))
    @test isnan(h.exponent) && isnan(h.error)
    @test h.times == t .- 11
end

@testset "Moving and rescaled spectra on two grids" begin
    tiny = [ones(Float32, 8) fill(eps(Float32)^5, 8)]
    @test self_similar_collapse(1:8, tiny, 1:2; a = 0, b = 0).mismatch ≈ 0.5f0
    @test self_similar_collapse(1:8, tiny, 1:2; a = -115, b = 0).mismatch < 1f-9
    t = [1.0, 1.5, 2.7, 4, 6.5]
    for k in (exp.(range(-4, 4; length = 101)), collect(range(0.05, 10; length = 128)))
        for (a, b) in ((1.35, -0.65), (-0.72, 0.37))
            S = [s^a*exp(-(q*s^b)^2) for q in k, s in t]
            for f in (self_similar_collapse(k, S, t), self_similar_collapse(k, S, t; a),
                      self_similar_collapse(k, S, t; b), self_similar_collapse(k, S, t; a, b))
                @test abs(f.a - a) < 1e-4 && abs(f.b - b) < 1e-4
                @test f.mismatch < 1e-10
                @test f.mean_curve ≈ exp.(-f.ξ.^2) rtol = 1e-5
                @test first(f.ξ) ≈ first(k)*maximum(t.^f.b)
                @test last(f.ξ) ≈ last(k)*minimum(t.^f.b)
            end
            bad = self_similar_collapse(k, S, t; a = 0, b = 0)
            @test bad.mismatch > 0.05
            @test bad.mismatch ≈ sum(abs2, bad.curves .- mean(bad.curves; dims = 2))/sum(abs2, bad.curves)
        end
    end
end

for T in (Float32, Float64, Double64, BigFloat)
    t, k = T.(1:8), T.(1:16)
    f = decay_exponent(t, 2 ./ t)
    @test f.power_law.exponent isa T && f.power_law.exponent ≈ 1
    @test f.exponential.rate isa T && f.exponential.aicc isa T
    g = decay_exponent(t, 3 ./ (t .+ 2); virtual_origin = true)
    @test g.power_law.t0 isa T && abs(g.power_law.t0 - 2) < 20sqrt(eps(T))
    S = [s*exp(-q/2) for q in k, s in t]
    h = cascade_front(k, S, t; level = exp(-one(T)))
    @test eltype(h.front) == T && h.front ≈ fill(T(3), length(t))
    @test eltype(cascade_front(k, S, t; method = :quantile).front) == T
    c = self_similar_collapse(k, S, t; b = 0)
    @test c.a isa T && c.a ≈ 1
    @test eltype(c.curves) == T && c.mismatch < 100eps(T)
end

@test_throws "one energy" decay_exponent(1:6, 1:4)
@test_throws "positive energies" decay_exponent(1:6, zeros(6))
@test_throws "from" decay_exponent(1:6, 1:6; from = 3, to = 2)
@test_throws "increasing" cascade_front([1, 3, 2], ones(3, 2), 1:2)
@test_throws "nonnegative" cascade_front(1:3, -ones(3, 2), 1:2)
@test_throws "per time" cascade_front(1:3, ones(3, 3), 1:2)
@test_throws "method" cascade_front(1:3, ones(3, 2), 1:2; method = :mean)
@test_throws "level" cascade_front(1:3, ones(3, 2), 1:2; level = 1, method = :quantile)
@test_throws "exceeds" cascade_front(1:3, ones(3, 2), 1:2; level = 2, absolute = true)
@test_throws "positive times" self_similar_collapse(1:3, ones(3, 2), 0:1)
@test_throws "common" self_similar_collapse(1:3, ones(3, 2), 1:2; b = 3)
@test_throws "a_bounds" self_similar_collapse(1:3, ones(3, 2), 1:2; a_bounds = (2, 1))

@testset "Tight fronts, boundary origins and collapse range guards" begin
    u_hi = 1e150 .+ (0:5) .* eps(1e150)
    de_hi = decay_exponent(u_hi, 6.0:-1.0:1.0)
    @test isfinite(de_hi.power_law.exponent) && isfinite(de_hi.power_law.rss)
    de_exp = decay_exponent(1:8, exp.(-collect(1:8)); virtual_origin = true)
    @test de_exp.preferred === :exponential && de_exp.power_law.boundary && isnan(de_exp.power_law.error)
    de_one = decay_exponent(1:8, ones(8); virtual_origin = true)
    @test de_one.preferred === :exponential && de_one.power_law.boundary && isnan(de_one.power_law.error)
    @test cascade_front(1:2, reshape([u_hi[4], u_hi[1]], 2, 1), [1.0]; level = u_hi[2], absolute = true).front[1] ≈ 5/3 rtol = 1e-12
    @test abs(cascade_front(1:2, ones(2, 3), u_hi[1:3]).exponent) < 1e-12
    @test cascade_front([1e160, 2e160], ones(2, 2), [1, 2]; method = :moment, order = 0).front ≈ [1.5e160, 1.5e160]
    @test cascade_front(1:2, [1.0 1.0; 0 0], [1.0, 2.0]; method = :quantile, level = 1e-20).front ≈ fill(2 - 1e-10, 2) rtol = 1e-6
    @test self_similar_collapse(1:3, fill(1e308, 3, 2), [1.0, 2.0]; a = 0, b = 0).mean_curve ≈ fill(1e308, 3) rtol = 1e-12
    @test_throws ArgumentError self_similar_collapse(1:3, ones(3, 2), [1e150, 2e150]; a = 3, b = 0)
    @test_throws ArgumentError self_similar_collapse(1:4, ones(4, 2), [1e150, 1.1e150]; a = 0, b = 3)
end
