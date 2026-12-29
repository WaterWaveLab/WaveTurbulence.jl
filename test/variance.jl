# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

rng = StableRNG(14)
# The correlation by direct sums, and the two times by hand.
x = cumsum(randn(rng, 101)) .+ 4
c, y = correlation_time(x; dt = 0.5, longest = 10), x .- mean(x)
@test c.times ≈ 0:0.5:10
@test c.correlation ≈ [mean(y[i]*y[i+k] for i in 1:101-k) for k in 0:20] ./ mean(abs2, y)
@test correlation_time(3 .- 2x; dt = 0.5, longest = 10).correlation ≈ c.correlation
# A cosine forgets itself after the time arccos(1/e)/ω, and the integral to its first zero is 1/ω.
c = correlation_time(cos.(2 .* (0:0.01:1000)); dt = 0.01)
@test c.decay ≈ acos(exp(-1))/2 rtol = 1e-3
@test c.integral ≈ 1/2 rtol = 1e-3
# Between two samples of an exponential decay the time is exact.
@test WT.first_fall(exp.(-(0:20) ./ 3.7)) ≈ 3.7
@test WT.first_fall([1.0, 0.5, -0.5]) ≈ 1.5 - exp(-1)
@test correlation_time(1:100; longest = 3).decay === nothing && correlation_time(1:100; longest = 3).integral === nothing
# A record in which each value keeps the share ρ of the last one forgets itself after the time −1/log ρ.
function chain(ρ, n)
    g = randn(rng, n)
    for k in 2:n
        g[k] = ρ*g[k-1] + sqrt(1 - ρ^2)*g[k]
    end
    return g
end
@test near([correlation_time(chain(0.8, 20_000); dt = 0.1, longest = 5).decay for _ in 1:200], -0.1/log(0.8))

# The covariance of log σ, by direct sums about the median of an even number of values.
x = chain(0.7, 100) .^ 3 .+ 2
c, v = variance_memory(x; longest = 8), x .- median(x)
l = log.(abs.(v)) .- mean(log.(abs.(v)))
known = [mean(l[i]*l[i+k] for i in 1:100-k) - π^2/8*mean(sign(v[i]*v[i+k]) for i in 1:100-k)^2 for k in 0:8]
@test c.covariance ≈ known && c.spread ≈ known[1]
@test variance_memory(7 .- 2x; longest = 8).covariance ≈ known
# An odd sample includes its own median. At zero lag the carrier
# correction is still π²/8, independently of that one tie.
@test variance_memory(-4:4).spread ≈ var(log.(max.(1, abs.(-4:4))); corrected = false) - π^2/8
# The identity behind it. Two Gaussian values of correlation cos φ are R cos θ and R cos(θ − φ), and the covariance of
# their logarithms is that of log R, π²/24, plus the one over the angle θ. Together they are (π/2 − φ)²/2.
for φ in (0.3, 1.0, 2.5)
    part(a, b) = integral(θ -> (log(abs(cos(θ))) + log(2))*(log(abs(cos(θ - φ))) + log(2)), a, b)/π
    zeros_of = sort([-π/2, mod(φ, π) - π/2, π/2])
    @test π^2/24 + part(zeros_of[1], zeros_of[2]) + part(zeros_of[2], zeros_of[3]) ≈ asin(cos(φ))^2/2 rtol = 1e-6
end
# A steady record has no spread, whatever its own memory, and a wandering one has the spread put into it.
for ρ in (0.0, 0.9)
    @test near([variance_memory(chain(ρ, 5000)).spread for _ in 1:200], 0)
    wandering() = exp.(sqrt(0.3) .* repeat(randn(rng, 500); inner = 20)) .* chain(ρ, 10_000)
    @test near([variance_memory(wandering()).spread for _ in 1:200], 0.3*(1 - 1/500))
end
# Each variance lasts for L samples, and c(τ) falls like 1 − τ/L. Averaged from τ/1.25 to 1.25τ it takes this value at
# 1.025τ, and the decay is the share (1 − 1/e)/1.025 of L.
m = [variance_memory(exp.(repeat(randn(rng, 1000); inner = 100)) .* randn(rng, 100_000); longest = 300) for _ in 1:60]
println("spread ", mean(f.spread for f in m), " for 1, decay ", mean(f.decay for f in m), " for ", 100*(1 - exp(-1))/1.025)
@test abs(mean(f.spread for f in m) - 1) < 0.03
@test abs(mean(f.decay for f in m)/(100*(1 - exp(-1))/1.025) - 1) < 0.03

# The kurtosis of all windows by its definition, far from zero, where sums of powers would lose their digits.
x = 1e6 .+ chain(0.5, 200) .* exp.(sin.(0.05 .* (1:200)))
kurtosis(w) = (d = w .- mean(w); mean(d .^ 4)/mean(d .^ 2)^2)
@test local_kurtosis(x, [2, 3, 17, 200]) ≈ [mean(kurtosis(x[i:i+w-1]) for i in 1:201-w) for w in (2, 3, 17, 200)] rtol = 1e-7
@test isnan(only(local_kurtosis(fill(3.0, 10), [4])))
@test local_kurtosis([0, 0, 0, 0, 1], [2])[1] ≈ 1
for unit in (1f-12, 1f12)
    short = Float32.(chain(0.5, 200))
    @test local_kurtosis(unit .* short, [4, 17]) ≈ local_kurtosis(short, [4, 17])
    @test correlation_time(unit .* short; longest = 9).correlation ≈ correlation_time(short; longest = 9).correlation
end
# For w independent Gaussian values the mean is 3(w − 1)/(w + 1). Two values have the kurtosis one and three have 3/2.
for w in (4, 5, 20)
    @test near([only(local_kurtosis(randn(rng, 2000), [w])) for _ in 1:300], 3(w - 1)/(w + 1))
end
# The passage through 3 by hand, nothing for a steady record, and its place near √(6mL/V).
x = repeat(exp.(randn(rng, 300) ./ 2); inner = 100) .* randn(rng, 30_000)
widths = [20, 40, 80, 160]
κ = [mean(kurtosis(x[i:i+w-1]) for i in 1:30_001-w) for w in widths]
j = findfirst(>=(3), κ)
@test variance_time(x, reverse(widths); dt = 0.1) ≈ 0.1*(widths[j-1] + (widths[j] - widths[j-1])*(3 - κ[j-1])/(κ[j] - κ[j-1])) rtol = 1e-7
@test variance_time(randn(rng, 20_000), 5:5:50) === nothing
for (ρ, L, V) in ((0.0, 1000, 0.3), (0.8, 1000, 0.3))
    squares = (1 + ρ^2)/(1 - ρ^2)
    wave() = exp.(sqrt(V)/2 .* repeat(randn(rng, 100_000 ÷ L); inner = L)) .* chain(ρ, 100_000)
    T = mean(variance_time(wave(), 20:40:900) for _ in 1:40)
    println("passage at ", T, ", estimate ", sqrt(6squares*L/V))
    @test 0.85 < T/sqrt(6squares*L/V) < 1.25
end

# Precisions by hand, side by side and overlapping.
x = randn(rng, 20)
β(i, w) = 1/var(x[i:i+w-1]; corrected = false)
@test local_precisions(x, 6) ≈ β.([1, 7, 13], 6)
@test local_precisions(x, 6; step = 5) ≈ β.([1, 6, 11], 6)
@test local_precisions([2, 2, 2, 3], 2) == [Inf, 4]
# The three laws, with densities as they stand in the documentation and norms found by integration.
b = exp.(0.6 .* randn(rng, 80))
f = fit_precisions(b)
shapes = (; chi_square = (β, p) -> exp((p.k/2 - 1)*log(β) - p.k*β/(2p.β₀)),
          inverse_chi_square = (β, p) -> exp(-(p.k/2 + 2)*log(β) - p.k*p.β₀/(2β)),
          log_normal = (β, p) -> exp(-log(β/p.m)^2/(2p.s^2) - log(β)))
for law in keys(shapes)
    g = f[law]
    norm = integral(β -> shapes[law](β, g.parameters), 0, Inf)
    likelihood(p) = sum(β -> log(shapes[law](β, p)), b) - 80log(integral(β -> shapes[law](β, p), 0, Inf))
    @test g.loglikelihood ≈ likelihood(g.parameters) rtol = 1e-8
    @test g.distance ≈ distance(b, t -> integral(β -> shapes[law](β, g.parameters), 0, t)/norm) rtol = 1e-6
    # The parameters are those of the greatest likelihood, and β₀ is the mean.
    for name in keys(g.parameters), change in (0.98, 1.02)
        @test likelihood(merge(g.parameters, (; name => change*g.parameters[name]))) < g.loglikelihood
    end
    law === :log_normal || @test integral(β -> β*shapes[law](β, g.parameters), 0, Inf)/norm ≈ g.parameters.β₀ rtol = 1e-6
end
@test f.best === keys(shapes)[argmax([f[law].loglikelihood for law in keys(shapes)])]
@test fit_precisions(100b).chi_square.parameters.k ≈ f.chi_square.parameters.k
@test all(isfinite, fit_precisions([1e-32, 1e-32, 1, 2, 3]).chi_square.parameters)
let b = [1e-4, 1.0, 2.0, 3.0]
    g = fit_precisions(b).inverse_chi_square
    a, r = 1 + g.parameters.k/2, g.rate
    @test 0 < a < 1 && isinf(g.parameters.β₀) && isnan(g.errors.β₀)
    @test r ≈ a/mean(inv.(b))
    @test g.loglikelihood ≈ sum(a*log(r) - loggamma(a) - (a + 1)*log(x) - r/x for x in b)
end
# Laws made from squares of normal draws. The second one has 1/β = χ²/(kβ₀) with k + 2 squares.
squares(k) = sum(abs2, randn(rng, k))
draws = (; chi_square = () -> 2squares(4)/4, inverse_chi_square = () -> 4*2/squares(6), log_normal = () -> 2exp(0.7*randn(rng)))
truth = (; chi_square = (; k = 4, β₀ = 2), inverse_chi_square = (; k = 4, β₀ = 2), log_normal = (; m = 2, s = 0.7))
for law in keys(draws)
    fits = [fit_precisions([draws[law]() for _ in 1:1000]) for _ in 1:300]
    @test mean(g.best === law for g in fits) > 0.9
    for name in keys(truth[law])
        held = mean(abs(g[law].parameters[name] - truth[law][name]) < 1.96g[law].errors[name] for g in fits)
        # The mean of a law whose fourth power has no mean is found with a skew error.
        @test law === :inverse_chi_square && name === :β₀ ? held > 0.88 : likely(held, 0.95, 300)
    end
end
# In windows of w values of a steady Gaussian record 1/β is a sum of w − 1 squares over w, so that k = w − 3.
for w in (10, 40)
    g = fit_precisions(local_precisions(randn(rng, 20_000w), w)).inverse_chi_square
    @test abs(g.parameters.k - (w - 3)) < 5g.errors.k && abs(g.parameters.β₀ - w/(w - 3)) < 5g.errors.β₀
end
# Regression checks: Float32 cancellation-free local_precisions, extreme scales, and large-a Gamma CDF.
@test local_precisions(Float32[1e8, 1e8 + 8], 2) == Float32[0.0625]
@test local_precisions([-1e154, 1e154], 2) ≈ [1e-308] rtol = 1e-12
let fp_tight = fit_precisions([1.0, 1.0 + 1e-6, 1.0 + 2e-6, 1.0 + 3e-6])
    @test all(law -> isfinite(fp_tight[law].distance), (:chi_square, :inverse_chi_square, :log_normal))
end
let fp_tiny = fit_precisions([1e-200, 2e-200, 3e-200, 4e-200])
    @test fp_tiny.best in (:chi_square, :inverse_chi_square, :log_normal)
    @test all(law -> isfinite(fp_tiny[law].loglikelihood), (:chi_square, :inverse_chi_square, :log_normal))
end
# Cancellation-free precision likelihoods near equal data and opposite-sign overflow protection.
for d in (1e-9, eps())
    fp_eq = fit_precisions([1.0, 1.0, 1.0 + d])
    @test isfinite(fp_eq.chi_square.loglikelihood)
    @test abs(fp_eq.chi_square.loglikelihood - fp_eq.log_normal.loglikelihood) < 1e-2
end
let x_ext = [1e308, -1e308, zeros(6)...]
    @test all(isfinite, correlation_time(x_ext).correlation)
    @test all(isfinite, local_kurtosis(x_ext, 4:5))
    @test !any(isnan, local_precisions(x_ext, 2))
end
