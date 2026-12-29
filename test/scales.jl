# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

rng = StableRNG(13)
# The moments, by their definition.
x, lags = cumsum(randn(rng, 300)), [1, 2, 5, 20]
s = structure_functions(x, [5, 20, 1, 2, 5]; orders = [0.5, 2, 4], parts = 4)
@test s.lags == lags
moment(ℓ, p) = mean(abs(x[i+ℓ] - x[i])^p for i in 1:300-ℓ)
@test s.moments ≈ [moment(ℓ, p) for ℓ in lags, p in (0.5, 2, 4)]
@test s.flatness ≈ [moment(ℓ, 4)/moment(ℓ, 2)^2 for ℓ in lags]
# The slope of the line through the logarithms by the normal equations with the weights 1/ℓ.
A, W = [ones(4) log.(lags)], Diagonal(1 ./ lags)
for (k, p) in enumerate((0.5, 2, 4))
    @test s.exponents[k] ≈ ((A'*W*A) \ (A'*W*log.(moment.(lags, p))))[2]
end
# A straight line grows like its lag, without any error, and an offset or a factor changes no exponent.
line = structure_functions(3 .* (1:200) .+ 1e3, 1:10; orders = [1, 3])
@test line.exponents ≈ [1, 3] && maximum(line.errors) < 1e-10
@test structure_functions(7 .- 2x, lags).exponents ≈ structure_functions(x, lags).exponents
for unit in (1f-12, 1f9)
    a, b = structure_functions(Float32.(x), lags), structure_functions(unit .* Float32.(x), lags)
    @test b.flatness ≈ a.flatness && b.exponents ≈ a.exponents && b.errors ≈ a.errors
end
# On a path of exponent H the moments of order p grow like the power pH, and the increments are Gaussian.
for H in (0.3, 0.6)
    runs = [structure_functions(cumsum(fractional_noise(H, 4000; rng)), 2 .^ (0:6)) for _ in 1:200]
    for p in 1:4
        ζ, e = [r.exponents[p] for r in runs], [r.errors[p] for r in runs]
        @test near(ζ, p*H) || abs(mean(ζ) - p*H) < 0.004p      # the logarithm of a mean is a little low
        @test 0.85 < mean(abs.(ζ .- p*H) .< 1.96e) < 0.99
    end
    @test abs(mean(r.flatness[1] for r in runs) - 3) < 0.02
end

# The mean square about the best polynomial of order m for independent values of variance one, whose running sum has
# the covariance min(i, j), against the closed form (m + 1)(s² − (m + 1)²)/(2(2m + 1)(2m + 3)s).
for m in 1:4, s in (m + 3, 20)
    P = [big(i)^k for i in 1:s, k in 0:m]
    R = I - P*inv(P'*P)*P'
    exact = sum(R[i, j]*min(i, j) for i in 1:s, j in 1:s)/s
    @test exact ≈ big(m + 1)*(s^2 - (m + 1)^2)/(2*(2m + 1)*(2m + 3)*s)
    @test WT.expected_variance(WT.residual_diagonals(Float64, s, m), 0.5) ≈ exact rtol = 1e-11
    # The same for noise with a memory, from the covariance of its path.
    for H in (0.2, 0.9)
        C(i, j) = (big(i)^(2H) + big(j)^(2H) - big(abs(i - j))^(2H))/2
        @test WT.expected_variance(WT.residual_diagonals(Float64, s, m), H) ≈ sum(R[i, j]*C(i, j) for i in 1:s, j in 1:s)/s rtol = 1e-10
    end
end
# The fluctuation, by its definition, with windows from both ends.
x = randn(rng, 103)
y = cumsum(x .- mean(x))
function residual(w, m)
    P = [float(i)^k for i in eachindex(w), k in 0:m]
    return sum(abs2, w - P*(P \ w))/length(w)
end
for m in (1, 2)
    f = detrended_fluctuation(x, [10, 25]; order = m)
    for (k, s) in enumerate((10, 25))
        n = 103 ÷ s
        V = [[residual(y[(b-1)*s+1:b*s], m) for b in 1:n]; [residual(y[104-b*s:103-(b-1)*s], m) for b in 1:n]]
        @test f.fluctuation[k] ≈ sqrt(mean(V))
    end
end
# A trend of degree m − 1 in the noise is a trend of degree m in its sum and leaves no trace.
trend = x .+ 5 .- 0.3 .* (1:103) .+ 0.01 .* (1:103) .^ 2
@test detrended_fluctuation(trend, [10, 25]; order = 3).fluctuation ≈ detrended_fluctuation(x, [10, 25]; order = 3).fluctuation
@test detrended_fluctuation(9x, [10, 25]).exponent ≈ detrended_fluctuation(x, [10, 25]).exponent
# The three methods on noise of a known exponent. The default holds the truth in 95 of 100 cases, about.
windows = unique(round.(Int, 2 .^ (2:0.5:9)))
for H in (0.2, 0.5, 0.8)
    runs = [fractional_noise(H, 4000; rng) for _ in 1:200]
    f = [detrended_fluctuation(v, windows) for v in runs]
    @test near([r.exponent for r in f], H) || abs(mean(r.exponent for r in f) - H) < 0.003
    @test 0.87 < mean(abs(r.exponent - H) < 1.96r.error for r in f) < 0.99
    spread(method) = sqrt(mean(abs2(detrended_fluctuation(v, windows; method).exponent - H) for v in runs))
    @test spread(:matched) < 0.7spread(:corrected) && spread(:matched) < 0.7spread(:plain)
end
# For independent values the corrected slope has no bias.
runs = [detrended_fluctuation(randn(rng, 4000), windows; method = :corrected).exponent for _ in 1:300]
@test near(runs, 0.5) || abs(mean(runs) - 0.5) < 0.005

# The mixture, on the values that divide its distribution into equal parts, so that chance plays no role.
function mixture_quantiles(λ², n)
    survival(u) = sum(exp(-z^2/2)*erfc(u*exp(-sqrt(λ²)*z)/sqrt(2)) for z in -8:0.05:8)*0.05/sqrt(2π)
    half = map(1:n÷2) do k
        lo, hi = 0.0, 1e4
        for _ in 1:60
            u = lo > 0 ? sqrt(lo*hi) : hi/2
            survival(u) > (k - 0.5)/(n÷2) ? (lo = u) : (hi = u)
        end
        (lo + hi)/2
    end
    return [half; -half]
end
for λ² in (0.1, 0.4)
    f = lognormal_mixture(mixture_quantiles(λ², 4000))
    @test f.λ² ≈ λ² atol = 0.002
    @test f.σ ≈ 1 atol = 0.002
    @test f.p < 1e-20
    # Offset and scale change nothing but the places of the cells, a twentieth wide in the logarithm.
    g = lognormal_mixture(5 .- 3 .* mixture_quantiles(λ², 4000))
    @test g.λ² ≈ f.λ² rtol = 1e-4
    @test g.σ ≈ 3f.σ rtol = 1e-4
end
@test lognormal_mixture(mixture_quantiles(0.0, 4000)).λ² < 1e-3
# A record of finite resolution has increments that are exactly zero. Steps of a fifth of σ change λ² little.
rounded = lognormal_mixture(round.(5 .* mixture_quantiles(0.2, 4000)) ./ 5)
@test abs(rounded.λ² - 0.2) < 0.03
# Compare the binned likelihood ratio with a separate quadrature, in
# physical units. The first interval runs from zero to half a unit.
let u = [zeros(8); repeat([1.0, -1.0], 7); 3; -3; 7; -7]
    fit = lognormal_mixture(u)
    cell(x) = iszero(x) ? (0.0, 0.5) : (b = exp(ceil(20log(2x))/20)/2; (b*exp(-0.05), b))
    bins = [(cell(x), count(==(x), abs.(u))) for x in (0, 1, 3, 7)]
    prob((a,b), σ) = erf(a/(sqrt(2)*σ), b/(sqrt(2)*σ))
    null(σ) = sum(k*log(prob(pair, σ)) for (pair, k) in bins)
    best = maximum(null, 1.5:0.0001:3.0)
    @test best > null(sqrt(mean(abs2, u))) + 0.001
    mix(pair) = sum(exp(-z^2/2)*prob(pair, fit.σ*exp(z*sqrt(fit.λ²))) for z in -10:0.05:10)*0.05/sqrt(2π)
    gain = sum(k*log(mix(pair)) for (pair, k) in bins) - best
    @test fit.p ≈ erfc(sqrt(gain))/2 rtol = 1e-6
end
# The likelihood written out, with its norm, is no better anywhere near the answer.
u = exp.(randn(rng, 500) ./ 2) .* randn(rng, 500)
u .-= median(u)
f = lognormal_mixture(u)
density(v, λ², σ) = sum(exp(-z^2/2)*exp(-(v/(σ*exp(sqrt(λ²)*z)))^2/2)/(σ*exp(sqrt(λ²)*z)) for z in -8:0.05:8)*0.05/2π
L(λ², σ) = sum(v -> log(density(v, λ², σ)), u)
around = [L(f.λ² + a*f.error, f.σ*(1 + b)) for a in -1:0.25:1, b in -0.1:0.025:0.1]
@test maximum(around) - L(f.λ², f.σ) < 0.05
# The error of λ² comes from the curvature of the likelihood in λ² and σ together.
near_by(a, b) = L(f.λ² + a/100, f.σ + b/100)
mixed = (near_by(1, 1) - near_by(1, -1) - near_by(-1, 1) + near_by(-1, -1))/4
curvature = 1e4 .* [near_by(1, 0)-2near_by(0, 0)+near_by(-1, 0) mixed; mixed near_by(0, 1)-2near_by(0, 0)+near_by(0, -1)]
@test f.error ≈ sqrt(inv(-curvature)[1, 1]) rtol = 0.15
# The errors and the probability on random draws. Under a Gaussian law p is one in half of all cases, and below any
# other value with this probability.
fits = [lognormal_mixture(exp.(sqrt(0.2) .* randn(rng, 2000)) .* randn(rng, 2000)) for _ in 1:300]
@test likely(mean(abs(f.λ² - 0.2) < 1.96f.error for f in fits), 0.95, 300)
@test abs(mean(f.λ² for f in fits) - 0.2) < 0.004
p = [lognormal_mixture(randn(rng, 2000)).p for _ in 1:400]
@test likely(mean(p .== 1), 0.5, 400) && likely(mean(p .< 0.1), 0.1, 400)
# Regression checks: exact polynomial rejection in detrended_fluctuation and scale invariance of lognormal_mixture.
@test_throws ArgumentError detrended_fluctuation(collect(1.0:200), [8, 16, 32]; order = 2)
let u = randn(StableRNG(13), 500)
    f1 = lognormal_mixture(u)
    f2 = lognormal_mixture(1e50 .* u)
    @test f1.λ² ≈ f2.λ² atol = 1e-10
    @test f2.σ ≈ 1e50 * f1.σ rtol = 1e-6
end
let x_ext = [1e308, -1e308, zeros(6)...]
    m_ext = structure_functions(x_ext, 1:2; parts = 2, orders = [1]).moments
    @test all(isfinite, m_ext) && all(>(0), m_ext)
end
@test isfinite(lognormal_mixture([1e308; fill(-1e308, 10); fill(-9.5e307, 9)]).λ²)
