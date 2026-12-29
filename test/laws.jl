# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The laws as they stand in the help, without their normalization.
shape(law, p, t) = law === :exponential ? exp(-t/p.τ) :
    law === :stretched ? exp(-(t/p.τ)^p.c) :
    law === :weibull ? t^(p.c - 1)*exp(-(t/p.τ)^p.c) :
    law === :qexponential ? (1 + (p.q - 1)*p.β*t)^(-1/(p.q - 1)) : t^(-p.γ)
fitted(law, p, a, b) = WaitFit(law, p, p, 0.0, [1.0], Float64[], float(a), float(b), nothing)
samples = ((:exponential, (; τ = 1.7)), (:stretched, (; τ = 0.4, c = 0.6)), (:stretched, (; τ = 2.0, c = 1.8)),
           (:weibull, (; τ = 1.3, c = 0.7)), (:weibull, (; τ = 1.1, c = 2.2)), (:qexponential, (; q = 1.3, β = 1.5)),
           (:power, (; γ = 2.4)))
for (law, p) in samples, (a, b) in ((0, Inf), (0, 3), (0.5, Inf), (0.5, 4), (6, 7))
    law === :power && a == 0 && continue
    f = fitted(law, p, a, b)
    whole = integral(s -> shape(law, p, s), a, b; h = 1/64)
    for wait in (a + 0.1, a + 0.7)
        @test fitted_density(f, wait) ≈ shape(law, p, wait)/whole rtol = 1e-9
        @test fitted_survival(f, wait) ≈ integral(s -> shape(law, p, s), wait, b; h = 1/64)/whole rtol = 1e-9
    end
    @test fitted_density(f, a - 0.1) == 0 && fitted_survival(f, a - 0.1) == 1
    isinf(b) || @test fitted_density(f, b + 0.1) == 0 && fitted_survival(f, b) == 0
    # Draws follow the same law.
    draws = random_waits(law, 20_000; from = a, to = b, rng = StableRNG(6), p...)
    @test all(s -> a <= s <= b, draws)
    @test distance(draws, s -> 1 - fitted_survival(f, s)) < farthest(20_000)
end
# The heavier law becomes the exponential one as q goes to one.
@test fitted_density(fitted(:qexponential, (; q = 1.0, β = 0.8), 0, Inf), 2) ≈ 0.8exp(-1.6)
@test fitted_density(fitted(:qexponential, (; q = 1 + 1e-9, β = 0.8), 0, Inf), 2) ≈ 0.8exp(-1.6) rtol = 1e-7

# Answers in closed form. An unfinished wait adds its length to the total and nothing to the number.
few = [0.7, 1.1, 2.0, 3.4, 5.9]
r = fit_waits(few, :exponential; from = 0.5, unfinished = [4.0, 0.2])
@test r.parameters.τ ≈ (sum(few .- 0.5) + 3.5)/5
@test r.errors.τ ≈ r.parameters.τ/sqrt(5) rtol = 1e-6
@test r.loglikelihood ≈ -5(1 + log(r.parameters.τ))
r = fit_waits(few, :power; from = 0.5)
@test r.parameters.γ ≈ 1 + 5/sum(log.(few ./ 0.5))
@test r.errors.γ ≈ (r.parameters.γ - 1)/sqrt(5) rtol = 1e-6
# On a finite range the mean of the fitted exponential law is the mean of the waits.
r = fit_waits(few, :exponential; from = 0.5, to = 8)
@test integral(s -> s*fitted_density(r, s), 0.5, 8) ≈ mean(few)
# A mean beyond the middle of the range asks for a growing density, and the constant one is the best that remains.
r = fit_waits([1.0, 5.0, 7.0, 7.5], :exponential; to = 8)
@test isinf(r.parameters.τ) && fitted_density(r, 3) ≈ 1/8 && fitted_survival(r, 6) ≈ 1/4

# The two-parameter laws have no closed answer. Here the likelihood is written again, with its norm from an integral,
# and must have its maximum and its curvature where the library finds them.
function loglikelihood(law, p, t, o, a, b)
    whole = integral(s -> shape(law, p, s), a, b)
    tail = sum(c -> log(integral(s -> shape(law, p, s), c, b)/whole), o; init = 0.0)
    return sum(s -> log(shape(law, p, s)/whole), t) + tail
end
rng = StableRNG(7)
for (law, truth) in ((:stretched, (; τ = 0.8, c = 0.7)), (:weibull, (; τ = 1.0, c = 0.6)), (:qexponential, (; q = 1.4, β = 2.0))),
        (a, b, o) in ((0, Inf, [2.0]), (0.2, Inf, Float64[]), (0.1, 6, Float64[]))
    draws = random_waits(law, 400; from = a, to = b, rng, truth...)
    f = fit_waits(draws, law; from = a, to = b, unfinished = o)
    names, x = keys(f.parameters), collect(values(f.parameters))
    L(y) = loglikelihood(law, NamedTuple{names}(Tuple(y)), draws, o, a, b)
    @test L(x) ≈ f.loglikelihood rtol = 1e-8
    e(i) = [i == 1, i == 2] .* 1e-3 .* x
    H = [(L(x + e(i) + e(j)) - L(x + e(i) - e(j)) - L(x - e(i) + e(j)) + L(x - e(i) - e(j)))/(4e-6*x[i]*x[j]) for i in 1:2, j in 1:2]
    slope = [(L(x + e(i)) - L(x - e(i)))/(2e-3*x[i]) for i in 1:2]
    errors = sqrt.(diag(inv(-H)))
    # The distance to the true maximum, in units of the standard errors.
    @test norm((-H \ slope) ./ errors) < 1e-3
    @test collect(values(f.errors)) ≈ errors rtol = 2e-3
end

# Two standard errors, more exactly 1.96, hold the truth in 95 of 100 sets of waits. Four hundred sets allow for a
# share between 0.895 and 1.
for (law, truth) in ((:exponential, (; τ = 2.0)), (:stretched, (; τ = 1.0, c = 0.8)), (:weibull, (; τ = 1.0, c = 0.7)),
                     (:qexponential, (; q = 1.35, β = 1.0)), (:power, (; γ = 2.5)))
    from = law === :power ? 1.0 : 0.0
    fits = [fit_waits(random_waits(law, 400; from, rng, truth...), law; from) for _ in 1:400]
    for name in keys(truth)
        share = mean(abs(f.parameters[name] - truth[name]) <= 1.96f.errors[name] for f in fits)
        @test likely(share, 0.95, 400)
    end
end
# Other units change the times and nothing else.
t = random_waits(:weibull, 300; rng, τ = 1.0, c = 0.7)
for law in (:exponential, :stretched, :weibull, :qexponential)
    f, g = fit_waits(t, law), fit_waits(1000t, law)
    @test g.loglikelihood ≈ f.loglikelihood - 300log(1000) rtol = 1e-10
    unit = law === :exponential ? 1000 : law === :qexponential ? 1/1000 : 1
    @test last(g.parameters) ≈ unit*last(f.parameters) rtol = 1e-6
end

# Wilks: for exponential waits twice the gain of the Weibull law is chi-square with one degree of freedom.
t = [random_waits(:exponential, 300; rng, τ = 1.0) for _ in 1:400]
c = [compare_fits(fit_waits(s, :weibull), fit_waits(s, :exponential)) for s in t]
@test all(k -> k.test === :nested && k.gain >= 0, c)
@test distance([k.p for k in c], identity) < farthest(400)
@test c[1].p ≈ erfc(sqrt(c[1].gain))
# The heavier law ends at the exponential one in about half of the sets, and then gains nothing.
c = [compare_fits(fit_waits(s, :qexponential), fit_waits(s, :exponential)) for s in t]
@test 0.35 < mean(k.p == 1 for k in c) < 0.7
@test mean(k.p < 0.05 for k in c) < 0.05 + 5sqrt(0.05*0.95/400)
# Two laws that do not contain each other.
s = random_waits(:weibull, 2000; from = 1.0, rng, τ = 1.0, c = 0.7)
f, g = fit_waits(s, :weibull; from = 1), fit_waits(s, :qexponential; from = 1)
c = compare_fits(f, g)
d = [log(fitted_density(f, x)/fitted_density(g, x)) for x in s]
@test c.test === :vuong && c.gain ≈ sum(d) && c.p ≈ erfc(abs(mean(d))*sqrt(length(d)/2)/std(d; corrected = false))
@test compare_fits(g, f).gain == -c.gain

# A law passes the test on its own waits with a uniform p and fails on others.
p = [goodness_of_fit(fit_waits(random_waits(:exponential, 60; rng, τ = 1.0), :exponential); trials = 99, rng).p for _ in 1:200]
@test distance(p, identity) < farthest(200) + 0.01
r = goodness_of_fit(fit_waits(random_waits(:weibull, 400; rng, τ = 1.0, c = 0.5), :exponential); trials = 199, rng)
@test r.p == 1/200 && r.trials == 199
s = [0.2, 0.9, 1.0, 4.0]
@test goodness_of_fit(fit_waits(s, :exponential); trials = 1, rng).distance ≈ distance(s, x -> 1 - exp(-x/mean(s)))
@test sprint(show, fit_waits([1.0, 2, 3], :power; from = 1)) == "WaitFit: power law of 3 waits from 1.0, γ = 2.674 ± 0.97"

# A law that fits worse than the simpler law inside it, as after a failed search, is never called better.
t = random_waits(:exponential, 200; τ = 2.0, rng = StableRNG(5))
simple = fit_waits(t, :exponential)
poor = WaitFit(:weibull, (; τ = 2.0, c = 0.3), (; τ = NaN, c = NaN), -1e3, simple.waits, simple.unfinished, 0.0, Inf, nothing)
c = compare_fits(poor, simple)
@test c.gain < -10 && c.p == 1 && compare_fits(simple, poor).p == 1
# The gain is the difference of the two sums of logarithms, written out for the exponential and the Weibull law.
f = fit_waits(t, :weibull)
τ, k, m = f.parameters.τ, f.parameters.c, mean(t)
@test compare_fits(f, simple).gain ≈ sum(log(k/τ) + (k - 1)*log(s/τ) - (s/τ)^k for s in t) + 200*(1 + log(m)) rtol = 1e-8

# Include the survival terms in the scatter as well as the gain.
censored = [0.1, 1.0, 3.0, 4.5]
few_wide = [0.1, 0.4, 1.0, 2.5, 9.0]
u = fit_waits(few_wide, :weibull; unfinished = censored)
v = fit_waits(few_wide, :stretched; unfinished = censored)
d = [log(fitted_density(u, x)/fitted_density(v, x)) for x in few_wide]
append!(d, [log(fitted_survival(u, x)/fitted_survival(v, x)) for x in censored])
contrast = compare_fits(u, v)
@test contrast.gain ≈ sum(d)
@test contrast.p ≈ erfc(abs(sum(d))/sqrt(2sum(abs2, d .- mean(d))))
# When the censored stretched fit reaches its upper box bound c = 10, Vuong p is withheld.
u_box = fit_waits(few, :weibull; unfinished = censored)
v_box = fit_waits(few, :stretched; unfinished = censored)
@test v_box.parameters.c ≈ 10 && isnan(v_box.errors.c) && isnothing(compare_fits(u_box, v_box).p)

# A power on a finite interval can rise. Its fit must also be drawable.
let f = fit_waits([1., 2., 4.], :power; from = 1, to = 4)
    @test f.parameters.γ ≈ 1
    @test f.errors.γ ≈ 2/log(4)
end
for r in (1e-5, -0.01, 0.7, -20.0)
    # Direct numerical variance of the log waits under the fitted family.
    local f = fitted(:power, (; γ = 1+r), 1, 4)
    μ = integral(t -> log(t)*fitted_density(f, t), 1, 4)
    variance = integral(t -> (log(t)-μ)^2*fitted_density(f, t), 1, 4)
    @test WT.rate_error(r, log(4), 3) ≈ inv(sqrt(3variance))
end
@test_throws ArgumentError random_waits(:stretched, 1; τ = 1.0, c = 2.0, from = 1e200)
rising = [1.9, 1.95, 1.99]
r = fit_waits(rising, :power; from = 1, to = 2)
@test r.parameters.γ < -9
@test integral(t -> fitted_density(r, t), 1, 2) ≈ 1
@test integral(t -> fitted_density(r, t), 1.96, 2) ≈ fitted_survival(r, 1.96)
@test goodness_of_fit(r; trials = 5, rng).p in (1:6) ./ 6
for γ in (-2000.0, -2.0, 0.0, 1.0)
    local d = random_waits(:power, 10_000; from = 1, to = 2, γ, rng)
    cdf(t) = γ == 1 ? log(t)/log(2) : ((t/2)^(1-γ) - 0.5^(1-γ))/(1 - 0.5^(1-γ))
    @test distance(d, cdf) < farthest(length(d))
    @test fitted_survival(fitted(:power, (; γ), 1, 2), 1.999) ≈ 1 - cdf(1.999)
end
for law in (:weibull, :stretched, :qexponential, :exponential)
    local f = fit_waits(rising, law; from = 1, to = 2)
    @test integral(t -> fitted_density(f, t), 1, 2) ≈ 1
    @test isfinite(f.loglikelihood)
    @test f.loglikelihood ≈ sum(t -> log(fitted_density(f, t)), rising) atol = 1e-12
    @test goodness_of_fit(f; trials = 5, rng).p in (1:6) ./ 6
    if law === :weibull
        @test isinf(f.parameters.τ) && f.parameters.c ≈ 10
        @test fitted_survival(f, 1.5) ≈ (2^10-1.5^10)/(2^10-1)
    else
        @test fitted_density(f, 1.1) ≈ 1 && fitted_density(f, 1.9) ≈ 1
        @test isnothing(compare_fits(r, f).p)
    end
end
# The q family can prefer its exponential limit to the power under test.
let t = [1.0, 2, 3, 4, 5]
    q = fit_waits(t, :qexponential; from = 1)
    a = fit_waits(t, :power; from = 1)
    @test q.limit.law === :exponential
    @test compare_fits(q, a).gain > 0
    @test isnothing(compare_fits(a, q).p)
end
# Regression checks: extreme-range power fit, unit-invariant SE, concrete inference, NaN & censored GOF refusal.
let fp = fit_waits([1e-300, 1.0, 1e300], :power; from = 1e-300)
    @test isfinite(fp.parameters.γ) && fp.parameters.γ > 1
end
let t = random_waits(:weibull, 120; τ = 3.0, c = 0.7, rng = StableRNG(9))
    f1 = fit_waits(t, :weibull)
    f2 = fit_waits(1e100 .* t, :weibull)
    @test f2.errors.τ ≈ 1e100 * f1.errors.τ rtol = 1e-6
    @test (@inferred fitted_density(f1, 2.0)) isa Float64
    @test (@inferred fitted_survival(f1, 2.0)) isa Float64
    @test_throws ArgumentError fitted_density(f1, NaN)
    @test_throws ArgumentError fitted_survival(f1, NaN)
    fc = fit_waits(t, :exponential; unfinished = [10.0])
    @test_throws ArgumentError goodness_of_fit(fc; trials = 5)
end
# Regression checks: unbounded q-exponential upper search, narrow intervals, and subnormal SE.
for t1 in (1e-150, 1e-300)
    t_q = [t1, 1.0, 3.0]
    fq = fit_waits(t_q, :qexponential; to = 4)
    β_ref = 1/t1
    L_ref = 3log(β_ref) - 3log(log1p(4β_ref)) - sum(log1p.(β_ref .* t_q))
    @test fq.loglikelihood >= L_ref - 1e-6
end
@test isfinite(fit_waits([1.0, 1 + 1e-15, 1 + 2e-15], :stretched; from = 1, to = 1 + 2e-15).loglikelihood)
let u = 1e150 .+ (0:5) .* eps(1e150)
    @test isfinite(fit_waits(u, :power; from = first(u), to = last(u)).parameters.γ)
    @test isinf(fit_waits(u, :exponential; from = first(u), to = last(u)).parameters.τ)
end
@test fit_waits([1e-310, 2e-310, 3e-310], :exponential).errors.τ ≈ 2e-310/sqrt(3) rtol = 1e-12
