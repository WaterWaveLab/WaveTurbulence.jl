# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
law_rng = Xoshiro(31)
w_weib = random_waits(:weibull, 400; τ = 10.0, c = 0.65, rng = law_rng)
km_weib = survival_curve(w_weib)
hd_weib = log_density(w_weib; bins = 12)
hd_area = sum(hd_weib.density .* (last.(hd_weib.edges) .- first.(hd_weib.edges)))
fit_w = fit_waits(w_weib, :weibull)
fit_e = fit_waits(w_weib, :exponential)
@assert abs(hd_area - 1) < 1e-12
@assert abs(fit_w.parameters.c - 0.65) < 3 * fit_w.errors.c
@assert abs(fitted_survival(fit_w, 10.0) -
            exp(-(10.0 / fit_w.parameters.τ)^fit_w.parameters.c)) < 1e-12
println((c = round(fit_w.parameters.c; digits = 3),
         c_err = round(fit_w.errors.c; digits = 3),
         τ = round(fit_w.parameters.τ; digits = 2),
         density_area = round(hd_area; digits = 4)))
##
fit_s = fit_waits(w_weib, :stretched)
fit_q = fit_waits(w_weib, :qexponential)
cmp_we = compare_fits(fit_w, fit_e)
cmp_wq = compare_fits(fit_w, fit_q)
gof_w = goodness_of_fit(fit_w; trials = 199, rng = Xoshiro(32))
gof_e = goodness_of_fit(fit_e; trials = 199, rng = Xoshiro(32))
@assert cmp_we.test === :nested && cmp_we.p < 1e-4
@assert cmp_wq.test === :vuong
@assert gof_w.p > 0.05 && gof_e.p < 0.02
println((nested_gain = round(cmp_we.gain; digits = 2),
         nested_p = round(cmp_we.p; sigdigits = 2),
         vuong_gain = round(cmp_wq.gain; digits = 2),
         gof_weibull_p = round(gof_w.p; digits = 3),
         gof_exp_p = round(gof_e.p; digits = 3)))
##
# Guardrails refuse invalid cutoffs and mismatched comparison ranges.
pow_refused = try fit_waits(w_weib, :power); false catch err; err isa ArgumentError end
fit_w_tail = fit_waits(w_weib, :weibull; from = 5.0)
fit_p_tail = fit_waits(w_weib, :power; from = 5.0)
mix_refused = try compare_fits(fit_w, fit_w_tail); false catch err; err isa ArgumentError end
@assert pow_refused && mix_refused && fit_p_tail.parameters.γ > 1
# A two-regime mixture lets Weibull beat exponential while failing goodness of fit.
mix_waits = vcat(random_waits(:exponential, 200; τ = 1.5, rng = Xoshiro(33)),
                 random_waits(:exponential, 200; τ = 45.0, rng = Xoshiro(34)))
mix_w = fit_waits(mix_waits, :weibull)
mix_e = fit_waits(mix_waits, :exponential)
cmp_mix = compare_fits(mix_w, mix_e)
gof_mix_w = goodness_of_fit(mix_w; trials = 199, rng = Xoshiro(35))
@assert cmp_mix.gain > 40 && cmp_mix.p < 1e-10 && gof_mix_w.p < 0.05
println((guardrails = (pow_refused, mix_refused),
         mix_gain = round(cmp_mix.gain; digits = 1),
         gof_mix_weibull_p = round(gof_mix_w.p; digits = 3)))
##
# Above the knee only the calm exponential regime remains.
fit_calm = fit_waits(mix_waits, :exponential; from = 15.0)
gof_calm = goodness_of_fit(fit_calm; trials = 199, rng = Xoshiro(36))
@assert gof_calm.p > 0.1 && abs(fit_calm.parameters.τ - 45.0) < 3 * fit_calm.errors.τ
# Adding a long unfinished wait stretches the estimated scale on [15, Inf).
calm_open = ceil(maximum(mix_waits)) + 20.0
fit_cens = fit_waits(mix_waits, :exponential; from = 15.0,
                     unfinished = [calm_open])
km_calm = survival_curve(filter(>=(15.0), mix_waits); unfinished = [calm_open])
@assert fit_cens.parameters.τ > fit_calm.parameters.τ && km_calm.survival[end] > 0
println((calm_τ = round(fit_calm.parameters.τ; digits = 2),
         calm_gof_p = round(gof_calm.p; digits = 3),
         censored_τ = round(fit_cens.parameters.τ; digits = 2),
         km_tail = round(km_calm.survival[end]; digits = 4)))
##
# On lighter-than-exponential waits (c > 1) a q-exponential hits its boundary.
w_light = random_waits(:weibull, 300; τ = 8.0, c = 1.4, rng = Xoshiro(37))
q_on_light = fit_waits(w_light, :qexponential)
e_on_light = fit_waits(w_light, :exponential)
cmp_qe = compare_fits(q_on_light, e_on_light)
at_boundary = !isnothing(q_on_light.limit) &&
              q_on_light.limit.law === :exponential
@assert at_boundary && isnan(q_on_light.errors.q) && cmp_qe.p == 1.0
@assert fitted_density(q_on_light, 8.0) > 0 && fitted_survival(q_on_light, 8.0) > 0
println((q = q_on_light.parameters.q, limit = q_on_light.limit.law,
         q_err = q_on_light.errors.q, nested_p = cmp_qe.p))
