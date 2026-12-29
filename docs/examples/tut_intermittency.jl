# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
int_rng = Xoshiro(41)
fgn_inc = fractional_noise(0.85, 16_384; rng = int_rng)
fgn_path = cumsum(fgn_inc)
dfa_widths = unique(round.(Int, 2 .^ (3:0.5:10)))
dfa_fgn = detrended_fluctuation(fgn_inc, dfa_widths; method = :matched)
sf_fgn = structure_functions(fgn_path, 2 .^ (0:6); orders = 1:4)
vt_fgn = variance_time(fgn_inc, [10, 20, 40, 80, 160])
@assert abs(dfa_fgn.exponent - 0.85) < 0.03
@assert abs(sf_fgn.flatness[1] - 3) < 0.25 && isnothing(vt_fgn)
println((dfa_H = round(dfa_fgn.exponent; digits = 3),
         dfa_err = round(dfa_fgn.error; digits = 3),
         sf_H2 = round(sf_fgn.exponents[2] / 2; digits = 3),
         flatness = round(sf_fgn.flatness[1]; digits = 2),
         crossing = vt_fgn))
##
function make_bursty(rng, L, B)
    g = randn(rng, L * B)
    for j in 2:length(g)
        g[j] = 0.8g[j - 1] + 0.6randn(rng)
    end
    σ = repeat(exp.(0.5 .* randn(rng, B)); inner = L)
    return g, σ .* g
end
int_dt, blk_L, blk_B = 0.5, 200, 300
g_carr, burst_rec = make_bursty(Xoshiro(42), blk_L, blk_B)
ct_burst = correlation_time(burst_rec; dt = int_dt)
mem_burst = variance_memory(burst_rec; dt = int_dt, longest = 400.0)
mix_burst = lognormal_mixture(burst_rec)
pred_decay = (1 - exp(-1)) * blk_L * int_dt
@assert ct_burst.decay < 4.0 && abs(mem_burst.decay - pred_decay) < 20.0
@assert abs(mix_burst.λ² - 0.25) < 0.08 && abs(mem_burst.spread - 0.25) < 0.08
println((carrier_s = round(ct_burst.decay; digits = 2),
         memory_s = round(mem_burst.decay; digits = 1),
         predicted_s = round(pred_decay; digits = 1),
         mix_λ2 = round(mix_burst.λ²; digits = 3),
         mem_spread = round(mem_burst.spread; digits = 3)))
##
# Pitfall 1: passing the cumulative path instead of increments saturates DFA.
dfa_wrong = detrended_fluctuation(fgn_path, dfa_widths; method = :matched)
# Pitfall 2: variance_time is a window width, much shorter than the block length.
kt_widths = [8, 12, 18, 28, 44, 68, 100, 160, 240]
kt_burst = local_kurtosis(burst_rec, kt_widths)
tw_burst = variance_time(burst_rec, kt_widths; dt = int_dt)
# Pitfall 3: even a steady Gaussian has random local precisions (k ≈ w − 3).
steady_g = randn(Xoshiro(43), 60_000)
fp_steady = fit_precisions(local_precisions(steady_g, 20))
@assert dfa_wrong.exponent > 0.98
@assert tw_burst < 0.6 * blk_L * int_dt
@assert fp_steady.best === :inverse_chi_square &&
        abs(fp_steady.inverse_chi_square.parameters.k - 17) < 2.5
println((path_dfa = round(dfa_wrong.exponent; digits = 3),
         window_s = round(tw_burst; digits = 1),
         block_s = blk_L * int_dt,
         steady_best = fp_steady.best,
         steady_k = round(fp_steady.inverse_chi_square.parameters.k; digits = 1)))
##
# Recovery: difference the path for DFA, use variance_time for non-overlapping
# precisions, and infer block duration from variance_memory.
dfa_fixed = detrended_fluctuation(diff(fgn_path), dfa_widths; method = :matched)
w_opt = round(Int, tw_burst / int_dt)
fp_burst = fit_precisions(local_precisions(burst_rec, w_opt))
L_inferred = mem_burst.decay / (1 - exp(-1))
@assert abs(dfa_fixed.exponent - 0.85) < 0.03
@assert fp_burst.best === :log_normal && abs(L_inferred - blk_L * int_dt) < 30.0
println((fixed_H = round(dfa_fixed.exponent; digits = 3),
         w_opt, burst_best = fp_burst.best,
         log_s = round(fp_burst.log_normal.parameters.s; digits = 2),
         inferred_block_s = round(L_inferred; digits = 1)))
##
# Thin correlated samples before reading the nominal standard error of λ².
mix_thin = lognormal_mixture(burst_rec[1:10:end])
sf_burst = structure_functions(cumsum(burst_rec), [1, 2, 4, 8]; orders = [2, 4])
@assert mix_thin.error > 2 * mix_burst.error && mix_thin.p < 1e-6
@assert sf_burst.flatness[1] > 5.0
println((thin_λ2 = round(mix_thin.λ²; digits = 3),
         thin_err = round(mix_thin.error; digits = 4),
         full_err = round(mix_burst.error; digits = 4),
         burst_flatness = round(sf_burst.flatness[1]; digits = 2)))
