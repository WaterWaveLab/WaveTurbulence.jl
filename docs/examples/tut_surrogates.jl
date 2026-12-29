# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
surr_rng = Xoshiro(2026)
surr_G(ω) = 4exp(-50(ω - 1)^2)
sea_lin = gaussian_signal(surr_G, 16_384; dt = 0.5, rng = surr_rng)
sea_sharp = sea_lin .+ 0.12 .* sea_lin .^ 2
function sample_skew(y)
    z = y .- sum(y) / length(y)
    return sum(z .^ 3) * sqrt(length(z)) / sum(abs2, z)^1.5
end
res_lin = comparison_rank(sample_skew, sea_lin; trials = 39, side = :larger,
                          rng = Xoshiro(2027))
res_sharp = comparison_rank(sample_skew, sea_sharp; trials = 39, side = :larger,
                            rng = Xoshiro(2027))
res_max = comparison_rank(maximum, sea_sharp; trials = 39, side = :both,
                          kind = :shuffled, rng = Xoshiro(2027))
@assert res_lin.p >= 0.1 && res_sharp.p == 1 / 40 && res_max.p == 1.0
println((lin_p = round(res_lin.p; digits = 3),
         sharp_skew = round(res_sharp.value; digits = 3),
         sharp_p = res_sharp.p, shuf_max_p = res_max.p))
##
function front_asym(y)
    d = diff(y)
    return sum(d .^ 3) * sqrt(length(d)) / sum(abs2, d)^1.5
end
sea_gauge = exp.(0.35 .* sea_lin)
res_g_ph = comparison_rank(sample_skew, sea_gauge; trials = 39, side = :larger,
                           kind = :phases, rng = Xoshiro(2028))
res_g_it = comparison_rank(front_asym, sea_gauge; trials = 39, side = :both,
                           kind = :iterated, rng = Xoshiro(2028))
# A wave pitched forward breaks time reversal even after keeping its histogram.
sea_pitch = [sea_lin[i] + 0.18 * sea_lin[i] * (sea_lin[mod1(i + 1, end)] -
             sea_lin[mod1(i - 1, end)]) for i in eachindex(sea_lin)]
res_p_it = comparison_rank(front_asym, sea_pitch; trials = 39, side = :both,
                           kind = :iterated, rng = Xoshiro(2028))
@assert res_g_ph.p == 1 / 40 && res_g_it.p >= 0.1 && res_p_it.p <= 2 / 40
println((gauge_phases_p = res_g_ph.p,
         gauge_iterated_p = round(res_g_it.p; digits = 3),
         pitched_iterated_p = res_p_it.p))
##
# Slice an aperiodic stretch whose two ends jump from a trough to a crest.
slice_lo = argmin(sea_lin[1001:1200]) + 1000
slice_hi = argmax(sea_lin[5001:5200]) + 5000
raw_cut = sea_lin[slice_lo:slice_hi]
step_energy(y) = sum(abs2, diff(y)) / (length(y) - 1)
res_bad = comparison_rank(step_energy, raw_cut; trials = 39, side = :smaller,
                          kind = :phases, rng = Xoshiro(2029))
spec_raw = spectrum(raw_cut; dt = 0.5, segment = length(raw_cut),
                    taper = _ -> 1.0)
tail_raw = sum(spec_raw.density[spec_raw.frequencies .> 3]) /
           count(>(3), spec_raw.frequencies)
@assert res_bad.p == 1 / 40 && abs(raw_cut[end] - raw_cut[1]) > 3
println((jump = round(raw_cut[end] - raw_cut[1]; digits = 3),
         false_alarm_p = res_bad.p,
         raw_tail = round(tail_raw; sigdigits = 3)))
##
trim = matched_ends(raw_cut; keep = 0.85)
clean_cut = raw_cut[trim.range]
res_clean = comparison_rank(step_energy, clean_cut; trials = 39,
                            side = :smaller, kind = :phases, rng = Xoshiro(2029))
spec_clean = spectrum(clean_cut; dt = 0.5, segment = length(clean_cut),
                      taper = _ -> 1.0)
tail_clean = sum(spec_clean.density[spec_clean.frequencies .> 3]) /
             count(>(3), spec_clean.frequencies)
sharp_cut = sea_sharp[slice_lo:slice_hi][trim.range]
res_sharp_clean = comparison_rank(sample_skew, sharp_cut; trials = 39,
                                  side = :larger, kind = :phases,
                                  rng = Xoshiro(2029))
@assert res_clean.p >= 0.1 && tail_clean < tail_raw / 10
@assert res_sharp_clean.p == 1 / 40
println((kept = length(clean_cut),
         mismatch = round(trim.mismatch; sigdigits = 3),
         clean_p = round(res_clean.p; digits = 3),
         tail_ratio = round(tail_raw / tail_clean; digits = 1),
         sharp_still_p = res_sharp_clean.p))
##
trim_tight = matched_ends(raw_cut; keep = 0.95)
trim_wide = matched_ends(raw_cut; keep = 0.70)
@assert trim_wide.mismatch <= trim.mismatch <= trim_tight.mismatch
crest_kept = maximum(clean_cut) == maximum(raw_cut)
lag1(y) = sum(y[1:end-1] .* y[2:end]) / sum(abs2, y)
res_shuf = comparison_rank(lag1, clean_cut; trials = 39, side = :larger,
                           kind = :shuffled, rng = Xoshiro(2030))
@assert sort(surrogate(clean_cut; kind = :shuffled, rng = Xoshiro(2030))) ==
        sort(clean_cut)
@assert res_shuf.p == 1 / 40
println((mismatch_95 = round(trim_tight.mismatch; sigdigits = 3),
         mismatch_70 = round(trim_wide.mismatch; sigdigits = 3),
         crest_kept, shuffled_lag1_p = res_shuf.p))
