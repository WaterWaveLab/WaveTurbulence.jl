# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
# Act 1: Competing free-decay laws (power-law vs viscous exponential) via AICc.
nst_t = collect(1.0:1.0:20.0)
nst_E_pow = 8.0 .* (nst_t .+ 2.0) .^ (-1.2)
nst_E_visc = 8.0 .* exp.(-2 * 0.12 .* nst_t)
nst_dec_pow = decay_exponent(nst_t, nst_E_pow; virtual_origin = true)
nst_dec_visc = decay_exponent(nst_t, nst_E_visc)
@assert nst_dec_pow.preferred === :power_law
@assert abs(nst_dec_pow.power_law.exponent - 1.2) < 1e-3
@assert abs(nst_dec_pow.power_law.t0 - 2.0) < 1e-2
@assert nst_dec_visc.preferred === :exponential
@assert abs(nst_dec_visc.exponential.rate - 0.12) < 1e-10
println((pow_pref = nst_dec_pow.preferred,
         alpha = round(nst_dec_pow.power_law.exponent; digits = 3),
         t0 = round(nst_dec_pow.power_law.t0; digits = 3),
         visc_pref = nst_dec_visc.preferred,
         gamma = round(nst_dec_visc.exponential.rate; digits = 3)))
##
# Act 2: Advancing spectral cascade front and self-similar collapse.
nst_k = collect(0.05:0.1:20.0)
nst_ts = [1.0, 2.0, 4.0, 8.0]
nst_S = [ti^(-0.75) * exp(-(ki * ti^(-0.5))^2) for ki in nst_k, ti in nst_ts]
nst_cf_th = cascade_front(nst_k, nst_S, nst_ts; method = :threshold,
                          level = exp(-1))
nst_cf_q = cascade_front(nst_k, nst_S, nst_ts; method = :quantile, level = 0.2)
nst_cf_m = cascade_front(nst_k, nst_S, nst_ts; method = :moment, order = 2)
nst_sc = self_similar_collapse(nst_k, nst_S, nst_ts)
@assert abs(nst_cf_th.exponent - 0.5) < 0.03
@assert abs(nst_sc.a + 0.75) < 1e-2 && abs(nst_sc.b + 0.5) < 1e-2
@assert nst_sc.mismatch < 1e-6
println((front_exps = round.((nst_cf_th.exponent, nst_cf_q.exponent,
                              nst_cf_m.exponent); digits = 3),
         collapse = (round(nst_sc.a; digits = 3), round(nst_sc.b; digits = 3)),
         mismatch = round(nst_sc.mismatch; sigdigits = 2)))
##
# Act 3: Trap — finite-sample burstiness bias and Poisson vs clustered Fano counts.
nst_rng = Xoshiro(81)
nst_periodic = fill(2.0, 40)
nst_poisson = random_waits(:exponential, 400; τ = 2.0, rng = nst_rng)
nst_clustered = [i % 6 == 0 ? 12.0 : 0.25 for i in 1:24]
nst_b_per = burstiness(nst_periodic)
nst_b_poi = burstiness(nst_poisson)
nst_b_clu = burstiness(nst_clustered)
nst_t_per = cumsum(nst_periodic)
nst_t_poi = cumsum(nst_poisson)
nst_t_clu = cumsum(nst_clustered)
nst_f_per = fano_factor(nst_t_per, [2.0, 6.0])
nst_f_poi = fano_factor(nst_t_poi, [4.0, 20.0])
nst_f_clu = fano_factor(nst_t_clu, [4.0, 12.0])
@assert nst_b_per.B == -1.0 && nst_b_per.B_n == -1.0
@assert abs(nst_b_poi.B) < 0.12 && abs(nst_b_poi.M) < 0.15
@assert nst_b_clu.B_n > nst_b_clu.B > 0.3
@assert nst_f_per.fano[1] == 0.0 && nst_f_clu.fano[1] > 1.5
println((B_clu = round(nst_b_clu.B; digits = 3),
         Bn_clu = round(nst_b_clu.B_n; digits = 3),
         fano_poi = round(nst_f_poi.fano[1]; digits = 2),
         fano_clu = round(nst_f_clu.fano[1]; digits = 2)))
##
# Act 4: Hilbert envelope, instantaneous frequency, and wave groupiness factor.
nst_dt = 0.05
nst_N = 2048
nst_T = nst_N * nst_dt
nst_tg = collect(0:nst_N - 1) .* nst_dt
nst_ωc = 64 * 2π / nst_T
nst_ωm = 4 * 2π / nst_T
nst_pure = 2.0 .* cos.(nst_ωc .* nst_tg)
nst_group = (1.0 .+ 0.7 .* cos.(nst_ωm .* nst_tg .+ 0.1)) .*
            cos.(nst_ωc .* nst_tg)
nst_h_pure = hilbert_envelope(nst_pure; dt = nst_dt)
nst_h_grp = hilbert_envelope(nst_group; dt = nst_dt)
nst_gf_pure = groupiness_factor(nst_pure; dt = nst_dt)
nst_gf_grp = groupiness_factor(nst_group; dt = nst_dt)
@assert maximum(abs.(nst_h_pure.envelope .- 2.0)) < 1e-12
@assert abs(nst_h_pure.instantaneous_frequency[500] - nst_ωc) < 1e-10
@assert nst_gf_pure.gf < 1e-12 && nst_gf_grp.gf > 0.75
@assert nst_gf_grp.mean_run_time > 5.0
println((pure_env = round(nst_h_pure.envelope[500]; digits = 3),
         pure_omega = round(nst_h_pure.instantaneous_frequency[500];
                            digits = 3),
         gf_pure = round(nst_gf_pure.gf; digits = 3),
         gf_group = round(nst_gf_grp.gf; digits = 3),
         run_s = round(nst_gf_grp.mean_run_time; digits = 2)))
##
# Act 5: Rescaled waiting-time collapse across multiple wave thresholds.
nst_sea = gaussian_signal(ω -> 4exp(-50 * (ω - 1)^2), 65_536;
                          dt = 0.5, rng = nst_rng)
nst_rw = rescaled_waits(nst_sea, [1.0, 1.4, 1.8]; dt = 0.5, together = 10.0)
@assert nst_rw.results[3].mean_wait > nst_rw.results[1].mean_wait
@assert nst_rw.collapse_distance < 0.25
println((mean_waits = round.([r.mean_wait for r in nst_rw.results]; digits = 1),
         collapse_ks = round(nst_rw.collapse_distance; digits = 3)))
