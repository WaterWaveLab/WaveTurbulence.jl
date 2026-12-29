# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
# Act 1: Exact circular Gaussian Fourier mode satisfies exponential RPA statistics.
rpa_rng = Xoshiro(71)
rpa_n = 4000
rpa_gauss = complex.(randn(rpa_rng, rpa_n), randn(rpa_rng, rpa_n)) ./ sqrt(2)
rpa_pdf_g = mode_amplitude_pdf(rpa_gauss; bins = 20, trials = 99, rng = rpa_rng)
rpa_pu_g = phase_uniformity(rpa_gauss)
rpa_mc_g = mode_cumulants(rpa_gauss; orders = 1:4)
@assert abs(rpa_pdf_g.moments[2] - 1.0) < 0.08 && rpa_pdf_g.p > 0.05
@assert rpa_pu_g.p_rayleigh > 0.05 && rpa_pu_g.p_kuiper > 0.05
@assert abs(rpa_mc_g.c4) < 0.08
println((gauss_m2 = round(rpa_pdf_g.moments[2]; digits = 3),
         gauss_c4 = round(rpa_mc_g.c4; digits = 3),
         p_ks = round(rpa_pdf_g.p; digits = 3),
         p_kuiper = round(rpa_pu_g.p_kuiper; digits = 3)))
##
# Act 2: Heavy-tailed intermittent mode with uniform phases departs from Gaussian.
rpa_heavy_amp = exp.(0.75 .* randn(rpa_rng, rpa_n))
rpa_heavy_mode = rpa_heavy_amp .* cis.(2π .* rand(rpa_rng, rpa_n))
rpa_pdf_h = mode_amplitude_pdf(rpa_heavy_mode; bins = 20, trials = 99,
                               rng = rpa_rng)
rpa_pu_h = phase_uniformity(rpa_heavy_mode)
rpa_mc_h = mode_cumulants(rpa_heavy_mode; orders = 1:4)
@assert rpa_pdf_h.moments[2] > 2.0 && rpa_mc_h.c4 > 1.0
@assert rpa_pdf_h.p < 0.05 && rpa_pu_h.p_kuiper > 0.05
println((heavy_m2 = round(rpa_pdf_h.moments[2]; digits = 3),
         heavy_c4 = round(rpa_mc_h.c4; digits = 3),
         heavy_p_ks = round(rpa_pdf_h.p; digits = 3),
         heavy_p_kuiper = round(rpa_pu_h.p_kuiper; digits = 3)))
##
# Act 3: Trap — opposite phase locking fools Rayleigh's R but fails Kuiper's V.
rpa_bimodal = repeat([1.0im, -1.0im], 200)
rpa_pu_bi = phase_uniformity(rpa_bimodal)
rpa_mc_bi = mode_cumulants(rpa_bimodal; orders = 1:4)
@assert rpa_pu_bi.R < 1e-12 && rpa_pu_bi.p_rayleigh > 0.9
@assert rpa_pu_bi.p_kuiper < 1e-6 && rpa_mc_bi.c4 ≈ -0.5
println((bimodal_R = round(rpa_pu_bi.R; digits = 4),
         p_rayleigh = round(rpa_pu_bi.p_rayleigh; digits = 3),
         p_kuiper = round(rpa_pu_bi.p_kuiper; sigdigits = 3),
         c4 = rpa_mc_bi.c4))
##
# Act 4: Extended self-similarity and multifractal Legendre spectrum.
rpa_p = collect(0:6)
rpa_H, rpa_μ = 0.5, 0.06
rpa_ζ_mono = rpa_H .* rpa_p
rpa_ζ_multi = [rpa_H * q - (rpa_μ / 2) * q * (q - 1) for q in rpa_p]
rpa_mf_mono = multifractal_spectrum(rpa_p, rpa_ζ_mono)
rpa_mf_multi = multifractal_spectrum(rpa_p, rpa_ζ_multi)
# Synthetic fractional Brownian path for direct ESS test.
rpa_inc = fractional_noise(0.65, 8192; rng = rpa_rng)
rpa_path = cumsum(rpa_inc)
rpa_ess = extended_self_similarity(rpa_path, [1, 2, 4, 8, 16];
                                   orders = [1, 2, 3, 4], reference = 2,
                                   parts = 8)
@assert rpa_mf_mono.width == 0.0 && rpa_mf_multi.width > 0.2 && rpa_mf_multi.concave
@assert abs(rpa_ess.exponents[4] - 2.0) < 0.12 && abs(rpa_ess.departure[2]) < 1e-12
println((mono_w = rpa_mf_mono.width,
         multi_w = round(rpa_mf_multi.width; digits = 3),
         ess_z4_z2 = round(rpa_ess.exponents[4]; digits = 3),
         ess_dep4 = round(rpa_ess.departure[4]; digits = 3)))
##
# Act 5: Pinpointing a localized wave burst with Morlet wavelet intermittency.
rpa_t = collect(0:511)
rpa_tone = cospi.(rpa_t ./ 8)
rpa_burst = 0.3 .* rpa_tone .+
            6.0 .* exp.(-((rpa_t .- 300) ./ 10) .^ 2) .* cospi.(rpa_t ./ 8)
# Morlet scale s₀ = ω₀ / (π/8) = 48/π for the default carrier ω₀ = 6.
rpa_s0 = 48.0 / π
rpa_wt_tone = wavelet_intermittency(rpa_tone, [rpa_s0]; dt = 1.0)
rpa_wt_burst = wavelet_intermittency(rpa_burst, [rpa_s0, 2rpa_s0]; dt = 1.0)
@assert abs(rpa_wt_tone.flatness[1] - 1.0) < 1e-3
@assert rpa_wt_burst.flatness[1] > 4.0
@assert abs(rpa_wt_burst.peak_times[1] - 300.0) <= 2.0
println((tone_flat = round(rpa_wt_tone.flatness[1]; digits = 3),
         burst_flat = round(rpa_wt_burst.flatness[1]; digits = 2),
         max_lim = round(rpa_wt_burst.max_lim[1]; digits = 2),
         peak_t = rpa_wt_burst.peak_times[1]))
