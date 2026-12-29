# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
# Act 1: Exact phase-locked triad vs independent random phases.
cpl_rng = Xoshiro(61)
cpl_M, cpl_m = 48, 64
cpl_t = collect(0:cpl_M*cpl_m-1)
cpl_w1, cpl_w2 = 2π * 5 / cpl_m, 2π * 7 / cpl_m
cpl_p1 = repeat(2π .* rand(cpl_rng, cpl_M); inner = cpl_m)
cpl_p2 = repeat(2π .* rand(cpl_rng, cpl_M); inner = cpl_m)
cpl_p3 = repeat(2π .* rand(cpl_rng, cpl_M); inner = cpl_m)
cpl_locked = cos.(cpl_w1 .* cpl_t .+ cpl_p1) .+
             cos.(cpl_w2 .* cpl_t .+ cpl_p2) .+
             0.6 .* cos.((cpl_w1 + cpl_w2) .* cpl_t .+ cpl_p1 .+ cpl_p2 .+ 0.5)
cpl_free = cos.(cpl_w1 .* cpl_t .+ cpl_p1) .+
           cos.(cpl_w2 .* cpl_t .+ cpl_p2) .+
           0.6 .* cos.((cpl_w1 + cpl_w2) .* cpl_t .+ cpl_p3)
cpl_b_lock = bicoherence(cpl_locked; segment = cpl_m, overlap = 0,
                         taper = _ -> 1.0)
cpl_b_free = bicoherence(cpl_free; segment = cpl_m, overlap = 0,
                         taper = _ -> 1.0)
@assert cpl_b_lock.squared[5, 7] ≈ 1.0
@assert abs(cpl_b_lock.biphase[5, 7] + 0.5) < 1e-10
@assert cpl_b_free.squared[5, 7] < cpl_b_free.threshold_95
println((locked_b2 = round(cpl_b_lock.squared[5, 7]; digits = 3),
         biphase = round(cpl_b_lock.biphase[5, 7]; digits = 3),
         free_b2 = round(cpl_b_free.squared[5, 7]; digits = 3),
         thresh95 = round(cpl_b_lock.threshold_95; digits = 3)))
##
# Act 2: Phase-locked four-wave quartet and space-time bound/free separation.
cpl_nx, cpl_ens = 32, 48
cpl_xg = 2π .* (0:cpl_nx-1) ./ cpl_nx
cpl_qfield = zeros(cpl_nx, cpl_ens)
for r in 1:cpl_ens
    a1, a2, a3 = 2π * rand(cpl_rng), 2π * rand(cpl_rng), 2π * rand(cpl_rng)
    a4 = a1 + a2 - a3 + 0.35
    b1, b6 = 2π * rand(cpl_rng), 2π * rand(cpl_rng)
    @. cpl_qfield[:, r] = cos(2 * cpl_xg + a1) + cos(5 * cpl_xg + a2) +
                          cos(3 * cpl_xg + a3) + 0.7 * cos(4 * cpl_xg + a4) +
                          0.5 * cos(1 * cpl_xg + b1) + 0.5 * cos(6 * cpl_xg + b6)
end
cpl_tri = tricoherence(cpl_qfield; quartets = [(2, 5, 3), (2, 5, 1)])
@assert cpl_tri.squared[1] ≈ 1.0 && abs(cpl_tri.triphase[1] - 0.35) < 1e-10
@assert cpl_tri.squared[2] < 0.25
# Space-time field: free deep-water waves (ω = √k) plus bound second harmonics.
cpl_dt, cpl_nt = 0.25, 256
cpl_tg = (0:cpl_nt-1) .* cpl_dt
cpl_u = [cos(2x - sqrt(2) * t) + 0.35 * cos(4x - 2 * sqrt(2) * t) +
         0.7 * cos(3x - sqrt(3) * t) + 0.25 * cos(6x - 2 * sqrt(3) * t)
         for x in cpl_xg, t in cpl_tg]
cpl_st = space_time_spectrum(cpl_u; dt = cpl_dt, segment = 128)
cpl_disp = k -> sqrt(abs(k))
cpl_split = bound_free_split(cpl_st; dispersion = cpl_disp, width = 0.2,
                             nyquist = true)
@assert cpl_split.fractions.free > 0.75 && cpl_split.fractions.bound > 0.10
@assert sum(values(cpl_split.fractions)) ≈ 1.0
println((tri_b2 = round(cpl_tri.squared[1]; digits = 3),
         tri_phase = round(cpl_tri.triphase[1]; digits = 3),
         free_share = round(cpl_split.fractions.free; digits = 3),
         bound_share = round(cpl_split.fractions.bound; digits = 3)))
##
# Act 3: Two traps — trivial quartet permutation and an unwindowed ridge jump.
cpl_lin = zeros(cpl_nx, cpl_ens)
for r in 1:cpl_ens, k in (2, 3, 4, 5)
    ϕ = 2π * rand(cpl_rng)
    @. cpl_lin[:, r] += cos(k * cpl_xg + ϕ)
end
cpl_triv = tricoherence(cpl_lin; quartets = [(2, 5, 2), (2, 5, 3)])
# At k = 4, only the bound second harmonic (ω = 2√2 ≈ 2.828) exists, not ω_lin(4) = 2.
cpl_ridge_all = dispersion_ridge(cpl_st; dispersion = cpl_disp)
cpl_k4 = findfirst(==(4.0), cpl_ridge_all.wavenumbers)
@assert cpl_triv.squared[1] ≈ 1.0 && cpl_triv.squared[2] < 0.25
@assert abs(cpl_ridge_all.peak[cpl_k4] - 2 * sqrt(2)) < 0.15
@assert cpl_ridge_all.shift[cpl_k4] > 0.7
println((triv_perm = round(cpl_triv.squared[1]; digits = 3),
         lin_quartet = round(cpl_triv.squared[2]; digits = 3),
         k4_peak = round(cpl_ridge_all.peak[cpl_k4]; digits = 3),
         k4_shift = round(cpl_ridge_all.shift[cpl_k4]; digits = 3)))
##
# Act 4: Windowed ridge extraction and FWHM versus RMS spectral broadening.
cpl_k2 = findfirst(==(2.0), cpl_st.wavenumbers)
cpl_ridge_win = dispersion_ridge(cpl_st; dispersion = cpl_disp, window = 0.4,
                                 method = :logparabolic)
cpl_broad_fwhm = spectral_broadening(cpl_st; dispersion = cpl_disp,
                                     method = :fwhm, window = 0.4)
cpl_broad_rms = spectral_broadening(cpl_st; dispersion = cpl_disp,
                                    method = :rms, window = 0.4)
@assert abs(cpl_ridge_win.peak[cpl_k2] - sqrt(2)) < 0.05
@assert cpl_broad_fwhm.width[cpl_k2] > 0 && cpl_broad_rms.width[cpl_k2] > 0
@assert cpl_broad_fwhm.nonlinear_time[cpl_k2] ≈ inv(cpl_broad_fwhm.width[cpl_k2])
println((k2_peak = round(cpl_ridge_win.peak[cpl_k2]; digits = 3),
         k2_lin = round(sqrt(2); digits = 3),
         fwhm = round(cpl_broad_fwhm.width[cpl_k2]; digits = 3),
         rms = round(cpl_broad_rms.width[cpl_k2]; digits = 3)))
##
# Act 5: Physical timescale hierarchy across a laboratory wave tank.
cpl_ks = [2.0, 10.0, 40.0, 400.0, 2000.0]
cpl_ts_grav = turbulence_timescales(cpl_ks; energy_flux = 1e-2,
                                    box_length = 2.0, regime = :gravity)
cpl_ts_cap = turbulence_timescales([200.0, 600.0, 2000.0]; energy_flux = 1e-4,
                                   box_length = 0.5, regime = :capillary)
cpl_ts_film = turbulence_timescales([40.0]; energy_flux = 1e-2,
                                    surface_film = true, regime = :gravity)
@assert cpl_ts_grav.dissipation_time[1] > cpl_ts_grav.dissipation_time[end]
@assert cpl_ts_film.dissipation_time[1] < cpl_ts_grav.dissipation_time[3]
@assert cpl_ts_grav.regime[1] in (:discrete, :mesoscopic)
@assert :kinetic in cpl_ts_grav.regime
@assert cpl_ts_grav.regime[end] in (:dissipative, :strongly_nonlinear)
println((grav_regimes = cpl_ts_grav.regime,
         cap_regimes = cpl_ts_cap.regime,
         film_ratio = round(cpl_ts_film.dissipation_time[1] /
                            cpl_ts_grav.dissipation_time[3]; digits = 3)))
