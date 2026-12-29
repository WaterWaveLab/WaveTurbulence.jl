# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
# Act 1: Exact analytical 2D Kolmogorov-Zakharov, Phillips, and thermal benchmarks.
s2d_gd = kz_slopes(:gravity_direct)
s2d_gi = kz_slopes(:gravity_inverse)
s2d_cd = kz_slopes(:capillary_direct)
s2d_gen = kz_slopes(; N = 4, b = 1//2, cascade = :direct)
@assert s2d_gd.E_k == -5//2 && s2d_gd.S_ω == -4 && s2d_gd.flux_exponent == 1//3
@assert s2d_gi.E_k == -7//3 && s2d_gi.S_ω == -11//3
@assert s2d_cd.E_k == -7//4 && s2d_cd.S_ω == -17//6 && s2d_cd.flux_exponent == 1//2
@assert s2d_gen.S_ω == s2d_gd.S_ω
s2d_ph = phillips_spectrum([1.0, 2.0]; variable = :frequency)
s2d_phk = phillips_spectrum([1.0, 2.0]; variable = :wavenumber)
s2d_th = thermal_equilibrium([1.0, 2.0]; temperature = 4.0, mode = :action)
@assert s2d_ph.values[1] / s2d_ph.values[2] ≈ 32.0 && s2d_phk.exponent == -3
@assert s2d_th.values == [4.0, 2.0]
println((kz_Sω = (s2d_gd.S_ω, s2d_gi.S_ω, s2d_cd.S_ω),
         kc = round(s2d_gd.crossover_wavenumber; digits = 1),
         phillips_exp = (s2d_ph.exponent, s2d_phk.exponent)))
##
# Act 2: 2D isotropic spectrum, directional spread, and Parseval conservation.
s2d_nx, s2d_ny = 32, 32
s2d_xg = 2π .* (0:s2d_nx-1) ./ s2d_nx
s2d_yg = 2π .* (0:s2d_ny-1) ./ s2d_ny
s2d_beam = [cos(3x + 3y) + 0.5 * cos(6x + 6y) for x in s2d_xg, y in s2d_yg]
s2d_iso_field = [cos(4x) + cos(4y) + cos(3x + 3y) + cos(3x - 3y)
                 for x in s2d_xg, y in s2d_yg]
s2d_spec_b = isotropic_spectrum(s2d_beam; length = (2π, 2π))
s2d_dir_b = directional_distribution(s2d_beam; length = (2π, 2π))
s2d_dir_i = directional_distribution(s2d_iso_field; length = (2π, 2π))
s2d_var_b = sum(abs2, s2d_beam .- sum(s2d_beam) / length(s2d_beam)) / length(s2d_beam)
@assert sum(s2d_spec_b.density) * s2d_spec_b.Δk ≈ s2d_var_b rtol = 1e-12
@assert abs(s2d_dir_b.mean_direction - π / 4) < 1e-10 && s2d_dir_b.R2 ≈ 1.0
@assert s2d_dir_i.R2 < 0.05 && s2d_dir_i.spread > s2d_dir_b.spread
println((parseval = round(sum(s2d_spec_b.density) * s2d_spec_b.Δk; digits = 4),
         beam_deg = round(rad2deg(s2d_dir_b.mean_direction); digits = 1),
         beam_R2 = round(s2d_dir_b.R2; digits = 3),
         iso_R2 = round(s2d_dir_i.R2; digits = 3)))
##
# Act 3: Real snapshots hide forward vs backward direction, and capillary 2π trap.
s2d_real_wave = [cos(3x - 4y) for x in s2d_xg, y in s2d_yg]
s2d_cplx_wave = [cis(3x - 4y) for x in s2d_xg, y in s2d_yg]
s2d_dr = directional_distribution(s2d_real_wave; length = (2π, 2π))
s2d_dc = directional_distribution(s2d_cplx_wave; length = (2π, 2π))
s2d_thk = thermal_equilibrium(100.0; temperature = 1.0, mode = :capillary,
                              variable = :wavenumber)
# Water capillary constant σ/ρ = 0.0728 / 1000 m³/s²
s2d_ω100 = sqrt((0.0728 / 1000) * 100.0^3)
s2d_thw = thermal_equilibrium(s2d_ω100; temperature = 1.0, mode = :capillary,
                              variable = :frequency)
s2d_dkdω = (2 / 3) * 100.0 / s2d_ω100
@assert s2d_dr.R1 == 0.0 && s2d_dr.R2 ≈ 1.0 && s2d_dc.R1 ≈ 1.0
@assert (s2d_thw.values / (s2d_thk.values * s2d_dkdω)) ≈ 2π rtol = 1e-12
println((real_R1_R2 = (s2d_dr.R1, round(s2d_dr.R2; digits = 3)),
         cplx_R1 = round(s2d_dc.R1; digits = 3),
         cap_ratio = round(s2d_thw.values / (s2d_thk.values * s2d_dkdω); digits = 4)))
##
# Act 4: 2D space-time spectrum recovery and 2D conservative radial flux.
s2d_nt, s2d_dt = 64, 0.2
s2d_nxm, s2d_nym = 16, 16
s2d_xm = 2π .* (0:s2d_nxm-1) ./ s2d_nxm
s2d_ym = 2π .* (0:s2d_nym-1) ./ s2d_nym
s2d_tm = (0:s2d_nt-1) .* s2d_dt
s2d_movie = [cos(2x + 0y - 2.0 * t) + 0.6 * cos(3x + 4y - 3.5 * t)
             for x in s2d_xm, y in s2d_ym, t in s2d_tm]
s2d_st = space_time_spectrum_2d(s2d_movie; length = (2π, 2π), dt = s2d_dt,
                                segment = 32, taper = _ -> 1.0)
s2d_pk_k, s2d_pk_w = Tuple(argmax(s2d_st.density))
@assert s2d_st.wavenumbers[s2d_pk_k] ≈ 2.0
@assert abs(s2d_st.frequencies[s2d_pk_w] - 2.0) < 0.25
# 2D dual transfer: |k| = 2 loses 10; |k| = 1 gains 4, |k| = 5 gains 6.
s2d_kx = [-5, -2, -1, 0, 1, 2, 5]
s2d_ky = [0, 0, 0, 0, 0, 0, 0]
s2d_T = [3.0, -5.0, 2.0, 0.0, 2.0, -5.0, 3.0]
s2d_f2d = cumulative_flux_2d(s2d_kx, s2d_ky, s2d_T)
@assert s2d_f2d.flux[end] == 0.0
@assert s2d_f2d.flux[2] == -4.0 && s2d_f2d.flux[3] == 6.0
println((peak_k = s2d_st.wavenumbers[s2d_pk_k],
         peak_w = round(s2d_st.frequencies[s2d_pk_w]; digits = 2),
         flux2d = s2d_f2d.flux))
##
# Act 5: Weak-turbulence validity window from gravity vs capillary breakdown.
s2d_ks = [0.5, 2.0, 10.0, 50.0, 200.0]
s2d_nr_g = nonlinearity_ratio(s2d_ks; energy_flux = 1e-2, regime = :gravity)
s2d_nr_c = nonlinearity_ratio([50.0, 200.0, 800.0]; energy_flux = 1e-2,
                              regime = :capillary)
@assert s2d_nr_g.ratio[1] < s2d_nr_g.ratio[end]
@assert s2d_nr_c.ratio[1] > s2d_nr_c.ratio[end]
@assert s2d_nr_g.breakdown_wavenumber > 100.0
println((grav_kbr = round(s2d_nr_g.breakdown_wavenumber; digits = 1),
         cap_kbr = round(s2d_nr_c.breakdown_wavenumber; digits = 1),
         grav_weak = s2d_nr_g.weak, cap_weak = s2d_nr_c.weak))
