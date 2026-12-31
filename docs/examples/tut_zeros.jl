# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
# Act 1: Anisotropic Gaussian zero density, variance split, and cutoff scaling.
wzr_mix = zero_density_gaussian([1.0, 1.0, 2.0, 2.0, 4.0, 4.0],
                                [-0.8, -1.2, -1.3, -1.6, -1.8, -2.3],
                                [0.15, 0.15, 0.2, 0.15, 0.2, 0.15])
wzr_dw = zero_density_cutoff(2.5, 0.5; ratio = 1e10, sided = :positive)
wzr_mmt = zero_density_cutoff(1.0, 0.5; ratio = 1e8, sided = :both)
wzr_conv = zero_density_cutoff(4.0, 0.5; ratio = 1e6, sided = :both)
wzr_aff = zero_density_cutoff(2.0, 1.0; ratio = 100.0, sided = :positive)
@assert abs(wzr_mix.dispersion_share + wzr_mix.broadening_share - 1.0) < 1e-14
@assert wzr_dw.regime === :ultraviolet_divergent &&
        abs(wzr_dw.scaling_exponent - 0.25) < 1e-14
@assert wzr_conv.regime === :ultraviolet_convergent &&
        wzr_aff.regime === :affine_degenerate && wzr_aff.density == 0.0
println((disp_share = round(wzr_mix.dispersion_share; digits = 3),
         dw_exp = wzr_dw.scaling_exponent,
         dw_const = round(wzr_dw.asymptotic_dimensionless / (1e10)^0.25;
                          digits = 3),
         mmt_const = round(wzr_mmt.asymptotic_dimensionless /
                           ((1e8)^1.5 / log(1e8)); digits = 4),
         affine_rho = wzr_aff.density))
##
# Act 2: Topological charge screening: empirical pair correlations vs Berry-Dennis.
wzr_f(s) = exp(-s^2 / 2)
wzr_df(s) = -s * exp(-s^2 / 2)
wzr_d2f(s) = (s^2 - 1) * exp(-s^2 / 2)
wzr_radii = collect(0.4:0.4:4.0)
wzr_gc = gaussian_charge_correlation(wzr_f, wzr_df, wzr_d2f, wzr_radii)
wzr_ran(h) = exp(-(h[1]^2 + h[2]^2) / 2) * cis(1.7 * h[1] - 0.9 * h[2])
wzr_dran(h) = ((-h[1] + 1.7im) * wzr_ran(h), (-h[2] - 0.9im) * wzr_ran(h))
wzr_d2ran(h) = [((-h[1] + 1.7im)^2 - 1) * wzr_ran(h)  (-h[1] + 1.7im) *
                    (-h[2] - 0.9im) * wzr_ran(h);
                (-h[1] + 1.7im) * (-h[2] - 0.9im) * wzr_ran(h)  ((-h[2] -
                    0.9im)^2 - 1) * wzr_ran(h)]
wzr_gc_an = gaussian_charge_correlation(wzr_ran, wzr_dran, wzr_d2ran,
                                        [(r, 0.0) for r in wzr_radii])
@assert maximum(abs.(wzr_gc_an.G .- wzr_gc.G)) < 1e-13
wzr_L = 16.0
wzr_ntrials = 20
wzr_spec(kx, ky) = exp(-(kx^2 + ky^2) / 2)
wzr_trials = [let ψt = gaussian_complex_field(wzr_spec, 64, 64;
                                              length = (wzr_L, wzr_L),
                                              rng = Xoshiro(3000 + trial))
                  st = phase_singularities(ψt; length = (wzr_L, wzr_L),
                                           periodic = (true, true))
                  singularity_correlations(st, wzr_radii;
                                           periodic = (true, true),
                                           lengths = (wzr_L, wzr_L))
              end for trial in 1:wzr_ntrials]
wzr_scr_emp = sum(t.screening_integral for t in wzr_trials) ./ wzr_ntrials
wzr_opp_emp = sum(t.opposite_neighbour_fraction for t in wzr_trials) /
              wzr_ntrials
@assert abs(wzr_scr_emp[end] - wzr_gc.screening_integral[end]) < 0.025
@assert wzr_opp_emp > 0.85
wzr_an_err = maximum(abs.(wzr_gc_an.G .- wzr_gc.G))
println((aniso_err = round(wzr_an_err; sigdigits = 2),
         emp_screen4 = round(wzr_scr_emp[end]; digits = 4),
         exact_screen4 = round(wzr_gc.screening_integral[end]; digits = 4),
         opp_nn = round(wzr_opp_emp; digits = 3)))
##
# Act 3: Two traps: unguarded time-join inflation and the radial flatness trap.
wzr_ψg = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2) / 2), 96, 96;
                                length = (24.0, 24.0), rng = Xoshiro(601))
wzr_zd_true = zero_density_gaussian(wzr_ψg; length = (24.0, 24.0),
                                    periodic = (true, true))
wzr_cut = wzr_ψg[:, 1:56]
wzr_zd_wrap = zero_density_gaussian(wzr_cut; dx = 0.25, dt = 0.25,
                                    periodic = (true, true))
wzr_zd_guard = zero_density_gaussian(wzr_cut; dx = 0.25, dt = 0.25,
                                     periodic = (true, false), guard = 4)
@assert wzr_zd_wrap.density > 1.2 * wzr_zd_true.density
@assert abs(wzr_zd_guard.density - wzr_zd_true.density) /
        wzr_zd_true.density < 0.20
wzr_s = sqrt(sum(abs2, wzr_ψg) / (2 * length(wzr_ψg)))
wzr_G = wzr_ψg ./ wzr_s
wzr_hrad = 0.02
wzr_ψrad = (1.0 .+ wzr_hrad .* abs2.(wzr_G)) .* wzr_G
wzr_fo_g = fourth_order_topology(wzr_G; levels = [0.0, 1.0, 2.0],
                                 length = (24.0, 24.0),
                                 periodic = (true, true))
wzr_fo_r = fourth_order_topology(wzr_ψrad; levels = [0.0, 1.0, 2.0],
                                 length = (24.0, 24.0),
                                 periodic = (true, true))
@assert wzr_fo_r.flatness > wzr_fo_g.flatness + 0.25
@assert abs(wzr_fo_r.zero_ratio - wzr_fo_g.zero_ratio) <
        0.25 * abs(wzr_fo_r.intensity_term - wzr_fo_g.intensity_term)
println((rho_true = round(wzr_zd_true.density; digits = 4),
         rho_wrap = round(wzr_zd_wrap.density; digits = 4),
         rho_guard = round(wzr_zd_guard.density; digits = 4),
         delta_flat = round(wzr_fo_r.flatness - wzr_fo_g.flatness; digits = 3),
         delta_int = round(wzr_fo_r.intensity_term - wzr_fo_g.intensity_term;
                           digits = 3),
         delta_ratio = round(wzr_fo_r.zero_ratio - wzr_fo_g.zero_ratio;
                             digits = 3)))
##
# Act 4: Slow-spectrum Minkowski decomposition and the local > global reversal.
wzr_n, wzr_Lr, wzr_h = 128, 32.0, 0.25
wzr_hot = gaussian_complex_field(
    (kx, ky) -> exp(-(kx^2 + ky^2) / (2 * (1 - wzr_h))),
    wzr_n, wzr_n; length = (wzr_Lr, wzr_Lr), rng = Xoshiro(501))
wzr_cold = gaussian_complex_field(
    (kx, ky) -> exp(-(kx^2 + ky^2) / (2 * (1 + wzr_h))),
    wzr_n, wzr_n; length = (wzr_Lr, wzr_Lr), rng = Xoshiro(502))
wzr_hot .*= sqrt(1 + wzr_h) / sqrt(sum(abs2, wzr_hot) / length(wzr_hot))
wzr_cold .*= sqrt(1 - wzr_h) / sqrt(sum(abs2, wzr_cold) / length(wzr_cold))
wzr_rev = hcat(wzr_hot[:, 1:64], wzr_cold[:, 65:128])
wzr_d_rev = local_spectral_decomposition(wzr_rev; tiles = (1, 2),
                                         dx = wzr_Lr / wzr_n,
                                         dy = wzr_Lr / wzr_n,
                                         periodic = (true, false), guard = 0)
wzr_d_hom = local_spectral_decomposition(wzr_ψg; tiles = (4, 4),
                                         length = (24.0, 24.0),
                                         periodic = (true, true))
@assert wzr_d_rev.power_bandwidth_cov < 0
@assert wzr_d_rev.local_density > wzr_d_rev.global_density
@assert abs((wzr_d_rev.global_bandwidth - wzr_d_rev.area_bandwidth) -
            (wzr_d_rev.carrier_spread + wzr_d_rev.shape_mixing +
             wzr_d_rev.power_bandwidth_cov)) < 1e-13
println((hom_ratio = round(wzr_d_hom.ratio; digits = 4),
         rev_ratio = round(wzr_d_rev.ratio; digits = 4),
         cov_term = round(wzr_d_rev.power_bandwidth_cov; digits = 4)))
##
# Act 5: Excursion Euler curve, fourth-order consistency, and coherent offset.
wzr_Qs = collect(0.0:0.1:3.5)
wzr_ec = euler_characteristic_curve(wzr_ψg, wzr_Qs; length = (24.0, 24.0),
                                    periodic = (true, true))
wzr_ec_off = euler_characteristic_curve(wzr_ψg, wzr_Qs;
                                        length = (24.0, 24.0),
                                        periodic = (true, true), offset = 1.2)
wzr_ec_emp = euler_characteristic_curve(wzr_ψg .+ 1.2 * wzr_s, wzr_Qs;
                                        length = (24.0, 24.0),
                                        periodic = (true, true))
wzr_fo_full = fourth_order_topology(wzr_ψg; levels = wzr_Qs,
                                    length = (24.0, 24.0),
                                    periodic = (true, true))
@assert abs(-wzr_fo_full.euler_density[1] / wzr_fo_full.gaussian_density -
            wzr_fo_full.zero_ratio) < 1e-13
@assert abs(wzr_ec_off.gaussian_density[1] / wzr_ec.gaussian_density[1] -
            exp(-1.2^2 / 2)) < 1e-13
@assert wzr_ec_emp.euler[3] > wzr_ec.euler[3]
println((euler_Q02 = round(wzr_ec.euler[3]; digits = 1),
         euler_peak = round(maximum(wzr_ec.euler); digits = 1),
         offset_Q02 = round(wzr_ec_emp.euler[3]; digits = 1),
         offset_ratio = round(wzr_ec_off.gaussian_density[1] /
                              wzr_ec.gaussian_density[1]; digits = 4)))
