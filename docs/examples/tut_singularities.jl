# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
# Act 1: Three dispersive waves (exact zero count, pass height, and triangle law).
sng_n = 64
sng_u = 2π .* (0:sng_n - 1) ./ sng_n
sng_ψ3 = [1.0 + 0.8 * cis(xi) + 0.6 * cis(ti) for xi in sng_u, ti in sng_u]
sng_s3 = phase_singularities(sng_ψ3; length = (2π, 2π),
                             periodic = (true, true))
sng_cp3 = charged_persistence(sng_ψ3; length = (2π, 2π),
                              periodic = (true, true),
                              levels = [0.2, 0.35, 0.45, 0.8])
sng_pz3 = protected_zeros(sng_cp3; levels = [0.0, 0.3, 0.5])
sng_ψ_no = [1.5 + 0.8 * cis(xi) + 0.6 * cis(ti) for xi in sng_u, ti in sng_u]
sng_s_no = phase_singularities(sng_ψ_no; length = (2π, 2π),
                               periodic = (true, true))
@assert sng_s3.count == 2 && sng_s3.net_charge == 0
@assert all(q -> abs(q - 0.4) < 3e-3, sng_cp3.screening_level)
@assert sng_pz3.counts == [2, 2, 0] && sng_s_no.count == 0
println((zeros_3w = sng_s3.count,
         pass_Y = round(sng_cp3.screening_level[1]; digits = 3),
         protected = sng_pz3.counts, no_tri_zeros = sng_s_no.count))
##
# Act 2: Hilbert lifting, step-by-step crest conservation, and 2D pair tracking.
sng_rng = Xoshiro(2026)
sng_η = real.(gaussian_complex_field(
    (k, ω) -> k > 0 ? exp(-(k - 3)^2 / 4 - (ω + sqrt(k))^2 / 1.5) : 0.0,
    64, 48; length = 2π, dt = 0.08, rng = sng_rng))
sng_ψ_lift = analytic_field(sng_η; dim = 1)
sng_w = winding_number(sng_ψ_lift; periodic = true)
sng_st = phase_singularities(sng_ψ_lift; length = 2π, dt = 0.08,
                             periodic = (true, false), method = :triangulation)
@assert real.(sng_ψ_lift) == sng_η
@assert sng_w.net_change == -sng_st.net_charge
for j in 1:size(sng_ψ_lift, 2) - 1
    q_step = sum(sng_st.charge[i] for i in eachindex(sng_st.charge)
                 if sng_st.cell_y[i] == j; init = 0)
    @assert sng_w.jumps[j] == -q_step
end
sng_nt = 48
sng_a_seq = [0.12 + 0.48 * cos(2π * k / sng_nt) for k in 0:sng_nt - 1]
sng_movie = [complex(1.0 - cos(x) + 0.5 * (1.0 - cos(y)) - a, sin(y))
             for x in sng_u, y in sng_u, a in sng_a_seq]
sng_tr = track_singularities(sng_movie; length = (2π, 2π), dt = 0.25,
                             periodic = (true, true))
@assert sng_tr.charge_conserved && all(==(0), sng_tr.net_charge)
@assert length(sng_tr.annihilations) == 1 && length(sng_tr.creations) == 1
println((crest_change = sng_w.net_change, singularities = sng_st.count,
         annihilations = length(sng_tr.annihilations),
         creations = length(sng_tr.creations),
         conserved = sng_tr.charge_conserved))
##
# Act 3: Trap: sub-cell opposite-charge dipole and positive modulation invariance.
sng_dip(u, v) = complex((u - 0.5) * (v - 0.5) + 0.04, (u - 0.5) + (v - 0.5))
sng_cell = [sng_dip(u, v) for u in (0.0, 1.0), v in (0.0, 1.0)]
sng_plaq = phase_singularities(sng_cell; dx = 1.0, dy = 1.0, periodic = false,
                               method = :plaquette)
sng_bil = phase_singularities(sng_cell; dx = 1.0, dy = 1.0, periodic = false,
                              method = :bilinear)
@assert sng_plaq.count == 0 && sng_bil.count == 2 && sng_bil.net_charge == 0
sng_gmod = [1.5 + 0.7 * cos(xi) + 0.3 * sin(2ti) for xi in sng_u, ti in sng_u]
sng_s3_tri = phase_singularities(sng_ψ3; length = (2π, 2π),
                                 periodic = (true, true),
                                 method = :triangulation)
sng_s3_mod = phase_singularities(sng_gmod .* sng_ψ3; length = (2π, 2π),
                                 periodic = (true, true),
                                 method = :triangulation)
@assert sng_s3_mod.count == sng_s3_tri.count == 2
@assert sng_s3_mod.charge == sng_s3_tri.charge
println((plaquette_hits = sng_plaq.count, bilinear_hits = sng_bil.count,
         mod_preserved = sng_s3_mod.count == sng_s3_tri.count))
##
# Act 4: Charged persistence and the Lipschitz stability envelope of protected zeros.
sng_base = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2) / 2), 64, 48;
                                  length = (12.0, 9.0), rng = Xoshiro(77))
sng_scale = sqrt(sum(abs2, sng_base) / (2 * length(sng_base)))
sng_f = sng_base ./ sng_scale
sng_δ = 0.08
sng_noise = complex.(randn(Xoshiro(78), 64, 48), randn(Xoshiro(79), 64, 48))
sng_noise .*= (0.95 * sng_δ) / maximum(abs, sng_noise)
sng_g = sng_f .+ sng_noise
sng_qs = collect(0.05:0.05:0.95)
sng_pf = protected_zeros(sng_f; levels = sng_qs, normalize = false,
                         periodic = (true, false))
sng_pf_hi = protected_zeros(sng_f; levels = sng_qs .+ sng_δ, normalize = false,
                            periodic = (true, false))
sng_pf_lo = protected_zeros(sng_f; levels = max.(0.0, sng_qs .- sng_δ),
                            normalize = false, periodic = (true, false))
sng_pg = protected_zeros(sng_g; levels = sng_qs, normalize = false,
                         periodic = (true, false))
@assert all(sng_pf_hi.counts .<= sng_pg.counts .<= sng_pf_lo.counts)
sng_mlen = max(length(sng_pf.costs), length(sng_pg.costs))
sng_bf = [j <= length(sng_pf.costs) ? sng_pf.costs[j] : 0.0
          for j in 1:sng_mlen]
sng_bg = [j <= length(sng_pg.costs) ? sng_pg.costs[j] : 0.0
          for j in 1:sng_mlen]
sng_max_cost_shift = maximum(abs.(sng_bf .- sng_bg))
@assert sng_max_cost_shift <= sng_δ + 1e-10
println((base_zeros = sng_pf.total, pert_zeros = sng_pg.total,
         max_cost_shift = round(sng_max_cost_shift; digits = 4),
         delta = sng_δ, sandwich_ok = true))
##
# Act 5: Exact Gaussian winding variance on a circle and a temporal probe.
sng_ws = winding_statistics([-2, -1, 0, 2, 3], [0.1, 0.2, 0.3, 0.25, 0.15])
sng_ws3 = winding_statistics([-3, 0, 3], [0.25, 0.5, 0.25])
sng_rg(h) = exp(-h^2 / 2) * cis(0.65 * h)
sng_drg(h) = (-h + 0.65im) * sng_rg(h)
sng_T_probe = [1.0, 2.0, 4.0, 8.0]
sng_wp = winding_statistics(sng_rg, sng_drg, sng_T_probe;
                            spectral_variance = 1.0)
sng_T_tiny = 1e-4
sng_wp_tiny = winding_statistics(sng_rg, sng_drg, sng_T_tiny;
                                 spectral_variance = 1.0)
@assert abs(sng_ws.mean - 0.55) < 1e-14 &&
        abs(sng_ws.variance - 0.857359) < 1e-5
@assert sng_ws3.multiplicity == 3
@assert abs(sng_wp.variance[3] - 8.43816246) < 1e-6
@assert abs(sng_wp_tiny.variance / sng_T_tiny^2 -
            (log(1 / sng_T_tiny) + 1.5)) < 1e-4
println((circle_var = round(sng_ws.variance; digits = 5),
         mult3 = sng_ws3.multiplicity,
         probe_var4 = round(sng_wp.variance[3]; digits = 4),
         short_const = round(sng_wp_tiny.variance / sng_T_tiny^2 -
                             log(1 / sng_T_tiny); digits = 4)))
