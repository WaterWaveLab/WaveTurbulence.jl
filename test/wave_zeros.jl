# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "gaussian_complex_field and zero_density_gaussian" begin
    # Exact discrete-mode Gaussian zero density benchmarks (T16 Table 1).
    # Equilateral triad: (2, 0), (-1, ±√3) => C = 2 I, det C = 4, d = 2, ρ = 1/π.
    zeq = zero_density_gaussian([2.0, -1.0, -1.0], [0.0, sqrt(3), -sqrt(3)], [1/3, 1/3, 1/3])
    @test abs(zeq.density - inv(π)) < 1e-14 && abs(zeq.bandwidth - 2.0) < 1e-14

    # Dispersive MMT triad: (1, -1), (4, -2), (9, -3) with weights (0.5, 0.3, 0.2).
    zmmt = zero_density_gaussian([1.0, 4.0, 9.0], [-1.0, -2.0, -3.0], [0.5, 0.3, 0.2])
    @test abs(zmmt.density - 0.055132889542179205) < 1e-13
    @test abs(zmmt.dispersion_share - 1.0) < 1e-13 && abs(zmmt.broadening_share) < 1e-13

    # Carrier-shifted oblique triad: (6, 3), (8, 4), (7, 7) with weights (0.2, 0.35, 0.45) => det C = 1.5435.
    zobl = zero_density_gaussian([6.0, 8.0, 7.0], [3.0, 4.0, 7.0], [0.2, 0.35, 0.45])
    @test abs(zobl.density - sqrt(1.5435) / (2π)) < 1e-14

    # Dispersion-curvature + frequency-broadening variance split identity:
    # det C == Var(k) * (branch_residual + broadening_variance).
    ks = [1.0, 1.0, 2.0, 2.0, 4.0, 4.0]
    ωs = [-0.8, -1.2, -1.3, -1.6, -1.8, -2.3]
    ws = [0.15, 0.15, 0.2, 0.15, 0.2, 0.15]
    zmix = zero_density_gaussian(ks, ωs, ws)
    @test abs(zmix.bandwidth^2 - zmix.k_variance*(zmix.branch_residual + zmix.broadening_variance)) < 1e-13
    @test abs(zmix.dispersion_share + zmix.broadening_share - 1.0) < 1e-14
    @test 0 < zmix.dispersion_share < 1 && 0 < zmix.broadening_share < 1

    # 2D matrix spectrum interface matches discrete mode weights identically.
    k_ax = [1.0, 2.0, 4.0]
    ω_ax = [-2.0, -1.0, 0.5]
    S_mat = [0.1 0.2 0.05; 0.15 0.1 0.05; 0.05 0.2 0.1]
    zmat = zero_density_gaussian(k_ax, ω_ax, S_mat; area = 10.0)
    k_flat = [k_ax[i] for i in 1:3 for j in 1:3]
    ω_flat = [ω_ax[j] for i in 1:3 for j in 1:3]
    w_flat = [S_mat[i, j] for i in 1:3 for j in 1:3]
    zvec = zero_density_gaussian(k_flat, ω_flat, w_flat; area = 10.0)
    @test zmat.density ≈ zvec.density && zmat.expected_count ≈ 10.0 * zmat.density
    @test zmat.dispersion_share ≈ zvec.dispersion_share

    # Field-based zero_density_gaussian: carrier invariance and periodic-vs-guarded strip test.
    rng = StableRNG(303)
    ψ = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/2), 64, 64;
                               length = (16.0, 16.0), rng)
    zd1 = zero_density_gaussian(ψ; length = (16.0, 16.0), periodic = (true, true))
    xg = 16.0 .* (0:63) ./ 64
    yg = 16.0 .* (0:63) ./ 64
    # Shift by periodic lattice wavevectors so the shifted field stays strictly periodic and bandlimited.
    k_sh = 2 * (2π / 16.0)
    l_sh = -3 * (2π / 16.0)
    ψ_shift = [ψ[i, j] * cis(k_sh*xg[i] + l_sh*yg[j]) for i in 1:64, j in 1:64]
    zd2 = zero_density_gaussian(ψ_shift; length = (16.0, 16.0), periodic = (true, true))
    @test abs(zd1.density - zd2.density) / zd1.density < 1e-12
    @test abs(zd1.bandwidth - zd2.bandwidth) / zd1.bandwidth < 1e-12

    # Non-periodic time slice with a jump across the ends: guard > 0 recovers true interior density.
    ψ_cut = ψ[:, 1:40]
    zd_open = zero_density_gaussian(ψ_cut; dx = 0.25, dt = 0.25, periodic = (true, false), guard = 4)
    @test zd_open.density > 0 && abs(zd_open.density - zd1.density) / zd1.density < 0.25

    # Ensemble verification: mean detected zeros across 24 draws matches Gaussian prediction 1/(2π).
    L = 16.0
    counts = Int[]
    preds = Float64[]
    for trial in 1:24
        ψt = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/2), 64, 64;
                                    length = (L, L), rng = StableRNG(1000 + trial))
        push!(counts, phase_singularities(ψt; length = (L, L), periodic = (true, true)).count)
        push!(preds, zero_density_gaussian(ψt; length = (L, L), periodic = (true, true)).expected_count)
    end
    mean_c = sum(counts)/length(counts)
    se_c = sqrt(sum((c - mean_c)^2 for c in counts) / (length(counts)*(length(counts) - 1)))
    @test abs(mean_c - L*L/(2π)) < 4*se_c
    @test abs(mean_c - sum(preds)/length(preds)) < 4*se_c
end

@testset "zero_density_cutoff" begin
    # Deep-water unidirectional elevation n(k) ∝ k^{-5/2}, ω = √(g k): d* ~ (3/2) R^{1/4}.
    z_dw = zero_density_cutoff(2.5, 0.5; ratio = 1e10, sided = :positive)
    @test z_dw.regime === :ultraviolet_divergent
    @test abs(z_dw.scaling_exponent - 0.25) < 1e-14
    @test abs(z_dw.asymptotic_dimensionless / (1e10)^0.25 - 1.5) < 1e-12
    @test abs(z_dw.dimensionless_bandwidth / z_dw.asymptotic_dimensionless - 1.0) < 3e-3

    # MMT k^{-1} (γ = 1, α = 1/2): leading constants 1/√2 (both) and 1/√18 (positive),
    # with logarithmic subleading factor √(1 - 4/log R) for sided = :both.
    R = 1e8
    z_mmt_both = zero_density_cutoff(1.0, 0.5; ratio = R, sided = :both)
    z_mmt_pos = zero_density_cutoff(1.0, 0.5; ratio = R, sided = :positive)
    @test abs(z_mmt_both.asymptotic_dimensionless / (R^1.5 / log(R)) - inv(sqrt(2))) < 1e-12
    @test abs(z_mmt_pos.asymptotic_dimensionless / (R^1.5 / log(R)) - inv(sqrt(18))) < 1e-12
    @test abs(z_mmt_both.dimensionless_bandwidth / (z_mmt_both.asymptotic_dimensionless * sqrt(1 - 4/log(R))) - 1.0) < 1e-3

    # UV-convergent regime γ = 4 > 1 + 2*max(1, 0.5) = 3.
    z_conv = zero_density_cutoff(4.0, 0.5; ratio = 1e6, sided = :both)
    @test z_conv.regime === :ultraviolet_convergent && z_conv.scaling_exponent == 0.0
    @test abs(z_conv.dimensionless_bandwidth / z_conv.asymptotic_dimensionless - 1.0) < 1e-4

    # Logarithmic borderline γ = 3, α = 0.5.
    z_log = zero_density_cutoff(3.0, 0.5; ratio = 1e6, sided = :both)
    @test z_log.regime === :logarithmic_borderline && z_log.scaling_exponent == 0.0

    # Affine degeneracy α = 1, sided = :positive gives identically zero density.
    z_aff = zero_density_cutoff(2.0, 1.0; ratio = 100.0, sided = :positive)
    @test z_aff.regime === :affine_degenerate && z_aff.density == 0.0

    # Discrete integer lattice matches direct discrete zero_density_gaussian to machine precision.
    z_lat = zero_density_cutoff(2.5, 0.5; ratio = 20.0, k0 = 2.0, c = 3.0, sided = :positive,
                                lattice = true, n0 = 2)
    ns = 2:40
    ks = [2.0 * (n / 2.0) for n in ns]
    ωs = [3.0 * sqrt(k) for k in ks]
    ws = [Float64(n)^(-2.5) for n in ns]
    z_dir = zero_density_gaussian(ks, ωs, ws)
    @test abs(z_lat.density - z_dir.density) < 1e-14
end

@testset "gaussian_charge_correlation and singularity_correlations" begin
    # Exact Berry–Dennis (2000) isotropic Gaussian f(s) = exp(-s^2/2).
    f(s) = exp(-s^2/2)
    df(s) = -s*exp(-s^2/2)
    d2f(s) = (s^2 - 1)*exp(-s^2/2)
    radii = [0.5, 1.0, 2.0, 3.0, 5.0]
    gc = gaussian_charge_correlation(f, df, d2f, radii)
    @test abs(gc.density - inv(2π)) < 1e-15
    @test gc.screening_integral ≈ [(r^2 / expm1(r^2) - 1) / (2π) for r in radii]
    @test abs(gc.screening_ratio[end] - 1.0) < 1e-8

    # Exact match between isotropic Berry–Dennis and general 4×4 anisotropic Schur-complement formula,
    # including nonzero complex carrier rotation exp(i (m1 hx + m2 hy)).
    m1, m2 = 1.7, -0.9
    r_an(h) = exp(-(h[1]^2 + h[2]^2)/2) * cis(m1*h[1] + m2*h[2])
    dr_an(h) = ((-h[1] + im*m1)*r_an(h), (-h[2] + im*m2)*r_an(h))
    d2r_an(h) = [((-h[1] + im*m1)^2 - 1)*r_an(h)          (-h[1] + im*m1)*(-h[2] + im*m2)*r_an(h);
                 (-h[1] + im*m1)*(-h[2] + im*m2)*r_an(h)   ((-h[2] + im*m2)^2 - 1)*r_an(h)]
    shifts = [(r*cos(0.4*i), r*sin(0.4*i)) for (i, r) in enumerate(radii)]
    gc_an = gaussian_charge_correlation(r_an, dr_an, d2r_an, shifts)
    @test abs(gc_an.density - gc.density) < 1e-14
    @test maximum(abs.(gc_an.G .- gc.G)) < 1e-14

    # Anisotropic scaling invariance check: r(hx, hy) = exp(-(a hx^2 + b hy^2)/2).
    a_sc, b_sc = 4.0, 1.0
    r_el(h) = exp(-(a_sc*h[1]^2 + b_sc*h[2]^2)/2)
    dr_el(h) = (-a_sc*h[1]*r_el(h), -b_sc*h[2]*r_el(h))
    d2r_el(h) = [(a_sc^2*h[1]^2 - a_sc)*r_el(h)  a_sc*b_sc*h[1]*h[2]*r_el(h);
                 a_sc*b_sc*h[1]*h[2]*r_el(h)     (b_sc^2*h[2]^2 - b_sc)*r_el(h)]
    # Rescaled shift (1/√a, 0) has s = 1 in whitened coordinates and Jacobian factor √(a b) = 2:
    # G_el(h) = (a b) G_iso(√(a hx^2 + b hy^2)).
    gc_el = gaussian_charge_correlation(r_el, dr_el, d2r_el, [(0.5, 0.0), (0.0, 1.0), (1.0, 0.0)])
    @test abs(gc_el.density - 2/(2π)) < 1e-14
    @test abs(gc_el.G[1] - 4*gc.G[2]) < 1e-13
    @test abs(gc_el.G[2] - 4*gc.G[2]) < 1e-13
    @test abs(gc_el.G[3] - 4*gc.G[3]) < 1e-13

    # Empirical singularity_correlations: deterministic exact pair test.
    cat_det = (; x = [0.0, 1.0, 4.0, 5.0], y = [0.0, 0.0, 0.0, 0.0],
                 charge = [1, -1, 1, -1], area = 100.0)
    sc_det = singularity_correlations(cat_det, [1.5, 3.5, 6.0];
                                      periodic = false, lengths = (10.0, 10.0),
                                      window_sizes = [2.5, 5.0])
    # Ordered pairs within r = 1.5: (1,2),(2,1),(3,4),(4,3) => sum q_i q_j = -4 => -4/100 = -0.04.
    @test abs(sc_det.screening_integral[1] + 0.04) < 1e-14
    @test sc_det.opposite_neighbour_fraction == 1.0
    @test sc_det.median_nn_distance == 1.0
    @test length(sc_det.window_variance) == 2

    # Empirical ensemble screening on Gaussian torus approaches -ρ = -1/(2π).
    scr3 = Float64[]
    opp_fr = Float64[]
    for trial in 1:16
        ψt = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/2), 64, 64;
                                    length = (16.0, 16.0), rng = StableRNG(2000 + trial))
        st = phase_singularities(ψt; length = (16.0, 16.0), periodic = (true, true))
        sct = singularity_correlations(st, [1.0, 2.0, 3.0];
                                       periodic = (true, true), lengths = (16.0, 16.0))
        push!(scr3, sct.screening_integral[3])
        push!(opp_fr, sct.opposite_neighbour_fraction)
    end
    @test abs(sum(scr3)/length(scr3) - (-0.158978)) < 0.025
    @test sum(opp_fr)/length(opp_fr) > 0.85
end

@testset "local_spectral_decomposition" begin
    # Exact algebraic three-term identity and nonnegativity of carrier_spread and shape_mixing.
    rng = StableRNG(404)
    ψ = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/2), 64, 64;
                               length = (16.0, 16.0), rng)
    d = local_spectral_decomposition(ψ; tiles = (4, 4), length = (16.0, 16.0), periodic = (true, true))
    @test abs((d.global_bandwidth - d.area_bandwidth) -
              (d.carrier_spread + d.shape_mixing + d.power_bandwidth_cov)) < 1e-13
    @test d.carrier_spread >= -1e-14 && d.shape_mixing >= -1e-14

    # Reversal example (T17 Section 3): hot narrow patch (w_+ = 1+h, C_+ = (1-h) I) beside
    # cold wide patch (w_- = 1-h, C_- = (1+h) I) gives power_bandwidth_cov < 0 and local_density > global_density.
    n = 128
    L = 32.0
    h = 0.25
    g_hot = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/(2*(1 - h))), n, n;
                                   length = (L, L), rng = StableRNG(501))
    g_cold = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/(2*(1 + h))), n, n;
                                    length = (L, L), rng = StableRNG(502))
    g_hot .*= sqrt(1 + h) / sqrt(sum(abs2, g_hot)/length(g_hot))
    g_cold .*= sqrt(1 - h) / sqrt(sum(abs2, g_cold)/length(g_cold))
    ψ_rev = hcat(g_hot[:, 1:64], g_cold[:, 65:128])
    d_rev = local_spectral_decomposition(ψ_rev; tiles = (1, 2), dx = L/n, dy = L/n,
                                         periodic = (true, false), guard = 0)
    @test d_rev.power_bandwidth_cov < 0
    @test d_rev.local_density > d_rev.global_density
    @test abs((d_rev.global_bandwidth - d_rev.area_bandwidth) -
              (d_rev.carrier_spread + d_rev.shape_mixing + d_rev.power_bandwidth_cov)) < 1e-13
end

@testset "euler_characteristic_curve and fourth_order_topology" begin
    # Three-wave torus: at Q = 0.05 (below pass 0.4), two dark discs => χ = -2;
    # at Q = 2.0 (bright peak near 2.4), one bright island => β₀ = 1, χ = +1.
    u = 2π .* (0:63) ./ 64
    ψ3 = [1.0 + 0.8*cis(ui) + 0.6*cis(vi) for ui in u, vi in u]
    ec3 = euler_characteristic_curve(ψ3, [0.05, 0.5, 2.0]; periodic = (true, true))
    @test ec3.euler[1] == -2.0 && ec3.betti0[end] == 1 && ec3.euler[end] == 1.0

    # Open rectangle with one interior zero: boundary-corrected χ at tiny Q equals -1.
    xg = range(-1.0, 1.0; length = 41)
    ψ_rect = [complex(xi, yi) for xi in xg, yi in xg]
    ec_r = euler_characteristic_curve(ψ_rect, [0.05]; dx = 0.05, dy = 0.05,
                                      periodic = false, normalize = false)
    @test ec_r.euler[1] == -1.0

    # Exact noncentral-χ² coherent-offset Euler density (Taylor 2006 / T17 Eq. 12):
    # at Q = 0, e_h(0) = -ρ_G * exp(-h^2/2).
    ψg = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/2), 64, 64;
                                length = (16.0, 16.0), rng = StableRNG(601))
    h_off = 0.9
    ec_off = euler_characteristic_curve(ψg, [0.0, 1.0, 2.0]; length = (16.0, 16.0),
                                        periodic = (true, true), offset = h_off)
    @test abs(ec_off.gaussian_density[1] / (-(ec_off.bandwidth/(2π))) - exp(-h_off^2/2)) < 1e-14

    # Fourth-order non-Gaussian topology: exact machine-precision -e_4(0)/ρ_G == zero_ratio.
    fo = fourth_order_topology(ψg; levels = [0.0, 1.0, 2.0, 3.0],
                               length = (16.0, 16.0), periodic = (true, true))
    @test abs(-fo.euler_density[1]/fo.gaussian_density - fo.zero_ratio) < 1e-13

    # Radial modulation (1 + h |G|²) G (T17 Section 5): raises flatness by ~16 h while keeping zeros fixed!
    # The fourth-order formula cancels intensity_term against mixed/gradient/jacobian terms to O(h^2).
    # Average over 16 independent Gaussian draws so Monte Carlo noise is tiny.
    h_rad = 0.02
    s_g = sqrt(sum(abs2, ψg) / (2 * length(ψg)))
    G_unit = ψg ./ s_g
    ψ_rad = (1.0 .+ h_rad .* abs2.(G_unit)) .* G_unit
    fo_g = fourth_order_topology(G_unit; levels = [0.0, 2.0], length = (16.0, 16.0), periodic = (true, true))
    fo_r = fourth_order_topology(ψ_rad; levels = [0.0, 2.0], length = (16.0, 16.0), periodic = (true, true))
    @test fo_r.flatness > fo_g.flatness + 0.15
    @test fo_r.intensity_term > fo_g.intensity_term + 0.08
    # While intensity_term rises substantially, the full 4-term zero_ratio stays close to the unperturbed ratio!
    @test abs(fo_r.zero_ratio - fo_g.zero_ratio) < 0.25 * abs(fo_r.intensity_term - fo_g.intensity_term)
    @test abs(-fo_r.euler_density[1]/fo_r.gaussian_density - fo_r.zero_ratio) < 1e-13
end

@testset "wave_zeros numerical edge cases" begin
    # Asymptotic I_0, I_1 sign and precision at x = 26 and noncentral Euler curve without NaN.
    i0_26, i1_26 = WT.bessel_i0_i1_scaled(26.0)
    @test abs(i0_26 - 0.07862365204001373) < 1e-14
    @test abs(i1_26 - 0.07709652456966624) < 1e-14

    ψ_e = [1.0 + 0.8 * cis(2π * i / 16) + 0.6 * cis(2π * j / 16) for i in 0:15, j in 0:15]
    ec_t = euler_characteristic_curve(ψ_e, [0.0, 1.0, 1e200]; periodic = (true, true), offset = 1.5)
    ec_o = euler_characteristic_curve(ψ_e, [0.0, 1.0, 1e200]; periodic = false, offset = 1.5)
    ec_h = euler_characteristic_curve(ψ_e, [1.0]; periodic = (true, true), offset = 1e200)
    @test all(isfinite, ec_t.gaussian_full) && ec_t.gaussian_density[3] == 0.0
    @test all(isfinite, ec_o.gaussian_full) && ec_h.gaussian_density[1] == 0.0
    ec_u1 = euler_characteristic_curve(ψ_e, [1.0]; periodic = (true, true), normalize = false)
    ec_u2 = euler_characteristic_curve(2.0 .* ψ_e, [2.0]; periodic = (true, true), normalize = false)
    @test abs(ec_u1.gaussian_bulk[1] - ec_u2.gaussian_bulk[1]) < 1e-14

    # Extreme Q, tiny disc_radius, and extreme field amplitude scaling 1e±170.
    fo_ex = fourth_order_topology(ψ_e; levels = [0.0, 1.0, 1e200], periodic = (true, true), disc_radius = 1e-200)
    @test fo_ex.euler_density[3] == 0.0 && isfinite(fo_ex.rice_density_factor)
    fo_hi = fourth_order_topology(1e165 .* ψ_e; levels = [0.0, 1.0], periodic = (true, true))
    fo_lo = fourth_order_topology(1e-170 .* ψ_e; levels = [0.0, 1.0], periodic = (true, true))
    @test abs(fo_hi.zero_ratio - fo_ex.zero_ratio) < 1e-12 && abs(fo_lo.zero_ratio - fo_ex.zero_ratio) < 1e-12

    # Tiny-separation charge correlation G(1e-6) avoids cancellation in both isotropic and anisotropic paths.
    gc_i = gaussian_charge_correlation(s -> exp(-s^2 / 2), s -> -s * exp(-s^2 / 2), s -> (s^2 - 1) * exp(-s^2 / 2), [1e-6])
    r_a(h) = exp(-(h[1]^2 + h[2]^2) / 2); dr_a(h) = (-h[1] * r_a(h), -h[2] * r_a(h))
    d2r_a(h) = [(h[1]^2 - 1) * r_a(h) h[1] * h[2] * r_a(h); h[1] * h[2] * r_a(h) (h[2]^2 - 1) * r_a(h)]
    gc_a = gaussian_charge_correlation(r_a, dr_a, d2r_a, [(1e-6, 0.0)])
    @test abs(gc_i.G[1] + inv(4π^2)) < 1e-4 && abs(gc_a.G[1] + inv(4π^2)) < 1e-4

    # Degenerate field split, near-collinear det C, 1e308 weights, narrow cutoff, and BigFloat lattice floor.
    zd_deg = zero_density_gaussian(repeat(ComplexF64[1, 2, 3], 1, 8); periodic = (true, false))
    @test zd_deg.bandwidth == 0.0 && zd_deg.branch_residual == 0.0 && zd_deg.broadening_variance == 0.0
    zd_col = zero_density_gaussian([0.0, 1.0, 2.0], [0.0, 1.0, 2.0 + 1e-8], [1.0, 1.0, 1.0])
    @test abs(zd_col.bandwidth - 1.924500897298752e-9) / 1.924500897298752e-9 < 1e-6
    zd_w = zero_density_gaussian([2.0, -1.0, -1.0], [0.0, sqrt(3), -sqrt(3)], [1e308, 1e308, 1e308])
    @test abs(zd_w.density - inv(π)) < 1e-14
    zc_nar = zero_density_cutoff(2.5, 0.5; ratio = 1.0001, sided = :positive)
    @test abs(zc_nar.dimensionless_bandwidth - 2.68937e-15) / 2.68937e-15 < 1e-4
    zc_lat = zero_density_cutoff(BigFloat(2.5), BigFloat(0.5); ratio = prevfloat(BigFloat(3)),
                                 sided = :positive, lattice = true, n0 = 1)
    @test iszero(zc_lat.bandwidth)
end
