# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "analytic_field" begin
    x = 2π .* (0:31) ./ 32
    t = 0.0:0.1:3.1
    η = [cos(3xi - 2ti) + 0.5*cos(5xi - 4ti + 0.4) for xi in x, ti in t]
    ψ = analytic_field(η; dim = 1)
    exact = [cis(3xi - 2ti) + 0.5*cis(5xi - 4ti + 0.4) for xi in x, ti in t]
    @test real.(ψ) == η
    @test maximum(abs.(ψ .- exact)) < 1e-13

    # Temporal Hilbert transform along dim = 2 preserves real part and lifts positive-frequency cosines.
    tt = 2π .* (0:63) ./ 64
    ηt = [cos(4ti + 0.2*j) for j in 1:5, ti in tt]
    ψt = analytic_field(ηt; dim = 2)
    @test real.(ψt) == ηt
    @test maximum(abs.(ψt .- [cis(4ti + 0.2*j) for j in 1:5, ti in tt])) < 1e-13

    # Constant (DC) and even Nyquist modes have zero quadrature.
    dc = fill(3.5, 8, 4)
    @test analytic_field(dc; dim = 1) == complex.(dc, 0.0)
    nyq = [(-1.0)^i for i in 0:7, j in 1:4]
    @test maximum(abs.(imag.(analytic_field(nyq; dim = 1)))) < 1e-15

    # Extreme scales avoid overflow and underflow.
    for scale in (1e150, 1e-150)
        ψs = analytic_field(scale .* η; dim = 1)
        @test maximum(abs.(ψs .- scale .* exact)) / scale < 1e-12
    end
end

@testset "phase_singularities" begin
    # Exact simple zero on a grid vertex (symbolic perturbation assigns it once with no double counting).
    xg = range(-1.0, 1.0; length = 21)
    yg = range(-1.0, 1.0; length = 21)
    for m in (:bilinear, :triangulation, :plaquette)
        sp = phase_singularities([complex(xi, yi) for xi in xg, yi in yg];
                                 dx = 0.1, dy = 0.1, periodic = false, method = m)
        @test sp.count == 1 && sp.positive == 1 && sp.negative == 0 && sp.charge == [1]
        @test abs(sp.x[1] - 1.0) < 1e-12 && abs(sp.y[1] - 1.0) < 1e-12
        @test abs(sp.jacobian[1] - 1.0) < 1e-12

        sm = phase_singularities([complex(xi, -yi) for xi in xg, yi in yg];
                                 dx = 0.1, dy = 0.1, periodic = false, method = m)
        @test sm.count == 1 && sm.charge == [-1] && abs(sm.jacobian[1] + 1.0) < 1e-12
    end

    # Off-grid exact location for a linear field ψ = (x - 0.37) + i (y - 0.62).
    xoff = collect(0.0:0.2:1.0)
    yoff = collect(0.0:0.2:1.0)
    ψoff = [complex(xi - 0.37, yi - 0.62) for xi in xoff, yi in yoff]
    soff = phase_singularities(ψoff; dx = 0.2, dy = 0.2, periodic = false)
    @test soff.count == 1 && soff.charge == [1]
    @test abs(soff.x[1] - 0.37) < 1e-14 && abs(soff.y[1] - 0.62) < 1e-14

    # Exact sub-cell opposite-charge dipole inside ONE coarse cell [0, 1]^2:
    # f(u, v) = ((u - 0.5)*(v - 0.5) + 0.04) + i*((u - 0.5) + (v - 0.5))
    # has exact roots at (0.3, 0.7) (q = +1, J = +0.4) and (0.7, 0.3) (q = -1, J = -0.4),
    # while the 4-corner plaquette winding is zero.
    f_dip(u, v) = complex((u - 0.5)*(v - 0.5) + 0.04, (u - 0.5) + (v - 0.5))
    cell_dip = [f_dip(u, v) for u in (0.0, 1.0), v in (0.0, 1.0)]
    s_plaq = phase_singularities(cell_dip; dx = 1.0, dy = 1.0, periodic = false, method = :plaquette)
    s_bil = phase_singularities(cell_dip; dx = 1.0, dy = 1.0, periodic = false, method = :bilinear)
    @test s_plaq.count == 0
    @test s_bil.count == 2 && s_bil.net_charge == 0
    ord = sortperm(s_bil.x)
    @test abs(s_bil.x[ord[1]] - 0.3) < 1e-14 && abs(s_bil.y[ord[1]] - 0.7) < 1e-14
    @test s_bil.charge[ord[1]] == 1 && abs(s_bil.jacobian[ord[1]] - 0.4) < 1e-14
    @test abs(s_bil.x[ord[2]] - 0.7) < 1e-14 && abs(s_bil.y[ord[2]] - 0.3) < 1e-14
    @test s_bil.charge[ord[2]] == -1 && abs(s_bil.jacobian[ord[2]] + 0.4) < 1e-14

    # Three dispersive plane waves k = (1, 4, 9), ω = √k = (1, 2, 3) => |Δ| = 2, 4 exact zeros on [0, 2π)^2.
    x3 = 2π .* (0:255) ./ 256
    t3 = 2π .* (0:127) ./ 128
    ψ3 = [cis(xi - ti) + cis(4xi - 2ti) + cis(9xi - 3ti) for xi in x3, ti in t3]
    s3 = phase_singularities(ψ3; length = (2π, 2π), periodic = (true, true))
    @test s3.count == 4 && s3.positive == 2 && s3.negative == 2 && s3.net_charge == 0
    @test s3.density ≈ 1 / π^2

    # Pathwise invariance of zeros and charges under positive modulation g(x, t) and unit phase e^{i φ}.
    g_mod = [1.5 + 0.7*cos(xi) + 0.3*sin(2ti) for xi in x3, ti in t3]
    φ_mod = [cis(0.8*sin(xi - 2ti) + 2xi) for xi in x3, ti in t3]
    s3_amp = phase_singularities(g_mod .* ψ3; length = (2π, 2π), periodic = (true, true), method = :triangulation)
    s3_ph = phase_singularities(φ_mod .* ψ3; length = (2π, 2π), periodic = (true, true), method = :triangulation)
    s3_tri = phase_singularities(ψ3; length = (2π, 2π), periodic = (true, true), method = :triangulation)
    @test s3_amp.count == s3_tri.count == 4 && s3_amp.charge == s3_tri.charge
    @test s3_ph.count == 4 && s3_ph.net_charge == 0

    # Nondispersive affine branch ω = 2 k + 1 with generic phases (periodic on [0, 2π)^2) has zero singularities.
    ψ_aff = [cis(2xi - 5ti) + 0.7*cis(4xi - 9ti + 0.3) + 0.5*cis(6xi - 13ti + 1.1) for xi in x3, ti in t3]
    @test phase_singularities(ψ_aff; length = (2π, 2π), periodic = (true, true)).count == 0

    # Peregrine breather (Peregrine 1983) has two opposite flanking zeros at (±√3/2, 0).
    xp = range(-2.5, 2.5; length = 201)
    tp = range(-1.5, 1.5; length = 121)
    ψ_per = [(1.0 - 4.0*(1.0 + 2im*ti)/(1.0 + 4*xi^2 + 4*ti^2)) * cis(ti) for xi in xp, ti in tp]
    s_per = phase_singularities(ψ_per; dx = step(xp), dt = step(tp), periodic = false)
    @test s_per.count == 2 && s_per.net_charge == 0
    x_per = sort(s_per.x .- 2.5)
    @test abs(x_per[1] + sqrt(3)/2) < 1e-3 && abs(x_per[2] - sqrt(3)/2) < 1e-3
    @test all(y -> abs(y - 1.5) < 1e-3, s_per.y)
end

@testset "track_singularities" begin
    # Translating vortex-antivortex lattice across a periodic torus boundary with known velocity (vx, vy).
    nx = 48
    xg = 2π .* (0:nx-1) ./ nx
    vx_true, vy_true, dt = 0.6, -0.4, 0.2
    nt = 12
    f_move = [cis((x - vx_true*k*dt)) + 0.8*cis((y - vy_true*k*dt)) + 0.8*cis(-(x - vx_true*k*dt) - (y - vy_true*k*dt))
              for x in xg, y in xg, k in 0:nt-1]
    tr = track_singularities(f_move; length = (2π, 2π), dt, periodic = (true, true))
    @test tr.charge_conserved && all(==(0), tr.net_charge)
    @test isempty(tr.creations) && isempty(tr.annihilations)
    @test all(t -> length(t.frames) == nt, tr.tracks)
    @test abs(tr.mean_speed - hypot(vx_true, vy_true)) < 2e-2
    @test all(t -> all(v -> abs(v - vx_true) < 3e-2, t.vx), tr.tracks)
    @test all(t -> all(v -> abs(v - vy_true) < 3e-2, t.vy), tr.tracks)

    # Periodic-torus pair annihilation and creation: 2 -> 0 -> 2.
    # ψ(x, y, t) = (1 - cos(x) + 0.5*(1 - cos(y)) - a(t)) + i*sin(y)
    # has exactly two opposite zeros at y = 0, cos(x) = 1 - a for 0 < a < 0.8, and zero for a < 0.
    a_seq = [0.6, 0.4, 0.2, 0.05, -0.2, -0.3, -0.2, 0.05, 0.2, 0.4, 0.6]
    xg2 = 2π .* (0:63) ./ 64
    f_ann = [complex(1.0 - cos(x) + 0.5*(1.0 - cos(y)) - a, sin(y))
             for x in xg2, y in xg2, a in a_seq]
    tr2 = track_singularities(f_ann; length = (2π, 2π), dt = 0.5, periodic = (true, true))
    @test tr2.charge_conserved && all(==(0), tr2.net_charge)
    @test tr2.counts == [2, 2, 2, 2, 0, 0, 0, 2, 2, 2, 2]
    @test length(tr2.annihilations) == 1 && length(tr2.creations) == 1
    @test tr2.annihilations[1].frame == 4 && tr2.creations[1].frame == 8
    @test count(t -> t.died_by === :annihilation, tr2.tracks) == 2
    @test count(t -> t.born_by === :creation, tr2.tracks) == 2
end

@testset "winding_number and winding_statistics" begin
    x = 2π .* (0:63) ./ 64
    for k in (-5, -1, 0, 1, 4)
        w = winding_number(cis.(k .* x); periodic = true)
        @test w.winding == k && abs(w.turns - k) < 1e-13
    end
    # Open probe path accumulating 3.25 turns.
    t_probe = range(0.0, 6.5π; length = 200)
    wp_open = winding_number(cis.(t_probe); periodic = false)
    @test abs(wp_open.winding - 3.25) < 1e-12
    @test abs((wp_open.unwrapped_phase[end] - wp_open.unwrapped_phase[1]) - 6.5π) < 1e-12

    # Exact crest conservation law W(t_2) - W(t_1) = -∑ q_z on every time step of a random complex wave.
    rng = StableRNG(2026)
    ψ_rand = gaussian_complex_field((k, ω) -> exp(-(k^2)/8 - (ω + sqrt(abs(k)))^2/2), 64, 48;
                                    length = 2π, dt = 0.08, rng)
    w_ts = winding_number(ψ_rand; periodic = true)
    s_ts = phase_singularities(ψ_rand; length = 2π, dt = 0.08, periodic = (true, false), method = :triangulation)
    @test w_ts.net_change == -s_ts.net_charge
    # Check step-by-step exact balance on every single time step!
    for j in 1:size(ψ_rand, 2)-1
        q_step = sum(s_ts.charge[i] for i in eachindex(s_ts.charge) if s_ts.cell_y[i] == j; init = 0)
        @test w_ts.jumps[j] == -q_step
    end

    # Exact Buckley–Feldheim (2017) spatial winding statistics (T16 Table 1 benchmark).
    ws = winding_statistics([-2, -1, 0, 2, 3], [0.1, 0.2, 0.3, 0.25, 0.15])
    @test abs(ws.mean - 0.55) < 1e-14
    @test abs(ws.variance - 0.8573589) < 1e-5
    @test ws.multiplicity == 1

    # Lattice multiplicity g = 3 and singleton mode.
    ws3 = winding_statistics([-3, 0, 3], [0.25, 0.5, 0.25])
    @test ws3.multiplicity == 3 && abs(ws3.mean) < 1e-14 && ws3.variance > 0
    ws1 = winding_statistics([7], [1.0])
    @test ws1.mean == 7.0 && ws1.variance == 0.0 && ws1.multiplicity == 0

    # Exact probe variance benchmark (Gaussian covariance with carrier 0.65, verified to 50 digits).
    r_g(h) = exp(-h^2/2) * cis(0.65*h)
    dr_g(h) = (-h + 0.65im) * r_g(h)
    wp = winding_statistics(r_g, dr_g, [4.0, 8.0]; spectral_variance = 1.0)
    @test abs(wp.mean[1] - 2.6) < 1e-12 && abs(wp.mean[2] - 5.2) < 1e-12
    @test abs(wp.variance[1] - 8.43816246176719) < 1e-9
    @test abs(wp.variance[2] - 17.6987919537288) < 1e-9

    # Corrected short-time asymptotics (Buckley–Feldheim Remark 1.4): Var Δ(T) = s² T² (log(1/T) + 3/2) + o(T²).
    T_small = 1e-4
    wp_s = winding_statistics(r_g, dr_g, T_small; spectral_variance = 1.0)
    @test abs(wp_s.variance / T_small^2 - (log(1 / T_small) + 1.5)) < 1e-4

    # Discrete-frequency probe matches continuous callable r(h) identically.
    freqs = [-1.0, 0.5, 2.0]
    pw = [0.2, 0.5, 0.3]
    r_d(h) = sum(pw[j]*cis(freqs[j]*h) for j in 1:3)
    dr_d(h) = sum(im*freqs[j]*pw[j]*cis(freqs[j]*h) for j in 1:3)
    w_disc = winding_statistics(freqs, pw, [1.5, 3.0])
    w_cont = winding_statistics(r_d, dr_d, [1.5, 3.0]; carrier = w_disc.carrier,
                                spectral_variance = w_disc.spectral_variance)
    @test w_disc.mean ≈ w_cont.mean && w_disc.variance ≈ w_cont.variance
end

@testset "charged_persistence and protected_zeros" begin
    # Exact three-wave charged landscape (M2 Proposition prop:threewave):
    # a = 1, b = 0.8, c = 0.6 => s = 1, pass height Y = b + c - a = 0.4.
    n = 64
    u = 2π .* (0:n-1) ./ n
    ψ3 = [1.0 + 0.8*cis(ui) + 0.6*cis(vi) for ui in u, vi in u]
    cp = charged_persistence(ψ3; periodic = (true, true), levels = [0.2, 0.35, 0.45, 0.8])
    @test cp.count == 2 && sum(cp.charge) == 0
    @test all(cp.certain) && all(isinf, cp.boundary_level)
    @test all(q -> abs(q - 0.4) < 2e-3, cp.screening_level)
    @test cp.neutral_fraction[1] == 0.0 && cp.neutral_fraction[2] == 0.0
    @test cp.neutral_fraction[3] == 1.0 && cp.neutral_fraction[4] == 1.0
    pz3 = protected_zeros(cp; levels = [0.0, 0.3, 0.5])
    @test pz3.total == 2 && pz3.counts == [2, 2, 0]
    @test all(c -> abs(c - 0.4) < 2e-3, pz3.costs)

    # Triangle inequality violated (a = 1.5 > 0.8 + 0.6) => zero singularities.
    ψ_no = [1.5 + 0.8*cis(ui) + 0.6*cis(vi) for ui in u, vi in u]
    cp_no = charged_persistence(ψ_no; periodic = (true, true))
    @test cp_no.count == 0 && isempty(cp_no.costs)

    # Exact synthetic protection example (M2/grid.jl) for a = 0.25, 1.0, 2.0.
    for a in (0.25, 1.0, 2.0)
        f = [complex(x, t) for x in (1.0, 0.5, -1.0, -0.5), t in (-a, a)]
        pz = protected_zeros(f; normalize = false)
        @test pz.costs == fill(min(a, 1.0), 2)
        @test protected_zeros(im .* f; normalize = false).costs == pz.costs
        @test protected_zeros(circshift(f, (2, 0)); normalize = false).costs == pz.costs
        @test isempty(protected_zeros(f .+ 2.0; normalize = false).costs)
    end

    # Unit-modulus phase factor e^{i φ(x, t)} leaves the entire charged landscape invariant.
    φ = [cis(0.5*sin(ui) + 0.7*cos(vi)) for ui in u, vi in u]
    cp_rot = charged_persistence(φ .* ψ3; periodic = (true, true))
    @test cp_rot.count == cp.count
    @test maximum(abs.(cp_rot.costs .- cp.costs)) < 3e-3

    # Exact Lipschitz stability theorem: R_f(Q + δ) ⩽ R_g(Q) ⩽ R_f(Q - δ) for ||g - f||_∞ ⩽ δ.
    rng = StableRNG(77)
    ψ_base = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2)/2), 48, 36;
                                    length = (10.0, 7.5), rng)
    s_base = sqrt(sum(abs2, ψ_base) / (2 * length(ψ_base)))
    f_norm = ψ_base ./ s_base
    δ = 0.08
    pert = complex.(randn(rng, 48, 36), randn(rng, 48, 36))
    pert .*= (0.95 * δ) / maximum(abs, pert)
    g_norm = f_norm .+ pert
    @assert maximum(abs.(g_norm .- f_norm)) <= δ

    qs = collect(0.15:0.1:0.95)
    pf = protected_zeros(f_norm; levels = qs, normalize = false, periodic = (true, false))
    pf_hi = protected_zeros(f_norm; levels = qs .+ δ, normalize = false, periodic = (true, false))
    pf_lo = protected_zeros(f_norm; levels = qs .- δ, normalize = false, periodic = (true, false))
    pg = protected_zeros(g_norm; levels = qs, normalize = false, periodic = (true, false))
    @test all(pf_hi.counts .<= pg.counts .<= pf_lo.counts)
    # Ordered cost stability |b_j(f) - b_j(g)| <= δ (padding shorter vector with 0).
    m_len = max(length(pf.costs), length(pg.costs))
    bf = [j <= length(pf.costs) ? pf.costs[j] : 0.0 for j in 1:m_len]
    bg = [j <= length(pg.costs) ? pg.costs[j] : 0.0 for j in 1:m_len]
    @test maximum(abs.(bf .- bg)) <= δ + 1e-10
end

@testset "singularities numerical edge cases" begin
    # Bilinear shared-edge zero plus interior zero on u = (-1, 0, 1), v = (0, 1): exactly 2 roots.
    F_edge = [complex(u + v - 0.75, u * (v - 0.25)) for u in (-1.0, 0.0, 1.0), v in (0.0, 1.0)]
    s_edge = phase_singularities(F_edge; dx = 1.0, dy = 1.0, periodic = false, method = :bilinear)
    @test s_edge.count == 2 && sort(round.(s_edge.x; digits = 6)) == [1.0, 1.5]

    # Float32 tight sub-cell opposite-charge dipole is preserved without over-deduplication.
    F_f32 = [complex(u + v - 1f0, (u - 0.499f0) * (v - 0.499f0)) for u in (0f0, 1f0), v in (0f0, 1f0)]
    s_f32 = phase_singularities(F_f32; dx = 1f0, dy = 1f0, periodic = false, method = :bilinear)
    @test s_f32.count == 2 && s_f32.net_charge == 0

    # Zero sitting directly on an open boundary edge records boundary_level == 0.
    F_bdry = [complex(x, y - 0.5) for x in (0.0, 1.0), y in (0.0, 1.0)]
    cp_bdry = charged_persistence(F_bdry; periodic = false, normalize = false)
    @test cp_bdry.count == 1 && cp_bdry.boundary_level[1] == 0.0

    # Unscaled tiny-amplitude field keeps distinct raw cost 1e-15 under default tolerance.
    F_tiny = [1e-15 * complex(x, y) for x in (-1.0, 0.0, 1.0), y in (-1.0, 0.0, 1.0)]
    cp_tiny = charged_persistence(F_tiny; periodic = false, normalize = false)
    @test abs(cp_tiny.costs[1] - 1e-15) < 1e-26

    # Underflow-safe point matching at 1e-200 rejects pairs beyond cutoff.
    @test isempty(WT.match_points([0.0], [0.0], [3e-200], [0.0], 1.0, 1.0, false, false, 1e-200))

    # Float32 large-variance and shifted-offset integer winding statistics.
    ws_bigk = winding_statistics([-1024, 0, 1024], Float32[1, 4, 1])
    @test abs(ws_bigk.variance - 192417.281f0) / 192417.281f0 < 1e-4
    wp_bigk = winding_statistics(Float32[-1024, 0, 1024], Float32[1, 4, 1], Float32(2π / 1024))
    @test abs(wp_bigk.variance - 7.24442f0) / 7.24442f0 < 1e-4
    ws_sh = winding_statistics([2^24, 2^24 + 1], Float32[1, 1])
    @test abs(ws_sh.variance - 0.25f0) < 1e-5

    # Cancellation-free dilogarithm endpoint at T = 1e-10 and multi-scale long horizon T = 1e4.
    wp_tiny = winding_statistics([-1.0, 1.0], [0.5, 0.5], 1e-10)
    @test abs(wp_tiny.variance - 2.45258509e-19) / 2.45258509e-19 < 1e-6
    wp_long = winding_statistics(h -> exp(-h^2 / 2), h -> -h * exp(-h^2 / 2), 1e4; spectral_variance = 1.0)
    @test abs(wp_long.variance - 23150.75127) / 23150.75127 < 1e-5
    @test_throws ArgumentError winding_statistics(h -> h == 0 ? 1.0 : NaN, h -> 0.0, 1.0; spectral_variance = 1.0)

    # Exact integer periodic winding in Float32 over 40,000 steps.
    w_long = winding_number(repeat(ComplexF32[1, im, -1, -im], 10_000); periodic = true)
    @test w_long.winding == 10_000
end
