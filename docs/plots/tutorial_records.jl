# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Included by records.jl after the ten worked examples have run.
using FFTW: fft
using Random: Xoshiro

let g = Gauge
    write_table("gauge_clock", "start_s,stop_s,complete",
                ((t, t + d, Int(i <= length(g.bursts.waits)))
                 for (i, (t, d)) in enumerate(zip(g.bursts.times, [g.bursts.waits; g.bursts.after]))))
    write_table("gauge_counts", "time_s,readings,rises,bursts",
                ((t, count(<=(t), g.marks.times), count(<=(t), g.ups.times),
                  count(<=(t), g.bursts.times)) for t in 0:g.dt/2:g.elapsed))
end

let s = TutSurrogates
    # Reproduce the first of the 39 iterated surrogates in the sensor example.
    y = surrogate(s.sea_gauge; kind = :iterated, rng = Xoshiro(2028))
    @assert sort(y) == sort(s.sea_gauge)
    @assert s.front_asym(y) ≈ first(s.res_g_it.others)
    write_table("sensor", "time_s,linear,sharp,sensor,iterated",
                (((i-1)/2, s.sea_lin[i], s.sea_sharp[i], s.sea_gauge[i], y[i])
                 for i in 1:81))
end

let w = TutLaws.w_weib
    write_table("arrivals", "wait_s,arrival_s", zip(w, cumsum(w)))
end

let v = TutIntermittency, n = 6v.blk_L
    # The scale is constant within a block, even at a zero of the carrier.
    idx = 1:v.blk_L:n
    σ = repeat(v.burst_rec[idx] ./ v.g_carr[idx]; inner = v.blk_L)
    @assert σ .* v.g_carr[1:n] ≈ v.burst_rec[1:n]
    write_table("carrier", "time_s,carrier,scaled,variance",
                (((i-1)*v.int_dt, v.g_carr[i], v.burst_rec[i], σ[i]^2) for i in 1:n))
    # Slide the same width for display only. The fit uses disjoint windows.
    w = v.w_opt
    p = local_precisions(v.burst_rec[1:n], w; step = 1)
    write_table("moving_variance", "start_s,stop_s,variance",
                (((i-1)*v.int_dt, (i+w-2)*v.int_dt, inv(p[i])) for i in eachindex(p)))
end

let c = TutCascades
    write_table("shell_gains", "shell,action,energy",
                ((k, sum(c.cas_T[abs.(c.cas_k) .== k]), sum((c.cas_ω .* c.cas_T)[abs.(c.cas_k) .== k]))
                 for k in (1, 16, 64)))
end

let c = TutCoupling
    # Extract only the participating modes from the actual 48 realisations.
    A = fft(reshape(c.cpl_locked, c.cpl_m, :), 1) ./ c.cpl_m
    B = fft(reshape(c.cpl_free, c.cpl_m, :), 1) ./ c.cpl_m
    C = fft(c.cpl_qfield, 1) ./ c.cpl_nx
    triad(X) = angle.(X[6,:] .* X[8,:] .* conj.(X[13,:]))
    quartet = angle.(conj.(C[3,:] .* C[6,:]) .* C[4,:] .* C[5,:])
    @assert all(isapprox.(triad(A), c.cpl_b_lock.biphase[5,7]))
    @assert all(isapprox.(quartet, c.cpl_tri.triphase[1]))
    write_table("phase_offsets", "segment,locked,free,quartet",
                zip(1:c.cpl_M, triad(A), triad(B), quartet))
    # One cycle of the segment and one of the tank, on a common fractional grid.
    part(X, ks, u) = 2real(sum(X[k+1,1]*cispi(2k*u) for k in ks))
    u = (0:384) ./ 384
    pair = part.(Ref(A), Ref((5,7)), u)
    third = part.(Ref(A), Ref((12,)), u)
    @assert (pair .+ third)[1:6:384] ≈ c.cpl_locked[1:c.cpl_m]
    write_table("locked_modes", "fraction,pair57,mode12,pair25,pair34",
                ((x, pair[i], third[i], part(C, (2,5), x), part(C, (3,4), x))
                 for (i, x) in enumerate(u)))
end

let s = TutSpatial2d
    # Store rows with x varying fastest. The first array index is x in Julia.
    write_table("plane_fields", "x,y,beam,four_axes",
                ((x, y, s.s2d_beam[i,j], s.s2d_iso_field[i,j])
                 for (j,y) in enumerate(s.s2d_yg) for (i,x) in enumerate(s.s2d_xg)))
    ns = 1:36
    z = s.s2d_movie[:,:,ns]
    F = fft(z, (1,2)) ./ (s.s2d_nxm*s.s2d_nym)
    a, b = F[3,1,:], F[4,5,:]
    @assert a ≈ 0.5 .* cis.(-2 .* s.s2d_tm[ns])
    @assert b ≈ 0.3 .* cis.(-3.5 .* s.s2d_tm[ns])
    write_table("plane_modes", "time,re20,im20,re34,im34",
                zip(s.s2d_tm[ns], real.(a), imag.(a), real.(b), imag.(b)))
    write_table("plane_movie", join(("x$(i)" for i in 0:s.s2d_nxm-1), ','),
                (z[:,j,l] for l in ns for j in 1:s.s2d_nym))
end

let r = TutRpa
    # Use equal phase sectors centred at multiples of 15 degrees.
    function sectors(z)
        bin = mod.(floor.(Int, 24 .* angle.(z) ./ (2π) .+ 0.5), 24)
        return [count(==(i), bin) / length(z) for i in 0:23]
    end
    write_table("phase_sectors", "angle_deg,gaussian,heavy,antipodal",
                zip(0:15:345, sectors(r.rpa_gauss), sectors(r.rpa_heavy_mode), sectors(r.rpa_bimodal)))
    write_table("packet", "time,signal,scale", ((t, y, r.rpa_s0) for (t,y) in zip(r.rpa_t, r.rpa_burst)))
end

let s = TutNonstationary
    write_table("decay", "time,power,viscous", zip(s.nst_t, s.nst_E_pow, s.nst_E_visc))
    # Six equal subintervals per unit time preserve all four original columns.
    t = collect(1:1/6:8)
    k = s.nst_k
    S = [τ^(-0.75) * exp(-(κ * τ^(-0.5))^2) for κ in k, τ in t]
    front = cascade_front(k, S, t; method = :threshold, level = exp(-1)).front
    columns = indexin(s.nst_ts, t)
    @assert S[:,columns] ≈ s.nst_S && front[columns] ≈ s.nst_cf_th.front
    write_table("front", "time,k_front,level", zip(t, front, vec(maximum(S; dims = 1)) ./ exp(1)))
    write_table("front_profiles", "k," * join(("t$(i)" for i in eachindex(t)), ','),
                ([k[i]; S[i,:]] for i in eachindex(k) if k[i] < 6))
end

let rw = TutNonstationary.nst_rw
    write_table("return_curves", "level,mean_wait,scaled_wait,survival",
                ((s.level, s.mean_wait, t, p) for s in rw.results for (t,p) in zip(s.times, s.survival)))
end

let s = TutSingularities
    # Tracked 2D vortex-antivortex pair through 48 periodic frames (2 -> 0 -> 2).
    tr = s.sng_tr
    mov = s.sng_movie
    nx, ny, nt = size(mov)
    rows_tr = Tuple{Int,Float64,Float64,Int,Float64,Float64,Float64,Float64}[]
    for k in 1:nt
        sf = phase_singularities(mov[:, :, k]; length = (2π, 2π), periodic = (true, true))
        ip = findfirst(==(1), sf.charge)
        im_idx = findfirst(==(-1), sf.charge)
        xp = isnothing(ip) ? NaN : sf.x[ip]
        yp = isnothing(ip) ? NaN : sf.y[ip]
        xn = isnothing(im_idx) ? NaN : sf.x[im_idx]
        yn = isnothing(im_idx) ? NaN : sf.y[im_idx]
        push!(rows_tr, (k, tr.times[k], s.sng_a_seq[k], sf.count, xp, yp, xn, yn))
    end
    write_table("vortex_tracks", "frame,time,a,count,x_pos,y_pos,x_neg,y_neg", rows_tr)
    # 32x32 stride-2 modulus frames on [0, 2π)^2 (rows: x varying fastest).
    idx2 = 1:2:nx
    write_table("vortex_movie", join(("x$(i)" for i in 0:length(idx2)-1), ','),
                (abs.(mov[idx2, j, k]) for k in 1:nt for j in idx2))

    # Space-time crest winding steps and cumulative signed singularities.
    w = s.sng_w.winding
    st = s.sng_st
    nt_w = length(w)
    q_cum = zeros(Int, nt_w)
    for j in 1:nt_w-1
        q_step = sum(st.charge[i] for i in eachindex(st.charge) if st.cell_y[i] == j; init = 0)
        q_cum[j + 1] = q_cum[j] - q_step
    end
    @assert all(j -> w[j] - w[1] == q_cum[j], 1:nt_w)
    write_table("winding_steps", "step,time,winding,cum_neg_charge",
                ((j, (j - 1) * 0.08, w[j], w[1] + q_cum[j]) for j in 1:nt_w))

    # Continuous Gaussian probe winding variance across T in [0.2, 10.0].
    Ts = collect(range(0.2, 10.0; length = 40))
    wp = winding_statistics(s.sng_rg, s.sng_drg, Ts; spectral_variance = 1.0)
    slope_exact = sqrt(π) * 2.6123753486854883 / 2
    write_table("probe_variance", "T,variance,asymptote",
                ((Ts[i], wp.variance[i], slope_exact * Ts[i]) for i in eachindex(Ts)))
end

let z = TutZeros
    dh, dr = z.wzr_d_hom, z.wzr_d_rev
    write_table("local_decomp", "case,carrier_spread,shape_mixing,power_bw_cov,net_gap",
                [(1, dh.carrier_spread, dh.shape_mixing, dh.power_bandwidth_cov,
                  dh.global_bandwidth - dh.area_bandwidth),
                 (2, dr.carrier_spread, dr.shape_mixing, dr.power_bandwidth_cov,
                  dr.global_bandwidth - dr.area_bandwidth)])
    fg, fr = z.wzr_fo_g, z.wzr_fo_r
    write_table("radial_trap", "term,delta",
                [(1, fr.intensity_term - fg.intensity_term),
                 (2, fr.mixed_term - fg.mixed_term),
                 (3, fr.gradient_norm_term - fg.gradient_norm_term),
                 (4, fr.jacobian_term - fg.jacobian_term),
                 (5, fr.zero_ratio - fg.zero_ratio)])

    # 48x48 stride-2 normalised amplitude field and 42-frame excursion Euler sweep.
    amp = abs.(z.wzr_ψg) ./ z.wzr_s
    idx2 = 1:2:size(amp, 1)
    write_table("excursion_field", join(("x$(i)" for i in 0:length(idx2)-1), ','),
                (amp[idx2, j] for j in idx2))
    q_sw = collect(range(0.22, 3.0; length = 42))
    ec_sw = euler_characteristic_curve(z.wzr_ψg, q_sw; length = (24.0, 24.0),
                                       periodic = (true, true))
    write_table("excursion_curve", "Q,euler,gaussian_bulk,betti0",
                ((q_sw[i], ec_sw.euler[i], ec_sw.gaussian_bulk[i], ec_sw.betti0[i])
                 for i in eachindex(q_sw)))
end
