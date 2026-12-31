# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# The graphs use exactly the records and trials that the reader computes.
function write_table(name, columns, rows)
    open(joinpath(@__DIR__, "data", name * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, columns)
        foreach(row -> println(io, join(row, ',')), rows)
    end
end

crests = include("examples/crests.jl")
write_table("crests", "time,sharpened,random phases",
            ((0.5*(i-1), crests.x[i], crests.y[i]) for i in 1:241))
write_table("ranks", "record,skewness", enumerate([crests.r.value; crests.r.others]))
waves = include("examples/spectra.jl")
let (; s, f) = waves
    @assert s.frequencies == f.frequencies
    Δk = f.wavenumbers[2] - f.wavenumbers[1]
    right = f.density[only(findall(==(3), f.wavenumbers)), :] .* Δk
    left = f.density[only(findall(==(-5), f.wavenumbers)), :] .* Δk
    @assert Δk == 1 && abs(f.frequencies[argmax(left)] - 3) < 0.07
    write_table("direction", "frequency,gauge,right,left",
                ((ω, s.density[j], right[j], left[j])
                 for (j, ω) in enumerate(s.frequencies) if ω <= 5))
end
groups = include("examples/waits.jl")
write_table("waits", "time,sample,level,start",
            ((i-1, x, groups.w.level, Int(i-1 in groups.w.times)) for (i,x) in enumerate(groups.x)))
fits = include("examples/laws.jl")
empirical = survival_curve(fits.t)
function observed(t)
    i = searchsortedlast(empirical.times, t)
    return iszero(i) ? 1.0 : empirical.survival[i]
end
grid = sort!(unique!([range(0, last(fits.t); length = 701); fits.t]))
write_table("laws", "time,empirical,exponential,weibull",
            ((t, observed(t), fitted_survival(fits.g, t), fitted_survival(fits.f, t)) for t in grid))
field = include("examples/cascades.jl")
function transfers(κ, j)
    shell = abs.(field.k) .== κ
    action, energy = field.T[shell], field.ω[shell] .* field.T[shell]
    return κ, sum(action), sum(energy), field.fq.flux[j], field.fp.flux[j]
end
write_table("cascades", "shell,action,energy,action flux,energy flux",
            (transfers(κ, j) for (j, κ) in enumerate(field.fq.wavenumbers)))

# Include each tutorial in a fresh namespace, just as a reader starting Julia.
module Gauge
include("examples/gauge.jl")
end
write_table("gauge", "time,height,run,burst",
            ((t, height, Int(t in Gauge.runs.times), Int(t in Gauge.bursts.times))
             for (t, height) in zip((0:length(Gauge.η)-1) .* Gauge.dt, Gauge.η)))
module Travel
include("examples/travel.jl")
end
write_table("travel", "position,time,east,west",
            ((x, t, Travel.east[i,j], Travel.west[i,j])
             for (j,t) in enumerate(Travel.clock_s[1:32]) for (i,x) in enumerate(Travel.xgrid)))

function peak_map(stride)
    field = Travel.east[:, 1:stride:end]
    s = space_time_spectrum(field; length = Travel.L, dt = stride * Travel.step_s,
                            segment = size(field, 2))
    return ((stride, k, ω, s.density[i, j])
            for (j, ω) in enumerate(s.frequencies) for (i, k) in enumerate(s.wavenumbers))
end
write_table("alias", "stride,wavenumber,frequency,density",
            Iterators.flatten(peak_map(stride) for stride in (4, 12)))

module TutSurrogates
include("examples/tut_surrogates.jl")
end
let raw = TutSurrogates.raw_cut, clean = TutSurrogates.clean_cut, m = 40
    # Show the last m samples followed by the first m samples across the periodic seam.
    write_table("tut_surrogates_ends", "offset,raw,clean",
                ((i - m, raw[i <= m ? end - m + i : i - m],
                  clean[i <= m ? end - m + i : i - m]) for i in 1:2m))
    sr, sc = TutSurrogates.spec_raw, TutSurrogates.spec_clean
    # Bin high-resolution periodograms into 120 log-uniform frequency bins for clean display.
    edges = exp.(range(log(0.25), log(3.1); length = 121))
    function bin_mean(spec, lo, hi)
        idx = findall(ω -> lo <= ω < hi, spec.frequencies)
        return isempty(idx) ? NaN : sum(spec.density[idx]) / length(idx)
    end
    rows_spec = Tuple{Float64,Float64,Float64,Float64}[]
    for j in 1:length(edges)-1
        ωc = sqrt(edges[j] * edges[j+1])
        dr, dc = bin_mean(sr, edges[j], edges[j+1]), bin_mean(sc, edges[j], edges[j+1])
        isfinite(dr) && isfinite(dc) && push!(rows_spec, (ωc, dr, dc, TutSurrogates.surr_G(ωc)))
    end
    write_table("tut_surrogates_spec", "frequency,raw,clean,true_G", rows_spec)
end

module TutLaws
include("examples/tut_laws.jl")
end
let km = TutLaws.km_weib, fw = TutLaws.fit_w, fe = TutLaws.fit_e
    write_table("tut_laws_weib", "time,empirical,weibull,exponential",
                ((t, s, fitted_survival(fw, t), fitted_survival(fe, t))
                 for (t, s) in zip(km.times, km.survival) if s > 0))
    km_m = survival_curve(TutLaws.mix_waits)
    mw, me, fc = TutLaws.mix_w, TutLaws.mix_e, TutLaws.fit_calm
    share = count(>=(15.0), TutLaws.mix_waits) / length(TutLaws.mix_waits)
    write_table("tut_laws_mix", "time,empirical,weibull,exponential,tail_exp",
                ((t, s, fitted_survival(mw, t), fitted_survival(me, t),
                  t >= 15.0 ? share * fitted_survival(fc, t) : NaN)
                 for (t, s) in zip(km_m.times, km_m.survival) if s > 0))
end

module TutIntermittency
include("examples/tut_intermittency.jl")
end
let ws = TutIntermittency.kt_widths, dt = TutIntermittency.int_dt
    kb = TutIntermittency.kt_burst
    kf = local_kurtosis(TutIntermittency.fgn_inc, ws)
    write_table("tut_intermittency_kt", "width_s,burst,fgn",
                ((w * dt, kb[i], kf[i]) for (i, w) in enumerate(ws)))
    mem = TutIntermittency.mem_burst
    L_s = TutIntermittency.blk_L * dt
    # Keep lags up to 160 s, sampling every 2nd lag so the file stays compact.
    idx = [i for i in 1:2:length(mem.times) if mem.times[i] <= 160.0]
    write_table("tut_intermittency_mem", "lag_s,covariance,theory",
                ((mem.times[i], mem.covariance[i], 0.25 * max(1 - mem.times[i] / L_s, 0.0))
                 for i in idx))
end

module TutCascades
include("examples/tut_cascades.jl")
end
let fq = TutCascades.cas_fq, fp = TutCascades.cas_fp
    write_table("tut_cascades_flux", "kappa,action_flux,energy_flux",
                ((fq.wavenumbers[i], fq.flux[i], fp.flux[i]) for i in eachindex(fq.wavenumbers) if fq.wavenumbers[i] >= 1))
    kpos, y = TutCascades.cas_kpos, TutCascades.cas_y
    pl, pg = TutCascades.pl_like, TutCascades.pl_log
    write_table("tut_cascades_spec", "k,observed,likelihood,logarithms,truth",
                ((k, y[i], pl.amplitude * k^pl.exponent, pg.amplitude * k^pg.exponent, 3.0 / k)
                 for (i, k) in enumerate(kpos)))
end

module TutCoupling
include("examples/tut_coupling.jl")
end
let bl = TutCoupling.cpl_b_lock, bf = TutCoupling.cpl_b_free
    idx = [j for j in eachindex(bl.frequencies)
           if isfinite(bl.squared[5, j]) && isfinite(bf.squared[5, j]) && j <= 25]
    write_table("tut_coupling_bi", "mode2,omega2,locked,free,threshold_95",
                ((j, bl.frequencies[j], bl.squared[5, j], bf.squared[5, j], bl.threshold_95)
                 for j in idx))
    st = TutCoupling.cpl_st
    ki = findall(k -> 0.0 <= k <= 8.0, st.wavenumbers)
    wi = findall(ω -> 0.0 <= ω <= 5.0, st.frequencies)
    write_table("tut_coupling_disp", "k,omega,density",
                ((st.wavenumbers[i], st.frequencies[j], st.density[i, j])
                 for j in wi for i in ki))
end

module TutSpatial2d
include("examples/tut_spatial2d.jl")
end
let gd = Float64(TutSpatial2d.s2d_gd.S_ω), gi = Float64(TutSpatial2d.s2d_gi.S_ω),
    cd = Float64(TutSpatial2d.s2d_cd.S_ω), ph = Float64(TutSpatial2d.s2d_ph.exponent)
    ωgrid = exp.(range(log(1.0), log(30.0); length = 80))
    write_table("tut_spatial2d_bench",
                "omega,gravity_direct,gravity_inverse,capillary_direct,phillips,thermal",
                ((ω, ω^gd, ω^gi, ω^cd, ω^ph, ω^(-1.0)) for ω in ωgrid))
    db, di = TutSpatial2d.s2d_dir_b, TutSpatial2d.s2d_dir_i
    write_table("tut_spatial2d_dir", "angle_deg,beam,isotropic",
                ((rad2deg(db.angles[i]), db.density[i], di.density[i])
                 for i in eachindex(db.angles)))
end

module TutRpa
include("examples/tut_rpa.jl")
end
let g_int = abs2.(TutRpa.rpa_gauss), h_int = abs2.(TutRpa.rpa_heavy_mode)
    gs = g_int ./ (sum(g_int) / length(g_int))
    hs = h_int ./ (sum(h_int) / length(h_int))
    sgrid = range(0.0, 8.0; length = 161)
    write_table("tut_rpa_pdf", "s,gaussian,heavy,exponential",
                ((s, count(>(s), gs) / length(gs), count(>(s), hs) / length(hs), exp(-s))
                 for s in sgrid))
    wt_b, wt_t = TutRpa.rpa_wt_burst, TutRpa.rpa_wt_tone
    write_table("tut_rpa_lim", "time,burst_lim,tone_lim",
                ((TutRpa.rpa_t[i], wt_b.local_intermittency[1, i], wt_t.local_intermittency[1, i])
                 for i in eachindex(TutRpa.rpa_t)))
end

module TutNonstationary
include("examples/tut_nonstationary.jl")
end
let ks = TutNonstationary.nst_k, S = TutNonstationary.nst_S,
    ts = TutNonstationary.nst_ts, sc = TutNonstationary.nst_sc
    rows_c = Tuple{Float64,Float64,Float64,Float64}[]
    for (j, ti) in enumerate(ts)
        for i in 1:2:length(ks)
            ξ = ks[i] * ti^sc.b
            ξ <= 3.2 && push!(rows_c, (ti, ξ, S[i, j] * ti^(-sc.a), exp(-ξ^2)))
        end
    end
    write_table("tut_nonstationary_collapse", "t,xi,rescaled_S,master", rows_c)
    tg, grp, env = TutNonstationary.nst_tg, TutNonstationary.nst_group, TutNonstationary.nst_h_grp.envelope
    write_table("tut_nonstationary_env", "time,elevation,envelope",
                ((tg[i], grp[i], env[i]) for i in eachindex(tg) if tg[i] <= 40.0))
end

module TutSingularities
include("examples/tut_singularities.jl")
end
let u = TutSingularities.sng_u, ψ = TutSingularities.sng_ψ3
    s = sqrt(sum(abs2, ψ) / (2 * length(ψ)))
    write_table("tut_singularities_3w", "x,t,amp",
                ((u[i], u[j], abs(ψ[i, j]) / s)
                 for j in eachindex(u) for i in eachindex(u)))
    qs = TutSingularities.sng_qs
    pf = TutSingularities.sng_pf.counts
    pg = TutSingularities.sng_pg.counts
    plo = TutSingularities.sng_pf_lo.counts
    phi = TutSingularities.sng_pf_hi.counts
    write_table("tut_singularities_prot", "Q,base,perturbed,lower_bound,upper_bound",
                ((qs[i], pf[i], pg[i], phi[i], plo[i]) for i in eachindex(qs)))
end

module TutZeros
include("examples/tut_zeros.jl")
end
let rs = TutZeros.wzr_radii, emp = TutZeros.wzr_scr_emp,
    ex = TutZeros.wzr_gc.screening_integral
    lim = -inv(2π)
    write_table("tut_zeros_screen", "radius,empirical,exact,limit",
                ((rs[i], emp[i], ex[i], lim) for i in eachindex(rs)))
    qs = TutZeros.wzr_Qs
    ec = TutZeros.wzr_ec
    eco = TutZeros.wzr_ec_off
    fo = TutZeros.wzr_fo_full
    write_table("tut_zeros_euler", "Q,empirical,gaussian,offset_h12,fourth_order",
                ((qs[i], ec.euler[i], ec.gaussian_bulk[i], eco.gaussian_bulk[i],
                  fo.euler_density[i] * ec.area) for i in eachindex(qs)))
end

include("plots/tutorial_records.jl")
