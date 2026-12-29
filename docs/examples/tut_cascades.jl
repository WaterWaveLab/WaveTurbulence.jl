# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
cas_s0 = cascade_slopes(1//2, 0)
cas_edge1 = cascade_slopes(1//2, 1//2)
cas_edge2 = cascade_slopes(1//2, 3//2)
cas_rise = cascade_slopes(1//2, 2)
@assert cas_s0.action ≈ -5 / 6 && cas_s0.energy ≈ -1 && cas_s0.possible
@assert !cas_edge1.possible && !cas_edge2.possible && cas_rise.possible
println((action = round(cas_s0.action; digits = 4), energy = cas_s0.energy,
         edges = (cas_edge1.possible, cas_edge2.possible),
         rising = (round(cas_rise.action; digits = 4), cas_rise.possible)))
##
# Steady dual cascade on k = -96:96 with ω = √|k|, forcing at |k| = 16
# and sinks at |k| = 1 (ω = 1) and |k| = 64 (ω = 8).
cas_k = collect(-96:96)
cas_ω = sqrt.(abs.(cas_k))
cas_F = 14.0
cas_Qminus = cas_F * (8 - 4) / (8 - 1)   # 8.0
cas_Qplus = cas_F * (4 - 1) / (8 - 1)    # 6.0
cas_T = [abs(j) == 1 ? cas_Qminus / 2 :
         abs(j) == 16 ? -cas_F / 2 :
         abs(j) == 64 ? cas_Qplus / 2 : 0.0 for j in cas_k]
cas_fq = cumulative_flux(cas_k, cas_T)
cas_fp = cumulative_flux(cas_k, cas_ω .* cas_T)
cas_losses = max.(cas_T, 0.0)
cas_sq = cascade_split(cas_k, cas_losses; at = 16.5)
cas_sp = cascade_split(cas_k, cas_ω .* cas_losses; at = 16.5)
@assert abs(cas_fq.flux[end]) < 1e-12 && abs(cas_fp.flux[end]) < 1e-12
@assert cas_fq.flux[10] ≈ -cas_sq.long ≈ -8.0
@assert cas_fp.flux[40] ≈ cas_sp.short ≈ 48.0
println((inv_action_flux = cas_fq.flux[10],
         dir_energy_flux = cas_fp.flux[40],
         split_action = (cas_sq.long, cas_sq.short),
         split_energy = (cas_sp.long, cas_sp.short)))
##
# Trap 1: a linear random field with a k^(-1) spectrum has zero flux.
cas_rng = Xoshiro(51)
function linear_power_field(rng, nx, nt)
    modes = collect(1:nx÷2-1)
    u = zeros(nx, nt)
    x = 2π .* (0:nx-1) ./ nx
    for s in 1:nt, k in modes
        amp = sqrt(2.0 / k)
        ϕ = 2π * rand(rng)
        @. u[:, s] += amp * cos(k * x + ϕ)
    end
    return u
end
wk_lin = wavenumber_spectrum(linear_power_field(cas_rng, 256, 400); length = 2π)
pl_lin = power_law(wk_lin; from = 4, to = 64)
zero_flux = cumulative_flux(wk_lin.wavenumbers, zeros(length(wk_lin.wavenumbers)))
# Trap 2: fitting logarithms of a ν = 2 spectrum underestimates amplitude by ~0.561.
cas_kpos = collect(1.0:200.0)
cas_y = [3.0 / k * (-log(rand(cas_rng))) for k in cas_kpos]
pl_log = power_law(cas_kpos, cas_y; from = 1, to = 200, method = :logarithms)
cut_refused = try cascade_split(cas_k, cas_losses; at = 16); false catch err; err isa ArgumentError end
@assert abs(pl_lin.exponent + 1) < 0.05 && all(iszero, zero_flux.flux)
@assert pl_log.amplitude < 2.0 && cut_refused
println((linear_slope = round(pl_lin.exponent; digits = 3),
         max_flux = maximum(abs, zero_flux.flux),
         log_amp = round(pl_log.amplitude; digits = 3),
         cut_refused))
##
# Recovery: likelihood fit keeps amplitude unbiased and checks scatter ≈ √(2/ν).
pl_like = power_law(cas_kpos, cas_y; from = 1, to = 200, method = :likelihood)
pl_sub = power_law(cas_kpos, cas_y; from = 16, to = 64, method = :likelihood)
@assert abs(pl_like.exponent + 1) < 3 * pl_like.error
@assert abs(pl_like.amplitude - 3.0) < 0.7 && 0.7 < pl_like.scatter < 1.3
@assert pl_sub.error > pl_like.error
println((like_slope = round(pl_like.exponent; digits = 3),
         like_amp = round(pl_like.amplitude; digits = 3),
         scatter = round(pl_like.scatter; digits = 3),
         err_wide = round(pl_like.error; digits = 3),
         err_sub = round(pl_sub.error; digits = 3)))
##
# Exact integer 1D deep-water resonant quartet: (-4, 49) <-> (9, 36),
# with frequencies ω = √|k| = (2, 7) <-> (3, 6).
q_k = [-4, 9, 36, 49]
q_ω = sqrt.(abs.(q_k))
@assert q_k[1] + q_k[4] == q_k[2] + q_k[3] == 45
@assert q_ω[1] + q_ω[4] == q_ω[2] + q_ω[3] == 9
q_a = ComplexF64[1 + 0im, 1 + 0im, 1 + 0im, 1 + 0im]
q_R = ComplexF64[-0.5, 0.5, 0.5, -0.5]
q_T = 2 .* real.(conj.(q_a) .* q_R)
q_fq = cumulative_flux(q_k, q_T)
q_fp = cumulative_flux(q_k, q_ω .* q_T)
@assert q_fq.flux[end] == 0 && q_fp.flux[end] == 0
println((quartet_T = q_T, action_flux = q_fq.flux, energy_flux = q_fp.flux))
