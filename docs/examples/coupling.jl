# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
let rng = Xoshiro(11), M = 32, m = 64
    t = collect(0:M*m-1)
    ω1, ω2 = 2π * 4 / m, 2π * 6 / m
    φ1 = repeat(2π .* rand(rng, M); inner = m)
    φ2 = repeat(2π .* rand(rng, M); inner = m)
    x = cos.(ω1 .* t .+ φ1) .+ cos.(ω2 .* t .+ φ2) .+
        0.5 .* cos.((ω1 + ω2) .* t .+ φ1 .+ φ2 .+ 0.4)
    b = bicoherence(x; segment = m, overlap = 0, taper = _ -> 1.0)
    xg = 2π .* (0:15) ./ 16
    u = [cos(2x_i - sqrt(2) * tj) + 0.3cos(4x_i - 2sqrt(2) * tj)
         for x_i in xg, tj in 0:0.25:63.75]
    st = space_time_spectrum(u; dt = 0.25, segment = 128)
    ridge = dispersion_ridge(st; dispersion = k -> sqrt(abs(k)))
    split = bound_free_split(st; dispersion = k -> sqrt(abs(k)),
                             width = 0.35, nyquist = true)
    ts = turbulence_timescales([1.0, 4.0]; surface_tension = 0.0,
                               energy_flux = 1e-4)
    println((b2 = round(b.squared[4, 6]; digits = 3),
             biphase = round(b.biphase[4, 6]; digits = 3),
             thresh = round(b.threshold_95; digits = 3)))
    println((free = round(split.fractions.free; digits = 3),
             bound = round(split.fractions.bound; digits = 3),
             regimes = ts.regime))
end
