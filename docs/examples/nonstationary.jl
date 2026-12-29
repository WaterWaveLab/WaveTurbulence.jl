# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence
let t = collect(1.0:12.0)
    E = 5.0 .* t .^ (-1.5)
    dec = decay_exponent(t, E)
    k = collect(0.5:0.5:24.0)
    ts = collect(1.0:5.0)
    S = [ti^(-1.0) * exp(-(ki / (3 * ti^0.5))^2) for ki in k, ti in ts]
    cf = cascade_front(k, S, ts; level = exp(-1))
    sc = self_similar_collapse(k, S, ts; b = -0.5)
    b = burstiness([0.2, 0.3, 0.25, 4.5, 0.2, 0.3, 5.0])
    tgrid = collect(0:0.1:40.0)
    x = (1.0 .+ 0.6 .* cos.(0.25 .* tgrid)) .* cos.(3.0 .* tgrid)
    gf = groupiness_factor(x; dt = 0.1)
    println((preferred = dec.preferred,
             alpha = round(dec.power_law.exponent; digits = 2),
             front_exp = round(cf.exponent; digits = 2),
             collapse_a = round(sc.a; digits = 2)))
    println((B = round(b.B; digits = 3), B_n = round(b.B_n; digits = 3),
             gf = round(gf.gf; digits = 3)))
end
