# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
let rng = Xoshiro(7), dt = 0.5, L = 200, B = 200
    g = randn(rng, L * B)
    for j in 2:length(g)
        g[j] = 0.8g[j - 1] + 0.6randn(rng)
    end
    σ = repeat(exp.(0.5 .* randn(rng, B)); inner = L)
    x = σ .* g
    ct = correlation_time(x; dt)
    mix = lognormal_mixture(x)
    mem = variance_memory(x; dt, longest = 500.0)
    widths = [10, 20, 40, 80, 160, 320]
    tw = variance_time(x, widths; dt)
    w = round(Int, tw / dt)
    fp = fit_precisions(local_precisions(x, w))
    secs(t) = round(t; digits = 2)
    println((signal = secs(ct.decay), window = secs(tw),
             memory = secs(mem.decay), block = L * dt))
    println(round.((mix.λ², mem.spread); digits = 3))
    println((width = w, preferred = fp.best))
end
