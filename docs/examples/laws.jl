# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
let
    t = [0.1, 0.2, 0.4, 0.9, 2.5, 7.0]
    f = fit_waits(t, :weibull)
    g = fit_waits(t, :exponential)
    c = compare_fits(f, g)
    println((gain = round(c.gain; digits = 3), test = c.test))
    println(round(c.p; digits = 2))
    b = goodness_of_fit(g; trials = 199, rng = Xoshiro(17))
    println(round(b.distance; digits = 3))
    (; t, f, g)
end;
