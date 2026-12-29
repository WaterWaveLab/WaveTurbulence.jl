# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
let rng = Xoshiro(3), dt = 0.5
    G(ω) = (0.05^2 + ω^2)^(-5/6)
    x = gaussian_signal(G, 16384; dt, rng)[2049:6144]
    s = spectrum(x; dt, segment = 1024)
    for method in (:likelihood, :logarithms)
        f = power_law(s; from = 0.5, to = 5.5, method)
        println(method, " ", round.((f.exponent, f.error, f.scatter);
                                    digits = 3), " ", f.points)
    end
    xwide = 10.0 .^ (-4:4)
    f = power_law(xwide, xwide .^ -4)
    @assert f.exponent ≈ -4
end
