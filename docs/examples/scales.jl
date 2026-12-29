# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
let rng = Xoshiro(4), H = 0.75
    x = fractional_noise(H, 4096; rng)
    widths = unique(round.(Int, 2 .^ (2:0.5:9)))
    for method in (:matched, :corrected, :plain)
        f = detrended_fluctuation(x, widths; method)
        println(method, " ", round.((f.exponent, f.error); digits = 3))
    end
    sf = structure_functions(cumsum(x), 2 .^ (0:7); orders = 1:4)
    println(round.(sf.exponents ./ (1:4); digits = 3))
    println(round(sf.flatness[1]; digits = 2))
end
