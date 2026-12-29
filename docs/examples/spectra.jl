# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
let rng = Xoshiro(2), dt = 0.2, L = 2π
    x = L .* (0:31) ./ 32
    t = dt .* (0:1023)
    u = [cos(3a - 2b) + 0.5cos(5a + 3b) + 0.2randn(rng)
         for a in x, b in t]
    s = spectrum(u[1, :]; dt, segment = 256)
    h = wavenumber_spectrum(u; length = L)
    f = space_time_spectrum(u; length = L, dt, segment = 256)
    i, j = Tuple(argmax(f.density))
    avg = (sum(s.density) - s.density[end]/2) * s.frequencies[1]
    println(round.((s.frequencies[argmax(s.density)], avg); digits = 3))
    println(h.wavenumbers[argmax(h.density)])
    println(round.((f.wavenumbers[i], f.frequencies[j]); digits = 3))
    @assert f.wavenumbers[i] == 3 && abs(f.frequencies[j] - 2) < 0.07
    (; s, f)
end;
