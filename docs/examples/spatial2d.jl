# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence
let xg = 2π .* (0:15) ./ 16, yg = 2π .* (0:15) ./ 16
    u = [cos(2x + 2y) for x in xg, y in yg]
    iso = isotropic_spectrum(u; length = (2π, 2π))
    dir = directional_distribution(u; length = (2π, 2π))
    f2d = cumulative_flux_2d([0, 1], [0, 1], [-4 1; 1 2])
    kz = kz_slopes(:gravity_direct)
    ph = phillips_spectrum([1.0, 2.0])
    nr = nonlinearity_ratio([1.0, 10.0]; energy_flux = 1e-2)
    println((energy = round(sum(iso.density) * iso.Δk; digits = 3),
             dir_deg = round(rad2deg(dir.mean_direction); digits = 1),
             R2 = round(dir.R2; digits = 3)))
    println((flux = Int.(f2d.flux), kz_Sω = kz.S_ω, phillips = ph.exponent,
             weak = nr.weak))
end
