# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
let rng = Xoshiro(2026)
    ψ = gaussian_complex_field((kx, ky) -> exp(-(kx^2 + ky^2) / 2), 64, 64;
                               length = (16.0, 16.0), rng)
    zd = zero_density_gaussian(ψ; length = (16.0, 16.0),
                               periodic = (true, true))
    zc = zero_density_cutoff(2.5, 0.5; ratio = 1e8, sided = :positive)
    f(s) = exp(-s^2 / 2)
    df(s) = -s * exp(-s^2 / 2)
    d2f(s) = (s^2 - 1) * exp(-s^2 / 2)
    gc = gaussian_charge_correlation(f, df, d2f, [1.0, 3.0])
    dec = local_spectral_decomposition(ψ; tiles = (4, 4),
                                       length = (16.0, 16.0),
                                       periodic = (true, true))
    ec = euler_characteristic_curve(ψ, [0.1, 1.0, 2.0];
                                    length = (16.0, 16.0),
                                    periodic = (true, true))
    fo = fourth_order_topology(ψ; levels = [0.0, 1.0, 2.0],
                               length = (16.0, 16.0),
                               periodic = (true, true))
    c_dw = round(zc.dimensionless_bandwidth / (1e8)^0.25; digits = 2)
    d_err = abs((dec.global_bandwidth - dec.area_bandwidth) -
                (dec.carrier_spread + dec.shape_mixing +
                 dec.power_bandwidth_cov))
    println((density = round(zd.density; digits = 4),
             cutoff_c = c_dw,
             screen3 = round(gc.screening_ratio[2]; digits = 4)))
    println((decomp_err = round(d_err; sigdigits = 2),
             euler_Q01 = round(ec.euler[1]; digits = 1),
             zero_ratio = round(fo.zero_ratio; digits = 3)))
end
