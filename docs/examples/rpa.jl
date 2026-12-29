# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
let rng = Xoshiro(21)
    a = complex.(randn(rng, 2000), randn(rng, 2000)) ./ sqrt(2)
    pdf = mode_amplitude_pdf(a; bins = 12)
    pu = phase_uniformity(a)
    mc = mode_cumulants(a; orders = 1:4)
    mf = multifractal_spectrum(0:4, [0.0, 0.45, 0.80, 1.05, 1.20])
    t = 0:255
    env = 4.0 .* exp.(-((t .- 128) ./ 8) .^ 2)
    burst = (1.0 .+ env) .* cospi.(t ./ 8)
    wi = wavelet_intermittency(burst, [48 / π])
    println((m2 = round(pdf.moments[2]; digits = 3),
             c4 = round(mc.c4; digits = 3),
             p_kuiper = round(pu.p_kuiper; digits = 3)))
    println((mf_width = round(mf.width; digits = 2),
             concave = mf.concave,
             flatness = round(wi.flatness[1]; digits = 2),
             peak_t = wi.peak_times[1]))
end
