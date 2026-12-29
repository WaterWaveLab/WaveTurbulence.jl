# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence
let
    x = [0, 2, 0, 0, 2, 0, 0, 0, 2, 2, 2, 0, 0]
    w = waiting_times(x, 1; event = :sample, together = 1)
    @assert w.before + sum(w.waits) + w.after == w.duration
    s = survival_curve(w)
    f = fit_waits(w, :exponential)
    println((starts = w.times, sizes = w.sizes))
    println((waits = w.waits, unfinished = w.after))
    println((at_risk = s.at_risk, mean = f.parameters.τ))
    (; x, w)
end;
