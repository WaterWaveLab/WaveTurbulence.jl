# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence
let x = 2π .* (0:63) ./ 64, t = 2π .* (0:63) ./ 64
    η = [cos(2xi - ti) + 0.6 * cos(5xi - 2ti) for xi in x, ti in t]
    ψ_lift = analytic_field(η; dim = 1)
    ψ3 = [1.0 + 0.8 * cis(xi) + 0.6 * cis(ti) for xi in x, ti in t]
    s = phase_singularities(ψ3; length = (2π, 2π), periodic = (true, true))
    w = winding_number(ψ3; periodic = true)
    cp = charged_persistence(ψ3; length = (2π, 2π), periodic = (true, true))
    pz = protected_zeros(cp; levels = [0.0, 0.2, 0.5])
    ws = winding_statistics([-2, -1, 0, 2, 3], [0.1, 0.2, 0.3, 0.25, 0.15])
    println((lift_ok = real.(ψ_lift) == η, count = s.count,
             net_charge = s.net_charge, winding_change = w.net_change))
    println((pass_Y = round(cp.screening_level[1]; digits = 3),
             protected = pz.counts,
             circle_mean = round(ws.mean; digits = 2),
             circle_var = round(ws.variance; digits = 5)))
end
