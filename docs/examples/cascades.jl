# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence
let k = collect(-16:16)
    T = [abs(j) == 1 ? 4 : abs(j) == 4 ? -6 : abs(j) == 16 ? 2 : 0 for j in k]
    ω = sqrt.(abs.(k))
    fq = cumulative_flux(k, T)
    fp = cumulative_flux(k, ω .* T)
    losses = max.(T, 0)
    sq = cascade_split(k, losses; at = 4.5)
    sp = cascade_split(k, ω .* losses; at = 4.5)
    s0 = cascade_slopes(1/2, 0)
    s1 = cascade_slopes(1/2, 1)
    @assert fq.flux[3] == -sq.long && fp.flux[9] == sp.short
    for flux in (fq, fp)
        println(Int.(flux.flux[[1, 3, 9, 17]]))
    end
    println((action = round(s0.action; digits = 4), energy = s0.energy))
    println((possible = (s0.possible, s1.possible),))
    (; k, T, ω, fq, fp)
end;
