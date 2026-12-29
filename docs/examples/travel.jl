# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence
L = 2π
step_s = π / 16
xgrid = L .* (0:31) ./ 32
clock_s = step_s .* (0:191)
wave(k) = [cos(k*x - 2t) for x in xgrid, t in clock_s]
east = wave(4)
west = wave(-4)
@assert east[1, :] == west[1, :]
println((points = size(east, 1), snapshots = size(east, 2)))
##
function peak(u, spacing)
    s = space_time_spectrum(u; length = L, dt = spacing,
                            segment = size(u, 2))
    i, j = Tuple(argmax(s.density))
    return (k = s.wavenumbers[i], ω = s.frequencies[j])
end
p, q = peak(east, step_s), peak(west, step_s)
@assert p.k == -q.k == 4 && p.ω ≈ 2 && q.ω ≈ 2
println((east = p, west = q))
##
coarse = east[:, 1:12:end]
slow = 12 * step_s
alias = peak(coarse, slow)
@assert alias.k == -4 && alias.ω ≈ 2/3
println((k = alias.k, ω = round(alias.ω; digits = 4)))
##
other = [cos(-4x - (2/3)*t) for x in xgrid, t in clock_s[1:12:end]]
@assert maximum(abs, coarse - other) < 1e-12
resolved = peak(east[:, 1:4:end], 4 * step_s)
@assert resolved.k == 4 && resolved.ω ≈ 2
println((restored = resolved, speed = resolved.ω / resolved.k))
##
edge = east[:, 1:8:end]
@assert maximum(abs, edge - west[:, 1:8:end]) < 1e-12
band = space_time_spectrum(edge; length = L, dt = 8 * step_s,
                           segment = size(edge, 2))
rows = abs.(band.wavenumbers) .== 4
peaks = band.density[rows, end] ./ maximum(band.density)
@assert peaks ≈ [1, 1] && last(band.frequencies) ≈ 2
println((k = band.wavenumbers[rows], relative = round.(peaks; digits = 3)))
