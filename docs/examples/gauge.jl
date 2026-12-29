# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence
dt = 0.5
η = [0, 0, 2, 2, 0, 2, 0, 0, 0, 0, 0, 2,
     0, 0, 0, 0, 0, 0, 2, 2, 2, 0, 0]
marks = waiting_times(η, 1; dt, event = :sample)
ups = waiting_times(η, 1; dt)
println((samples = marks.times,))
println((crossings = ups.times,))
@assert ups.times == [0.75, 2.25, 5.25, 8.75]
##
groups(y, gap) = waiting_times(y, 1; dt, event = :sample, together = gap)
runs = groups(η, 0.5)
bursts = groups(η, 1.0)
println((runs = runs.times,))
println((bursts = bursts.times, sizes = bursts.sizes))
@assert bursts.times == [1, 5.5, 9] && bursts.sizes == [3, 1, 3]
##
elapsed = bursts.before + sum(bursts.waits) + bursts.after
@assert elapsed == bursts.duration == (length(η) - 1) * dt
complete = fit_waits(bursts.waits, :exponential)
watched = fit_waits(bursts, :exponential)
println((seconds = elapsed, unfinished = bursts.after))
println((complete = complete.parameters.τ, watched = watched.parameters.τ))
@assert complete.parameters.τ == 4 && watched.parameters.τ == 5
##
longer = groups([η; zeros(4)], 1.0)
extended = fit_waits(longer, :exponential)
@assert longer.times == bursts.times
@assert extended.parameters.τ == 6
println((unfinished = longer.after, fitted = extended.parameters.τ))
##
fine = zeros(2length(η) - 1)
fine[1:2:end] = η
fine[2:2:end] = (η[1:end-1] .+ η[2:end]) ./ 2
again = waiting_times(fine, 1; dt = dt/2, event = :sample, together = 1)
@assert waiting_times(fine, 1; dt = dt/2).times == ups.times
@assert again.times == bursts.times && again.sizes == [4, 1, 5]
println((readings = sum(again.sizes), starts = again.times))
