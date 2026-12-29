<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on counting high waves

Use eleven seconds of synthetic gauge data to decide what counts as a high wave and how to use the quiet interval at the end.

Start Julia as in [the first example](index.md). Run the four steps and the exercise in order in one session. You need only WaveTurbulence. The complete script is `docs/examples/gauge.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. The printed tutorial is in [tutorial-gauge](@manual).

## Count before running Julia

Count the readings above one metre. Now count the upward crossings. Would sampling more often along the straight lines change both counts?

[Circles show synthetic readings. The dashed line marks one metre. Triangles start runs of high samples. Diamonds start bursts that allow up to one second between successive high readings.](@drawing:gauge)

[gauge-1](@example)

Seven samples are high. There are four upward crossings. The first rise crosses halfway between 0.5 and 1 second. Interpolating extra samples can add high readings while leaving the crossings fixed, whose mean rate for a smooth stationary Gaussian signal is governed by the crossing theory of [Rice1945](@cite), pp. 53–55, and [Leadbetter1983](@cite), pp. 152–153. You can download the [readings and group starts](@data:gauge).

## Allow a brief dip

Each run starts with a high sample after a low one. A burst can span a dip. Predict whether the reading at 2.5 seconds starts a second burst when the gap allowed between successive high readings is one second.

[gauge-2](@example)

[The second rise occurs at 2.25 seconds. The next reading at 2.5 seconds still belongs to the first burst. The final counts are seven high readings, four rises and three bursts.](@animation:gauge_count)

Compare the [running counts](@data:gauge_counts) at quarter-second intervals. Only the half-second readings enter the sample count.

The gap from 1.5 to 2.5 seconds is allowed. The first burst has three high readings. Grouping nearby exceedances into clusters is known as runs declustering, whose sensitivity to the chosen separation gap is analysed by [Ferro2003](@cite), pp. 545–546. The field `times` of [`waiting_times`](@ref) gives the first time of each group. Try `waiting_times(η, 1; dt, together = 1)` with the default crossing rule. The gap now separates successive upward crossings. The first pair are 1.5 seconds apart and all four groups remain separate. See [waits](@manual) and [Kac1947](@cite), p. 1004, for why the mean return time depends on what is counted as an event.

## Account for every second

The first burst begins one second into the record. The other two start at 5.5 and 9 seconds. Predict how long the next wait has lasted when you stop recording. The fields `before`, `waits` and `after` give the initial interval, the complete waits and the final unfinished wait. The parameter `τ` is the mean wait under the exponential model.

[gauge-3](@example)

[Each diamond restarts the clock. The last ramp reaches two seconds without a return, so it adds exposure to the fit. The shaded first second has no observed start.](@drawing:gauge_clock)

The [three intervals](@data:gauge_clock) show which waits ended during the watch.

The complete waits of 4.5 and 3.5 seconds average four seconds. For an exponential fit with no upper cutoff, which corresponds to the high-threshold Poisson limit of [Leadbetter1983](@cite), p. 102, passing the whole record of events to [`fit_waits`](@ref) includes the final two seconds as a right-censored exposure in the sense of [Kaplan1958](@cite), pp. 461–463. The result is `(4.5 + 3.5 + 2)/2 = 5` seconds. The high readings at 9.5 and 10 seconds never restart the clock. The first second has no observed starting event. See [fit](@manual) for the likelihood.

## Keep watching

Try two more seconds without a new event. The number of completed waits stays the same. How far should the fitted mean move?

[gauge-4](@example)

The two extra seconds divided by two returns add one second to the estimate. This example checks the accounting. Two waits are too few to decide which [law](laws.md) suits the data, such as the stretched-exponential, Weibull or q-exponential return models studied by [Bunde2005](@cite), [Santhanam2008](@cite) and [Manshour2016](@cite).

Our fit starts at zero, although grouping excludes waits of one second or less. Try `fit_waits(bursts, :exponential; from = 1)` on the original record. The fitted scale now measures the mean excess above one second. It is `(3.5 + 2.5 + 1)/2 = 3.5` seconds. The conditional mean wait is 4.5 seconds. A fixed cutoff alone cannot describe every effect of grouping. A burst lasting two seconds, for example, rules out a new start for those two seconds plus the gap.

For your own gauge choose the level and gap before fitting. Use a stretch with uniform spacing and no missing readings. Give `dt` and `together` in the same units. Analyse stretches on either side of a gap separately. Filling a gap with zeros would invent quiet time. Fitting requires more complete waits than parameters and at least two distinct durations in range.

## Exercise on adding samples

Interpolate a midpoint between each pair of readings in the original trace. Keep the threshold at one metre and the gap at one second. Predict which counts and times will change before you run the check.

[gauge-5](@example)

Midpoints on each rise or fall land exactly at the threshold and are excluded. Three new high readings lie on flat tops. The burst sizes become 4, 1 and 5. The straight lines still cross at the same times and the bursts begin as before. Try allowing just two refined time steps between high readings. That halves the gap in seconds and splits the first burst.

Does the agreement persist at a level of 0.9 metres? Keep the gap at one second. Compare `waiting_times(η, 0.9; dt, event = :sample, together = 1)` with `waiting_times(fine, 0.9; dt = dt/2, event = :sample, together = 1)`. Inspect the fields `times`, `waits` and `after`. The starts shift from 1, 5.5 and 9 seconds to 0.75, 5.25 and 8.75 seconds. The complete waits stay fixed. The last interval grows to 2.25 seconds and the exponential mean to 5.125 seconds. The interpolated crossings at this level still agree across the two grids. See [sampling](@manual).
