<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on tracking a moving crest

Reverse a wave in a periodic tank and discover how saving too few snapshots can reverse its apparent direction.

Start Julia as in [the first example](index.md). Run the four steps and the exercise in order in one session. You need only WaveTurbulence. The complete script is `docs/examples/travel.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. See [tutorial-travel](@manual) for the experiment and its derivation.

## Put a gauge at the origin

Each synthetic field covers a period of `2π` metres. The elevations are `cos(4x − 2t)` and `cos(−4x − 2t)` metres with time in seconds. Predict what the gauge will see when the wave turns around.

[After a quarter period the gauge at the origin reads zero for both waves. At a distance of π/8 metres to the east, a crest and a trough give opposite readings. The plot spans half the tank.](@drawing:travel_gauge)

[travel-1](@example)

Each column is a snapshot. The first row gives the gauge record, exactly `cos(2t)` for both waves. The spatial grid omits the repeated endpoint.

[Follow a dark blue crest upwards in time. It moves right in the eastward wave and left in the westward wave. The two left edges give identical traces.](@drawing:travel)

Download the [first 32 snapshots of both fields](@data:travel). In the image, time runs upwards. In the Julia array, time advances across the columns.

## Recover the direction

At positive angular frequency the sign of the wavenumber gives the direction. A constant phase moves at speed `ω/k`. Predict both velocities.

For a real field the joint spectrum keeps positive frequencies in its columns and signed wavenumbers in its rows. The two indices below locate the largest density.

[travel-2](@example)

The peaks give wavenumbers of 4 and −4 rad/m at 2 rad/s. The velocities are 0.5 and −0.5 m/s. The row index increases eastwards. Representing a moving wave field in wavenumber and frequency follows [Longuet-Higgins1957](@cite), pp. 325–327, and separating propagation directions in space–time spectra follows [Cobelli2009a](@cite) and [Herbert2010](@cite), p. 2. See [`space_time_spectrum`](@ref) and [spectra-spacetime](@manual) for the transform signs.

## Keep every twelfth column

Give Julia the time between saved columns. Will the eastern wave still appear to move east?

[travel-3](@example)

The apparent direction has changed. The new interval is `h = 3π/4` seconds. At each sampled time `jh`, adding `2πj` leaves a cosine unchanged. Thus `cos(4x − 2jh) = cos(−4x − (2/3)jh)`. The samples agree everywhere with a slower westward wave. This ambiguity is called aliasing, governed by the periodic folding of spectra analysed in [Percival2020a](@cite), pp. 81–82 and 122.

[Diamonds mark the grid values saved every twelfth frame. Both waves pass through all the diamonds, yet the circles move east and the squares move west between saves.](@animation:travel_alias)

## Test a remedy

First check the agreement with the slower wave to within rounding. Then go back to the original array and save every fourth column. The Nyquist frequency rises from `4/3` to `4` rad/s. Predict the speed now.

[travel-4](@example)

[The peak switches from positive to negative wavenumber when we keep every twelfth frame instead of every fourth. The dashed line marks the new Nyquist frequency. Both panels use the same maximum as unit density.](@drawing:alias)

The [two density arrays](@data:alias) include the full sampling bands. The plot shows the central wavenumbers and the frequencies up to 2.55 rad/s. The Nyquist frequency `π/h` marks the upper edge of the sampled band at interval `h`. Higher frequencies can appear at lower ones. At the boundary itself the direction is ambiguous.

The eastward velocity returns. A longer record at the sparse interval would leave the ambiguity intact. With your own [field](spectra.md) check the grid orientation and halve the time between outputs to test whether each peak persists. The direction of propagation and [transfer between scales](cascades.md) are separate questions.

## Exercise at the sampling limit

Keep every eighth column. This leaves two snapshots per period. Predict which of the two wavenumbers, 4 or −4 rad/m, will give the larger density at the last frequency.

[travel-5](@example)

Both attain the maximum. At times `t = jπ/2` the two fields both equal `(−1)^j cos(4x)`. A single index from `argmax` would hide the tie and rounding can favour either peak. The sampled fields themselves carry no direction. See [sampling](@manual).

## Can one peak also hide the direction?

Keep all 192 frames and take every fourth spatial point. Try `peak(east[1:4:end, :], step_s)`. Only eight points remain, two per wavelength. Would the westward wave give the same samples?

At each retained position `x = pπ/4` both waves equal `(−1)^p cos(2t)`. Check with `east[1:4:end, :] ≈ west[1:4:end, :]`. The signed wavenumbers on this grid run from −4 to 3 rad/m. The two signs of the spatial Nyquist mode share a single row. The lone peak at −4 rad/m and 2 rad/s therefore gives no direction. On even grids check the first wavenumber row as carefully as the last frequency column. A reliable direction requires `|k| < π/Δx` and `ω < π/Δt` for spatial spacing `Δx` and time step `Δt`.

Try one more check with all the snapshots. What does `peak(reverse(east; dims = 1), step_s)` return? The peak is at −4 rad/m and 2 rad/s. The simulation is unchanged. The rows now run westwards, so a negative velocity along the rows still describes a crest moving east. Check the coordinates before attributing a sign change to sparse sampling.
