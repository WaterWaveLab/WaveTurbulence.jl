<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on testing a wave gauge for nonlinearity

Decide whether sharp crests or asymmetric slopes in a gauge record come from genuine nonlinear wave dynamics, a distorted sensor, or an artificial jump between the ends of the record.

Start Julia as in [the first example](index.md). Run the five steps in order in one session. You need only WaveTurbulence and the standard `Random` library. The complete script is `docs/examples/tut_surrogates.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. See [tutorial-surrogates](@manual) for the printed version.

## Predict skewness and check a linear sea

Draw a periodic Gaussian sea of variance near one with angular frequencies centred around one radian per second, using the harmonic superposition of [Rice1944](@cite), p. 328, and [Longuet-Higgins1957](@cite), pp. 325–327. Sharpening the crests by adding `0.12 g²` yields an analytical skewness of `(6a + 8a³) / (1 + 2a²)^(3/2) ≈ 0.703` at `a = 0.12`, as derived in [trial](@manual). Predict which records the phase-randomised rank test of [Theiler1992](@cite), p. 81, and [Schreiber2000](@cite), p. 352, should reject, and what happens to a statistic that shuffled surrogates preserve.

[tut_surrogates-1](@example)

[The shaded gap shows what the quadratic correction adds to the first forty seconds of the linear record. It raises the crests and makes the troughs shallower.](@drawing:sensor_crests)

With 39 phase surrogates the linear sea is consistent with random phases (`lin_p = 0.475`), whereas the sharpened record ranks highest (`sharp_p = 0.025`, skewness near `0.682`). Shuffling keeps every observed value, so the sample maximum cannot distinguish the original record from its permutations (`shuf_max_p = 1.0`). Always choose a statistic that the surrogate family does not hold fixed.

## Separate wave dynamics from a distorted sensor

Apply a monotone exponential calibration distortion `exp(0.35 g)` to the same linear sea. Compare that trace against a wave whose crests pitch forward in time, breaking time-reversal symmetry. Randomising phases alone tests Gaussianity as well as linearity, whereas `:iterated` surrogates follow [Schreiber1996](@cite) and [Lancaster2018](@cite), pp. 10–17, by preserving the exact histogram while approximating the spectrum. Because static skewness is fixed by the histogram, test time asymmetry through the skewness of one-step differences.

[tut_surrogates-2](@example)

The default `:phases` test rejects the distorted sensor immediately (`gauge_phases_p = 0.025`), because the exponentiated values are no longer Gaussian. Switching to `:iterated` surrogates with the difference-skewness statistic accepts the monotonically distorted linear sea (`gauge_iterated_p = 0.7`) while rejecting the pitched-forward wave (`pitched_iterated_p = 0.05`). See [nulls](@manual) and [rank-test](@manual) for what each null hypothesis establishes.

## Watch an aperiodic cut trigger a false alarm

Real gauge records rarely end at the exact elevation and slope where they began. Slice a stretch of the purely linear sea from a trough to a crest, creating a jump above five units across the wrap-around seam. Run a naive `:phases` test on the mean squared one-step difference without trimming the ends.

[tut_surrogates-3](@example)

Randomising phases spreads the sharp jump across the entire interior of every surrogate, inflating their one-step differences far above the original linear trace. The rank test reports `false_alarm_p = 0.025` on a purely linear Gaussian sea, and the untapered full-record periodogram shows a high-frequency leakage floor above three radians per second. See [join-ends](@manual) for the boundary criterion of [Schreiber2000](@cite), pp. 357–358.

[The upper panel compares the distorted sensor with its first iteratively amplitude-adjusted Fourier surrogate (IAAFT). Scrambling phases shifts the crests. Below, the scan crosses the periodic join of the linear slice. Trimming removes the jump between offsets zero and one.](@animation:sensor_join)

The [sensor and surrogate samples](@data:sensor) retain the original time scale. Each panel reveals two more samples per frame.

## Trim the ends and recover the right verdict

Use [`matched_ends`](@ref) to select a sub-interval of at least 85 per cent of the slice whose extrapolated endpoint joins the beginning smoothly in both level and slope. Repeat the same `:phases` test on the trimmed linear slice and verify that true crest sharpening on the same sub-interval is still detected.

[tut_surrogates-4](@example)

[Matching the endpoints eliminates the seam cliff on the left and cuts high-frequency spectral leakage by three orders of magnitude on the right.](@drawing:tut_surrogates)

Download the [endpoint seam profiles](@data:tut_surrogates_ends) and the [binned periodograms](@data:tut_surrogates_spec). Matching the ends drives the normalised mismatch down to `3.09 × 10⁻⁹`, cuts high-frequency leakage by more than two thousand times, removes the false alarm (`clean_p = 0.95`), and still detects the bound-wave crest sharpening (`sharp_still_p = 0.025`).

## Check the cost of trimming and transfer to a real gauge

Varying `keep` trades a tighter periodic join against discarding observations near the boundaries. Check whether trimming dropped the highest crest in the slice, and confirm that `:shuffled` surrogates destroy lag-one correlation while keeping the exact multiset of elevations.

[tut_surrogates-5](@example)

Lowering `keep` from `0.95` to `0.70` cuts the mismatch by more than an order of magnitude while retaining the highest crest in this record. For your own gauge, remove or split at missing samples before calling [`matched_ends`](@ref), record the retained sub-interval, verify that trimming did not discard the extreme wave under study, pre-specify the test statistic, tail direction and trial count (at least 19 for one-sided or 39 for two-sided five-per-cent tests), and check false-alarm rates on synthetic records whenever using `:iterated` surrogates as warned in [false-alarms](@manual).
