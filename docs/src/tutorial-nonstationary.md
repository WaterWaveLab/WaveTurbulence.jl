<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on free decay, cascade fronts and wave clustering

Distinguish algebraic nonlinear decay from viscous exponential damping, track self-similar cascade fronts, and quantify wave groups and event clustering using burstiness, Fano counts, Hilbert envelopes, groupiness factors, and rescaled waiting times.

Start Julia as in [the first example](index.md). Run the five steps in order in one session. You need only WaveTurbulence and the standard `Random` library. The complete script is `docs/examples/tut_nonstationary.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. See [tutorial-nonstationary](@manual) for the printed version.

## Separate algebraic nonlinear decay from viscous exponential damping

Generate two noise-free decay records over `t = 1..20`: a shifted weak-turbulence power decay `8 (t + 2)^(−1.2)` and a viscous exponential decay `8 exp(−0.24 t)`, and compare them with [`decay_exponent`](@ref), following [Deike2012](@cite), [Bedard2013](@cite), [Deike2015](@cite), Fig. 13, and [Falcon2022](@cite), Section 7.2.

[tut_nonstationary-1](@example)

[Divide each energy by its first value. Only the exponential gives a straight line on the logarithmic energy scale. The power law flattens as the decay slows.](@drawing:decay_laws)

The [decay records](@data:decay) give the energies before normalisation.

Corrected AICc selects `:power_law` on the algebraic trace while recovering both exponent `1.2` and virtual origin `t0 = 2.0`, and selects `:exponential` on the viscous trace while recovering the exact amplitude damping rate `γ = 0.12`.

## Track an advancing cascade front and test self-similar collapse

Construct an evolving spectrum `S(k, t) = t^(−0.75) exp(−(k t^(−0.5))²)` whose front advances like `k_f ∝ t^(0.5)`. Measure the front propagation exponent across all three definitions (`:threshold`, `:quantile`, and `:moment`) with [`cascade_front`](@ref) and recover both scaling exponents `(a, b) = (−0.75, −0.5)` jointly with [`self_similar_collapse`](@ref), following [Connaughton2003a](@cite) and [Nazarenko2011](@cite), Section 9.2.3 and Eq. (9.39).

[tut_nonstationary-2](@example)

[The square marks the point where the spectrum falls to the current peak divided by e. As the peak falls, the front advances from wavenumber 1 to about 2.83. The plot shows wavenumbers below six.](@animation:decay_front)

Compare the [front locations and levels](@data:front) with the [spectral profiles](@data:front_profiles). Successive columns after the wavenumber follow the times in the first file.

All three front definitions capture the `t^(0.5)` advance and [`self_similar_collapse`](@ref) recovers `(−0.75, −0.5)` with near-zero normalised mismatch across the common rescaled grid.

## Catch finite-sample burstiness bias and measure counting overdispersion

Short clustered event sequences underestimate burstiness under the raw Goh–Barabási formula `B = (σ − μ)/(σ + μ)` because a finite sample of length `n` caps the coefficient of variation at `√(n − 1)`. Compare periodic, Poisson, and short clustered trains with [`burstiness`](@ref) ([Goh2008](@cite); [Kim2016](@cite), Eq. (22)) and [`fano_factor`](@ref) ([Fano1947](@cite)).

[tut_nonstationary-3](@example)

Periodic arrivals give `B = B_n = −1` and `F(T) = 0`, Poisson arrivals stay near `B ≈ 0` and `F(T) ≈ 1`, and on the short twenty-four-interval burst train the finite-sample index `B_n` lifts the downward bias of `B` while the Fano factor climbs well above `1`.

## Extract Hilbert envelopes and wave groupiness factors

Measure a steady monochromatic cosine alongside a slowly modulated wave group using [`hilbert_envelope`](@ref) ([Marple1999](@cite); [Percival2020a](@cite), p. 562) and [`groupiness_factor`](@ref) ([Funke1980](@cite); [Goda2000](@cite), pp. 239 and 270).

[tut_nonstationary-4](@example)

[Self-similar spectral collapse onto a single master curve appears on the left, while the modulated wave trace and its Hilbert envelope appear on the right.](@drawing:tut_nonstationary)

Download the [self-similar collapse curves](@data:tut_nonstationary_collapse) and the [modulated envelope trace](@data:tut_nonstationary_env). The discrete analytic signal recovers the exact constant envelope `2.0` and carrier angular frequency `3.927` radians per second on the pure wave (`GF = 0`), whereas the modulated wave group raises `GF` sharply (`0.807`) and yields multi-second envelope runs. See [nonstat-decay](@manual) and [nonstat-groups](@manual).

## Test rescaled waiting-time collapse across multiple wave thresholds

Synthesise a narrowband Gaussian sea with [`gaussian_signal`](@ref) and test whether declustered waiting times across thresholds `1.0`, `1.4`, and `1.8` collapse onto a shared curve after dividing by each level's mean wait, using [`rescaled_waits`](@ref), following [Corral2004](@cite) and [Bunde2005](@cite).

[tut_nonstationary-5](@example)

[The left panel shows the first 240 seconds of waiting time. The right panel shows four mean waits at each level. The ochre segment marks the largest remaining gap, 0.156. All three samples come from one record.](@drawing:return_curves)

Compare the [three survival curves](@data:return_curves) before and after rescaling.

Mean waiting times lengthen substantially with threshold height while the rescaled empirical distributions stay close across levels (`collapse_distance < 0.25`). In field or laboratory analyses, test `virtual_origin = true` before declaring exponential decay, verify that spectra have a resolved front before optimising `(a, b)` in [`self_similar_collapse`](@ref), prefer `B_n` on short event records, and pair [`groupiness_factor`](@ref) with [`rescaled_waits`](@ref) to connect continuous envelope modulation to discrete extreme-event clustering.
