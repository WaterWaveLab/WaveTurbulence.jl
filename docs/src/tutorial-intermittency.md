<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on roughness, intermittency, and wandering variance

Distinguish persistent Gaussian scaling from a bursty sea with wandering local variance, choose the right averaging window, and recover how long bursts persist.

Start Julia as in [the first example](index.md). Run the five steps in order in one session. You need only WaveTurbulence and the standard `Random` library. The complete script is `docs/examples/tut_intermittency.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. See [tutorial-intermittency](@manual) for the printed version.

## Check a persistent Gaussian baseline

Generate `16,384` increments of fractional Gaussian noise at `H = 0.85` using [`fractional_noise`](@ref), following [Mandelbrot1968](@cite) and the circulant method of [DAVIES1987](@cite). For this smooth Gaussian path `cumsum(fgn_inc)`, structure-function exponents follow `ζ_p = pH`, increment flatness stays near `3` as discussed in [Frisch1995](@cite), pp. 58–59, and [`local_kurtosis`](@ref) never crosses `3`. Compare [`detrended_fluctuation`](@ref) on the increments against [`structure_functions`](@ref) on the path.

[tut_intermittency-1](@example)

The matched detrended fluctuation estimator of [Peng1994](@cite) and [Kantelhardt2001](@cite) recovers `H = 0.844 ± 0.008`, the second-order structure function gives `0.842`, lag-one flatness is `2.89`, and [`variance_time`](@ref) returns `nothing` because no window kurtosis crosses three. See [scales-dfa](@manual) and [scales-error](@manual).

## Separate fast carrier memory from slow variance memory

Construct a synthetic bursty sea sampled every `0.5` seconds (`60,000` samples in total) by multiplying a correlated Gaussian carrier (`ρ = 0.8`, theoretical `1/e` decay `−dt / ln(0.8) ≈ 2.24` seconds) by independent lognormal scale blocks of standard deviation `λ = 0.5` (`λ² = 0.25`) lasting `L = 200` samples (`100` seconds) each. Predict the carrier correlation time, the Castaing lognormal spread of [Castaing1990](@cite), pp. 184–185, and the `1/e` decay time `(1 − 1/e) L dt ≈ 63.2` seconds of [`variance_memory`](@ref).

[tut_intermittency-2](@example)

[Compare the same Gaussian carrier before and after multiplication by a scale held fixed for 100 seconds. Alternating bands mark the first six blocks. The fifth amplifies fluctuations that were already present.](@drawing:variance_blocks)

The [paired traces](@data:carrier) include the prescribed variance of each block.

The two clocks separate cleanly: [`correlation_time`](@ref) decays in `2.14` seconds, whereas [`variance_memory`](@ref) decays in `60.3` seconds (close to `63.2` seconds) after subtracting the carrier sign correction `π² s(τ)² / 8` proved in [var-arcsine](@manual). Both [`lognormal_mixture`](@ref) (`0.231`) and the zero-lag spread (`0.22`) recover the prescribed `λ² = 0.25`.

## Trigger three classic analysis traps

Three mistakes frequently distort scaling and superstatistical studies. First, passing a cumulative path instead of its first differences into [`detrended_fluctuation`](@ref) drives the matched exponent against its upper boundary `0.999`. Second, reading [`variance_time`](@ref) of [Beck2005](@cite) and [VanderStraeten2009](@cite) as the block persistence underestimates the `100`-second duration because `w_opt ≈ √(6 m₂ L / V)` balances sampling noise against block jumps. Third, calling [`local_precisions`](@ref) and [`fit_precisions`](@ref) on a completely steady Gaussian noise still yields a spread of precisions following an inverse chi-square law with `k = w − 3`.

[tut_intermittency-3](@example)

All three traps appear clearly: detrending the path saturates at `0.999`, [`variance_time`](@ref) crosses three at `48.4` seconds rather than `100` seconds, and the steady white record yields `:inverse_chi_square` with `k = 17.1` for `w = 20` (matching `w − 3 = 17`). See [var-kurtosis](@manual) and [var-precisions](@manual).

[The shaded window slides over 97 readings at a time. The variance at its centre follows the jump at 400 seconds but rounds off the edges. The precision fit uses separate, non-overlapping windows.](@animation:variance_scan)

The [sliding estimates](@data:moving_variance) give the first and last sample times of each window.

## Recover the exponent, precision law, and block duration

Pass `diff(fgn_path)` to [`detrended_fluctuation`](@ref), use the crossing width `w_opt` from [`variance_time`](@ref) specifically for non-overlapping [`local_precisions`](@ref) windows, compare the three superstatistical classes of [Beck2003](@cite), pp. 269–271, with [`fit_precisions`](@ref), and convert the memory decay into block duration by dividing by `1 − exp(−1)`.

[tut_intermittency-4](@example)

[Local kurtosis crosses three near 48 seconds while the steady fractional noise stays below three on the left, and the log-scale covariance tracks the triangular block theory on the right.](@drawing:tut_intermittency)

Download the [local kurtosis curves](@data:tut_intermittency_kt) and the [log-scale covariance](@data:tut_intermittency_mem). Differencing restores `H = 0.845`, non-overlapping windows of `97` samples identify `:log_normal` precision with log standard deviation `s = 0.93` (close to `2λ = 1.0`), and the memory estimate infers a `95.5`-second block duration against the true `100` seconds.

## Thin correlated samples and transfer to real measurements

Because [`lognormal_mixture`](@ref) computes standard errors and Gaussian `p`-values assuming independent observations, correlated samples make its nominal error artificially tight. Thin the bursty trace by taking every tenth sample (five seconds apart, longer than the `2.14`-second carrier decay) and compare its standard error and lag-one increment flatness with the unthinned record.

[tut_intermittency-5](@example)

Thinning preserves `λ² = 0.23` while widening the standard error by more than three times (`0.0147` versus `0.0046`), and the bursty lag-one flatness (`8.39`, close to `3 exp(4λ²) ≈ 8.15`) contrasts sharply with the Gaussian baseline (`2.89`), matching the experimental intermittency signature noted in [Falcon2007a](@cite). On real gauge traces, always supply increments (not raw elevations) to [`detrended_fluctuation`](@ref), check whether `exponent` approaches `0.999`, treat [`variance_time`](@ref) strictly as an averaging window rather than a persistence time, test against `:phases` surrogates before claiming wandering variance, and thin out carrier correlations before citing the `p`-value of [`lognormal_mixture`](@ref).
