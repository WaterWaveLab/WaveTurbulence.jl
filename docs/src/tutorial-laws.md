<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on choosing a waiting-time law

Compare five parametric return-time laws on the same range, verify right-censored exposure, and learn how goodness-of-fit testing catches when every candidate law fails.

Start Julia as in [the first example](index.md). Run the five steps in order in one session. You need only WaveTurbulence and the standard `Random` library. The complete script is `docs/examples/tut_laws.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. See [tutorial-laws](@manual) for the printed version.

## Draw clustered waits and fit the baseline

Generate 400 independent Weibull waiting times with scale `τ = 10` seconds and shape `c = 0.65`, representing clustered return intervals as studied by [Santhanam2008](@cite), p. 4. Compute the nonparametric [`survival_curve`](@ref) of [Kaplan1958](@cite), pp. 461–463, and the logarithmic histogram [`log_density`](@ref) for display, then fit individual durations directly with [`fit_waits`](@ref) as recommended by [Clauset2009](@cite), p. 677.

[tut_laws-1](@example)

[Read the first 24 waits in draw order. Several lie far below the ten-second scale marked by the dashed line, yet the twenty-third lasts over eighty seconds.](@drawing:wait_order)

The histogram integrates to `1.0` across its variable-width bins, and maximum likelihood recovers `c = 0.62 ± 0.024` and `τ = 9.78` seconds directly from the individual waits. Evaluating [`fitted_survival`](@ref) agrees with `exp(-(t/τ)^c)` to machine precision. See [families](@manual) and [transform-laws](@manual) for the five supported densities and their exact sampling formulas.

## Compare nested and non-nested laws

Fit `:stretched` (studied by [Bunde2005](@cite) and [Altmann2005](@cite)) and `:qexponential` (studied by [Beck2003](@cite) and [Manshour2016](@cite)) on the same interval `[0, ∞)`. Use [`compare_fits`](@ref) for both the nested Weibull-versus-exponential test and the non-nested Weibull-versus-q-exponential test of [Vuong1989](@cite), p. 318. Check absolute adequacy with [`goodness_of_fit`](@ref), which refits each synthetic draw following [Lilliefors1969](@cite), pp. 387–388, and [Clauset2009](@cite), p. 677.

[tut_laws-2](@example)

[Each tick marks a return. Short waits give steep steps near 90 and 150 seconds. The long twenty-third wait leaves the count at 22 when the clock reaches 250 seconds. Such groups occur even with independent draws.](@animation:wait_clusters)

Sum the [successive waits](@data:arrivals) to recover the arrival times.

Weibull improves the log likelihood over the exponential baseline of [Leadbetter1983](@cite), p. 102, by `101.66` units (`nested_p ≈ 3.9 × 10⁻⁴⁶`) and outperforms the q-exponential by `22.9` units under the Vuong comparison. The refitted bootstrap accepts Weibull (`gof_weibull_p = 0.09`) and rejects the exponential law (`gof_exp_p = 0.005`). See [comparison](@manual) and [goodness](@manual).

## Catch invalid ranges and a failing winner

Two mistakes often corrupt empirical waiting-time studies. First, fitting a power law from zero or comparing two laws fitted on different cutoffs violates likelihood normalisation; both raise `ArgumentError`. Second, winning a relative likelihood comparison does not prove that the winning law fits the data. Mix 200 fast storm waits (`τ = 1.5` seconds) with 200 calm waits (`τ = 45` seconds) and compare Weibull against exponential.

[tut_laws-3](@example)

Weibull beats the exponential law by `166.8` log-likelihood units, yet [`goodness_of_fit`](@ref) rejects Weibull cleanly (`gof_mix_weibull_p = 0.005`). Stopping after [`compare_fits`](@ref) would mistake the least bad candidate for a valid physical law.

## Isolate a regime and keep unfinished waits

Restrict the fit to the calm tail above `from = 15` seconds, where the storm component has decayed. Check both absolute adequacy and the effect of adding a single right-censored open calm longer than the largest observed wait.

[tut_laws-4](@example)

[The Weibull fit follows the first sample. In the mixture it beats the exponential in likelihood but fails the fit check. Beyond 15 seconds the shaded tail agrees with a separate exponential fit.](@drawing:tut_laws)

Download the [Weibull survival curves](@data:tut_laws_weib) and the [two-regime mixture curves](@data:tut_laws_mix). Above 15 seconds the single exponential passes the refitted goodness-of-fit check (`calm_gof_p = 0.44`) with `τ = 48.18` seconds, and including the open watch raises the scale to `50.69` seconds while keeping the Kaplan–Meier tail strictly positive (`km_tail = 0.0069`). See [fit](@manual) for censored likelihood accounting.

## Inspect a parameter-boundary collapse

Fit `:qexponential` (which restricts `1 < q ⩽ 2`) to waits drawn from a lighter-than-exponential Weibull distribution (`c = 1.4`). Observe how [`WaitFit`](@ref) records the simpler boundary law when the interior optimum leaves the parameter domain, following the boundary theory of [Self1987](@cite), p. 608.

[tut_laws-5](@example)

The fit snaps cleanly to its exponential boundary (`q = 1.0`, `limit = :exponential`), marks the boundary standard error as `NaN`, and yields `nested_p = 1.0`, while [`fitted_density`](@ref) and [`fitted_survival`](@ref) continue evaluating the limiting exponential smoothly. For real buoy or flume data, choose `from` and `to` in physical time units before inspecting log likelihoods, fit individual waits rather than binned histograms, inspect `f.limit` and `NaN` errors, pair [`compare_fits`](@ref) with [`goodness_of_fit`](@ref) and [`survival_curve`](@ref), and pass the whole [`WaitingTimes`](@ref) object when `to = Inf` so right-censored exposure is retained.
