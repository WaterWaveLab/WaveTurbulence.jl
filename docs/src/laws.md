<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Which law describes a wait?

Fit the same durations to the Weibull and exponential laws, then check whether the extra shape parameter earns its place.

## Compare two fits

[laws](@example)

[The six illustrative waits give a steep initial drop. The fitted curves differ most at short durations.](@drawing:laws)

The gain is the log likelihood of the first fit minus that of the second. If independent exponential waits generated the data, the large-sample probability of a gain this large would be about 0.27. With six observations this is a rough guide. See the [plotted survival probabilities](@data:laws) and [comparison](@manual).

## Keep the same observations

Give [`fit_waits`](@ref) positive times in one unit. Set `from` and `to` in that unit before fitting. The options are `:exponential` for the high-threshold Poisson baseline of [Leadbetter1983](@cite), p. 102, `:stretched` for the correlated return law of [Bunde2005](@cite), pp. 1–2, and [Altmann2005](@cite), p. 4, `:weibull` for the long-memory return distribution of [Santhanam2008](@cite), p. 4, `:qexponential` for the superstatistical shape of [Beck2003](@cite), p. 271, and [Manshour2016](@cite), p. 2, Eq. (1), and `:power` for power-law tails as in [Clauset2009](@cite). Powers require a positive lower cutoff. A power can increase on a finite interval. See [families](@manual) for the five densities.

Each complete wait contributes its density. With no upper cutoff an unfinished interval contributes its survival probability. With a finite upper cutoff the fit uses only complete waits in range. A limiting fit may have undefined standard errors. Use [`fitted_density`](@ref) and [`fitted_survival`](@ref) to evaluate it. See [transform-laws](@manual) for sampling and [fit](@manual) for estimation.

The comparison of nested laws uses the simpler model as its hypothesis. A one-sided parameter boundary can change the reference distribution, as in [Self1987](@cite), p. 608. The alternative comparison assumes distinct limits with equal expected log likelihood, as in [Vuong1989](@cite), pp. 318–320. Treat `p = nothing` as unavailable.

## Check a single law

The final number in the example is the largest gap between the empirical and fitted distribution functions. Because estimating parameters from the same sample invalidates standard Kolmogorov–Smirnov tables, as shown for exponential samples by [Lilliefors1969](@cite), pp. 387–388, the function [`goodness_of_fit`](@ref) simulates independent complete waits and refits each sample, keeping the cutoffs fixed. See [Clauset2009](@cite), p. 677, and [goodness](@manual). Reproduce the observation rule separately when censoring or dependence matters.

[laws](@notation)
