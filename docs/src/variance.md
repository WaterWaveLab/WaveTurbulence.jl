<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Does the variance wander?

High waves can come in bursts. A gauge records both the rapid change of elevation and the slower change of its scale. See [variance](@manual) for the distinction.

[variance](@example)

Read the four labelled times in seconds. The first is the decay of elevation, the second a width for measuring local variance, the third a decay time for log scale and the fourth the imposed block duration. The next line estimates the variance of log scale twice. Its prescribed value is 0.25.

## Separate the clocks

For `x = m + σg` assume that `g` is a stationary standard Gaussian process independent of a positive stationary scale `σ`. The function [`correlation_time`](@ref) measures the first decay to `1/e` and the area to the first zero using the sample autocorrelation conventions of [Percival2020a](@cite), pp. 72–73 and 166. The function [`variance_memory`](@ref) subtracts `π²s²/8` from the covariance of `ln|x − m|` at each lag, where `s` is the mean sign product at positive lags and equals one at zero lag. See [var-arcsine](@manual). For independent blocks of `L` samples the population decay occurs at `(1 − 1/e)L` samples.

The function [`lognormal_mixture`](@ref) fits a Gaussian with lognormal scale as in [Castaing1990](@cite). Use at least two occupied magnitude cells. Its error and comparison with a Gaussian fitted to those same cells assume independent observations. See [var-mixture](@manual), [Self1987](@cite) and the [mixture comparisons](@data:mixtures).

## Choose a width

[Symbols compare the first crossing of three with the width giving the smallest mean squared error in log variance. Bars show one standard deviation across twelve records.](@drawing:variance)

The function [`variance_time`](@ref) returns the first upward crossing of three by [`local_kurtosis`](@ref), or `nothing`. The [window measurements](@data:windows) show where the crossing fails. See [var-kurtosis](@manual), [Beck2005](@cite) with [Beck2006](@cite), and [VanderStraeten2009](@cite).

The function [`local_precisions`](@ref) gives the reciprocal variances. A constant window gives infinity. Pass finite positive values to [`fit_precisions`](@ref), which compares the three superstatistical precision classes introduced by [Beck2003](@cite), pp. 269–271, and tested on time series by [Beck2005](@cite). The field `inverse_chi_square.rate` identifies the gamma rate for reciprocal precision even if the mean precision diverges. Even a stationary Gaussian signal gives a distribution of precisions. See [var-precisions](@manual).

[variance](@notation)
