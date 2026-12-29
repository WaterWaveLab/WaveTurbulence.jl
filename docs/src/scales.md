<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Measure scaling across lags and windows

Use increments for detrended fluctuation analysis and the path itself for structure functions. Both recover the same population exponent in the following Gaussian model.

[scales](@example)

The first three lines give the estimated exponent and its error. Compare the next four values with the prescribed `H = 0.75` and the last with the Gaussian flatness of three.

## Simulate a path

The call [`fractional_noise`](@ref) generates increments with variance one for `0 < H < 1`. Their sum over `ℓ` samples has variance `ℓ^(2H)`. To use the convention of [Mandelbrot1968](@cite), equation (3.2), multiply each increment by `√V_H`, where `V_H` is the variance of a unit increment in that convention. This changes the amplitude and leaves `H` unchanged.

See [scales-fgn](@manual) for the covariance and the simulation method of [DAVIES1987](@cite) and [Percival2020a](@cite).

For the path, [`structure_functions`](@ref) estimates absolute moments of differences at integer lags. Their powers of lag are `pH` for order `p` in the Gaussian model. Avoid negative orders for quantised data with zero increments. See [scales-structure](@manual), [Frisch1995](@cite), pp. 58–59 and 131–132, and the experimental wave-turbulence intermittency study by [Falcon2007a](@cite), pp. 1–3.

## Compare the estimates

[Root mean square errors over 200 records of 10,000 samples at each exponent. Errors from structure functions grow near the persistent end of the range.](@drawing:scales)

For increments, [`detrended_fluctuation`](@ref) removes a polynomial from the running sum in each window. The minimum width is `order + 3` samples. The default matches the exact mean squared fluctuation of fractional noise at each width. The option `:corrected` uses the white noise correction and `:plain` fits an uncorrected slope. See [Peng1994](@cite), [Kantelhardt2001](@cite), [Kantelhardt2002](@cite), pp. 88–90, and [scales-dfa](@manual).

Both methods estimate errors by omitting one part of the record at a time. Strong dependence can defeat this check. At `H = 0.9` the nominal 95% interval for the second-order structure estimate covered the truth in 51.5% of the longer [test records](@data:exponents). See [scales-error](@manual).

[scales](@notation)
