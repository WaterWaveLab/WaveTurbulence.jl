<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Fit a spectral slope

Choose an interval before fitting a power law. The spread of an exponent can be small even when the spectrum curves across that interval.

[slopes](@example)

The prescribed spectrum approaches the Kolmogorov slope `−5/3` at high frequencies, discussed in [Frisch1995](@cite), pp. 58–59. Read the exponent, its standard error and the residual scatter, followed by the number of points. The last check fits values spanning 32 orders of magnitude.

## Fit the band

Give [`power_law`](@ref) the result of [`spectrum`](@ref) or [`wavenumber_spectrum`](@ref), or two vectors. The fit to `y ≈ A xᵇ` uses positive abscissae between `from` and `to` inclusive. At least three points and two distinct abscissae are needed.

The default assumes nonnegative ordinates with common relative scatter. A finite unique likelihood slope needs positive ordinates on both sides of the geometric centre. The option `:logarithms` requires every ordinate to be positive. See [slopes-estimators](@manual) and [Percival2020a](@cite).

## Judge the uncertainty

[With two degrees of freedom the likelihood fit has less scatter. At six points both methods miss the nominal coverage of 95%.](@drawing:slopes)

The [slope measurements](@data:slopes) separate independent points from estimates on the same spectrum. For a temporal spectrum `independent` accounts approximately for the ties between neighbouring bins. Compare the scatter of the likelihood fit with `√(2/freedom)`. A large discrepancy warrants a look at the residuals. See [slopes-error](@manual).

A power law alone cannot identify a cascade, since wave-breaking equilibrium ranges such as the spectrum of [Phillips1958](@cite), p. 426, also produce power laws without weak-turbulence energy transfer. Check the spectral variable, the scale range and the transfers against the constant-flux Kolmogorov–Zakharov spectra of [Zakharov1967](@cite), [Zakharov1992](@cite) and [Nazarenko2011](@cite), p. 140. See [slopes-kz](@manual) and [cascades](@manual).

[slopes](@notation)
