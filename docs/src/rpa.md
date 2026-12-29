<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Are the wave modes independent and monofractal?

Weak wave-turbulence theory assumes near-uniform independent phases and near-exponential modal intensities, while real wave fields can exhibit heavy amplitude tails, multifractal structure functions, and localised intermittent bursts. See [rpa](@manual) for the derivations.

[rpa](@example)

The first printed line confirms that a complex circular Gaussian mode yields normalised second intensity moment near one, fourth circular cumulant `c4` near zero, and a high Kuiper probability consistent with uniform phases. The second line evaluates the multifractal singularity width of a concave exponent sequence and detects a localised wave packet with wavelet flatness far above the unit baseline of a steady tone.

## Random-phase and modal statistics

The function [`mode_amplitude_pdf`](@ref) compares the normalised intensities `s = |a|²/⟨|a|²⟩` of a complex Fourier mode against the circular Gaussian exponential benchmark `exp(−s)` of [Nazarenko2011](@cite), Chapter 11, reporting empirical densities, survival probabilities, normalised moments `⟨s^p⟩/p!`, the Kolmogorov–Smirnov distance, and an optional [Lilliefors1969](@cite) bootstrap probability. Random phases alone do not guarantee exponential intensities, as emphasised by [Choi2005d](@cite), Section 2.1, and closure of heavy tails requires probability-conserving dynamics as analysed by [Eyink2012](@cite).

The function [`mode_cumulants`](@ref) computes empirical normalised moments, their excess above one, normalised intensity cumulants `κ_p/(p − 1)!` through order six, and the fourth circular cumulant `c4 = ⟨s²⟩/2 − 1` for a centred circular mode, following [Nazarenko2011](@cite), Section 11.1, and [Tanaka2013](@cite). Independently of amplitude, [`phase_uniformity`](@ref) tests marginal circular uniformity of nonzero mode phases using both the resultant-length test of [Rayleigh1880](@cite) and the rotation-invariant test of [Kuiper1960](@cite) with the Stephens adjustment [Press2007](@cite), p. 739, Eq. (14.3.25), catching opposite-phase bimodality that cancels in the Rayleigh vector sum. See [rpa-modes](@manual).

## Extended self-similarity, multifractality and wavelets

When finite-size or viscous effects shorten the direct inertial range, [`extended_self_similarity`](@ref) regresses `log S_p` against a reference structure function `log S_reference` following [Benzi1993](@cite), estimating relative exponents `ζ(p)/ζ(r)` and their intermittency departure `ζ(p)/ζ(r) − p/r` with matched-block jackknife errors when given the raw record.

Given structure-function orders and exponents, [`multifractal_spectrum`](@ref) evaluates the finite-order Legendre transform `D(h) = d + min_p (p h − ζ(p))` of [Frisch1995](@cite), p. 145, Eq. (8.47), and [Kantelhardt2002](@cite), reporting the singularity spectrum, its width, its peak Hölder exponent, and concavity. To pinpoint intermittent events in both scale and time, [`wavelet_intermittency`](@ref) applies the zero-mean-admissible continuous Morlet transform and computes the Local Intermittency Measure `LIM(s, t)` and scale-by-scale flatness of [Farge1992](@cite), Eq. (59), where a resolved steady tone gives flatness near `1`, a circular Gaussian field approaches `2` in large samples, and localised bursts produce sharp peaks. See [rpa-multifractal](@manual).

[rpa](@notation)
