<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on random phases, multifractality and wavelet bursts

Test whether complex Fourier modes follow circular Gaussian statistics and uniform phases, detect intermittency with extended self-similarity and multifractal singularity spectra, and locate individual bursts in time with continuous Morlet wavelets.

Start Julia as in [the first example](index.md). Run the five steps in order in one session. You need only WaveTurbulence and the standard `Random` library. The complete script is `docs/examples/tut_rpa.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. See [tutorial-rpa](@manual) for the printed version.

## Verify circular Gaussian mode statistics under random phases

Draw four thousand complex samples of a circular Gaussian Fourier mode and test them with [`mode_amplitude_pdf`](@ref), [`phase_uniformity`](@ref), and [`mode_cumulants`](@ref), following [Nazarenko2011](@cite), Chapter 11, [Lilliefors1969](@cite), [Rayleigh1880](@cite), and [Kuiper1960](@cite). Under this benchmark the normalised intensity `s = |a|²/⟨|a|²⟩` follows `exp(−s)`, giving `⟨s^p⟩/p! = 1` and `c4 = 0`.

[tut_rpa-1](@example)

The normalised second intensity moment stays near `1.0`, the fourth circular cumulant `c4` stays near `0.0`, and both the Lilliefors exponential test and the Kuiper phase test return non-significant probabilities.

## Separate heavy-tailed amplitude intermittency from phase coherence

As stressed by [Choi2005d](@cite), Section 2.1, uniform random phases do not force exponential mode intensities. Multiply independent uniform phases by lognormal amplitudes and rerun all three modal diagnostics, recalling also the probability-conserving tail analysis of [Eyink2012](@cite) and numerical checks in [Tanaka2013](@cite).

[tut_rpa-2](@example)

[The dotted line gives equal weight to each of 24 phase sectors. Both random ensembles spread around the circle. The two opposite phases tested next cancel exactly while occupying just two sectors.](@drawing:phase_sectors)

Compare the [sector fractions](@data:phase_sectors) on the two vertical scales.

The phase test remains fully consistent with circular uniformity (`p_kuiper > 0.05`), yet the normalised second moment jumps well above `2`, `c4` exceeds `1`, and the Lilliefors test rejects the Gaussian exponential law sharply.

## Catch bimodal phase locking that fools the Rayleigh test

A mode alternating between opposite phases `+i` and `−i` has zero vector mean, so the classic resultant-length test of [Rayleigh1880](@cite) returns `R = 0` and `p_rayleigh ≈ 1` even though the phases sit strictly on two points. Check how [`phase_uniformity`](@ref) exposes this trap through the rotation-invariant test of [Kuiper1960](@cite) while [`mode_cumulants`](@ref) flags the constant-amplitude sub-Gaussian cumulant `c4 = −0.5`.

[tut_rpa-3](@example)

Rayleigh's statistic vanishes completely while Kuiper's test rejects uniformity decisively (`p_kuiper < 1e-6`), illustrating why circular uniformity should never be judged by `R` alone.

## Measure extended self-similarity and multifractal singularity width

Compare a monofractal scaling sequence `ζ(p) = p H` against a concave lognormal multifractal law `ζ(p) = p H − (μ/2) p(p − 1)` using [`multifractal_spectrum`](@ref) ([Frisch1995](@cite), Eq. (8.47); [Kantelhardt2002](@cite)), and measure relative scaling exponents on a synthetic fractional Brownian path with [`extended_self_similarity`](@ref) ([Benzi1993](@cite)).

[tut_rpa-4](@example)

[Empirical mode intensity survival curves separate circular Gaussian modes from heavy-tailed modes on the left, while the local Morlet wavelet intermittency profile on the right pinpoints the wave burst at time 300.](@drawing:tut_rpa)

Download the [modal intensity survival curves](@data:tut_rpa_pdf) and the [wavelet intermittency profile](@data:tut_rpa_lim). The monofractal sequence collapses to zero singularity width, the concave sequence produces a broad positive singularity spectrum, and extended self-similarity recovers `ζ(4)/ζ(2) ≈ 2` with matched-block jackknife uncertainty. See [rpa-modes](@manual) and [rpa-multifractal](@manual).

## Locate a localised wave burst in time with Morlet wavelets

Structure functions and mode PDFs average over time and cannot say when an extreme packet arrived. Compare a steady pure cosine against the same cosine carrying a localised Gaussian packet centred at `t = 300` using [`wavelet_intermittency`](@ref), following [Farge1992](@cite), Eq. (59).

[tut_rpa-5](@example)

[The band extends one wavelet scale on either side of the centre. Local power reaches 13.6 times its mean at time 300, just as the carrier crosses zero. The dotted line marks the mean.](@animation:packet_scan)

Compare the [packet and scale](@data:packet) with the local power above. The band shows the scale of the measurement, while the calculation uses the full record.

The steady tone gives wavelet flatness `1.0`, whereas the localised packet raises flatness above `4` and places the maximum local intermittency measure right at `t = 300`. In practice, always pair [`mode_amplitude_pdf`](@ref) with [`phase_uniformity`](@ref) (reading Kuiper `p_kuiper` alongside Rayleigh `p_rayleigh`), verify concavity before interpreting a multifractal width, and inspect `peak_times` from [`wavelet_intermittency`](@ref) to confirm that extreme peaks are physical bursts rather than boundary jumps.
