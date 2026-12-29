<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# How does energy spread in two dimensions?

Surface waves propagate across a two-dimensional plane, so radial shell averaging, angular spread, radial flux, and dimensional benchmarks are needed to tell isotropic cascades apart from narrow directional beams, breaking saturation, or thermal equilibrium. See [spatial2d](@manual) for the proofs.

[spatial2d](@example)

The first printed line checks exact Parseval energy conservation, the `45`-degree wave axis, and unit axial alignment `R2` for a two-dimensional cosine field. The second line evaluates a conservative two-dimensional radial flux, compares the gravity Kolmogorov–Zakharov frequency exponent `−4` with Phillips saturation `−5`, and tests weak nonlinearity at two wavenumbers.

## Radial spectra, directionality and flux

The function [`isotropic_spectrum`](@ref) integrates two-dimensional spatial Fourier powers over concentric radial shells of width `Δk`, conserving mean spatial variance for real snapshots and mean squared modulus for complex snapshots while reporting block standard errors and shell anisotropy, following [Herbert2010](@cite) and [Falcon2022](@cite). The function [`directional_distribution`](@ref) computes unbinned circular moments `R1` and `R2`, mean direction, circular spread, and normalised angular density inside any wavenumber band `k_range`, following [Longuet-Higgins1957](@cite) and [Holthuijsen2007](@cite), Section 6.3.4.

For time-resolved two-dimensional movies, [`space_time_spectrum_2d`](@ref) combines tapered [Welch1967](@cite) temporal segments with radial shell summation to produce a radial-wavenumber versus frequency density ready for [`dispersion_ridge`](@ref) and [`bound_free_split`](@ref). Given two-dimensional modal transfer rates, [`cumulative_flux_2d`](@ref) sums inward and outward exchange across circles of constant `|k|` following [Zakharov1992](@cite), Section 2.2.1, and [Nazarenko2011](@cite). See [spatial2d-spectra](@manual).

## Analytical benchmarks and breakdown

The function [`kz_slopes`](@ref) returns exact rational Kolmogorov–Zakharov exponents `E_k`, `S_k`, `S_ω`, flux exponents, and parameter exponents for `:gravity_direct`, `:gravity_inverse`, `:capillary_direct`, or any homogeneous `N`-wave dispersion `ω = a k^b`, together with the gravity–capillary crossover wavenumber `√(ρg/σ)` and wave-breaking flux `(σg/ρ)^(3/4)`, following [Zakharov1967](@cite), [Newell1992](@cite), [Nazarenko2011](@cite), Chapter 9, and [Falcon2022](@cite), Eqs. (7)–(11).

The function [`phillips_spectrum`](@ref) evaluates the wave-breaking saturation laws `α g² ω^(−5)` and `(α/2) k^(−3)` of [Phillips1958](@cite), Eq. (5), and [Holthuijsen2007](@cite), p. 162. The function [`thermal_equilibrium`](@ref) evaluates the Rayleigh–Jeans action and energy equilibria of [Zakharov1992](@cite), Eq. (2.2.12b), and [Nazarenko2011](@cite), Eq. (9.3), together with the capillary elevation benchmarks quoted in [Falcon2022](@cite), Section 4.3. Finally, [`nonlinearity_ratio`](@ref) computes `ε_NL(k)` from spectral broadening, elevation steepness `√(k³ S_k)`, or constant-flux scalings and locates the breakdown wavenumber `ε_NL = 1`, following [Biven2003](@cite), [Newell2011](@cite), and [Falcon2022](@cite), Sections 2 and 5.1. See [spatial2d-benchmarks](@manual).

[spatial2d](@notation)
