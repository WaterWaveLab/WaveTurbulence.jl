<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on two-dimensional spectra and wave-turbulence benchmarks

Compute radial and directional spectra of two-dimensional wave fields, verify two-dimensional radial fluxes, and compare observed slopes and steepnesses against exact Kolmogorov–Zakharov, Phillips, thermal-equilibrium, and breakdown laws.

Start Julia as in [the first example](index.md). Run the five steps in order in one session. You need only WaveTurbulence and the standard `Random` library. The complete script is `docs/examples/tut_spatial2d.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. See [tutorial-spatial2d](@manual) for the printed version.

## Evaluate exact Kolmogorov–Zakharov, Phillips and thermal benchmarks

Before measuring a two-dimensional field, compute the exact analytical targets with [`kz_slopes`](@ref), [`phillips_spectrum`](@ref), and [`thermal_equilibrium`](@ref), following [Phillips1958](@cite), [Zakharov1967](@cite), [Zakharov1992](@cite), [Nazarenko2011](@cite), Chapter 9, and [Falcon2022](@cite), Eqs. (7)–(11). Check exact rational slopes for direct gravity, inverse gravity, and direct capillary cascades, confirm that the general `(N, b)` interface matches, and compare the frequency and wavenumber exponents of Phillips saturation.

[tut_spatial2d-1](@example)

Exact rational arithmetic preserves `S_ω = −4`, `−11/3`, and `−17/6` for the three classic cascades alongside the gravity–capillary crossover wavenumber near `367` inverse metres in water, while Phillips saturation gives `ω^(−5)` and `k^(−3)` and Rayleigh–Jeans equilibrium scales as `T/ω`.

## Measure radial energy and directional spread on two-dimensional snapshots

Build two periodic snapshots on `[0, 2π)²`. Compare a beam at `45` degrees with four waves of equal amplitude on four axes. Check Parseval variance conservation with [`isotropic_spectrum`](@ref) and measure the directional spread using [`directional_distribution`](@ref), following [Longuet-Higgins1957](@cite), [Holthuijsen2007](@cite), Section 6.3.4, and [Herbert2010](@cite).

[tut_spatial2d-2](@example)

[Both snapshots use the same elevation scale. Parallel crests reveal the beam axis. Superposing four axes produces isolated peaks even though the second directional moment vanishes.](@drawing:plane_fields)

The [two fields](@data:plane_fields) use the same 32 by 32 periodic grid.

The radial sum `sum(density) * Δk` matches the exact spatial variance to machine precision, the unidirectional beam recovers `45.0` degrees with axial moment `R2 = 1.0`, and the four-axis field gives `R2` near zero. The four axes cancel in this moment, yet the angular histogram still has eight distinct peaks.

## Catch real-field directional ambiguity and capillary normalisation factors

Two subtle pitfalls appear in two-dimensional diagnostics. First, a single real snapshot `cos(3x − 4y)` obeys conjugate symmetry so its first circular moment `R1` vanishes identically; only a complex wave field (or a time-resolved movie) resolves forward versus backward propagation (`R1 = 1`). Second, the two capillary thermal-equilibrium elevation laws quoted in [Falcon2022](@cite), Section 4.3, `T/(2πσk)` and `2T/(3σω)`, differ by an explicit factor of `2π` after changing variables with `ω ∝ k^(3/2)`.

[tut_spatial2d-3](@example)

The real snapshot gives `R1 = 0` and `R2 = 1` whereas the complex exponential gives `R1 = 1`, and the ratio of the two published capillary equilibrium forms reproduces `2π ≈ 6.2832` exactly.

## Resolve two-dimensional space–time spectra and conservative radial fluxes

Extend the analysis to a periodic three-dimensional movie `u[x, y, t]` with [`space_time_spectrum_2d`](@ref) and track a conservative two-dimensional modal exchange with [`cumulative_flux_2d`](@ref), following [Herbert2010](@cite) and [Zakharov1992](@cite), Section 2.2.1.

[The surface changes as two Fourier coefficients rotate at different rates. Their radii stay at 0.5 and 0.3. Each cell is one sample, with wine at −1.6 and navy at 1.6.](@animation:plane_rotation)

Read the [elevations](@data:plane_movie) in groups of 16 rows, one group per time in the [mode record](@data:plane_modes). Each row runs along the horizontal axis.

[tut_spatial2d-4](@example)

[The left panel compares four frequency slopes. A real snapshot gives two opposite peaks for a single beam. Its 45-degree axis falls on a bin edge, so the peaks appear at the bin centres of 50 and 230 degrees.](@drawing:tut_spatial2d)

Download the [benchmark slope comparison](@data:tut_spatial2d_bench) and the [directional distribution curves](@data:tut_spatial2d_dir). The two-dimensional space–time spectrum recovers the radial wavenumber and angular frequency of the dominant wave, and the radial flux closes cleanly to zero at the largest shell while showing negative inverse flux below the source and positive direct flux above it. See [spatial2d-spectra](@manual) and [spatial2d-benchmarks](@manual).

## Locate the weak-turbulence breakdown scale

Evaluate [`nonlinearity_ratio`](@ref) across gravity and capillary wavenumbers at fixed energy flux following [Biven2003](@cite), [Newell2011](@cite), and [Falcon2022](@cite), Section 5.1.

[tut_spatial2d-5](@example)

Gravity nonlinearity grows with wavenumber and breaks down at short waves above `k_br`, whereas capillary nonlinearity grows toward long waves and breaks down below its critical wavenumber. In every two-dimensional study, check Parseval conservation on [`isotropic_spectrum`](@ref), inspect `R2` (or `R1` for complex fields) before claiming isotropy, verify that [`cumulative_flux_2d`](@ref) closes to zero, and compare observed exponents only inside the weak-nonlinearity window `ratio < 1`.
