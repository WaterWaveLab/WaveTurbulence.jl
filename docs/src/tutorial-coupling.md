<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on phase locking, bound waves and timescales

Separate resonant phase-locked wave interactions from linear random seas, split free waves from bound harmonics in space–time spectra, and classify whether a wave field sits in the kinetic, discrete, viscous, or strongly nonlinear regime.

Start Julia as in [the first example](index.md). Run the five steps in order in one session. You need only WaveTurbulence and the standard `Random` library. The complete script is `docs/examples/tut_coupling.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. See [tutorial-coupling](@manual) for the printed version.

## Detect a phase-locked triad against random phases

A power spectrum cannot distinguish three waves with locked phases `φ₃ = φ₁ + φ₂ + φ₀` from three independent waves with identical amplitudes. Build two forty-eight-segment records sharing the same Fourier moduli at modes `5`, `7`, and `12`, one with constant phase offset `φ₀ = 0.5` radians and one with fresh random phases at mode `12`, and compare them with [`bicoherence`](@ref), following [Kim1979](@cite), Eq. (19), and [Elgar1985](@cite), Eqs. (2.9)–(2.13).

[tut_coupling-1](@example)

[Squares show the free triad. For the locked triad, the parent phases sum to 0.5 radians less than the phase of mode 12. For the quartet, the phase sum of modes 3 and 4 exceeds that of modes 2 and 5 by 0.35 radians. Both offsets are taken modulo a full turn.](@drawing:phase_offsets)

Compare the [individual phase offsets](@data:phase_offsets) before averaging over the ensemble.

The phase-locked triad attains squared bicoherence `1.0` with biphase `−0.5` radians, far above the ninety-five per cent threshold `3/48 = 0.0625`, whereas the independent-phase record stays below the significance floor despite carrying the exact same power spectrum.

## Measure four-wave coherence and split bound harmonics from free waves

In deep-water gravity wave turbulence, quadratic three-wave resonances are absent and transfer proceeds through resonant quartets `k₁ + k₂ = k₃ + k₄` as measured by [Aubourg2017](@cite), Eq. (11), and [Falcon2022](@cite), Section 8. Build a forty-eight-snapshot ensemble with one locked quartet `(2, 5, 3, 4)` at phase offset `0.35` radians, then build a space–time field combining two free deep-water waves (`ω = √k`) with their bound second harmonics (`2k`, `2√k`) and partition total power with [`tricoherence`](@ref) and [`bound_free_split`](@ref), following [Herbert2010](@cite).

[tut_coupling-2](@example)

[The percentage locates the centre of each moving window. The upper window scans 64 time samples and the lower one scans a spatial period. Dashed lines isolate mode 12 above and modes 3 and 4 below.](@animation:locked_scan)

The [mode sums](@data:locked_modes) isolate the triad and quartet. The scan repeats each periodically, omitting the unrelated spatial modes 1 and 6.

The locked quartet yields unit squared tricoherence and exact triphase `0.35` radians while the uncoupled quartet has squared tricoherence below `0.25`. The function [`bound_free_split`](@ref) accounts for one hundred per cent of the resolved variance as disjoint free, bound, and residual shares.

## Catch a trivial quartet permutation and an unwindowed ridge jump

Two traps distort higher-order coupling diagnostics. First, passing a trivial permutation `(2, 5, 2)` (so `k₄ = 5`) into [`tricoherence`](@ref) pairs the same two modes against themselves and produces squared tricoherence `1.0` even for a purely linear random-phase sea. Second, running [`dispersion_ridge`](@ref) across the whole frequency axis at wavenumber `k = 4`, where only the bound second harmonic (`ω = 2√2 ≈ 2.828`) is excited and no free wave exists at `ω_lin(4) = 2`, mistakes the bound harmonic for a large positive nonlinear frequency shift.

[tut_coupling-3](@example)

The trivial permutation returns `1.0` on a linear sea while the distinct quartet stays low, and the unwindowed ridge at `k = 4` picks up the bound harmonic. The measured shift is `0.809` radians per second above the linear curve.

## Recover the free ridge and measure spectral broadening

Restrict [`dispersion_ridge`](@ref) and [`spectral_broadening`](@ref) to a local window `window = 0.4` around the linear curve `ω = √|k|`, use three-point `:logparabolic` refinement, and compare half-maximum broadening (`:fwhm`) with the local root-mean-square width (`:rms`) and implied nonlinear time `1/δω`, following [Herbert2010](@cite) and [Falcon2022](@cite), Section 5.1.

[tut_coupling-4](@example)

[Only the triad at indices 5, 7 and 12 has power in all three modes. Its squared bicoherence is 1 for locked phases and 0.003 for independent phases. The square root of relative density reveals the weaker bound harmonics at wavenumbers 4 and 6.](@drawing:tut_coupling)

Download the [bicoherence comparison](@data:tut_coupling_bi) and the [space–time dispersion slice](@data:tut_coupling_disp). The other rows of the bicoherence table normalise roundoff at unexcited modes. The windowed log-parabolic ridge recovers `ω_lin(2) = √2 ≈ 1.414` accurately and supplies finite nonlinear timescales from both broadening definitions. See [coupling-coherence](@manual) and [coupling-dispersion](@manual).

## Classify the physical timescale hierarchy of a wave tank

Before interpreting a measured slope as a weak-turbulence cascade, check whether `τ_L ≪ τ_NL ≪ τ_d` and `τ_NL ≪ 2 τ_disc` using [`turbulence_timescales`](@ref), following [Pan2017](@cite) and [Falcon2022](@cite), Sections 5.1–5.3. Compare bulk viscous damping against an inextensible contaminated surface film (`surface_film = true`) across laboratory gravity and capillary wavenumbers.

[tut_coupling-5](@example)

Surface contamination shortens the damping time sharply at intermediate wavenumbers, and short gravity waves cross from kinetic turbulence into dissipation or strong nonlinearity. Always check non-trivial quartets, window the dispersion ridge around the linear branch before reading shifts, inspect the bound-wave fraction before fitting slopes, and verify the four-clock hierarchy across the full resolved wavenumber band.
