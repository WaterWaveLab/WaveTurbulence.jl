<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Which waves are phase-locked?

Power spectra measure how variance is distributed across frequencies, yet they discard every phase relation between waves. Higher-order coherence, space–time ridge tracking, bound–free separation, and physical timescale ratios tell resonant cascades apart from bound harmonics, viscous decay, and finite-basin effects. See [coupling](@manual) for the derivations.

[coupling](@example)

The first printed line confirms unit squared bicoherence and biphase `−0.4` radians for a synthetic phase-locked triad against the ninety-five per cent noise threshold. The second line separates the free deep-water wave from its bound second harmonic and classifies the kinetic regime at two wavenumbers.

## Three-wave and four-wave coherence

The function [`bicoherence`](@ref) evaluates the normalised squared bicoherence `b²(ω₁, ω₂)` and biphase `β(ω₁, ω₂)` on Welch segments of a time series or ensemble snapshots of a periodic field, following [Kim1979](@cite), p. 123, Eq. (19), and [Elgar1985](@cite), Eqs. (2.9)–(2.13). Entries whose sum `ω₁ + ω₂` leaves the resolved grid are flagged with `valid = false`. For `M` independent realisations with exchangeable amplitude profiles the nominal squared-coherence background is `1/M` and the heuristic ninety-five per cent reference level is `3/M` (unattainable for `M < 4`); overlapping tapered segments reduce the effective independent count.

When dispersion forbids three-wave resonances, as for deep-water surface gravity waves, [`tricoherence`](@ref) measures four-wave phase locking `ω₁ + ω₂ = ω₃ + ω₄` on explicit quartet lists or two-dimensional slices at fixed `ω3` or `k3`, following [Aubourg2017](@cite), Eq. (11), and [Falcon2022](@cite), Section 8. Supply non-trivial quartets whose incoming and outgoing pairs are distinct, since permuting the same pair yields trivial unit coherence even in a linear sea. See [coupling-coherence](@manual).

## Dispersion ridge, broadening and timescales

Given a space–time spectrum from [`space_time_spectrum`](@ref) or [`space_time_spectrum_2d`](@ref), the function [`dispersion_ridge`](@ref) locates the empirical peak frequency `ω_peak(k)` with optional parabolic, log-parabolic, or centroid sub-bin refinement and reports its shift from linear gravity–capillary dispersion [Holthuijsen2007](@cite), Eq. (5.4.40), or any custom callable `dispersion(k)`. As a fixed-wavenumber analogue of the fixed-frequency spatial scans of [Herbert2010](@cite), p. 2, the function [`spectral_broadening`](@ref) measures the angular width `δω(k)` by half-maximum crossings (`:fwhm`) or local root-mean-square spread (`:rms`) and forms the implied nonlinear timescale `1/δω`, following [Falcon2022](@cite), Section 5.1.

The function [`bound_free_split`](@ref) partitions total space–time spectral power (giving the temporal Nyquist bin half weight whenever `nyquist = true`) into three disjoint shares: free waves near `dispersion(abs(k))`, bound harmonics near `n*dispersion(abs(k)/n)` (or along a signed carrier line `ω = carrier*k`), and residual background, following [Herbert2010](@cite) and [Falcon2022](@cite), Section 8. Finally, [`turbulence_timescales`](@ref) compares the linear time `1/ω`, the nonlinear time `τ_NL`, the bulk or surface-film viscous damping time `τ_d`, and the reflecting-basin discreteness time `L/(π|c_g|)` of [Pan2017](@cite) and [Falcon2022](@cite), Sections 5.1–5.3, labelling each wavenumber as `:kinetic`, `:mesoscopic`, `:discrete`, `:dissipative`, or `:strongly_nonlinear`. See [coupling-dispersion](@manual) and [coupling-timescales](@manual).

[coupling](@notation)
