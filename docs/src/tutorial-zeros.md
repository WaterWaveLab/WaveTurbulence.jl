<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on wave-zero density, charge screening and fourth-order topology

Predict Gaussian zero density, separate dispersion curvature from broadening, measure cutoff laws and charge screening, avoid time-join and radial-flatness traps, and track excursion Euler curves.

Start Julia as in [the first example](index.md). Run the five steps in order in one session. You need only WaveTurbulence and the standard `Random` library. The complete script is `docs/examples/tut_zeros.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. See [tutorial-zeros](@manual) for the printed version.

## Separate dispersion curvature from broadening and check ultraviolet cutoffs

Evaluate the exact anisotropic Kac–Rice zero density and variance split on a broadened dispersive triad with [`zero_density_gaussian`](@ref) ([Berry1978](@cite), pp. 28 and 34; [Azais2008](@cite), Theorem 6.2), and compare power-law cutoff regimes across deep-water gravity waves, inverse-cascade slopes, ultraviolet-convergent tails, and nondispersive affine branches with [`zero_density_cutoff`](@ref) ([Majda1997](@cite), Eq. (2.3)).

[tut_zeros-1](@example)

The mixed triad reports a `4.1` per cent dispersion-curvature share alongside `95.9` per cent broadening, the unidirectional deep-water `k^(−5/2)` law recovers exponent `0.25` and constant `1.5`, the two-sided `k^(−1)` law recovers `1/√2 ≈ 0.7071`, and the affine branch returns exact zero density.

## Measure topological charge screening against the exact Berry–Dennis law

Verify that the isotropic Berry–Dennis charge pair correlation agrees to machine precision with the general four-by-four anisotropic Schur-complement formula even under nonzero complex carrier rotation using [`gaussian_charge_correlation`](@ref) ([Berry2000](@cite), Eqs. (2.23)–(2.24) and (4.47); [Dennis2003](@cite), Eqs. (4.7)–(4.9); [Foltin2003](@cite), Eq. (59); [Wilkinson2004](@cite), pp. 6764–6766), then average empirical pair correlations over twenty synthetic Gaussian tori with [`singularity_correlations`](@ref).

[tut_zeros-2](@example)

The anisotropic and isotropic correlation functions agree to `3.0 × 10⁻¹⁶`, the empirical cumulative screening integral at radius `4` (`−0.1605`) closely matches the exact limit `−1/(2π) ≈ −0.1592`, and `92.5` per cent of singularities have an opposite-charge nearest neighbour.

## Catch the unguarded time-join trap and the radial flatness trap

First, slicing a periodic Gaussian record in time creates an artificial end jump: evaluating [`zero_density_gaussian`](@ref) with `periodic = (true, true)` inflates the apparent density by over thirty per cent, whereas `periodic = (true, false), guard = 4` recovers the true interior density. Second, applying the strictly positive radial map `ψ_rad = (1 + h |G|²) G` (`h = 0.02`) moves no zeros at all yet lifts one-point flatness `F` sharply; evaluating [`fourth_order_topology`](@ref) ([Matsubara2003](@cite); [Matsubara2010](@cite); [Pogosyan2009](@cite); [Gay2012](@cite)) shows that gradient and mixed cumulants cancel the spurious intensity rise.

[tut_zeros-3](@example)

Wrapped time differentiation inflates `rho_true = 0.1642` up to `rho_wrap = 0.224` while the guarded open estimate restores `0.166`. On the radially sharpened field, flatness jumps by `+0.417` and the naive intensity term jumps by `+0.209`, yet the full four-term zero-density ratio shifts by only `−0.032`.

## Diagnose slow-spectrum modulation and the local-exceeds-global reversal

Juxtapose an energetic narrowband patch beside a quieter broadband patch and decompose `d_glob − d_area` with [`local_spectral_decomposition`](@ref), applying Minkowski's determinant inequality ([Horn2012](@cite), Theorem 7.8.21, p. 510).

[tut_zeros-4](@example)

[Nonnegative carrier spread and shape mixing keep the homogeneous sea below one on the left, while negative power–bandwidth covariance reverses the ratio above one on the two-patch field; the right panel shows the fourth-order cancellation of the radial flatness trap.](@drawing:local_decomp)

Inspect the [local decomposition terms](@data:local_decomp) and the [fourth-order radial cumulant breakdown](@data:radial_trap). While the homogeneous sea keeps `local_density / global_density = 0.9771 < 1`, negative power–bandwidth covariance (`−0.0751`) drives the two-patch field above one (`1.0732`), proving that spatial inhomogeneity can raise local zero density above the global Gaussian prediction. See [zeros-slow](@manual).

## Trace excursion Euler curves, fourth-order consistency and coherent offsets

Sweep amplitude thresholds `Q ∈ [0, 3.5]` on the Gaussian wave torus with [`euler_characteristic_curve`](@ref) ([Adler1981](@cite), Theorem 7.3.1; [Worsley1994](@cite), Corollary 3.6; [Adler2007](@cite), Theorem 15.10.1; [Fedele2012e](@cite)), verify exact `-e₄(0) / ρ_G = zero_ratio` in [`fourth_order_topology`](@ref), and test noncentral-`χ²` coherent-offset suppression `exp(−h² / 2)` at `h = 1.2` ([Taylor2006a](@cite), Lemma 5.1).

[tut_zeros-5](@example)

[Sweeping the threshold Q turns dark zero holes near Q = 0 into connected ridges around Q = 1 and isolated extreme crests above Q = 2 while the live marker traces the Euler characteristic curve on the right.](@animation:excursion_sweep)

[Empirical topological charge screening tracks the exact Berry–Dennis integral to −1/(2π) on the left, while the excursion Euler curve matches the exact Gaussian and coherent-offset kinematic curves on the right.](@drawing:tut_zeros)

Download the [screening integral table](@data:tut_zeros_screen), the [Euler characteristic curves](@data:tut_zeros_euler), the [excursion field snapshot](@data:excursion_field), and the [sweep curve](@data:excursion_curve). The Euler characteristic rises from `−93.0` dark zero holes at `Q = 0.2` to `+48.0` bright peaks before decaying across extreme crests, while adding a coherent offset `h = 1.2` lifts the empirical `Q = 0.2` Euler value to `−62.0` and suppresses the exact Gaussian zero density by `exp(−0.72) = 0.4868`. In practical wave analyses, always trim non-periodic ends with `guard`, never infer zero-density changes from one-point flatness alone without checking all four cumulant terms in [`fourth_order_topology`](@ref), test [`local_spectral_decomposition`](@ref) when wave packets vary across tiles, and inspect the full [`euler_characteristic_curve`](@ref) alongside [`singularity_correlations`](@ref). See [zeros-density](@manual), [zeros-screening](@manual), and [zeros-topology](@manual).
