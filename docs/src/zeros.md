<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# What controls the density and clustering of wave zeros?

Statistical topology links the density, charge screening, slow modulation, and excursion geometry of wave zeros directly to the spectrum and fourth-order cumulants of a sea. See [zeros](@manual) for the proofs and derivations.

[zeros](@example)

The first printed line evaluates the anisotropic Gaussian zero density of a synthetic complex wave field, the unidirectional deep-water `k^(−5/2)` cutoff constant near `1.5`, and the Berry–Dennis charge screening ratio at radius `3`. The second line confirms exact machine-precision closure of the three-term slow-spectrum Minkowski decomposition, the negative Euler characteristic driven by dark zero holes near `Q = 0.1`, and the fourth-order non-Gaussian zero-density ratio.

## Anisotropic Gaussian zero density and ultraviolet cutoffs

The function [`gaussian_complex_field`](@ref) synthesises stationary proper complex Gaussian wave fields from a continuous two-dimensional spectrum or discrete mode list. Given a complex field, a two-dimensional spectral density matrix, or discrete mode weights, [`zero_density_gaussian`](@ref) computes the exact anisotropic Kac–Rice zero density `ρ_G = √(det C) / (2π)` ([Berry1978](@cite), pp. 28 and 34; [Berry2000](@cite), Eq. (4.6); [Adler2007](@cite), Theorem 11.2.1; [Azais2008](@cite), Theorem 6.2), with optional trimmed `guard` margins on non-periodic axes to avoid temporal wrap-around bias, and separates `det C` into exact dispersion-curvature and conditional frequency-broadening shares.

For power-law spectra `n(k) ∝ |k|^(−γ)` and dispersion `ω(k) = c |k|^α` (including the one-dimensional Majda–McLaughlin–Tabak family of [Majda1997](@cite), Eq. (2.3)), [`zero_density_cutoff`](@ref) computes exact continuum and discrete integer-lattice bandwidths, scaling exponents, and asymptotic constants across ultraviolet-divergent, borderline, convergent, and affine-degenerate regimes. See [zeros-density](@manual).

## Topological charge pair correlations and screening

Opposite topological charges attract and screen one another over a correlation length. The function [`gaussian_charge_correlation`](@ref) evaluates both the closed-form isotropic Berry–Dennis signed pair correlation `G(s)` and screening integral ([Berry2000](@cite), Eqs. (2.23)–(2.24) and (4.47); [Berry2000a](@cite); [Foltin2003](@cite), Eq. (59)) and the general anisotropic four-by-four Schur-complement correlation `G(h)` ([Dennis2003](@cite), Eqs. (4.7)–(4.9) and (7.4); [Wilkinson2004](@cite), pp. 6764–6766). On empirical catalogues from [`phase_singularities`](@ref), [`singularity_correlations`](@ref) measures `G(r)`, `g(r) = G(r) / ρ²`, cumulative screening integrals, opposite-charge nearest-neighbour fractions, and sub-Poissonian window charge variances. See [zeros-screening](@manual).

## Slow-spectrum decomposition, Euler curves and fourth-order topology

Partitioning a wave field into tiles, [`local_spectral_decomposition`](@ref) applies Minkowski's determinant inequality ([Horn2012](@cite), Theorem 7.8.21, p. 510) to split `d_glob − d_area` into nonnegative `carrier_spread`, nonnegative `shape_mixing`, and signed `power_bandwidth_cov`, identifying when energetic narrowband patches reverse the inequality to yield `local_density > global_density`.

Across amplitude thresholds `Q`, [`euler_characteristic_curve`](@ref) computes the triangulated excursion Euler characteristic `χ(A_Q)` (with exact boundary correction on non-periodic domains) and bright component count `β₀(A_Q)` alongside the exact anisotropic Gaussian kinematic curve ([Adler1981](@cite), Theorem 7.3.1; [Worsley1994](@cite), Corollary 3.6; [Adler2007](@cite), Theorem 15.10.1; [Fedele2012e](@cite)) and the noncentral-`χ²` coherent-offset curve ([Taylor2006a](@cite), Lemma 5.1). Finally, [`fourth_order_topology`](@ref) computes the four-term fourth-cumulant non-Gaussian zero-density ratio and full six-variable Euler density `e₄(Q)`, extending [Matsubara2003](@cite), [Matsubara2010](@cite), [Pogosyan2009](@cite), [Pogosyan2010](@cite), and [Gay2012](@cite) to phase-invariant complex wave envelopes, together with small-disc Rice factorization diagnostics. See [zeros-slow](@manual) and [zeros-topology](@manual).

[zeros](@notation)
