<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Where do wave crests end and how are singularities protected?

At an instant where a complex wave envelope vanishes, its phase becomes undefined and a wavefront crest terminates or splits into signed charges `+1` and `−1`. See [singularities](@manual) for the derivations.

[singularities](@example)

The first printed line confirms that spatial Hilbert lifting reproduces the real wave identically and locates the two opposite-charge zeros of the three-wave benchmark with zero net charge and zero total winding change. The second line recovers the exact saddle pass height `Y = 0.4`, evaluates the protected-zero counts at budgets `Q ∈ {0, 0.2, 0.5}`, and computes the exact circle-winding mean and variance of a five-mode Gaussian wave.

## Analytic lifting, singularity detection and tracking

The function [`analytic_field`](@ref) lifts any real record, space–time matrix, or multidimensional wave field along a chosen dimension `dim` via the FFT Hilbert transform of [Marple1999](@cite) and [Percival2020a](@cite), p. 562, preserving the exact real part identically while protecting against overflow and underflow.

Given a two-dimensional complex field `ψ`, [`phase_singularities`](@ref) locates isolated zeros and their topological charges `q = sign(Im(conj(ψ_x) ψ_y))` following [Nye1974](@cite), pp. 170–175 and Eq. (39) on p. 183, [Freund1994a](@cite), p. 5165, and [Berry2000](@cite), p. 2061. Three methods are provided: `:bilinear` (default, solving the exact cell quadratic to catch sub-cell opposite-charge dipoles), `:triangulation` (piecewise-affine with exact symbolic perturbation matching [`charged_persistence`](@ref) and [`protected_zeros`](@ref) one-to-one), and `:plaquette` (four-corner phase winding). For evolving two-dimensional complex movies `(nx, ny, nt)`, [`track_singularities`](@ref) links trajectories across periodic or open frames by minimum-cost assignment, reports unwrapped velocities and lifetimes, and detects pair creation and annihilation events while verifying charge conservation. See [sing-detection](@manual).

## Crest conservation and exact Gaussian winding statistics

The function [`winding_number`](@ref) computes the spatial crest winding `W(t)` around every periodic slice (or unwrapped fractional turns along an open trace) and verifies the exact crest conservation law `W(t₂) − W(t₁) = −Σ q_z` against triangulated singularities.

For stationary proper complex Gaussian waves, [`winding_statistics`](@ref) evaluates the exact mean and variance of the spatial circle winding and of the temporal unwrapped phase increment `Δ(T)` in radians, following [Buckley2017](@cite), Theorems 1–4 and Proposition 4.1, pp. 585–588 and 598–599, incorporating the exact removable limit `H(0) = s²`, the corrected short-time law `Var Δ(T) = s² T² (log(1 / (s T)) + 3/2) + o(T²)`, and cancellation-free trigonometric and Euler-reflected dilogarithm formulas. See [sing-winding](@manual).

## Charged persistence and protected zeros

Because raw zero counts jump discontinuously when noise creates shallow opposite-charge pairs, [`charged_persistence`](@ref) builds the exact triangulated degree-labelled merge tree of dark sublevel sets `{|ψ| / s ⩽ Q}`, adapting the static robustness framework of [Wang2013i](@cite), Sections 2–3, pp. 222–224, and persistent homology in [Edelsbrunner2010](@cite) and [Hatcher2002](@cite). It records each zero's screening level `Q_z`, boundary-contact level `B_z`, and certainty flag `Q_z < B_z`. From that tree (or directly from a field), [`protected_zeros`](@ref) computes the protected-zero count `R_f(Q)` and ordered annihilation costs `b₁ ⩾ … ⩾ b_N`, obeying the exact Lipschitz stability sandwich `R_f(Q + δ) ⩽ R_g(Q) ⩽ R_f(Q − δ)` for every perturbation `‖g − f‖_∞ ⩽ δ`. See [sing-protection](@manual).

[singularities](@notation)
