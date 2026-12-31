<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on phase singularities, crest conservation and protected zeros

Locate isolated wave zeros, verify exact crest conservation, track vortex annihilation, resolve sub-cell dipoles, quantify protected zeros under noise, and compute exact Gaussian winding variance.

Start Julia as in [the first example](index.md). Run the five steps in order in one session. You need only WaveTurbulence and the standard `Random` library. The complete script is `docs/examples/tut_singularities.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. See [tutorial-singularities](@manual) for the printed version.

## Predict three-wave singularities and saddle pass height by hand

Construct the canonical three-wave torus `ψ(x, t) = 1 + 0.8 exp(i x) + 0.6 exp(i t)` on `[0, 2π)²`. Because the amplitudes obey the strict triangle inequality `0.8 + 0.6 > 1.0`, the field holds one `+1` zero and one `−1` zero separated by an exact normalised saddle pass height `Y = (0.8 + 0.6 − 1.0) / 1.0 = 0.4`, whereas increasing the dominant amplitude to `1.5` violates the triangle inequality and eliminates all zeros. Measure both fields with [`phase_singularities`](@ref), [`charged_persistence`](@ref), and [`protected_zeros`](@ref), following [Nye1974](@cite), pp. 170–175 and Eq. (39), and [Wang2013i](@cite), Sections 2–3.

[tut_singularities-1](@example)

The detector recovers two opposite-charge zeros, exact screening level `0.4`, protected counts `[2, 2, 0]` at budgets `[0.0, 0.3, 0.5]`, and zero singularities once the triangle inequality breaks.

## Lift a real wave, verify crest conservation and track vortex annihilation

Lift a real dispersive space–time sea `η(x, t)` to its complex analytic wave with [`analytic_field`](@ref) ([Marple1999](@cite); [Percival2020a](@cite), p. 562), verify exact step-by-step crest conservation `W(t₂) − W(t₁) = −Σ q_z` between [`winding_number`](@ref) and triangulated [`phase_singularities`](@ref), and then track a two-dimensional vortex–antivortex pair through periodic annihilation and re-creation with [`track_singularities`](@ref) ([Freund1994a](@cite), p. 5165; [Berry2000](@cite), p. 2061).

[tut_singularities-2](@example)

[The two opposite-charge singularities converge, annihilate into a vortex-free saddle, and nucleate again across one periodic cycle while net topological charge stays zero on every frame.](@animation:vortex_tracks)

Inspect the [tracked trajectories](@data:vortex_tracks) and [frame snapshots](@data:vortex_movie). Spatial Hilbert lifting reproduces `η` identically, every time step satisfies exact crest balance, and the periodic movie records one annihilation, one creation, and strict charge conservation.

## Catch sub-cell dipoles missed by plaquettes and test modulation invariance

A coarse cell holding an opposite-charge dipole has zero boundary winding, so four-corner plaquette counting (`method = :plaquette`) misses both zeros completely while exact bilinear root finding (`method = :bilinear`) resolves both locations and charges. In contrast, multiplying a complex wave by any strictly positive smooth envelope leaves every triangulated zero and charge unchanged.

[tut_singularities-3](@example)

The plaquette counter reports `0` hits on the dipole cell while the bilinear solver locates both opposite-charge roots, and multiplying the three-wave field by `1.5 + 0.7 cos(x) + 0.3 sin(2 t)` preserves every triangulated singularity identically.

## Measure charged persistence and verify the Lipschitz stability envelope

Add a uniform complex perturbation of maximum amplitude `0.95 δ` (`δ = 0.08`) to a normalised Gaussian wave field and test the exact Lipschitz stability theorem `R_f(Q + δ) ⩽ R_g(Q) ⩽ R_f(Q − δ)` and `|b_j(f) − b_j(g)| ⩽ δ` with [`protected_zeros`](@ref), following [Edelsbrunner2010](@cite) and [Wang2013i](@cite).

[tut_singularities-4](@example)

[The left panel displays the three-wave modulus with its opposite-charge zeros and saddle pass contour at 0.4, while the right panel confirms that the perturbed protection curve stays inside the shifted Lipschitz envelope across all budgets.](@drawing:tut_singularities)

Download the [three-wave modulus map](@data:tut_singularities_3w) and the [protection stability curves](@data:tut_singularities_prot). The perturbed curve stays strictly inside the shifted bounds at every budget, and the largest shift across ordered annihilation costs (`0.0224`) sits well below `δ = 0.08`. See [sing-detection](@manual) and [sing-protection](@manual).

## Evaluate exact Gaussian winding variance on a circle and a temporal probe

Compute exact spatial circle winding statistics for a five-mode spectrum and a multiplicity-three lattice, then compare a continuous Gaussian temporal probe `r(h) = exp(−h² / 2) exp(i 0.65 h)` across horizons `T = 1, 2, 4, 8` and in the short-time limit `T = 10⁻⁴` with [`winding_statistics`](@ref), following [Buckley2017](@cite), Theorems 1–4 and Proposition 4.1, pp. 585–588 and 598–599.

[tut_singularities-5](@example)

[Step changes in spatial crest winding balance signed singularities on the left, while the exact Gaussian probe winding variance approaches its asymptotic linear slope on the right.](@drawing:winding_steps)

Compare the [space–time winding steps](@data:winding_steps) and [probe variance curve](@data:probe_variance). The circle variance matches `0.85736`, the lattice step reports `multiplicity = 3`, the probe variance at `T = 4` matches `8.4382`, and the short-time residual reproduces the exact constant `3/2`. On measured wave arrays, lift real gauges along the periodic axis with [`analytic_field`](@ref), prefer `:bilinear` when checking coarse cells for tight pairs, use `:triangulation` when matching [`winding_number`](@ref) and [`charged_persistence`](@ref), and replace raw zero counts with [`protected_zeros`](@ref) whenever sensor noise is present. See [sing-winding](@manual).
