// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= How does energy spread in two dimensions? <spatial2d>

Surface gravity and capillary waves propagate on a two-dimensional plane. A single gauge collapses all propagation angles into one frequency axis, hiding whether energy spreads isotropically over a circle of wavenumbers or stays concentrated in a narrow directional beam. This chapter develops the two-dimensional spatial, directional, space--time, and radial-flux diagnostics together with the analytical Kolmogorov--Zakharov, Phillips, Rayleigh--Jeans, and weak-nonlinearity benchmarks against which observed spectra are tested.

#example("spatial2d")

The first printed line confirms that the two-dimensional cosine $cos(2x + 2y)$ on $[0, 2π)^2$ has integrated radial energy $1/2$, a mean wave axis at $45$ degrees, and second directional moment $R_2 = 1$. The second line computes the outward radial flux of a conservative two-dimensional exchange, checks the direct deep-water gravity Kolmogorov--Zakharov frequency exponent $-4$ against the Phillips saturation exponent $-5$, and tests which wavenumbers remain weakly nonlinear at the given energy flux.

== Radial spectra, directionality and two-dimensional flux <spatial2d-spectra>

Let $u(x_a, y_b, t_r)$ be sampled on a periodic rectangular grid of $N_x × N_y$ points covering lengths $(L_x, L_y)$ over $N_t$ snapshots. Define the fundamental wavenumbers $Δ k_x = 2π/L_x$ and $Δ k_y = 2π/L_y$, the signed integer wavevectors $(p, q)$ in the discrete two-dimensional Fourier transform, and the normalised modal amplitudes
$ hat(u)_(p,q) (r) = 1/(N_x N_y) sum_(a=0)^(N_x - 1) sum_(b=0)^(N_y - 1) u(x_a, y_b, t_r) exp(-2π i (p a / N_x + q b / N_y)), $ <eq-fft2d>
associated with wavevector $bold(k)_(p,q) = (p Δ k_x, q Δ k_y)$ of radius $κ_(p,q) = sqrt((p Δ k_x)^2 + (q Δ k_y)^2)$ and azimuth $θ_(p,q) = arg(p Δ k_x + i q Δ k_y)$.

#proposition[Partition all nonzero modes (for a real field) or all modes including $(0,0)$ (for a complex field) into disjoint radial shells $cal(S)_m$ of uniform width $Δ k$. Defining the radial spectral density
$ E_m = 1/(N_t Δ k) sum_(r=1)^(N_t) sum_((p,q) in cal(S)_m) abs(hat(u)_(p,q) (r))^2, $ <eq-iso-spec>
the radial sum $Δ k sum_m E_m$ equals the snapshot-averaged spatial variance $1/(N_t N_x N_y) sum_(r,a,b) (u_(a,b,r) - macron(u)_r)^2$ for real fields and the snapshot-averaged mean square $1/(N_t N_x N_y) sum_(r,a,b) abs(u_(a,b,r))^2$ for complex fields.] <prop-parseval2d>
#proof[
For a fixed snapshot $r$, summing $exp(2π i ((p - p') a / N_x + (q - q') b / N_y))$ over $a=0,…,N_x-1$ and $b=0,…,N_y-1$ factors into two geometric sums, giving $N_x N_y$ if $(p, q) = (p', q')$ and zero otherwise. Expanding the double sum of $abs(hat(u)_(p,q) (r))^2$ over all $(p, q)$ therefore yields
$ sum_(p,q) abs(hat(u)_(p,q) (r))^2 = 1/(N_x N_y) sum_(a=0)^(N_x - 1) sum_(b=0)^(N_y - 1) abs(u(x_a, y_b, t_r))^2. $
For a complex field every mode belongs to exactly one shell $cal(S)_m$, so multiplying @eq-iso-spec by $Δ k$ and summing over $m$ reproduces the snapshot average of the right-hand side. For a real field the $(0, 0)$ mode equals the spatial mean $macron(u)_r$, so omitting $(0, 0)$ subtracts $macron(u)_r^2$, leaving the snapshot-averaged spatial variance by the identity $1/(N_x N_y) sum_(a,b) (u_(a,b,r) - macron(u)_r)^2 = (1/(N_x N_y) sum_(a,b) u_(a,b,r)^2) - macron(u)_r^2$.
]

The function #name("isotropic_spectrum") implements @eq-iso-spec, reports the mode count per shell, estimates standard errors across `parts` consecutive snapshot blocks exactly as in @spectra-spacetime, and measures shell-by-shell anisotropy from circular angular moments. For a real snapshot, conjugate symmetry $hat(u)_(-p,-q) = overline(hat(u)_(p,q))$ pairs opposite interior wavevectors so directional alignment is measured modulo $π$ by the doubled-angle moment $R_2 = abs(sum P_(p,q) exp(2 i θ_(p,q))) \/ sum P_(p,q)$, whereas a complex field carries directed orientation modulo $2π$ measured by $R_1 = abs(sum P_(p,q) exp(i θ_(p,q))) \/ sum P_(p,q)$ (@Longuet-Higgins1957; @Holthuijsen2007, Section 6.3.4). On an even grid, self-conjugate Nyquist modes (such as the checkerboard mode $(-1)^(a+b)$) have indistinguishable opposite or diagonal orientations, so their signed DFT representative determines their contribution to $R_2$ while #name("directional_distribution") enforces $R_1 = 0$ by splitting real-field power symmetrically between opposite directions.

The function #name("directional_distribution") evaluates both $R_1$ and $R_2$ directly on unbinned modal powers inside `k_range`, forms the normalised angular density $D(θ)$ with $Δ θ sum D(θ) = 1$ (splitting power equally between opposite directions for real fields), and computes the circular directional spread $σ_θ = sqrt(2(1 - R_1))$ for complex fields or $sqrt(2(1 - R_2))/2$ for real fields. Combining the spatial transform @eq-fft2d with the tapered temporal Welch transform of @spectra-spacetime gives #name("space_time_spectrum_2d"), which integrates all wavevectors inside each radial shell into a radial-wavenumber versus angular-frequency density $S(κ, ω)$ following @Herbert2010 and @Falcon2022. Finally, given modal transfer rates $T(k_x, k_y)$, the function #name("cumulative_flux_2d") groups equal radii $κ = sqrt(k_x^2 + k_y^2)$ and computes the outward radial flux $Π(κ) = -sum_(abs(bold(k)) lt.eq.slant κ) T(bold(k))$ following @Zakharov1992, Section 2.2.1, and @Nazarenko2011.

== Kolmogorov--Zakharov, Phillips and thermal benchmarks <spatial2d-benchmarks>

Weak wave-turbulence theory predicts exact power-law stationary spectra for isotropic two-dimensional wave fields with homogeneous dispersion $ω(k) = a k^b$ ($b > 0$) and $N$-wave resonant interactions ($N gt.eq.slant 3$), as established by @Zakharov1967, @Zakharov1992, @Nazarenko2011, Chapter 9, and @Falcon2022, Eqs. (7)–(11).

#theorem[Let an isotropic two-dimensional surface-wave system have homogeneous dispersion $ω = a k^b$ ($b > 0$) governed by a single dimensional parameter $a$, the deep-water quadratic energy normalisation $E(k) = (ω^2 / k) S_k (k)$, and an admissible local stationary constant-flux solution of the $N$-wave kinetic equation carrying constant kinematic energy flux $P$ (direct cascade, $m = 3$) or constant kinematic wave-action flux $Q$ (inverse cascade for even $N$ with wave-action conservation, $m = 2$). Setting $p = 1/(N - 1)$, dimensional scaling determines the radial energy spectrum $E(k) prop P^p a^ξ k^(α_E)$ (replacing $P$ by $Q$ for an inverse cascade), the radial elevation spectrum $S_k (k) prop k E(k)/ω^2 prop k^(α_k)$, and the angular-frequency elevation spectrum $S_ω (ω) = S_k (k) dif k \/ dif ω prop ω^(α_ω)$ with exact exponents
$ ξ = 2 - m p, quad α_E = 2b - 4 + (3 - m b) p, quad α_k = α_E + 1 - 2b, quad α_ω = (α_k + 1)/b - 1. $ <eq-kz-general>
For deep-water surface waves this gives the three classic Kolmogorov--Zakharov spectra:
- direct gravity cascade ($N=4$, $b=1/2$, $m=3$): $p = 1/3$, $α_E = -5/2$, $α_k = -5/2$, $α_ω = -4$;
- inverse gravity cascade ($N=4$, $b=1/2$, $m=2$): $p = 1/3$, $α_E = -7/3$, $α_k = -7/3$, $α_ω = -11/3$;
- direct capillary cascade ($N=3$, $b=3/2$, $m=3$): $p = 1/2$, $α_E = -7/4$, $α_k = -15/4$, $α_ω = -17/6$.] <thm-kz2d>
#proof[
Work in kinematic units (per unit fluid density) with dispersion parameter $[a] = L^b T^(-1)$ and wavenumber $[k] = L^(-1)$. The elevation variance spectrum $S_k (k)$ satisfies $integral S_k (k) dif k = chevron.l η^2 chevron.r$, so $[S_k (k)] = L^3$. For both deep-water gravity waves ($g η^2$) and capillary waves ($(σ/ρ) k^2 η^2$), the quadratic energy density per unit horizontal area and fluid density is $(ω^2 / k) η^2$.

Its spectral density $E(k) = (ω^2 / k) S_k (k)$ therefore carries dimensions $[E(k)] = (T^(-2) L) L^3 = L^4 T^(-2)$. Integrating $E(k)$ over $k$ yields energy per unit horizontal area and density of dimension $L^3 T^(-2)$. Consequently, the spectral energy flux $P$ has dimensions $[P] = L^3 T^(-3)$ and the wave-action flux $Q = P/ω$ has dimensions $[Q] = L^3 T^(-2)$. Writing both fluxes uniformly as $[F] = L^3 T^(-m)$ gives $m = 3$ for a direct energy cascade and $m = 2$ for an inverse action cascade.

In the $N$-wave kinetic equation, the collision integral is homogeneous of degree $N - 1$ in the spectrum, so a stationary constant-flux solution scales as $E(k) prop F^p a^ξ k^(α_E)$ with flux exponent $p = 1/(N - 1)$. Matching powers of time $T$ gives
$ -2 = -m p - ξ arrow.r.double ξ = 2 - m p. $
Matching powers of length $L$ gives
$ 4 = 3 p + b ξ - α_E arrow.r.double α_E = 3 p + b(2 - m p) - 4 = 2b - 4 + (3 - m b) p. $
Substituting $(N, b, m) = (4, 1/2, 3)$, $(4, 1/2, 2)$, and $(3, 3/2, 3)$ yields $α_E = -5/2$, $-7/3$, and $-7/4$ respectively.

Because $S_k (k) = (k/ω^2) E(k) = a^(-2) k^(1 - 2b) E(k)$, adding $1 - 2b$ to $α_E$ gives $α_k = α_E + 1 - 2b$, yielding $-5/2$, $-7/3$, and $-15/4$. Finally, conservation of total elevation variance $S_ω (ω) dif ω = S_k (k) dif k$ with $k = (ω/a)^(1/b)$ and $dif k \/ dif ω = (1/(b a^(1/b))) ω^(1/b - 1)$ yields
$ S_ω (ω) prop (ω^(1/b))^(α_k) ω^(1/b - 1) = ω^((α_k + 1)/b - 1), $
giving $α_ω = (α_k + 1)/b - 1$, namely $-4$, $-11/3$, and $-17/6$.
]

The function #name("kz_slopes") evaluates @eq-kz-general for both the three named regimes (in exact rational arithmetic) and any general $(N, b)$ law (returning exact rationals whenever rational inputs are supplied), together with the gravity--capillary crossover wavenumber $k_c = sqrt(ρ g \/ σ)$ and the wave-breaking critical flux $P_b = (σ g \/ ρ)^(3/4)$ introduced by @Newell1992 and reviewed in @Falcon2022. Homogeneous dispersion and $N$ alone do not certify that resonant manifolds exist or that the collision integral converges locally; for example, deep-water gravity triads ($N = 3$, $b = 1/2$) have no nonzero resonant solutions because $sqrt(abs(bold(k)_1 + bold(k)_2)) < sqrt(abs(bold(k)_1)) + sqrt(abs(bold(k)_2))$.

When wave steepness saturates by breaking rather than weak resonant transfer, @Phillips1958, Eq. (5), showed by dimensional analysis that the elevation spectrum loses its dependence on the energy flux and depends only on gravity $g$, giving
$ S_ω (ω) = α g^2 ω^(-5), quad S_k (k) = S_ω (sqrt(g k)) (dif ω)/(dif k) = α g^2 (g k)^(-5/2) (sqrt(g))/(2 sqrt(k)) = α/2 k^(-3), $ <eq-phillips>
evaluated by #name("phillips_spectrum") with the canonical constant $α = 0.0081$ (@Holthuijsen2007, p. 162).

In the opposite limit of vanishing flux, the kinetic equation admits the Rayleigh--Jeans thermal equilibrium $n(k) = T/(ω(k) + μ)$ with temperature $T$ in energy units, chemical potential $μ$, and zero mean drift (@Nazarenko2011, Eq. (9.3), for the wave-action conserving form, reducing at $μ = 0$ to the energy-equipartition form $n(k) = T/ω(k)$ of @Zakharov1992, Eq. (2.2.12b)). The function #name("thermal_equilibrium") evaluates `:action`, `:energy` (the $μ = 0$ benchmark $ω n = T$), and the two capillary elevation equipartition laws quoted separately in @Falcon2022, Section 4.3: $S_k (k) = T/(2π σ k)$ and $S_ω (ω) = 2T/(3 σ ω)$. Changing variables via $ω = sqrt((σ/ρ) k^3)$ gives $S_k (k) dif k \/ dif ω = T/(3π σ ω)$, which differs from $2T/(3 σ ω)$ by a factor of $2π$; the two published expressions therefore do not conserve the same elevation variance, so #name("thermal_equilibrium") preserves both published conventions as separate benchmarks and leaves the choice of normalisation to the caller.

Finally, #name("nonlinearity_ratio") tests the weak-nonlinearity hypothesis $ε_"NL" (k) < 1$ from either spectral broadening $δ ω / ω$, elevation steepness $sqrt(k^3 S_k (k))$, or the flux scalings of @Biven2003, @Newell2011, and @Falcon2022, Sections 2 and 5.1:
$ ε_"NL"^(("grav")) (k) = (P^(2/3) k)/g, quad
  ε_"NL"^(("inv")) (k) = (Q/g)^(2/3) k^(4/3), quad
  ε_"NL"^(("cap")) (k) = P^(1/2) (k σ/ρ)^(-3/4). $ <eq-nonlin-ratio>
Notice the opposite scale dependence: direct gravity turbulence becomes more nonlinear at short wavelengths (breaking above $k_"br" = g / P^(2/3)$), whereas capillary turbulence becomes more nonlinear at long wavelengths (below $k_"br" = P^(2/3) ρ / σ$). The field `breakdown_wavenumber` locates $ε_"NL" = 1$ analytically for flux inputs and by linear interpolation for measured broadening or spectra.

#notation(key:"spatial2d")
