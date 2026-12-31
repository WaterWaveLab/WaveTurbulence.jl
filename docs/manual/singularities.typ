// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Where do wave crests end and how are singularities protected? <singularities>

At an instant when the complex envelope of a wave field vanishes, its phase becomes undefined and a wavefront crest splits or terminates. These isolated zeros, introduced as wavefront dislocations by @Nye1974 (pp. 170--172 and Eq. (39) on p. 183) and studied in random waves by @Berry1978, @Freund1994a, and @Berry2000, carry signed integer topological charges $q_z in {+1, -1}$ that govern crest creation, crest annihilation, and phase jumps at a fixed gauge. This chapter presents analytic Hilbert lifting, three complementary singularity detectors, periodic multi-frame tracking, exact crest-number conservation, exact Gaussian winding statistics, and the charged persistence and protected-zero framework that separates robust topological structure from shallow numerical noise.

#example("singularities")

The first printed line confirms that spatial Hilbert lifting preserves the real wave elevation identically and locates the two opposite-charge singularities of the three-wave benchmark with zero net charge and zero total winding change. The second line recovers the exact three-wave saddle pass height $Y = 0.4$, counts the zeros surviving perturbation budgets $Q in {0, 0.2, 0.5}$, and evaluates the exact circle-winding mean and variance of a five-mode Gaussian wave.

== Analytic lifting, phase singularities and crest conservation <sing-detection>

A real surface elevation $η(x, t)$ or two-dimensional snapshot can be lifted along either coordinate to its complex analytic wave $ψ = η + i tilde(η)$ with #name("analytic_field"), using the discrete Fourier Hilbert multiplier of @Marple1999 and @Percival2020a (p. 562) already written in @eq-marple. Scaling each slice before the transform protects extreme amplitudes against floating-point overflow or underflow, and zeroing the imaginary part of the zero and even Nyquist frequencies reproduces the input real part identically.

For any two-dimensional complex field $ψ(x, y) = u(x, y) + i v(x, y)$ (where $y$ stands for time $t$ in a one-dimensional space--time record or transverse coordinate in a two-dimensional snapshot), an isolated simple zero $z_0$ has real Jacobian determinant
$ J_ψ (z_0) = det mat(u_x, u_y; v_x, v_y) = u_x v_y - u_y v_x = Im(overline(∂_x ψ) ∂_y ψ) eq.not 0 $ <eq-sing-jacobian>
and topological charge $q_(z_0) = "sign"(J_ψ (z_0)) in {+1, -1}$, equal to the counterclockwise winding number $(2 π)^(-1) integral.cont dif arg ψ$ around a small closed loop enclosing only $z_0$ (@Nye1974, Eq. (39), p. 183; @Freund1994a, p. 5165).

The function #name("phase_singularities") supports three cell-level detectors on periodic tori, space--time cylinders, and open rectangles. The default `:bilinear` detector solves the exact bilinear system $ψ(ξ, η) = c_0 + c_1 ξ + c_2 η + c_3 ξ η = 0$ on $[0, 1]^2$, reducing it to the scalar quadratic $Im(overline(c_2 + c_3 ξ)(c_0 + c_1 ξ)) = 0$ so that even an opposite-charge dipole sharing a single coarse cell (where the four-corner plaquette winding cancels to zero) is resolved cleanly. The `:triangulation` detector splits each cell along its lower-left to upper-right diagonal and locates zeros of the piecewise affine interpolant with symbolic perturbation $ψ arrow.r ψ - ε (1 + i (sqrt(5) - 1)/2)$ ($ε arrow.r 0^+$), guaranteeing that zeros lying on grid vertices or edges are assigned once without double-counting and matching #name("charged_persistence") and #name("protected_zeros") one-to-one. The `:plaquette` detector evaluates the four-corner phase winding directly and locates at most one net zero per cell.

In slowly modulated wave trains without dislocations, crest conservation obeys $∂_t k + ∂_x ω = 0$ (@Whitham1974, Eq. (11.38); @Tulin1999); whenever a phase singularity crosses a periodic slice, the integer crest count jumps by minus its charge (@Nye1974, Eq. (40), p. 183; @Hatcher2002, Theorem 4.57).

#proposition[Let $ψ(x, t)$ be a continuous complex field on the space--time cylinder $S_L^1 times [t_1, t_2]$ with no zeros on the end slices $t = t_1$ and $t = t_2$, and finitely many isolated simple zeros $z_1, …, z_M$ in $S_L^1 times (t_1, t_2)$. Defining the spatial crest winding number at slice $t$ by $W(t) = (2 π)^(-1) integral_0^L ∂_x arg ψ(x, t) dif x in ZZ$, the net change in crest number equals minus the total topological charge inside the strip:
$ W(t_2) - W(t_1) = - sum_(j=1)^M q_(z_j). $ <eq-crest-conservation>
] <prop-crest-conservation>
#proof[
*Orientation of the strip boundary.* Excising small open discs $D_j$ of radius $r > 0$ around each zero $z_j$ leaves a compact domain $Ω_r = (S_L^1 times [t_1, t_2]) without union.big_(j=1)^M D_j$ on which $ψ$ never vanishes. The closed one-form $ω = dif arg ψ = (u dif v - v dif u)/(u^2 + v^2)$ is smooth and closed ($dif ω = 0$) on $Ω_r$.

*Boundary integration.* Orienting $Ω_r$ by $(x, t)$ gives positive (counterclockwise) orientation $+S_L^1 times {t_1}$ along the bottom slice $t = t_1$, negative orientation $-S_L^1 times {t_2}$ along the top slice $t = t_2$, and negative (clockwise) orientation $-∂ D_j$ around each excised disc. Because $S_L^1$ is periodic, the vertical seams at $x = 0$ and $x = L$ cancel identically.

*Applying Stokes's theorem.* Integrating $dif ω = 0$ over $Ω_r$ and dividing by $2 π$ gives
$ 0 = 1/(2 π) integral_(∂ Ω_r) ω = 1/(2 π) integral_(S_L^1 times {t_1}) dif arg ψ - 1/(2 π) integral_(S_L^1 times {t_2}) dif arg ψ - sum_(j=1)^M 1/(2 π) integral.cont_(∂ D_j) dif arg ψ. $
Recognizing the first two terms as $W(t_1)$ and $-W(t_2)$ and each counterclockwise loop integral around $∂ D_j$ as the integer charge $q_(z_j)$ yields $0 = W(t_1) - W(t_2) - sum_(j=1)^M q_(z_j)$, which rearranges directly to @eq-crest-conservation.
]

The function #name("winding_number") computes $W(t)$ along every periodic slice (or the unwrapped fractional phase turns along an open probe trace) and verifies @eq-crest-conservation step-by-step against `:triangulation` singularities. For evolving two-dimensional wave movies $ψ(x_i, y_j, t_k)$, #name("track_singularities") links same-charge singularities across consecutive frames by exact minimum-cost linear assignment under periodic or open geometry, detects opposite-charge creation and annihilation pairs when counts change, and reports unwrapped velocities, lifetimes, and per-frame charge conservation.

== Exact Gaussian winding statistics <sing-winding>

When a stationary proper complex Gaussian wave has normalised correlation $r(h) = E[overline(ψ(0)) ψ(h)] \/ E[abs(ψ(0))^2]$ with $r(0) = 1$, mean carrier $b = Im(r'(0))$, and centred spectral variance $σ^2 = -Re(r''(0)) - b^2$, the phase increment $Δ(T)$ over a temporal probe of length $T > 0$ (in radians) or the spatial winding $W$ around a periodic circle of length $2 π$ (in turns) has exact second-order statistics established by @Buckley2017 (Theorems 1--4, pp. 585--588, and Proposition 4.1, pp. 598--599). Writing the nonnegative kernel
$ H(h) = (abs(r'(h) - i b r(h))^2)/(1 - abs(r(h))^2), $ <eq-bf-kernel>
the mean and exact variance of the unwrapped probe increment $Δ(T)$ are
$ E[Δ(T)] = b T, quad "Var"(Δ(T)) = 2 integral_0^T (T - h) H(h) dif h + 1/2 (op("Li")_2 (1) - op("Li")_2 (abs(r(T))^2)), $ <eq-bf-probe>
where $op("Li")_2 (u) = sum_(m=1)^∞ u^m \/ m^2$ is the dilogarithm with $op("Li")_2 (1) = π^2 \/ 6$. For the Gaussian correlation $r(h) = e^(-σ^2 h^2 \/ 2 + i b h)$, expanding $H(h) = σ^4 h^2 e^(-σ^2 h^2) \/ (1 - e^(-σ^2 h^2)) = σ^4 h^2 sum_(m=1)^∞ e^(-m σ^2 h^2)$ and integrating term-by-term over $(0, ∞)$ gives the exact long-time linear growth $"Var"(Δ(T)) tilde.op 2 T integral_0^∞ H(h) dif h = (sqrt(π) ζ(3/2) \/ 2) σ T$, where $ζ(3/2) = sum_(m=1)^∞ m^(-3/2) approx 2.6124$ is the Riemann zeta function. On a periodic circle with integer wavenumbers $k_j$ and normalised spectral weights $p_j$, the spatial winding $W = Δ(2 π) \/ (2 π)$ has $abs(r(2 π)) = 1$ so the dilogarithm endpoint vanishes, leaving
$ E[W] = b = sum_j p_j k_j, quad "Var"(W) = 1/(2 π) integral_0^(2 π) H(u) dif u. $ <eq-bf-circle>

#proposition[Let $r(h)$ be a twice continuously differentiable normalised complex correlation function with $r(0) = 1$, $r'(0) = i b$, and $r''(0) = -(b^2 + σ^2)$ where $σ > 0$. Then the kernel @eq-bf-kernel has the finite removable limit $lim_(h arrow.r 0) H(h) = σ^2$, and the probe variance @eq-bf-probe satisfies the short-time asymptotic expansion
$ "Var"(Δ(T)) = σ^2 T^2 (ln(1 / (σ T)) + 3/2) + o(T^2) quad (T arrow.r 0^+). $ <eq-bf-short-time>
] <prop-bf-short-time>
#proof[
*Step 1: Expansion of the numerator and denominator of $H(h)$.* By Taylor's theorem at $h = 0$,
$ r(h) = 1 + i b h - 1/2 (b^2 + σ^2) h^2 + o(h^2), quad r'(h) = i b - (b^2 + σ^2) h + o(h). $
Subtracting $i b r(h) = i b - b^2 h + o(h)$ from $r'(h)$ gives $r'(h) - i b r(h) = -σ^2 h + o(h)$, so its squared modulus is $abs(r'(h) - i b r(h))^2 = σ^4 h^2 + o(h^2)$. For the denominator, multiplying $r(h)$ by its conjugate gives
$ abs(r(h))^2 = (1 - 1/2 (b^2 + σ^2) h^2)^2 + b^2 h^2 + o(h^2) = 1 - σ^2 h^2 + o(h^2), $
and hence $1 - abs(r(h))^2 = σ^2 h^2 + o(h^2)$. Dividing numerator by denominator yields $H(h) = (σ^4 h^2 + o(h^2)) \/ (σ^2 h^2 + o(h^2)) arrow.r σ^2$ as $h arrow.r 0$.

*Step 2: Short-time limit of the integral term.* Because $H(h)$ is continuous on $[0, T]$ with $H(0) = σ^2$, setting $h = T u$ gives
$ 2 integral_0^T (T - h) H(h) dif h &= 2 T^2 integral_0^1 (1 - u) H(T u) dif u \
  &= 2 T^2 (σ^2 integral_0^1 (1 - u) dif u + o(1)) = σ^2 T^2 + o(T^2). $

*Step 3: Short-time expansion of the dilogarithm endpoint.* Set $a = 1 - abs(r(T))^2 = σ^2 T^2 + o(T^2)$. By Euler's reflection identity for the dilogarithm on $0 < a < 1$,
$ op("Li")_2 (1) - op("Li")_2 (1 - a) = -op("Li")_2 (a) - ln(a) ln(1 - a) = integral_0^a (-ln v)/(1 - v) dif v. $
Writing $1/(1 - v) = 1 + v/(1 - v)$ and integrating $-ln v$ explicitly gives
$ integral_0^a (-ln v) dif v = a (1 - ln a). $
On $0 < a lt.eq.slant 1/2$, the remainder satisfies $0 lt.eq.slant integral_0^a (v (-ln v))/(1 - v) dif v lt.eq.slant 2 integral_0^a (-v ln v) dif v = a^2 (1/2 - ln a) = o(a)$. Substituting $a = σ^2 T^2 (1 + o(1))$ gives
$ 1/2 (op("Li")_2 (1) - op("Li")_2 (abs(r(T))^2)) = 1/2 σ^2 T^2 (1 - ln(σ^2 T^2)) + o(T^2) = σ^2 T^2 (ln(1/(σ T)) + 1/2) + o(T^2). $

*Step 4: Combining both terms.* Adding the integral contribution $σ^2 T^2 + o(T^2)$ from Step 2 to the endpoint contribution $σ^2 T^2 (ln(1/(σ T)) + 1/2) + o(T^2)$ from Step 3 yields $σ^2 T^2 (ln(1/(σ T)) + 3/2) + o(T^2)$, establishing @eq-bf-short-time.
]

#remark[Four printed slips in @Buckley2017 require care when translating their text into computations. First, Remark 1.2 on p. 586 states that the original correlation kernel $K(t)$ of their Eq. (5) is nonnegative; for the symmetric three-tone wave $r(t) = (2 + cos t)/3$, direct evaluation at $t = π$ yields $K(π) = -(1/2) ln(9/8) approx -0.05889 < 0$, whereas the integrated-by-parts kernel $H(t)$ in @eq-bf-kernel is genuinely nonnegative everywhere and vanishes at $t = π$. Second, Remark 1.4 on p. 587 omits one factor of $T$ in the short-time leading variance; @prop-bf-short-time proves the exact $σ^2 T^2 ln(1/T)$ scaling together with the constant $3/2$. Third, Remark 4.2 on pp. 598--599 gives the limit of $H(t)$ at perfect correlation as $2 σ^2$ instead of $σ^2$ (Step 1 above proves $H(0) = σ^2$). Fourth, Observation 5.2 on p. 601 writes a minimum where a maximum is needed for the majorant. The function #name("winding_statistics") implements the exact forms @eq-bf-kernel, @eq-bf-probe, and @eq-bf-circle with cancellation-free trigonometric identities $1 - abs(sum p_j e^(i k_j u))^2 = 4 sum_(j < l) p_j p_l sin^2 ((k_j - k_l) u / 2)$ and Euler-reflected dilogarithm evaluation.] <rem-bf-corrections>

== Charged persistence and protected zeros <sing-protection>

Raw singularity counts react discontinuously to tiny measurement noise because an arbitrarily shallow dip in $abs(ψ)$ can dip below zero and spawn a nearby $+1$/$-1$ pair. Following the static robustness framework of @Wang2013i (Sections 2--3, pp. 222--224) and the persistent-homology foundations of @Edelsbrunner2010 and @Hatcher2002, we filter the normalised modulus $abs(f) = abs(ψ) \/ s$ (where $s = sqrt(macron(abs(ψ)^2) \/ 2)$ is the quadrature root-mean-square scale) from zero upward. Every connected component $U$ of the dark sublevel set $D_Q = {abs(f) lt.eq.slant Q}$ that does not touch a non-periodic boundary carries a well-defined integer total topological charge $q(U) = sum_(z in U) q_z$.

The function #name("charged_persistence") constructs the exact degree-labelled merge tree of $D_Q$ on the triangulated grid, recording for each singularity $z$ its screening level $Q_z$ (the lowest threshold at which $z$ enters a component of net charge zero), its boundary-contact level $B_z$ (the lowest threshold at which its component meets a non-periodic boundary, or $+∞$ on a periodic torus), and its certainty flag $Q_z < B_z$. As $Q$ increases through the merge tree, whenever two bounded components of charges $q_1$ and $q_2$ coalesce at level $Q$, exactly $abs(q_1) + abs(q_2) - abs(q_1 + q_2)$ units of net charge cancel and record annihilation cost $Q$; whenever a bounded component of charge $q_1$ meets $∂ Ω$ at level $Q$, its remaining $abs(q_1)$ units record loss cost $Q$. Sorting these $N$ recorded event levels in descending order produces the annihilation costs $b_1 gt.eq.slant b_2 gt.eq.slant dots.c gt.eq.slant b_N > 0$, from which #name("protected_zeros") evaluates the exact protected-zero count surviving any uniform perturbation strictly below $Q$,
$ R_f (Q) = sum_(U subset D_Q \ U inter ∂ Ω = emptyset) abs(q(U)) = \#{j : b_j > Q}. $ <eq-protected-zeros>

#theorem[Let $f$ and $g$ be continuous complex fields on a compact domain $Ω$ satisfying $norm(g - f)_∞ = sup_(x in Ω) abs(g(x) - f(x)) lt.eq.slant δ$. For every threshold $Q > δ$, the protected-zero count @eq-protected-zeros obeys the exact Lipschitz sandwich inequality
$ R_f (Q + δ) lt.eq.slant R_g (Q) lt.eq.slant R_f (Q - δ), $ <eq-lipschitz-sandwich>
and padding the shorter vector of ordered loss costs with zeros gives $abs(b_j (f) - b_j (g)) lt.eq.slant δ$ for every index $j gt.eq.slant 1$.] <thm-lipschitz-protection>
#proof[
*Step 1: Sublevel-set inclusion and linear homotopy.* By the reverse triangle inequality, for every point $x in Ω$, $abs(abs(g(x)) - abs(f(x))) lt.eq.slant abs(g(x) - f(x)) lt.eq.slant δ$. Therefore the dark sublevel sets obey the nested inclusions
$ D_(Q - δ)^f subset.eq D_Q^g subset.eq D_(Q + δ)^f. $
On any connected component $V$ of $D_Q^g$ disjoint from $∂ Ω$, every boundary point $x in ∂ V$ satisfies $abs(g(x)) = Q$. Consider the linear homotopy $h_t (x) = (1 - t) g(x) + t f(x)$ for $t in [0, 1]$. For every $x in ∂ V$ and every $t in [0, 1]$, the triangle inequality gives
$ abs(h_t (x)) = abs(g(x) + t (f(x) - g(x))) gt.eq.slant abs(g(x)) - t abs(f(x) - g(x)) gt.eq.slant Q - δ > 0. $
Because $h_t$ never vanishes on $∂ V$ for any $t in [0, 1]$, homotopy invariance of the planar winding number implies that the total topological charge of $g$ inside $V$ equals the total topological charge of $f$ inside $V$: $q_g (V) = q_f (V)$.

*Step 2: Upper bound $R_g (Q) lt.eq.slant R_f (Q - δ)$.* Every zero of $f$ inside $V$ has $abs(f(x)) = 0 lt.eq.slant Q - δ$, so it lies inside a connected component $U$ of $D_(Q - δ)^f$. Because $D_(Q - δ)^f subset.eq D_Q^g$, each such component $U$ is contained wholly inside one component $V$ of $D_Q^g$ and is also disjoint from $∂ Ω$. By additivity of degree over the components $U subset.eq V$ and the triangle inequality,
$ abs(q_g (V)) = abs(q_f (V)) = abs(sum_(U subset.eq V) q_f (U)) lt.eq.slant sum_(U subset.eq V) abs(q_f (U)). $
Summing over all interior components $V$ of $D_Q^g$ yields $R_g (Q) lt.eq.slant R_f (Q - δ)$, since the subsets $U$ are pairwise disjoint interior components of $D_(Q - δ)^f$.

*Step 3: Lower bound $R_f (Q + δ) lt.eq.slant R_g (Q)$.* Replacing the roles of $f$ and $g$ and substituting $Q + δ$ for $Q$ in Step 2 (noting $Q + δ > δ$) gives $R_f (Q + δ) lt.eq.slant R_g ((Q + δ) - δ) = R_g (Q)$, which completes @eq-lipschitz-sandwich.

*Step 4: Stability of ordered loss costs.* For any index $j gt.eq.slant 1$, the cost $b_j (f)$ is the supremum of all levels $Q gt.eq.slant 0$ at which $R_f (Q) gt.eq.slant j$. Take any $ε > 0$ and set $Q = b_j (g) - δ - ε$. If $Q lt.eq.slant 0$, then $b_j (g) lt.eq.slant δ + ε lt.eq.slant b_j (f) + δ + ε$ holds immediately because $b_j (f) gt.eq.slant 0$. If $Q > 0$, then $Q + δ = b_j (g) - ε < b_j (g)$, so $R_g (Q + δ) gt.eq.slant j$; applying the upper bound of @eq-lipschitz-sandwich with $f$ and $g$ swapped gives $R_f (Q) gt.eq.slant R_g (Q + δ) gt.eq.slant j$, hence $b_j (f) gt.eq.slant Q = b_j (g) - δ - ε$. Letting $ε arrow.r 0^+$ yields $b_j (g) - b_j (f) lt.eq.slant δ$, and swapping $f$ and $g$ gives $abs(b_j (f) - b_j (g)) lt.eq.slant δ$.
]

To calibrate the protection scale analytically, consider the canonical three-wave torus $ψ(u, v) = a + b e^(i u) + c e^(i v)$ with real amplitudes $a gt.eq.slant b gt.eq.slant c > 0$.

#proposition[For $ψ(u, v) = a + b e^(i u) + c e^(i v)$ with $a gt.eq.slant b gt.eq.slant c > 0$ and quadrature scale $s = sqrt((a^2 + b^2 + c^2) \/ 2)$, the field has phase singularities if and only if $b + c > a$, in which case it has exactly one $+1$ zero and one $-1$ zero per period cell $[0, 2 π)^2$. Both zeros have exact normalised screening level and protection cost
$ Y = (b + c - a) / s, $ <eq-three-wave-pass>
and when $(a, b, c)$ are independent equal-power Rayleigh amplitudes of a three-mode circular Gaussian field, the probability of holding a zero pair is exactly $π \/ (3 sqrt(3)) approx 0.6046$.] <prop-three-wave>
#proof[
*Step 1: Existence and count of zeros.* Setting $ψ(u, v) = 0$ is equivalent to forming a triangle with side lengths $a, b, c$ from the three complex phasors $a$, $b e^(i u)$, and $c e^(i v)$. Since $a gt.eq.slant b gt.eq.slant c > 0$, a non-degenerate triangle exists if and only if $b + c > a$, and reflection across the real axis yields exactly two distinct solutions $(u_*, v_*)$ and $(-u_*, -v_*)$ in $(0, 2 π)^2$ with $cos(v_* - u_*) = (a^2 - b^2 - c^2) \/ (2 b c)$. Their Jacobians are $J_ψ (u, v) = Im(overline(i b e^(i u)) (i c e^(i v))) = b c sin(v - u)$, which take opposite signs at the two solutions.

*Step 2: Saddle pass height.* Writing $S(u, v) = abs(ψ(u, v))^2 = a^2 + b^2 + c^2 + 2 a b cos u + 2 a c cos v + 2 b c cos(u - v)$, the partial derivatives are $S_u = -2 a b sin u - 2 b c sin(u - v)$ and $S_v = -2 a c sin v + 2 b c sin(u - v)$. Away from the zeros, stationary points occur at the four critical pairs $(u, v) in {0, π}^2$ where both sines vanish. Evaluating $abs(ψ)$ at all four points gives $a + b + c$ at $(0, 0)$, $abs(a - b - c) = b + c - a$ at $(π, π)$, $a - b + c$ at $(π, 0)$, and $a + b - c$ at $(0, π)$. Because $a gt.eq.slant b gt.eq.slant c > 0$, these satisfy $(a - b + c) - (b + c - a) = 2(a - b) gt.eq.slant 0$ and $(a + b - c) - (b + c - a) = 2(a - c) gt.eq.slant 0$, so $(π, π)$ is the lowest critical value. The Hessian of $S$ at $(π, π)$ has determinant $4 a b c (a - b - c) < 0$, confirming a true saddle point. The curve $b e^(i u) + c e^(i v)$ pointing opposite to $a$ with $v - u$ sweeping continuously from $-(v_* - u_*)$ through $0$ to $+(v_* - u_*)$ connects the two zeros inside $abs(ψ) lt.eq.slant b + c - a$, achieving maximum modulus $b + c - a$ at $(π, π)$. Dividing by $s$ yields @eq-three-wave-pass.

*Step 3: Equal-power Rayleigh probability.* Let $a, b, c$ be independent Rayleigh variables with common density $2 r e^(-r^2)$ on $(0, ∞)$ (tail $P(a > r) = e^(-r^2)$). The triangle inequality fails on the union of three mutually disjoint events ${a > b + c}$, ${b > a + c}$, and ${c > a + b}$, each having the same probability. Conditioning on $(b, c)$ and setting $c = z b$ ($z > 0$, $dif c = b dif z$) gives
$ P(a > b + c) = integral_0^∞ integral_0^∞ 4 b c e^(-b^2 - c^2) e^(-(b + c)^2) dif b dif c = integral_0^∞ integral_0^∞ 4 z b^3 e^(-2 (1 + z + z^2) b^2) dif b dif z. $
Substituting $w = 2 (1 + z + z^2) b^2$ (with $4 b^3 dif b = w dif w \/ (1 + z + z^2)^2$ and $integral_0^∞ w e^(-w) dif w = 1$) integrates $b$ in closed form to
$ P(a > b + c) = integral_0^∞ z / (2 (1 + z + z^2)^2) dif z = 1/3 - π / (9 sqrt(3)), $
evaluated by splitting $z = (1/2)(2 z + 1) - 1/2$ and completing the square $1 + z + z^2 = (z + 1/2)^2 + 3/4$. Subtracting three times this failure probability from $1$ gives $1 - 3(1/3 - π/(9 sqrt(3))) = π \/ (3 sqrt(3))$.
]

#notation(key:"singularities")
