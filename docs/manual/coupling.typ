// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Which waves are phase-locked? <coupling>

A power spectrum tells how much variance lives at each frequency, yet it throws away every phase relation between waves. Bound harmonics travelling at the speed of a parent carrier, resonant triads exchanging energy in capillary turbulence, and resonant quartets driving deep-water gravity cascades all leave their mark in the joint phases and in the shape of the space--time ridge. This chapter introduces higher-order spectral coherence, dispersion ridge extraction, spectral broadening, bound-versus-free energy separation, and the hierarchy of physical timescales that separates weak kinetic turbulence from strongly nonlinear, viscous, and discrete-basin regimes.

#example("coupling")

The first printed line shows that the synthetic phase-locked triad (with an imposed phase offset of $+0.4$ radians on the sum mode) produces a squared bicoherence of one with a measured biphase of $-0.4$ radians, matching $β = -φ_0$ in @prop-coherence and standing well above the heuristic ninety-five per cent reference level for thirty-two independent segments. The second line separates the free deep-water wave at $k=2$ from its bound second harmonic at $k=4$ in the space--time spectrum and checks the kinetic-regime classification at two wavenumbers.

== Three-wave and four-wave phase locking <coupling-coherence>

Consider $M$ segments of a real time record (centred and tapered as in @spectra-welch) or $M$ spatial snapshots of a periodic wave field, with normalised discrete Fourier coefficients $X_r (j)$ for realisation $r=1,…,M$ and mode index $j$. For two modes with frequencies or wavenumbers $ω_1, ω_2$ whose sum $ω_3 = ω_1 + ω_2$ lies inside the resolved grid without wraparound, the sample bispectrum is
$ B(ω_1, ω_2) = 1/M sum_(r=1)^M X_r (ω_1) X_r (ω_2) overline(X_r (ω_1+ω_2)). $ <eq-bispectrum>
Following @Kim1979, p. 123, Eq. (19), and @Elgar1985, pp. 427–428, Eqs. (2.9)–(2.13), the function #name("bicoherence") normalises the squared modulus of @eq-bispectrum by the product of the mean powers of $X_r (ω_1) X_r (ω_2)$ and $X_r (ω_1+ω_2)$, returning
$ b^2 (ω_1, ω_2) = (abs(sum_(r=1)^M X_r (ω_1) X_r (ω_2) overline(X_r (ω_1+ω_2)))^2)/((sum_(r=1)^M abs(X_r (ω_1) X_r (ω_2))^2)(sum_(r=1)^M abs(X_r (ω_1+ω_2))^2)), $ <eq-bicoherence>
together with the biphase $β(ω_1, ω_2) = arg B(ω_1, ω_2) in [-π, π]$ (evaluated by the principal complex argument, taking $-π$ only along the negative real axis with negative zero imaginary part). Entries whose sum falls outside the resolved band are marked invalid (`valid = false`) and set to zero.

When three-wave resonances are forbidden by the dispersion curve, as for deep-water surface gravity waves, nonlinear transfer proceeds through four-wave quartets satisfying $ω_1 + ω_2 = ω_3 + ω_4$. Following @Aubourg2017, Eq. (11), and @Falcon2022, Section 8, the function #name("tricoherence") forms the sample trispectrum
$ T(ω_1, ω_2, ω_3) = 1/M sum_(r=1)^M overline(X_r (ω_1) X_r (ω_2)) X_r (ω_3) X_r (ω_1+ω_2-ω_3) $ <eq-trispectrum>
and its squared tricoherence
$ t^2 (ω_1, ω_2, ω_3) = (abs(sum_(r=1)^M overline(X_r (ω_1) X_r (ω_2)) X_r (ω_3) X_r (ω_4))^2)/((sum_(r=1)^M abs(X_r (ω_1) X_r (ω_2))^2)(sum_(r=1)^M abs(X_r (ω_3) X_r (ω_4))^2)), $ <eq-tricoherence>
with triphase $arg T(ω_1, ω_2, ω_3)$. Callers specify either a list of triples `(ω₁, ω₂, ω₃)` or a fixed third mode `ω3` (or `k3` for spatial fields) to inspect a two-dimensional slice.

#proposition[Let $a_r, b_r in CC$ for $r=1,…,M$ with $sum_(r=1)^M abs(a_r)^2 > 0$ and $sum_(r=1)^M abs(b_r)^2 > 0$. The normalised squared coherence satisfies $0 lt.eq.slant abs(sum_r a_r overline(b_r))^2 \/ ((sum_r abs(a_r)^2)(sum_r abs(b_r)^2)) lt.eq.slant 1$, is unchanged when every $a_r$ or $b_r$ is multiplied by a common nonzero constant, and equals one if and only if there exists $c in CC without {0}$ such that $b_r = c a_r$ for every $r$. In particular, a triad with constant phase relation $φ_3 (r) = φ_1 (r) + φ_2 (r) + φ_0$ and constant amplitude ratio yields $b^2 = 1$ and biphase $β = -φ_0$ modulo $2π$.] <prop-coherence>
#proof[
Write $u = (a_1,…,a_M)^T$ and $v = (b_1,…,b_M)^T$ in $CC^M$ with the inner product $chevron.l u, v chevron.r = sum_(r=1)^M a_r overline(b_r)$ and norm $norm(u) = (sum_(r=1)^M abs(a_r)^2)^(1/2)$. For any complex scalar $λ$, nonnegativity of the squared norm gives
$ 0 lt.eq.slant norm(v - λ u)^2 = norm(v)^2 - λ chevron.l u, v chevron.r - overline(λ) overline(chevron.l u#[,] v chevron.r) + abs(λ)^2 norm(u)^2. $
Choose $λ = chevron.l v, u chevron.r \/ norm(u)^2 = overline(chevron.l u#[,] v chevron.r) \/ norm(u)^2$. Substituting this value yields
$ 0 lt.eq.slant norm(v)^2 - (abs(chevron.l u#[,] v chevron.r)^2)/(norm(u)^2), $
and dividing by $norm(v)^2 > 0$ gives $0 lt.eq.slant abs(chevron.l u#[,] v chevron.r)^2 \/ (norm(u)^2 norm(v)^2) lt.eq.slant 1$. Equality holds if and only if $norm(v - λ u)^2 = 0$, which means $v = λ u$ with $λ != 0$ because $norm(v) > 0$. Replacing $u$ by $α u$ and $v$ by $γ v$ for nonzero $α, γ in CC$ multiplies numerator and denominator alike by $abs(α)^2 abs(γ)^2$, leaving the ratio unchanged.

For the phase-locked triad, write $X_r (ω_1) = A_1 exp(i φ_1 (r))$, $X_r (ω_2) = A_2 exp(i φ_2 (r))$, and $X_r (ω_3) = A_3 exp(i(φ_1 (r) + φ_2 (r) + φ_0))$ with positive amplitudes $A_1, A_2, A_3$. Each summand in @eq-bispectrum equals $A_1 A_2 A_3 exp(-i φ_0)$, which is independent of $r$. Hence $b_r = X_r (ω_3) = (A_3 \/ (A_1 A_2)) exp(i φ_0) a_r$, achieving equality $b^2 = 1$, while $B(ω_1, ω_2) = A_1 A_2 A_3 exp(-i φ_0)$ has argument $-φ_0$ modulo $2π$.
]

For $M$ independent realisations with independent uniformly distributed relative phases and exchangeable independent amplitude profiles, the conditional expectation of the squared coherence equals $1/M$ (which the library reports as the nominal squared-coherence background `noise_floor`, not a variance; for $M = 1$ any nonzero product gives $b^2 = 1$ identically with zero variance). Following @Elgar1985, pp. 427–428, Eqs. (2.9)–(2.13), the field `threshold_95` reports the heuristic ninety-five per cent reference level $3/M$ corresponding to $2M$ degrees of freedom (which cannot serve as an attainable strict rejection threshold when $M < 4$ since $b^2 lt.eq.slant 1$). Overlapping tapered segments reduce the effective number of independent realisations, so `threshold_95` should be treated as an optimistic baseline whenever `overlap > 0`. In #name("tricoherence"), exchanging the same pair of modes ($ω_3 = ω_1$ and $ω_4 = ω_2$) produces $b_r = a_r$ identically and therefore yields $t^2 = 1$ even for a purely linear Gaussian sea; genuine four-wave interaction tests evaluate non-trivial quartets with distinct incoming and outgoing pairs.

== Dispersion ridge, broadening and bound waves <coupling-dispersion>

In a resolved space--time spectrum $S(k, ω)$ from #name("space_time_spectrum") or #name("space_time_spectrum_2d"), weak free waves concentrate near the linear gravity--capillary dispersion curve
$ ω_"lin" (k) = sqrt((g abs(k) + σ/ρ abs(k)^3) tanh(abs(k) h)), $ <eq-lin-disp>
where $g$ is gravitational acceleration, $σ$ is surface tension, $ρ$ is fluid density, and $h$ is water depth (@Holthuijsen2007, Eq. (5.4.40); @Herbert2010; @Falcon2022). In deep water ($h = ∞$), the factor $tanh(abs(k) h)$ is unity. Any custom dispersion law `dispersion(k)` can be supplied in place of @eq-lin-disp.

At each wavenumber $k$, the function #name("dispersion_ridge") locates the highest sample $S_j$ inside the optional search window and refines the peak frequency between neighbouring bins $ω_(j-1), ω_j, ω_(j+1)$ of spacing $Δ ω$. Writing $a = S_(j-1)/S_j$ and $b = S_(j+1)/S_j$, the three-point quadratic polynomial through $(-1, a)$, $(0, 1)$, and $(1, b)$ is $P(u) = 1 + ((b - a)/2) u + ((a + b - 2)/2) u^2$. Setting $P'(u) = 0$ yields the sub-bin offset
$ u_* = (a - b)/(2(a + b - 2)), quad ω_"peak" = ω_j + u_* Δ ω, $ <eq-parabolic-ridge>
whenever $a + b - 2 < 0$, with refined height $S_j (1 - (a + b - 2) u_*^2 \/ 2)$. The option `method = :logparabolic` applies the same three-point quadratic fit to $ln S$ beside strictly positive neighbours, which is exact for a Gaussian line shape, while `:centroid` uses $u_* = (b - a)/(a + 1 + b)$ and `:bin` keeps $ω_j$ unrefined. Comparing $ω_"peak" (k)$ with $ω_"lin" (k)$ quantifies the nonlinear frequency shift reported in laboratory wave turbulence by @Herbert2010, Fig. 2, and @Falcon2022, Section 5.1.

Finite nonlinearity, finite observation time, and damping broaden the spectral energy around $ω_"peak" (k)$. As a fixed-wavenumber frequency-domain analogue of the fixed-frequency spatial wavenumber scans in @Herbert2010, p. 2, the function #name("spectral_broadening") measures this angular-frequency width either by linear interpolation of the two nearest half-maximum crossings (`:fwhm`) or by the power-weighted root-mean-square spread about the refined peak (`:rms`, respecting the `nyquist` half-weight flag on the top bin), and forms the implied nonlinear interaction timescale $τ_"NL" (k) = 1 / δ ω(k)$.

Harmonics bound to a parent wave of wavenumber $k/n$ oscillate at $n ω_"lin" (abs(k)/n)$ rather than $ω_"lin" (abs(k))$, or along the straight carrier line $ω = c k$ when locked to a dominant carrier of phase speed $c$ (@Herbert2010; @Falcon2022, Section 8). Given a frequency half-width $w(k)$ (defaulting to one frequency step $Δ ω$), the function #name("bound_free_split") partitions every cell $(k_i, ω_j)$ of the space--time spectrum into three mutually disjoint sets:
+ the free-wave band $abs(ω_j - ω_"lin" (abs(k_i))) lt.eq.slant w(k_i)$;
+ the bound-wave band of cells outside the free band that satisfy $abs(ω_j - n ω_"lin" (abs(k_i)/n)) lt.eq.slant w(k_i)$ for some requested harmonic order $n gt.eq.slant 2$ (or $abs(ω_j - c k_i) lt.eq.slant w(k_i)$ when a signed carrier speed $c$ is given);
+ the residual background comprising all remaining cells.

Because the three index sets are disjoint and cover the entire grid, the integrated powers `free`, `bound`, and `residual` sum identically to the total integrated power of the supplied space--time spectrum (the segment average of tapered centred power, giving the temporal Nyquist cell half weight whenever `nyquist = true`, which both #name("space_time_spectrum") and #name("space_time_spectrum_2d") report automatically), and their normalised shares sum to one.

== Separating kinetic, discrete, viscous and strong regimes <coupling-timescales>

Weak wave-turbulence theory rests on a separation of timescales at each wavenumber $k > 0$: the linear wave time $τ_L (k) = 1/ω(k)$ must be much shorter than the nonlinear interaction time $τ_"NL" (k)$, which in turn must be shorter than both the viscous damping time $τ_d (k)$ and twice the finite-basin discreteness time $τ_"disc" (k)$ (@Pan2017; @Falcon2022, Sections 5.1–5.3).

Differentiating the logarithm of @eq-lin-disp yields the exact linear group velocity used by #name("turbulence_timescales"):
$ c_g (k) = (dif ω)/(dif k) = ω/(2k) (1 + (2 (σ/ρ) k^2)/(g + (σ/ρ) k^2) + (2 k h)/(sinh(2 k h))). $ <eq-group-speed>
To verify @eq-group-speed, note that $2 ln ω = ln k + ln(g + a k^2) + ln tanh(k h)$ with $a = σ/ρ$. Differentiating with respect to $k$ gives
$ 2/ω (dif ω)/(dif k) = 1/k + (2 a k)/(g + a k^2) + (h "sech"^2 (k h))/(tanh(k h)) = 1/k (1 + (2 a k^2)/(g + a k^2) + (2 k h)/(sinh(2 k h))), $
since $2 sinh(k h) cosh(k h) = sinh(2 k h)$. Multiplying by $ω/2$ produces @eq-group-speed, whose depth correction tends smoothly to zero as $k h arrow.r ∞$ and to one as $k h arrow.r 0$.

For the nonlinear interaction time, callers supply a measured `nonlinear_time`, a measured angular `broadening` ($τ_"NL" = 1/δ ω$), or a constant kinematic energy flux $P$ (in $"m"^3/"s"^3$) or wave-action flux $Q$ (in $"m"^3/"s"^2$) using the pure deep-water dimensional scalings of @Falcon2022, Section 5.1 (with unit prefactors):
$ τ_"NL"^(("grav")) (k) = sqrt(g/k)/(k P^(2/3)), quad
  τ_"NL"^(("inv")) (k) = ((g k)^(1/2)/Q^2)^(1/3)/k^2, quad
  τ_"NL"^(("cap")) (k) = ((σ/ρ)^(1/2)/(k^(3/2) P))^(1/2). $ <eq-kinetic-times>
The linear damping time is $τ_d (k) = 1/(2 ν k^2)$ for bulk viscous dissipation of kinematic viscosity $ν$, or $τ_d (k) = 2 sqrt(2)/(k sqrt(ν ω))$ for an inextensible contaminated surface film (@Falcon2022, Section 5.2). In a closed reflecting basin of side $L$, the standing-wave spacing between neighbouring discrete eigenfrequencies is $Δ ω_"disc" approx (π/L) abs(c_g (k))$, yielding the discreteness time $τ_"disc" (k) = L/(π abs(c_g (k)))$ (@Pan2017; @Falcon2022, Section 5.3); a periodic domain of length $L$ instead has axial spacing $2π/L$, giving half that discreteness time. Comparing the three dimensionless ratios
$ r_1 = τ_L / τ_"NL", quad r_2 = τ_"NL" / τ_d, quad r_3 = τ_"NL" / (2 τ_"disc") $ <eq-regime-ratios>
classifies each wavenumber in priority order using the library's factor-of-two mesoscopic band: `:strongly_nonlinear` when $r_1 gt.eq.slant 1$, `:dissipative` when $r_2 gt.eq.slant 1$, `:discrete` when $r_3 > 2$, `:mesoscopic` when $1/2 lt.eq.slant r_3 lt.eq.slant 2$, and `:kinetic` otherwise.

#notation(key:"coupling")
