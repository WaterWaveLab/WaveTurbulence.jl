// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Are the wave modes independent and monofractal? <rpa>

Weak wave-turbulence theory is built on two statistical pillars: individual Fourier modes carry nearly uniform marginal phases and near-exponential marginal intensities while distinct modes remain nearly independent, and spatial or temporal increments across scales either follow monofractal self-similarity or bend downward into multifractal intermittency punctuated by localized bursts. This chapter presents the single-mode diagnostics of the random-phase-and-amplitude formalism (checking marginal phase uniformity and intensity statistics of one mode; cross-mode coupling is tested in @coupling) alongside extended self-similarity, multifractal singularity spectra, and continuous Morlet wavelet intermittency.

#example("rpa")

The first printed line confirms that a complex circular Gaussian Fourier mode has normalised second intensity moment $⟨s^2⟩/2!$ near one, fourth circular cumulant $c_4$ near zero, and a high Kuiper probability consistent with uniform phases. The second line evaluates the multifractal singularity width of a concave sequence of exponents and shows how a localised wave packet raises the wavelet flatness well above the unit value of a steady pure tone while pinpointing the burst at sample $128$.

== Mode intensities, phase uniformity and cumulants <rpa-modes>

Let $a_1,…,a_n in CC$ be successive snapshots of one Fourier mode $a_k$, with ensemble mean intensity $I_0 = E[abs(a_k)^2] > 0$, empirical sample mean $macron(I) = 1/n sum_(j=1)^n abs(a_j)^2 > 0$, and sample-normalised intensities $s_j = abs(a_j)^2 / macron(I)$. Under the circular Gaussian benchmark of the random-phase-and-amplitude formalism (@Nazarenko2011, Chapter 11; @Tanaka2013), real and imaginary parts of $a_k$ are independent zero-mean normal variables of common variance $I_0 / 2$.

#proposition[If $a = X + i Y$ with independent $X, Y tilde.op cal(N)(0, I_0 / 2)$, then the ensemble-normalised intensity $tilde(s) = abs(a)^2 / I_0$ has the unit exponential density $f(tilde(s)) = exp(-tilde(s))$ on $[0, ∞)$. Its $p$-th raw moment is $E[tilde(s)^p] = p!$ and its $p$-th cumulant is $κ_p (tilde(s)) = (p - 1)!$ for every integer $p gt.eq.slant 1$.] <prop-rpa-exp>
#proof[
Write $X = sqrt(I_0 / 2) U$ and $Y = sqrt(I_0 / 2) V$ with independent standard normal $U, V$. Then $tilde(s) = (U^2 + V^2)/2$. Converting the joint density $(2π)^(-1) exp(-(u^2 + v^2)/2) dif u dif v$ to polar coordinates $(r, θ)$ with $r^2 = 2 tilde(s)$ gives $r dif r = dif tilde(s)$ and integrates $θ$ over $[0, 2π)$ to yield the marginal density $f(tilde(s)) = exp(-tilde(s))$ for $tilde(s) gt.eq.slant 0$.

For any integer $p gt.eq.slant 1$, repeated integration by parts gives
$ E[tilde(s)^p] = integral_0^∞ tilde(s)^p e^(-tilde(s)) dif tilde(s) = Γ(p + 1) = p!. $
For $abs(t) < 1$, the moment generating function is $M(t) = E[e^(t tilde(s))] = integral_0^∞ e^(-(1-t) tilde(s)) dif tilde(s) = (1 - t)^(-1)$. Its logarithm is the cumulant generating function
$ K(t) = ln M(t) = -ln(1 - t) = sum_(p=1)^∞ t^p/p = sum_(p=1)^∞ ((p - 1)!) t^p/(p!), $
whose Taylor coefficient of $t^p / p!$ identifies $κ_p (tilde(s)) = (p - 1)!$ identically.
]

In a finite sample of $n$ independent exponential intensities normalised by their empirical mean $macron(I)$, the ratios $s_j = abs(a_j)^2 / macron(I)$ satisfy $sum_(j=1)^n s_j = n$ on the simplex, so each $s_j / n$ follows the $"Beta"(1, n - 1)$ marginal and has exact second moment $E[s_j^2] = 2 n / (n + 1)$ rather than $2$ (approaching $2$ as $n arrow.r ∞$). The function #name("mode_amplitude_pdf") compares the empirical density, survival curve, and sample-normalised moments $⟨s^p⟩/p!$ against the large-sample benchmark $exp(-s)$ and tests goodness of fit by the Kolmogorov--Smirnov distance, optionally calibrated by a Lilliefors refitted-mean bootstrap (@Lilliefors1969) that mirrors the empirical mean normalisation exactly. As emphasised by @Choi2005d, Section 2.1, marginal phase uniformity, Gaussian intensity marginals, and cross-mode independence are distinct properties: random phases and independent amplitudes alone do not force $tilde(s)$ to be exponential, and testing one mode cannot verify independence across distinct modes. Moreover, probability-conserving closures for anomalous intensity tails require careful treatment of the probability flux (@Eyink2012, Eqs. (151)–(154)), so empirical tails should always be inspected directly alongside higher cumulants.

To measure higher-order departures cleanly, #name("mode_cumulants") computes the empirical normalised moments $m_p = ⟨s^p⟩/p!$, their excess $m_p - 1$, the normalised cumulants $κ_p / (p-1)!$ up to order six via the Bell recursion on central moments of $s - 1$, and the fourth circular cumulant $c_4 = ⟨s^2⟩/2 - 1$. That formula for $c_4$ assumes a centred circular mode (zero mean); it vanishes asymptotically for a circular Gaussian mode and equals $-1/2$ for a constant-amplitude harmonic wave or a deterministic nonzero constant mode.

To test marginal phase uniformity of one mode independently of amplitudes, #name("phase_uniformity") extracts the angles $φ_j = arg(a_j)$ of all nonzero samples and applies two complementary circular tests (returning exact inclusive tail probabilities $p = 1$ for $n = 1$, where both statistics are identically one):
+ the Rayleigh resultant-length test (@Rayleigh1880), with mean resultant $R = n^(-1) abs(sum_(j=1)^n exp(i φ_j))$, statistic $Z = n R^2$, and finite-sample asymptotic tail expansion through order $1/n^2$;
+ the rotation-invariant Kuiper test (@Kuiper1960), ordering $u_j = (φ_j mod 2π)/(2π)$ on $[0, 1)$ and forming
  $ V = max_(1 lt.eq.slant j lt.eq.slant n) (j/n - u_j) + max_(1 lt.eq.slant j lt.eq.slant n) (u_j - (j - 1)/n), $ <eq-kuiper>
  with the Stephens finite-sample adjustment $V_* = V(sqrt(n) + 0.155 + 0.24/sqrt(n))$ (@Press2007, p. 739, Eq. (14.3.25)).

Opposite phase clusters (such as a purely imaginary mode alternating between $+i$ and $-i$) cancel to $R = 0$ in the Rayleigh test, whereas the Kuiper statistic @eq-kuiper detects bimodal or multimodal phase locking cleanly. To evaluate the asymptotic Kuiper tail $P(V_* gt.eq.slant x) = 2 sum_(j=1)^∞ (4 j^2 x^2 - 1) exp(-2 j^2 x^2)$ without catastrophic cancellation when $x < 4/5$, the library applies Poisson summation, obtaining the strictly positive complementary series $1 - sqrt(2π) (π^2 / x^3) sum_(j=1)^∞ j^2 exp(-π^2 j^2 \/ (2 x^2))$.

== Extended self-similarity, multifractality and wavelet bursts <rpa-multifractal>

In finite basins and laboratory experiments, power-law inertial ranges are often too short to fit $S_p (ℓ) prop ℓ^(ζ_p)$ accurately against the lag $ℓ$ alone. Following @Benzi1993, #name("extended_self_similarity") regresses $ln S_p (ℓ)$ directly against a reference moment $ln S_r (ℓ)$ (by default $r = 2$), estimating the relative scaling exponents $ζ_p / ζ_r$ and their intermittency departure $ζ_p / ζ_r - p/r$. Because finite-size and viscous bendings affect all orders simultaneously, the relative log--log relation frequently remains straight over a much wider range of lags. When given the raw record `x` directly, #name("extended_self_similarity") computes jackknife standard errors by deleting matching blocks from both coordinates together.

Given a measured set of exponents $(p_j, ζ(p_j))$, #name("multifractal_spectrum") computes the finite-order Legendre transform of @Frisch1995, p. 145, Eq. (8.47), and @Kantelhardt2002:
$ D(h) = d + min_j (p_j h - ζ(p_j)), $ <eq-legendre>
where $d$ is the ambient dimension (default $1$). Including $(p, ζ) = (0, 0)$ caps $D(h) lt.eq.slant d$. By default the evaluation grid `h` consists of the distinct slopes of the least concave majorant of $(p_j, ζ(p_j))$, and the flag `concave` reports whether the supplied exponents are already concave up to floating-point rounding. A monofractal process with $ζ(p) = p H$ collapses to a single point $h = H$ with $D(H) = d$ and zero width, whereas concave bending produces a positive singularity spectrum width.

Structure functions average over the whole record and cannot say *when* an intermittent burst occurred. Following the Local Intermittency Measure introduced by Farge et al. (1990) and presented in @Farge1992, Section 5, Eq. (59), #name("wavelet_intermittency") applies the continuous zero-mean-admissible Morlet wavelet transform with carrier parameter $ω_0$ (default $ω_0 = 6$) at scales $s$ (in samples, corresponding to physical angular frequencies $ω_0 / (s Δ t)$) via the exact Fourier multiplier at signed angular frequency $ω$ in radians per sample (equivalently $ω_"phys" Δ t$)
$ hat(ψ)_s (ω) = s^(1/2) π^(-1/4) (exp(-(s ω - ω_0)^2 / 2) - exp(-ω_0^2 / 2) exp(-(s ω)^2 / 2)), $ <eq-morlet>
which vanishes identically at $ω = 0$ so that any constant offset lies in its kernel. From the complex wavelet coefficients $W(s, t)$, the Local Intermittency Measure is
$ "LIM"(s, t) = (abs(W(s, t))^2)/(1/N sum_(l=0)^(N-1) abs(W(s, t_l))^2), $ <eq-lim>
whose time mean is identically one at every scale. The wavelet flatness at scale $s$ is the time average $F_W (s) = N^(-1) sum_l "LIM"(s, t_l)^2$. For a single complex exponential or a strictly analytic filter, $abs(W(s, t))$ is constant and $F_W = 1$ identically; for a resolved real sinusoid, the zero-mean Morlet kernel keeps a small negative-frequency contribution that vanishes rapidly as $ω_0$ increases, giving $F_W$ near one (within $10^(-8)$ at $ω_0 = 6$). For a stationary circular Gaussian field, @prop-rpa-exp gives an exponential marginal for the ensemble-normalised squared modulus, so $F_W$ approaches $2$ as a large-sample benchmark (subject to finite-record correlation between neighbouring wavelet coefficients). Values of $F_W (s)$ well above two, accompanied by sharp peaks `max_lim` at `peak_times`, pinpoint localized wave bursts in both scale and time.

#notation(key:"rpa")
