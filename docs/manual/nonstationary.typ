// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= How do waves decay and cluster in groups? <nonstationary>

Wave turbulence is rarely stationary for long. When forcing switches off in a laboratory tank or a storm moves away from an ocean buoy, total energy decays through competing nonlinear and viscous stages while spectral fronts advance or retreat self-similarly across wavenumbers. At the same time, large waves arrive in modulated groups and bursts rather than as isolated independent events. This chapter presents the non-stationary decay and front-collapse diagnostics together with point-process burstiness, counting fluctuations, Hilbert envelopes, wave groupiness, and rescaled waiting-time collapse.

#example("nonstationary")

The first printed line shows that the synthetic algebraic decay selects `:power_law` with exponent $1.5$, tracks the advancing front $k_f (t) prop t^(1/2)$, and collapses the evolving spectra with amplitude exponent $a = -1.0$. The second line computes the burstiness index of a clustered wait sequence and the wave-energy groupiness factor of a slowly modulated carrier.

== Free decay, cascade fronts and self-similar collapse <nonstat-decay>

When mechanical forcing stops in a surface-wave experiment (@Bedard2013, Fig. 4; @Deike2015, Fig. 13; @Falcon2022, Section 7.2), a fixed-shape $N$-wave nonlinear energy balance $dif E \/ dif t = -C E^(N-1)$ predicts an initial algebraic decay $E(t) = A (t + t_0)^(-α)$ with exponent $α = 1/(N - 2)$ (giving $α = 1/2$ for four-wave gravity turbulence and $α = 1$ for three-wave capillary turbulence, as observed for individual spectral components in @Deike2015, Fig. 13, and during early gravity decay in @Bedard2013, Fig. 4), whereas viscous damping produces exponential decay $E(t) = E_0 exp(-2 γ t)$ once nonlinearity becomes weaker than dissipation (and dominates throughout in viscous capillary decay experiments such as @Deike2012). The function #name("decay_exponent") fits both models on the same positive-energy interval by least squares in $ln E$, optionally optimising a virtual origin $t_0$ (`virtual_origin = true`) through the shift-invariant coordinate $ln(1 + (t - t_"min")/τ)$ while flagging boundary or unidentified optima (`boundary = true`, `error = NaN`) and reporting `log_amplitude`, and compares them by the small-sample corrected Akaike information criterion
$ "AIC"_c = n ln("RSS"/n) + 2 k + (2 k (k + 1))/(n - k - 1), $ <eq-aicc>
where $k$ counts the fitted parameters plus the unknown log-noise variance ($k = 3$ for exponential or fixed-origin power decay, $k = 4$ with a free virtual origin). The exponential fit reports the amplitude damping rate $γ$ and energy dissipation time $1/(2 γ)$.

During the build-up of a direct cascade from low-wavenumber forcing, the high-wavenumber spectral front propagates toward short scales as $k_f (t) prop t^β$ (or explodes in finite time as $(t_* - t)^(-β)$ in finite-capacity cascades; @Connaughton2003a; @Nazarenko2011, Section 9.2.3). Given a matrix of evolving spectra $S(k_i, t_j)$, #name("cascade_front") tracks $k_f (t_j)$ by three complementary definitions:
+ `:threshold`, the outermost wavenumber where the spectrum crosses a fraction `level` of its snapshot peak (or an absolute level), interpolated linearly in $ln S$ versus $k$;
+ `:quantile`, the wavenumber leaving a fraction `level` of the piecewise-linear spectral integral above it;
+ `:moment`, the trapezoidal moment-weighted wavenumber $(integral k^(m+1) S(k) dif k) \/ (integral k^m S(k) dif k)$.

Regressing $ln k_f$ against $ln t$ on positive times estimates the propagation exponent $β$ and its standard error.

To test the stronger self-similar scaling hypothesis of @Connaughton2003a and @Nazarenko2011, Eq. (9.39),
$ n(k, t) = t^a f(k t^b), $ <eq-self-sim>
the function #name("self_similar_collapse") maps every snapshot onto the common rescaled wavenumber grid $ξ = k t^b$ by local high-order polynomial interpolation of $ln n$, computes the rescaled profiles $f_j (ξ) = t_j^(-a) n(ξ t_j^(-b), t_j)$, and measures the normalised collapse mismatch
$ J(a, b) = (sum_(i,j) (f_j (ξ_i) - macron(f)(ξ_i))^2)/(sum_(i,j) f_j (ξ_i)^2), $ <eq-collapse-mismatch>
where $macron(f)(ξ_i) = N_t^(-1) sum_j f_j (ξ_i)$ is the mean collapsed profile. Either or both exponents $(a, b)$ can be fixed to test a theoretical prediction or left free to be minimised over supplied bounds. Notice that a pure power law $n(k, t) = C t^a k^(-γ)$ satisfies $t^a (k t^b)^(-γ) = t^(a - b γ) k^(-γ)$, so a featureless power law without a front cannot separate $a$ from $b$.

== Burstiness, counting fluctuations and rescaled waits <nonstat-clustering>

Waiting-time distributions tell how broadly inter-event intervals are spread, yet two event trains with the same distribution can behave very differently if short waits cluster together instead of arriving in random order. For $n$ complete positive waits with mean $μ$ and population standard deviation $σ$, @Goh2008 introduced the burstiness index $B$ and lag-one memory coefficient $M$:
$ B = (σ - μ)/(σ + μ) = (r - 1)/(r + 1), quad
  M = (sum_(j=1)^(n-1) (w_j - macron(w)_1)(w_(j+1) - macron(w)_2))/(sqrt(sum_(j=1)^(n-1) (w_j - macron(w)_1)^2 sum_(j=1)^(n-1) (w_(j+1) - macron(w)_2)^2)), $ <eq-goh-barabasi>
where $r = σ/μ$ is the coefficient of variation and $macron(w)_1, macron(w)_2$ are the sample means of the leading and trailing $n - 1$ waits. Because a finite sequence of $n$ positive intervals has supremum coefficient of variation $r_"sup" = sqrt(n - 1)$ (approached when one wait carries almost the entire duration), $B$ can never reach $1$ in a small sample. Following @Kim2016, Eq. (22), #name("burstiness") also reports the finite-sample adjusted index
$ B_n = (sqrt(n + 1) r - sqrt(n - 1))/((sqrt(n + 1) - 2) r + sqrt(n - 1)), $ <eq-kim-jo>
which maps $r = 0$ (strictly periodic arrivals) to $-1$, $r = sqrt((n - 1)/(n + 1))$ to $0$ (approaching $r = 1$ as $n arrow.r ∞$), and approaches $+1$ as $r arrow.r sqrt(n - 1)$ even for short bursts; note that its finite-sample expectation on exponential waits remains slightly negative (for instance $-0.1036$ at $n = 2$).

Counting the number of events $N_j (T)$ falling inside $K$ disjoint complete windows $((j - 1) T, j T]$ (including $t = 0$ in the first window) gives the variance-to-mean ratio of @Fano1947, computed by #name("fano_factor"):
$ F(T) = ("Var"(N(T)))/(macron(N)(T)) = (1/(K - 1) sum_(j=1)^K (N_j (T) - macron(N)(T))^2)/(macron(N)(T)). $ <eq-fano>
For a homogeneous Poisson process over a fixed observation span with $K gt.eq.slant 2$ complete bins, conditioning on at least one event ($sum_j N_j > 0$) yields multinomial counts with equal probabilities and exact conditional expectation $E[F(T) | sum_j N_j > 0] = 1$ at every window width $T$ (whereas letting the span stop at the last observed event changes the conditioning). Regular arrivals yield $F(T) = 0$ whenever every complete bin captures the same number of events (watch the boundary convention at $t = 0$ when an arrival sits right at the origin), whereas clustered bursts produce overdispersion $F(T) > 1$ that grows with $T$ across the cluster duration.

To test whether rare and moderate extreme events share one universal waiting-time shape, #name("rescaled_waits") extracts waiting times at multiple thresholds $u_1,…,u_L$, rescales each set by its mean completed wait $tilde(w) = w / macron(w)$ (adapting the rate rescaling $R w$ of @Corral2004 and @Bunde2005), and computes the largest pairwise Kolmogorov--Smirnov distance across all threshold pairs. A small `collapse_distance` across separated thresholds indicates scale-invariant waiting-time distribution shape; because independent exponential waits of different rates also collapse onto $exp(-tilde(w))$, a small distance alone does not prove temporal clustering without checking the shape itself and the lag memory $M$.

== Hilbert envelopes and wave groupiness <nonstat-groups>

To measure wave groups directly from a continuous surface-elevation trace $x_0,…,x_(N-1)$ without choosing a threshold first, #name("hilbert_envelope") constructs the discrete-time analytic signal $z_j = x_j + i tilde(x)_j$ by the fast Fourier method of @Marple1999 (see also @Percival2020a, p. 562):
$ hat(z)_m = cases(hat(x)_m & "if" m = 0 "or" m = N/2, 2 hat(x)_m & "if" 1 lt.eq.slant m < N/2, 0 & "if" N/2 < m lt.eq.slant N - 1). $ <eq-marple>
Setting the imaginary part of $hat(z)_m$ at $m = 0$ and even Nyquist $m = N/2$ to zero leaves the real part identically equal to $x_j$ while shifting every interior periodic DFT-bin cosine $cos(2π m j / N)$ ($1 lt.eq.slant m < N/2$) to its exact quadrature partner $sin(2π m j / N)$, giving constant envelope $A_j = abs(z_j)$, phase $φ_j = arg(z_j)$, and locally unwrapped instantaneous frequency $ω_"inst" (t_j) = dif φ \/ dif t$ (at DC and even Nyquist the quadrature component vanishes and half-turn phase increments are ambiguous).

From the squared Hilbert envelope $E_j = A_j^2$ (the local wave-energy proxy, optionally smoothed by a moving average of `smooth` samples, adapting the smoothed instantaneous wave-energy history of @Funke1980 and @Goda2000, pp. 239 and 270), #name("groupiness_factor") computes the energy groupiness factor $"GF"$ and the unsmoothed amplitude groupiness factor $"GF"_A$:
$ "GF" = (sqrt(1/M sum_(j=1)^M (macron(E)_j - macron(E))^2))/(macron(E)), quad
  "GF"_A = (sqrt(1/N sum_(j=0)^(N-1) (A_j - macron(A))^2))/(macron(A)), $ <eq-gf>
together with the lengths and durations of consecutive envelope runs strictly above a chosen threshold `level`.

#proposition[For a narrowband Gaussian sea whose unsmoothed Hilbert envelope $A$ follows the Rayleigh density $f_A (r) = (r/σ^2) exp(-r^2 \/ (2 σ^2))$ on $[0, ∞)$, the population groupiness factors take the exact values $"GF" = 1$ and $"GF"_A = sqrt(4/π - 1) approx 0.5227$.] <prop-rayleigh-gf>
#proof[
Substitute $u = r^2 / (2 σ^2)$ with $r dif r = σ^2 dif u$. The squared envelope $E = A^2 = 2 σ^2 u$ has the exponential density $(2 σ^2)^(-1) exp(-E / (2 σ^2))$, whose mean is $E[E] = 2 σ^2$ and whose second moment is $E[E^2] = 2 (2 σ^2)^2$ by @prop-rpa-exp. Hence $"Var"(E) = E[E^2] - E[E]^2 = (2 σ^2)^2 = E[E]^2$, giving $"GF" = sqrt("Var"(E)) \/ E[E] = 1$.

For the amplitude itself, $E[A^2] = 2 σ^2$ and
$ E[A] = integral_0^∞ r^2/σ^2 exp(-r^2/(2 σ^2)) dif r = sqrt(2) σ integral_0^∞ u^(1/2) e^(-u) dif u = sqrt(2) σ Γ(3/2) = sqrt(π/2) σ, $
because $Γ(3/2) = (1/2) Γ(1/2) = sqrt(π)/2$. Therefore $"Var"(A) = 2 σ^2 - (π/2) σ^2 = (2 - π/2) σ^2$, and dividing its square root by $E[A] = sqrt(π/2) σ$ yields
$ "GF"_A = sqrt((2 - π/2)/(π/2)) = sqrt(4/π - 1). $
]

An interior periodic monochromatic wave has constant envelope and therefore $"GF" = "GF"_A = 0$, whereas values exceeding the narrowband Rayleigh benchmarks indicate stronger wave-group modulation or envelope intermittency.

#notation(key:"nonstationary")
