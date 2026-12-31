// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Twelve tutorials <tutorials>

Start Julia as on page two. Twelve guided tutorials (accompanied by the two sampling exercises in @sampling, which continue the sessions of @tutorial-gauge and @tutorial-travel) walk through every diagnostic family in the library; run any tutorial in one session from start to finish.

== How many high waves passed the gauge? <tutorial-gauge>

*Count by eye.* A gauge records elevation every half second. How many readings exceed one metre? How many times does the trace rise through that level?

#drawing("gauge", placement:none, width:98%, caption:[Circles show synthetic readings. The dashed line marks one metre. Triangles start runs of high samples. Diamonds start bursts that allow up to one second between successive high readings.]) <fig-gauge>

#example("gauge-1")

Seven readings are high. The first rise crosses halfway between $0.5$ and $1$ second. Sampling the straight lines more often could add high readings while leaving the four crossings fixed, whose expected rate for a smooth stationary Gaussian record follows the crossing theory of @Rice1945, pp. 53–55, and @Leadbetter1983, pp. 152–153.

*Group the readings.* Does the reading at $2.5$ seconds start a new burst if we allow a one-second gap?

#example("gauge-2")

#animation("gauge_count", placement:none, width:98%, caption:[The second rise occurs at 2.25 seconds. The next reading at 2.5 seconds still belongs to the first burst. The final counts are seven high readings, four rises and three bursts. (Animated on the online tutorial page.)]) <fig-gauge_count>

*Check the clock.* The first burst includes the high reading at $2.5$ s because the gap is exactly one second. For the sensitivity of runs declustering to this gap, see @Ferro2003, pp. 545–546. With `:crossing` the first two rises are $2.25-0.75=1.5$ s apart, leaving four events. The event definition sets the mean return time by the recurrence theorem of @Kac1947, p. 1004.

Bursts start at $1$, $5.5$ and $9$ s. At $11$ s we have one initial second (`before`), two waits of $4.5$ and $3.5$ s (`waits`) and two seconds without a return (`after`). What mean $τ$ does an exponential fit give?

#example("gauge-3")

#drawing("gauge_clock", placement:none, width:98%, caption:[Each diamond restarts the clock. The last ramp reaches two seconds without a return, so it adds exposure to the fit. The shaded first second has no observed start.]) <fig-gauge_clock>

For the exponential law of @fit, which arises as the high-threshold Poisson limit in @Leadbetter1983, p. 102, each return contributes one factor $1/τ$ to the likelihood. All the time watched from the first start contributes to the exponential, even when the next return is unseen and treated as right-censored exposure in the sense of @Kaplan1958, pp. 461–463. Hence
$ hat(τ) = (4.5+3.5+2)/2 " s"=5 " s". $
The fit to the complete intervals alone gives four seconds. Passing the whole result of #name("waiting_times") to #name("fit_waits") keeps the last two seconds. The samples at $9.5$ and $10$ seconds belong to the same burst. They never restart the clock.

*Try a longer watch.* Keep recording for two seconds with no new event. How far will the estimate move? Add four zero samples to the synthetic trace.

#example("gauge-4")

The two additional seconds are shared between two completed waits, so the estimate rises by one second. The observed burst count has remained three.

*With your gauge.* Give the threshold in height units and the gap in time units. Analyse uninterrupted stretches separately. Filling missing readings with zeros invents quiet time.

Grouping excludes waits of one second or less here. Our fit from zero illustrates the accounting. Try `fit_waits(bursts, :exponential; from = 1)`. The fitted mean *excess* above one second is $(3.5+2.5+1)/2=3.5$ seconds. The conditional mean wait is $4.5$ seconds. A burst of duration $d$ also rules out a new start for $d$ plus the gap. Two waits give little evidence for choosing between exponential waits and the correlated return laws of @Bunde2005, @Santhanam2008 or @Manshour2016. See @waits and @comparison.

#pagebreak(weak:true)
== Which way does the crest travel? <tutorial-travel>

*Make two fields.* In a periodic tank of length $2π$ metres the elevations are $cos(4x-2t)$ and $cos(-4x-2t)$ metres. Can a gauge at the origin tell these waves apart?

#drawing("travel_gauge", placement:none, width:98%, caption:[After a quarter period the gauge at the origin reads zero for both waves. At a distance of π/8 metres to the east, a crest and a trough give opposite readings. The plot spans half the tank.]) <fig-travel_gauge>

#example("travel-1")

Each column is a snapshot. Both first rows give $cos(2t)$. The grid omits the repeated endpoint.

#drawing("travel",width:94%,placement:none,caption:[Follow a dark blue crest upwards through the first 32 synthetic snapshots. It moves right in the eastward wave and left in the westward wave. The left edges show identical gauge traces.]) <fig-travel>

*Measure the speed.* Representing a moving wave surface in wavenumber and frequency follows @Longuet-Higgins1957, pp. 325–327, and separating opposite propagation directions in space–time spectra follows @Cobelli2009a, Fig. 2, and @Herbert2010, p. 2. The transform in @spectra-spacetime places signed wavenumbers $k$ in rows and positive angular frequencies $ω$ in columns for a real field. Predict each crest velocity $ω/k$.

#example("travel-2")

The peaks at $k=±4$ rad/m and $ω=2$ rad/s give velocities of $±0.5$ m/s for rows ordered eastwards.

*Save fewer snapshots.* Keep every twelfth column of the eastern field. Will the peak still point east?

#example("travel-3")

The peak points west. With a new interval $h=12π/16=3π/4$ seconds and integer frame number $j$,
$ cos(4x-2j h)=cos(4x-2j h+2π j)=cos(-4x-(2/3)j h). $
The last equality uses the evenness of the cosine. A slower westward wave gives identical data at *every* sampled position and time. This ambiguity is called aliasing, governed by the periodic spectral folding of @Percival2020a, pp. 81–82 and 122. The Nyquist frequency $π/h=4/3$ rad/s sets the upper edge of the sampled frequency band.

#animation("travel_alias", placement:none, width:98%, caption:[Diamonds mark the grid values saved every twelfth frame. Both waves pass through all the diamonds, yet the circles move east and the squares move west between saves. (Animated on the online tutorial page.)]) <fig-travel_alias>

*Recover the direction.* Check the competing wave to within rounding. Return to the original field and save every fourth frame. The Nyquist frequency rises to four radians per second. Predict the velocity.

#example("travel-4")

#drawing("alias",width:89%,placement:none,caption:[Both spectra of the eastern wave use the same peak as unit density. The dashed line marks the lower Nyquist frequency. The darker cell moves to the wrong side when the sampling is too sparse.]) <fig-alias>

*With your own snapshots.* For grid spacing $Δ x$ and output interval $Δ t$, keep $abs(k)<π/Δ x$ and $abs(ω)<π/Δ t$. Check for faster modes by saving more often. A longer record at the same sparse interval would leave the ambiguity intact.

#pagebreak(weak:true)
== Two experiments with the sampling interval <sampling>

Keep the Julia session from the corresponding tutorial. Predict each result before running the code.

*At the gauge.* Put a sample halfway along each straight line in @fig-gauge. Keep the level at one metre and the gap at one second. Will the count, crossing times or burst starts change?

#example("gauge-5")

There are now ten high readings. Each rising or falling segment has its midpoint exactly at the threshold. The strict test excludes it. Three new high readings lie on flat tops. The bursts contain $4,1,5$ high samples and begin as before. Keeping a gap of two time steps would halve the gap in seconds and split the first burst.

*Does that agreement persist?* Try a level of $0.9$ metres on both grids, still with a one-second gap. The crossing times agree across the grids. The first high samples now come a quarter of a second earlier on the finer grid, at $0.75$, $5.25$ and $8.75$ seconds. Both complete waits stay the same. The unfinished wait grows to $2.25$ seconds and the fitted mean to $5.125$ seconds. Interpolation has changed the estimate without adding any observation of the water.

*In the field.* Keep every eighth snapshot of @tutorial-travel, two frames per period. Which gives the larger density at the Nyquist frequency, $k=4$ or $k=-4$?

#example("travel-5")

Both peaks attain the maximum. At $t=j π/2$ seconds both fields equal $(-1)^j cos(4x)$. The observations carry no direction. A call to `argmax` returns one index even at a tie. Rounding can favour either peak. Check both signs at the edge of the band.

*What if only one peak appears?* Try `peak(east[1:4:end, :], step_s)`. The eight remaining points give two per wavelength. At $x=p π/4$ both waves equal $(-1)^p cos(2t)$. The grid stores wavenumbers from $-4$ to $3$~rad/m. The single peak at $-4$~rad/m represents both directions.

*Check the coordinates.* On the original grid try `peak(reverse(east; dims = 1), step_s)`. The peak is again at $-4$~rad/m and $2$~rad/s. We reversed the order of the points in space. A negative velocity along rows now running west still describes a crest moving east.

#pagebreak(weak:true)
== Testing a wave gauge for nonlinearity <tutorial-surrogates>

*Predict skewness and check a linear sea.* Draw a periodic Gaussian sea of variance near one with angular frequencies near one radian per second, following @Rice1944, p. 328, and @Longuet-Higgins1957, pp. 325–327. Sharpening its crests by $x = g + a g^2$ with $a = 0.12$ predicts skewness $(6a + 8a^3)/(1 + 2a^2)^(3/2) approx 0.703$ by the calculation in @trial. Check how the phase-randomised rank test of @Theiler1992, p. 81, and @Schreiber2000, p. 352, separates the linear sea from the sharpened one, and verify that shuffled surrogates hold the sample maximum fixed.

#example("tut_surrogates-1")

#drawing("sensor_crests", placement:none, width:98%, caption:[The shaded gap shows what the quadratic correction adds to the first forty seconds of the linear record. It raises the crests and makes the troughs shallower.]) <fig-sensor_crests>

With 39 phase surrogates the linear sea is compatible with random phases (`lin_p = 0.475`), whereas the sharpened record ranks highest (`sharp_p = 0.025`). Shuffling preserves every value, so the sample maximum always yields `shuf_max_p = 1.0`.

*Separate wave dynamics from a distorted sensor.* Pass the linear sea through a monotone distortion $exp(0.35 g)$ and compare it with a wave whose crests pitch forward in time. Phase randomisation tests Gaussianity as well as linearity; `:iterated` surrogates follow @Schreiber1996 and @Lancaster2018, pp. 10–17, preserving the value distribution while approximating the spectrum. Because static skewness is fixed by the histogram, test time-reversal asymmetry through the skewness of one-step differences.

#example("tut_surrogates-2")

The `:phases` test rejects the distorted sensor (`gauge_phases_p = 0.025`) because exponentiation breaks Gaussianity. Under `:iterated` surrogates, difference skewness accepts the monotonically distorted linear sea (`gauge_iterated_p = 0.7`) while rejecting the pitched-forward wave (`pitched_iterated_p = 0.05`). See @nulls and @rank-test.

*Watch an aperiodic cut trigger a false alarm.* Slice a stretch of the purely linear sea from a trough to a crest, introducing a wrap-around jump above five units. Apply a naive `:phases` test to the mean squared one-step difference without trimming the ends.

#example("tut_surrogates-3")

Phase randomisation spreads the seam cliff across the interior of every surrogate, making every surrogate rougher than the original linear trace and triggering `false_alarm_p = 0.025` on a purely linear sea.

#animation("sensor_join", placement:none, width:98%, caption:[The upper panel compares the distorted sensor with its first iteratively amplitude-adjusted Fourier surrogate (IAAFT). Scrambling phases shifts the crests. Below, the scan crosses the periodic join of the linear slice. Trimming removes the jump between offsets zero and one. (Animated on the online tutorial page.)]) <fig-sensor_join>

*Trim the ends and recover the right verdict.* Apply #name("matched_ends") to select a sub-interval of at least 85 per cent of the slice whose extrapolated endpoint matches the start in level and slope, following @Schreiber2000, pp. 357–358, and @join-ends.

#example("tut_surrogates-4")

#drawing("tut_surrogates",width:96%,placement:none,caption:[Matching the endpoints removes the periodic seam jump on the left and reduces high-frequency leakage in the untapered full-record periodogram by three orders of magnitude on the right.]) <fig-tut_surrogates>

The normalised mismatch drops to $3.09 times 10^(-9)$, high-frequency spectral leakage falls by more than two thousand times, the false alarm vanishes (`clean_p = 0.95`), and the sharpened-crest wave on the same trimmed interval is still caught (`sharp_still_p = 0.025`).

*Check the cost of trimming.* Vary `keep` to compare mismatch against discarded data, verify that the highest crest stayed inside `trim.range`, and confirm that `:shuffled` surrogates destroy lag-one correlation while preserving all values.

#example("tut_surrogates-5")

*With your own gauge.* Remove or split at missing samples before calling #name("matched_ends"), record the retained range, verify that trimming kept the extreme wave of interest, pre-specify the statistic, tail side and trial count before looking at the rank, and test false-alarm rates on synthetic draws whenever using `:iterated` surrogates as shown in @false-alarms.

#pagebreak(weak:true)
== Choosing a waiting-time law <tutorial-laws>

*Draw clustered waits and fit the baseline.* Generate 400 Weibull return times with scale $τ = 10$~s and shape $c = 0.65$, modelling clustered extremes as in @Santhanam2008, p. 4. Compute the nonparametric #name("survival_curve") of @Kaplan1958, pp. 461–463, and #name("log_density") for display, then fit the individual durations directly with #name("fit_waits") following @Clauset2009, p. 677.

#example("tut_laws-1")

#drawing("wait_order", placement:none, width:98%, caption:[Read the first 24 waits in draw order. Several lie far below the ten-second scale marked by the dashed line, yet the twenty-third lasts over eighty seconds.]) <fig-wait_order>

The logarithmic density integrates to one, maximum likelihood recovers $c = 0.62 plus.minus 0.024$ and $τ = 9.78$~s, and #name("fitted_survival") matches $exp(-(t\/τ)^c)$ to machine precision. See @families and @transform-laws.

*Compare nested and non-nested laws.* Fit `:stretched` (@Bunde2005; @Altmann2005) and `:qexponential` (@Beck2003; @Manshour2016) on $[0, ∞)$. Compare Weibull against exponential (nested, @Leadbetter1983, p. 102) and against #emph[q]-exponential (non-nested, @Vuong1989, p. 318), then run the refitted Kolmogorov–Smirnov check #name("goodness_of_fit") following @Lilliefors1969, pp. 387–388.

#example("tut_laws-2")

#animation("wait_clusters", placement:none, width:98%, caption:[Each tick marks a return. Short waits give steep steps near 90 and 150 seconds. The long twenty-third wait leaves the count at 22 when the clock reaches 250 seconds. Such groups occur even with independent draws. (Animated on the online tutorial page.)]) <fig-wait_clusters>

Weibull improves the log likelihood over exponential by $101.66$ units and over #emph[q]-exponential by $22.9$ units. The refitted bootstrap accepts Weibull (`gof_weibull_p = 0.09`) and rejects exponential (`gof_exp_p = 0.005`). See @comparison and @goodness.

*Catch invalid ranges and a failing winner.* Fitting a power law from zero or comparing fits from different cutoffs raises `ArgumentError`. More subtly, winning a relative likelihood comparison does not imply an adequate model: mix 200 fast storm waits ($τ = 1.5$~s) with 200 calm waits ($τ = 45$~s) and compare Weibull against exponential.

#example("tut_laws-3")

Weibull beats exponential by $166.8$ log-likelihood units, yet #name("goodness_of_fit") rejects Weibull cleanly (`gof_mix_weibull_p = 0.005`).

*Isolate a regime and keep unfinished waits.* Fit above `from = 15` seconds where the storm component has decayed, and test adding an unfinished open watch longer than the largest observed wait.

#example("tut_laws-4")

#drawing("tut_laws", placement:none, width:98%, caption:[The Weibull fit follows the first sample. In the mixture it beats the exponential in likelihood but fails the fit check. Beyond 15 seconds the shaded tail agrees with a separate exponential fit.]) <fig-tut_laws>

Above 15 seconds a single exponential passes #name("goodness_of_fit") (`calm_gof_p = 0.44`) with $τ = 48.18$~s. Including the right-censored calm raises the scale to $50.69$~s while keeping the Kaplan–Meier tail strictly positive (`km_tail = 0.0069`). See @fit.

*Inspect a parameter-boundary collapse.* Fit `:qexponential` ($1 < q lt.eq.slant 2$) to lighter-than-exponential Weibull waits ($c = 1.4$) to observe how #name("WaitFit") reports a boundary collapse in `.limit` following @Self1987, p. 608.

#example("tut_laws-5")

The fit collapses to the exponential boundary (`q = 1.0`, `limit = :exponential`) with `NaN` boundary error and `nested_p = 1.0`, while #name("fitted_density") and #name("fitted_survival") evaluate the limiting exponential smoothly.

*With your own waits.* Fix `from` and `to` in physical time units before comparing likelihoods, fit individual waits instead of histogram bins, check `.limit` and `NaN` errors, pair #name("compare_fits") with #name("goodness_of_fit") and #name("survival_curve"), and pass the full #name("WaitingTimes") record when `to = Inf`.

#pagebreak(weak:true)
== Roughness, intermittency, and wandering variance <tutorial-intermittency>

*Check a persistent Gaussian baseline.* Draw $16,384$ increments of fractional Gaussian noise at $H = 0.85$ with #name("fractional_noise"), following @Mandelbrot1968 and @DAVIES1987. On the cumulative path, structure functions obey $ζ_p = p H$ with Gaussian flatness near three (@Frisch1995, pp. 58–59), and #name("local_kurtosis") never crosses three.

#example("tut_intermittency-1")

The matched detrended fluctuation estimator of @Peng1994 and @Kantelhardt2001 recovers $H = 0.844 plus.minus 0.008$, the second-order structure function gives $0.842$, lag-one flatness is $2.89$, and #name("variance_time") returns `nothing`. See @scales-dfa and @scales-error.

*Separate fast carrier memory from slow variance memory.* Multiply a correlated Gaussian carrier ($ρ = 0.8$, step $0.5$~s, theoretical $1\/e$ decay $approx 2.24$~s) by lognormal scale blocks ($λ^2 = 0.25$) lasting $L = 200$ samples ($100$~s) each. Predict the fast correlation time, the Castaing spread of @Castaing1990, pp. 184–185, and the $1\/e$ decay $(1 - 1\/e) L Δ t approx 63.2$~s of #name("variance_memory").

#example("tut_intermittency-2")

#drawing("variance_blocks", placement:none, width:98%, caption:[Compare the same Gaussian carrier before and after multiplication by a scale held fixed for 100 seconds. Alternating bands mark the first six blocks. The fifth amplifies fluctuations that were already present.]) <fig-variance_blocks>

The fast carrier decays in $2.14$~s while #name("variance_memory") decays in $60.3$~s after removing the sign correction $π^2 s(τ)^2 \/ 8$ proved in @var-arcsine. Both #name("lognormal_mixture") ($0.231$) and `mem_burst.spread` ($0.22$) recover $λ^2 = 0.25$.

*Trigger three classic analysis traps.* First, passing a cumulative path instead of its first differences to #name("detrended_fluctuation") pushes the matched exponent against its upper limit $0.999$. Second, mistaking #name("variance_time") (@Beck2005; @VanderStraeten2009) for the block persistence underestimates the $100$~s duration because $w_"opt" approx sqrt(6 m_2 L \/ V)$ balances finite-window scatter against block jumps. Third, even a steady white Gaussian noise produces finite-window precision scatter obeying an inverse chi-square law with $k = w - 3$.

#example("tut_intermittency-3")

All three traps appear at once: path detrending saturates at $0.999$, #name("variance_time") gives $48.4$~s rather than $100$~s, and the steady white record prefers `:inverse_chi_square` with $k = 17.1$ at $w = 20$. See @var-kurtosis and @var-precisions.

#animation("variance_scan", placement:none, width:98%, caption:[The shaded window slides over 97 readings at a time. The variance at its centre follows the jump at 400 seconds but rounds off the edges. The precision fit uses separate, non-overlapping windows. (Animated on the online tutorial page.)]) <fig-variance_scan>

*Recover the exponent, precision law, and block duration.* Supply `diff(fgn_path)` to #name("detrended_fluctuation"), use `w_opt` from #name("variance_time") as the non-overlapping window width in #name("local_precisions") and #name("fit_precisions") (@Beck2003, pp. 269–271), and divide the memory decay by $1 - e^(-1)$ to recover the block length.

#example("tut_intermittency-4")

#drawing("tut_intermittency",width:96%,placement:none,caption:[On the left, local kurtosis of the bursty sea crosses three near 48~s, well below the dashed 100~s block duration, while steady fractional noise stays below three. On the right, log-scale covariance tracks the triangular block decay.]) <fig-tut_intermittency>

Differencing recovers $H = 0.845$, non-overlapping windows of 97 samples identify `:log_normal` precision with $s = 0.93$ (near $2λ = 1$), and the memory decay infers a $95.5$~s block length against the true $100$~s.

*Thin correlated samples for mixture uncertainty.* Thin the bursty trace to every tenth sample (five seconds apart, longer than the $2.14$~s carrier decay) before checking the nominal independent-sample error of #name("lognormal_mixture") and comparing lag-one flatness against the Gaussian baseline (matching the intermittency signature in @Falcon2007a).

#example("tut_intermittency-5")

*With your own trace.* Supply increments rather than raw elevations to #name("detrended_fluctuation"), watch for exponents pinned near $0.999$, treat #name("variance_time") as an averaging window rather than a persistence time, test against `:phases` surrogates before claiming wandering variance, and thin out carrier correlation before quoting the `p`-value of #name("lognormal_mixture").

#pagebreak(weak:true)
== Diagnosing dual wave-turbulence cascades <tutorial-cascades>

*Predict slopes and check exact boundaries.* For one-dimensional four-wave turbulence with $ω = abs(k)^α$ and coupling $abs(k)^(-β\/4)$ per wave (@Majda1997, p. 11; @Zakharov2001, p. 579), evaluate #name("cascade_slopes") on rational arguments at $α = 1\/2$ to check the Kolmogorov–Zakharov action slopes $s_Q = -5\/6$ and $s_P = -1$ together with the open-interval endpoints $β = 1\/2$ and $β = 3\/2$ proved in @cas-theorem.

#example("tut_cascades-1")

Exact rational inputs exclude both open-interval endpoints while confirming the rising-spectrum branch at $β = 2$.

*Verify a steady dual cascade across two inertial ranges.* Build a forced–damped balance on $k = -96, dots, 96$ with $ω = sqrt(abs(k))$, forcing action at rate $F = 14$ at $abs(k) = 16$ ($ω_f = 4$) and damping at $abs(k) = 1$ ($ω_- = 1$) and $abs(k) = 64$ ($ω_+ = 8$). By the Fjørtoft balance @eq-cas-fjortoft-q (@Zakharov2004, pp. 15–16; @Nazarenko2011, pp. 126–127), conservation fixes $Q_- = 8$ and $Q_+ = 6$, yielding flat outward action flux $-8$ on $1 lt.eq.slant κ < 16$ and flat outward energy flux $+48$ on $16 lt.eq.slant κ < 64$.

#drawing("shell_exchange", placement:none, width:98%, caption:[The nonlinear exchange takes action and energy from shell 16. Shell 1 receives more action than shell 64, yet shell 64 receives six times as much energy as shell 1.]) <fig-shell_exchange>

#example("tut_cascades-2")

Both cumulative fluxes return to zero at the largest shell, confirming conservation, and #name("cascade_split") recovers the exact dissipation split $(8, 6)$ for action and $(8, 48)$ for energy.

#animation("cascade_fill", placement:none, width:98%, caption:[The curves accumulate the steady flux across each cut, divided by one time unit of the corresponding input. Negative values indicate transfer towards long waves. Only the accumulated amounts change with time. (Animated on the online tutorial page.)]) <fig-cascade_fill>

*Catch a zero-flux slope and logarithmic amplitude bias.* First, a linear random field with a $k^(-1)$ wavenumber spectrum exhibits a clean $-1$ slope in #name("wavenumber_spectrum") despite having identically zero nonlinear transfer everywhere, underscoring the distinction between cascades (@Zakharov1967; @Zakharov1992) and equilibrium spectra (@Phillips1958). Second, fitting a single-segment ($ν = 2$) chi-square spectrum $3 k^(-1)$ with `method = :logarithms` shifts the fitted amplitude down by $exp(ψ(1)) approx 0.561$, as shown in @slopes-estimators and @Percival2020a, p. 409. Placing `at = 16` directly on an active shell in #name("cascade_split") raises `ArgumentError`.

#example("tut_cascades-3")

*Recover unbiased slopes and pair them with flux plateaus.* Switch #name("power_law") to `:likelihood`, verify that the residual scatter matches $sqrt(2\/ν) = 1$, and compare slope precision on the full band $1, dots, 200$ against the narrower inertial subrange $16, dots, 64$.

#example("tut_cascades-4")

#drawing("tut_cascades",width:96%,placement:none,caption:[Outward action and energy fluxes hold flat across the two shaded inertial ranges on the left. On the right, likelihood estimation removes the downward amplitude bias of logarithmic least squares on a chi-square spectrum.]) <fig-tut_cascades>

Likelihood estimation restores an unbiased slope ($-0.971$), unbiased amplitude ($2.644$), and expected scatter ($0.976$), while restricting to $16, dots, 64$ widens the standard error from $0.072$ to $0.382$. See @slopes-error and @slopes-kz.

*Check a resonant quartet and connect your own solver.* For canonical wave amplitudes (@Zakharov1968, pp. 190–191), modal action transfer is $T_k = 2 "Re"(overline(a_k) R_k)$. Test this relation on the exact integer deep-water quartet $k = (-4, 9, 36, 49)$ with $ω = sqrt(abs(k)) = (2, 3, 6, 7)$, satisfying $-4 + 49 = 9 + 36 = 45$ and $2 + 7 = 3 + 6 = 9$.

#example("tut_cascades-5")

*With your own simulation.* Check that total flux closes to zero at the largest wavenumber, keep forcing and damping bands outside the `from..to` slope window, place the separator `at` of #name("cascade_split") strictly between active shells, compare `power_law` residual scatter against $sqrt(2\/"freedom")$, and pair every reported spectral slope with a sustained flux plateau of the predicted sign.

#pagebreak(weak:true)
== Phase locking, bound waves and timescales <tutorial-coupling>

*Detect a phase-locked triad against random phases.* A power spectrum discards phase relations and cannot tell three phase-locked modes $φ_3 = φ_1 + φ_2 + φ_0$ apart from three independent waves with identical amplitudes. Build two forty-eight-segment records sharing identical Fourier moduli at modes $5$, $7$, and $12$, one locked with phase offset $φ_0 = 0.5$ rad and one independent, and test them with #name("bicoherence"), following @Kim1979, Eq. (19), and @Elgar1985, Eqs. (2.9)–(2.13).

#example("tut_coupling-1")

#drawing("phase_offsets", placement:none, width:98%, caption:[Squares show the free triad. For the locked triad, the parent phases sum to 0.5 radians less than the phase of mode 12. For the quartet, the phase sum of modes 3 and 4 exceeds that of modes 2 and 5 by 0.35 radians. Both offsets are taken modulo a full turn.]) <fig-phase_offsets>

The locked triad attains unit squared bicoherence with biphase $-0.5$ rad, far above the ninety-five per cent floor $3\/48 = 0.0625$, while the random-phase triad stays below the floor (`free_b2 = 0.003`).

*Measure four-wave coherence and split bound harmonics from free waves.* Deep-water gravity waves transfer energy through resonant quartets $k_1 + k_2 = k_3 + k_4$ (@Aubourg2017, Eq. (11); @Falcon2022, Section 8). Build an ensemble with one locked quartet $(2, 5, 3, 4)$ at phase offset $0.35$ rad, then construct a space–time field holding two free deep-water waves ($ω = sqrt(k)$) alongside their bound second harmonics ($2k, 2 sqrt(k)$), and analyse both with #name("tricoherence") and #name("bound_free_split") (@Herbert2010).

#example("tut_coupling-2")

#animation("locked_scan", placement:none, width:98%, caption:[The percentage locates the centre of each moving window. The upper window scans 64 time samples and the lower one scans a spatial period. Dashed lines isolate mode 12 above and modes 3 and 4 below. (Animated on the online tutorial page.)]) <fig-locked_scan>

The locked quartet recovers unit squared tricoherence and exact triphase $0.35$ rad, while #name("bound_free_split") partitions total resolved power into disjoint free (`0.812`), bound (`0.105`), and residual shares summing to one.

*Catch a trivial quartet permutation and an unwindowed ridge jump.* First, evaluating #name("tricoherence") on a trivial permutation $(2, 5, 2)$ (where $k_4 = 5$) pairs each wave with its own conjugate and yields $1.0$ even on a linear random-phase sea. Second, running #name("dispersion_ridge") without a local window at $k = 4$, where only the bound harmonic at $ω = 2 sqrt(2) approx 2.828$ rad/s is active and no free wave exists at $ω_"lin" (4) = 2$ rad/s, mistakes the bound branch for a $+0.809$ rad/s nonlinear frequency shift.

#example("tut_coupling-3")

*Recover the free ridge and measure spectral broadening.* Restrict #name("dispersion_ridge") and #name("spectral_broadening") to a local window `window = 0.4` around $ω = sqrt(abs(k))$ with `:logparabolic` peak interpolation, comparing `:fwhm` and `:rms` widths and their implied nonlinear time $1\/δ ω$ (@Herbert2010; @Falcon2022, Section 5.1).

#example("tut_coupling-4")

#drawing("tut_coupling", placement:none, width:98%, caption:[Only the triad at indices 5, 7 and 12 has power in all three modes. Its squared bicoherence is 1 for locked phases and 0.003 for independent phases. The square root of relative density reveals the weaker bound harmonics at wavenumbers 4 and 6.]) <fig-tut_coupling>

Near $ω_"lin" (2) = sqrt(2) approx 1.414$ rad/s, the fitted peak is $1.417$ rad/s. The widths are `fwhm = 0.291` and `rms = 0.114` rad/s. See @coupling-coherence and @coupling-dispersion.

*Compare tank timescales.* Use #name("turbulence_timescales") for both wave bands, then add an inextensible film to the gravity case (`surface_film = true`), following @Pan2017 and @Falcon2022, Sections 5.1–5.3.

#example("tut_coupling-5")

The film cuts the damping time at $k = 40$ rad/m by a factor of nearly twenty (`film_ratio = 0.051`). The gravity band passes from `:discrete` through `:mesoscopic` and `:kinetic` to `:strongly_nonlinear`. Use distinct modes, window the ridge, measure the bound fraction and check the timescales across the band. See @coupling-timescales.

#pagebreak(weak:true)
== Two-dimensional spectra and wave-turbulence benchmarks <tutorial-spatial2d>

*Evaluate exact Kolmogorov–Zakharov, Phillips and thermal benchmarks.* Compute exact rational exponents with #name("kz_slopes"), saturation laws with #name("phillips_spectrum"), and equipartition spectra with #name("thermal_equilibrium"), following @Phillips1958, @Zakharov1967, @Zakharov1992, @Nazarenko2011, Chapter 9, and @Falcon2022, Eqs. (7)–(11).

#example("tut_spatial2d-1")

Exact rational arithmetic returns frequency exponents $-4$, $-11\/3$, and $-17\/6$ for direct gravity, inverse gravity, and direct capillary cascades together with the water gravity–capillary crossover $k_c approx 367.0$ rad/m, while Phillips saturation yields $ω^(-5)$ and $k^(-3)$.

*Measure radial energy and directional spread on two-dimensional snapshots.* On the periodic square $[0, 2π)^2$, compare a beam at $45^∘$ with four waves of equal amplitude on four axes using #name("isotropic_spectrum") and #name("directional_distribution") (@Longuet-Higgins1957; @Holthuijsen2007, Section 6.3.4; @Herbert2010).

#example("tut_spatial2d-2")

#drawing("plane_fields", placement:none, width:98%, caption:[Both snapshots use the same elevation scale. Parallel crests reveal the beam axis. Superposing four axes produces isolated peaks even though the second directional moment vanishes.]) <fig-plane_fields>

The radial integral reproduces spatial variance $0.625$ to machine precision, the beam recovers $45.0^∘$ with axial moment `R2 = 1.0`, and the four-axis field gives `R2` near zero. The four axes cancel in this moment, yet the angular histogram still has eight distinct peaks.

*Catch real-field directional ambiguity and capillary normalisation factors.* First, a real snapshot $cos(3x - 4y)$ is symmetric under $k arrow.r -k$, forcing its first circular moment `R1` to vanish identically; only a complex field or a movie distinguishes forward from backward propagation (`R1 = 1.0`). Second, the two capillary thermal-equilibrium elevation formulas quoted in @Falcon2022, Section 4.3, $T\/(2π σ k)$ and $2T\/(3 σ ω)$, differ by exactly $2π approx 6.2832$ under the Jacobian $d k\/d ω = (2\/3) k\/ω$.

#example("tut_spatial2d-3")

*Resolve two-dimensional space–time spectra and conservative radial fluxes.* Analyse a periodic movie with #name("space_time_spectrum_2d") and sum a conservative two-dimensional modal transfer with #name("cumulative_flux_2d") (@Herbert2010; @Zakharov1992, Section 2.2.1).

#animation("plane_rotation", placement:none, width:98%, caption:[The surface changes as two Fourier coefficients rotate at different rates. Their radii stay at 0.5 and 0.3. Each cell is one sample, with wine at −1.6 and navy at 1.6. (Animated on the online tutorial page.)]) <fig-plane_rotation>

#example("tut_spatial2d-4")

#drawing("tut_spatial2d", placement:none, width:98%, caption:[The left panel compares four frequency slopes. A real snapshot gives two opposite peaks for a single beam. Its 45-degree axis falls on a bin edge, so the peaks appear at the bin centres of 50 and 230 degrees.]) <fig-tut_spatial2d>

The two-dimensional space–time spectrum recovers the dominant mode `(k = 2.0, ω = 1.96)`, and the radial flux closes exactly to zero (`[0.0, -4.0, 6.0, 0.0]`). See @spatial2d-spectra and @spatial2d-benchmarks.

*Locate the weak-turbulence breakdown scale.* Evaluate #name("nonlinearity_ratio") across gravity and capillary wavenumbers at fixed flux $P = 10^(-2)$ following @Biven2003, @Newell2011, and @Falcon2022, Section 5.1.

#example("tut_spatial2d-5")

Gravity nonlinearity grows toward short waves (`grav_kbr = 211.3` rad/m), whereas capillary nonlinearity grows toward long waves (`cap_kbr = 637.6` rad/m). Always check Parseval conservation on #name("isotropic_spectrum"), inspect `R2` (or `R1` on complex fields) before assuming isotropy, verify that #name("cumulative_flux_2d") closes to zero, and compare slopes only inside the weak-nonlinearity window `ratio < 1`.

#pagebreak(weak:true)
== Random phases, multifractality and wavelet bursts <tutorial-rpa>

*Verify circular Gaussian mode statistics under random phases.* Draw four thousand independent samples of a circular Gaussian Fourier mode and apply #name("mode_amplitude_pdf"), #name("phase_uniformity"), and #name("mode_cumulants"), following @Nazarenko2011, Chapter 11, @Lilliefors1969, @Rayleigh1880, and @Kuiper1960.

#example("tut_rpa-1")

The normalised second intensity moment `gauss_m2 = 1.004` sits near one, the fourth circular cumulant `gauss_c4 = 0.004` sits near zero, and both Lilliefors (`p_ks = 0.73`) and Kuiper (`p_kuiper = 0.432`) tests accept the benchmark.

*Separate heavy-tailed amplitude intermittency from phase coherence.* Uniform random phases do not imply exponential mode intensities (@Choi2005d, Section 2.1; @Eyink2012; @Tanaka2013). Multiply independent uniform phases by lognormal amplitudes and rerun all three diagnostics.

#example("tut_rpa-2")

#drawing("phase_sectors", placement:none, width:98%, caption:[The dotted line gives equal weight to each of 24 phase sectors. Both random ensembles spread around the circle. The two opposite phases tested next cancel exactly while occupying just two sectors.]) <fig-phase_sectors>

The phase distribution stays completely uniform (`heavy_p_kuiper = 0.33`), yet the second intensity moment jumps to `3.009`, the fourth cumulant rises to `2.009`, and the Lilliefors exponential check rejects Gaussianity (`heavy_p_ks = 0.01`).

*Catch bimodal phase locking that fools the Rayleigh test.* Alternating opposite phases $+i$ and $-i$ have zero mean vector, so #name("phase_uniformity") returns Rayleigh's $R = 0$ and `p_rayleigh = 1.0` even though all phases sit on two opposite points. Checking Kuiper's rotation-invariant statistic exposes the locking (`p_kuiper = 3.92e-86`), while #name("mode_cumulants") reports the sub-Gaussian constant-amplitude cumulant $c_4 = -0.5$.

#example("tut_rpa-3")

*Measure extended self-similarity and multifractal singularity width.* Contrast a monofractal sequence $ζ(p) = p H$ against a concave lognormal law $ζ(p) = p H - (μ\/2) p(p - 1)$ with #name("multifractal_spectrum") (@Frisch1995, Eq. (8.47); @Kantelhardt2002), and check relative scaling on a fractional Brownian path with #name("extended_self_similarity") (@Benzi1993).

#example("tut_rpa-4")

#drawing("tut_rpa",width:96%,placement:none,caption:[Empirical mode intensity survival separates circular Gaussian modes from heavy-tailed modes on the left, while the local Morlet wavelet intermittency profile $"LIM"(s_0, t)$ at scale $s_0 = 48/π$ (carrier $ω_0 = 6$) on the right pinpoints the wave burst at time 300.]) <fig-tut_rpa>

The monofractal spectrum collapses to width $0.0$, the concave sequence opens to width $0.3$, and extended self-similarity recovers $ζ(4)\/ζ(2) = 1.994$ with departure $-0.006$. See @rpa-modes and @rpa-multifractal.

*Locate a localised wave burst in time with Morlet wavelets.* Compare a steady tone against the same tone modulated by a localised Gaussian packet centred at $t = 300$ using #name("wavelet_intermittency") (@Farge1992, Eq. (59)).

#example("tut_rpa-5")

#animation("packet_scan", placement:none, width:98%, caption:[The band extends one wavelet scale on either side of the centre. Local power reaches 13.6 times its mean at time 300, just as the carrier crosses zero. The dotted line marks the mean. (Animated on the online tutorial page.)]) <fig-packet_scan>

The steady tone gives flatness $1.0$, whereas the localised packet lifts flatness to `8.21` and peaks with `max_lim = 13.6` at `peak_t = 300.0`. Always pair #name("mode_amplitude_pdf") with both Rayleigh and Kuiper phase checks, inspect concavity before reading a multifractal width, and inspect `peak_times` to distinguish genuine packets from record edges.

#pagebreak(weak:true)
== Free decay, cascade fronts and wave clustering <tutorial-nonstationary>

*Separate algebraic nonlinear decay from viscous exponential damping.* Compare a shifted weak-turbulence power decay $8(t + 2)^(-1.2)$ against a viscous exponential decay $8 exp(-0.24 t)$ using #name("decay_exponent"), following @Deike2012, @Bedard2013, @Deike2015, Fig. 13, and @Falcon2022, Section 7.2.

#example("tut_nonstationary-1")

#drawing("decay_laws", placement:none, width:98%, caption:[Divide each energy by its first value. Only the exponential gives a straight line on the logarithmic energy scale. The power law flattens as the decay slows.]) <fig-decay_laws>

Corrected AIC selects `:power_law` on the algebraic decay while recovering $α = 1.2$ and virtual origin $t_0 = 2.0$, and selects `:exponential` on the viscous decay with exact amplitude damping rate $γ = 0.12$.

*Track an advancing cascade front and test self-similar collapse.* Construct $S(k, t) = t^(-0.75) exp(-(k t^(-0.5))^2)$ and apply #name("cascade_front") alongside #name("self_similar_collapse"), following @Connaughton2003a and @Nazarenko2011, Section 9.2.3 and Eq. (9.39).

#example("tut_nonstationary-2")

#animation("decay_front", placement:none, width:98%, caption:[The square marks the point where the spectrum falls to the current peak divided by e. As the peak falls, the front advances from wavenumber 1 to about 2.83. The plot shows wavenumbers below six. (Animated on the online tutorial page.)]) <fig-decay_front>

All three front definitions recover the $t^(0.5)$ propagation (`0.5`, `0.491`, `0.5`) and #name("self_similar_collapse") returns `(a, b) = (-0.75, -0.5)` with normalised mismatch $1.0 times 10^(-20)$.

*Catch finite-sample burstiness bias and measure counting overdispersion.* Compare periodic, Poisson, and short clustered twenty-four-interval trains using #name("burstiness") (@Goh2008; @Kim2016, Eq. (22)) and #name("fano_factor") (@Fano1947).

#example("tut_nonstationary-3")

Periodic arrivals yield $B = B_n = -1$ and $F = 0$, Poisson arrivals remain near $B approx 0$ and $F approx 1$, and on the short clustered train the finite-sample correction lifts raw $B = 0.33$ up to $B_n = 0.476$ while the Fano factor climbs to `3.59`.

*Extract Hilbert envelopes and wave groupiness factors.* Compare a periodic monochromatic cosine against a slowly modulated wave group with #name("hilbert_envelope") (@Marple1999; @Percival2020a, p. 562) and #name("groupiness_factor") (@Funke1980; @Goda2000, pp. 239 and 270).

#example("tut_nonstationary-4")

#drawing("tut_nonstationary",width:96%,placement:none,caption:[Four evolving spectra collapse onto the single Gaussian master curve on the left. On the right, the Hilbert envelope traces the slow modulation of the wave group cleanly.]) <fig-tut_nonstationary>

The discrete analytic signal recovers exact constant envelope `2.0`, carrier frequency `3.927` rad/s, and `gf_pure = 0.0` on the monochromatic wave, while the modulated wave group yields `gf_group = 0.807` and `run_s = 10.24` s. See @nonstat-decay and @nonstat-groups.

*Test rescaled waiting-time collapse across multiple wave thresholds.* Draw a narrowband Gaussian sea with #name("gaussian_signal") and test whether declustered waiting times at levels $1.0$, $1.4$, and $1.8$ collapse when scaled by their respective means using #name("rescaled_waits") (@Corral2004; @Bunde2005).

#example("tut_nonstationary-5")

#drawing("return_curves", placement:none, width:98%, caption:[The left panel shows the first 240 seconds of waiting time. The right panel shows four mean waits at each level. The ochre segment marks the largest remaining gap, 0.156. All three samples come from one record.]) <fig-return_curves>

Mean waiting times lengthen from `45.1` to `73.5` while the maximum pairwise Kolmogorov--Smirnov distance across rescaled distributions stays low (`0.156`). Test `virtual_origin = true` before declaring viscous decay, prefer `B_n` on short event records, and pair #name("groupiness_factor") with #name("rescaled_waits") to link continuous wave modulation to extreme-event clustering. See @nonstat-clustering.

#pagebreak(weak:true)
== Phase singularities, crest conservation and protected zeros <tutorial-singularities>

*Predict three-wave singularities and saddle pass height by hand.* Build the canonical three-wave torus $ψ(x, t) = 1 + 0.8 e^(i x) + 0.6 e^(i t)$ and test both strict and violated triangle inequalities with #name("phase_singularities"), #name("charged_persistence"), and #name("protected_zeros"), following @Nye1974 (pp. 170--175, Eq. (39)) and @Wang2013i (Sections 2--3).

#example("tut_singularities-1")

The detector locates two opposite-charge zeros, recovers exact pass height `0.4` and protected counts `[2, 2, 0]`, and confirms zero singularities when the dominant amplitude rises to $1.5$.

*Lift a real wave, verify crest conservation and track vortex annihilation.* Lift a real dispersive space--time record with #name("analytic_field") (@Marple1999; @Percival2020a, p. 562), verify exact step-by-step crest balance between #name("winding_number") and triangulated #name("phase_singularities"), and track a two-dimensional vortex--antivortex pair through annihilation and re-nucleation with #name("track_singularities") (@Freund1994a, p. 5165; @Berry2000, p. 2061).

#example("tut_singularities-2")

#animation("vortex_tracks", placement:none, width:98%, caption:[The two opposite-charge singularities approach, annihilate into a vortex-free saddle, and re-nucleate over one periodic cycle while net topological charge stays zero on every frame. (Animated on the online tutorial page.)]) <fig-vortex_tracks>

Spatial Hilbert lifting reproduces the real wave identically, every time step satisfies exact crest conservation, and the periodic trajectory records one annihilation and one creation event.

*Catch sub-cell dipoles missed by plaquettes and test modulation invariance.* Contrast `:plaquette` against `:bilinear` on a single coarse cell containing an exact opposite-charge dipole, and confirm exact invariance of `:triangulation` zeros under strictly positive amplitude modulation.

#example("tut_singularities-3")

The plaquette method returns `0` hits on the dipole cell whereas `:bilinear` resolves both opposite-charge roots, and smooth positive modulation preserves every triangulated singularity identically.

*Measure charged persistence and verify the Lipschitz stability envelope.* Perturb a normalised Gaussian wave field by $norm(g - f)_∞ lt.eq.slant 0.08$ and verify the Lipschitz sandwich $R_f (Q + δ) lt.eq.slant R_g (Q) lt.eq.slant R_f (Q - δ)$ and ordered cost bound $abs(b_j (f) - b_j (g)) lt.eq.slant δ$ using #name("protected_zeros") (@Edelsbrunner2010; @Wang2013i).

#example("tut_singularities-4")

#drawing("tut_singularities", placement:none, width:98%, caption:[The left panel shows the three-wave modulus with its opposite-charge zeros and saddle pass contour at 0.4, while the right panel confirms that the perturbed protection curve lies inside the shifted Lipschitz envelope across all budgets.]) <fig-tut_singularities>

The perturbed protection curve stays strictly inside the shifted bounds at every level, with maximum ordered cost shift `0.0224` well below $δ = 0.08$. See @sing-detection and @sing-protection.

*Evaluate exact Gaussian winding variance on a circle and a temporal probe.* Compute spatial circle winding statistics alongside a Gaussian temporal probe and its corrected short-time constant $3/2$ with #name("winding_statistics"), following @Buckley2017 (Theorems 1--4 and Proposition 4.1, pp. 585--588 and 598--599).

#example("tut_singularities-5")

#drawing("winding_steps", placement:none, width:98%, caption:[Space--time crest winding steps balance signed phase singularities on the left, while the exact Gaussian probe variance approaches its linear asymptotic slope on the right.]) <fig-winding_steps>

The circle variance matches `0.85736`, the lattice spectrum reports `multiplicity = 3`, the probe variance at $T = 4$ matches `8.4382`, and the short-time constant equals `1.5`. Lift real records along periodic axes with #name("analytic_field"), choose `:bilinear` for tight cell pairs, use `:triangulation` to match #name("winding_number") and #name("charged_persistence"), and report #name("protected_zeros") whenever measurement noise is present. See @sing-winding.

#pagebreak(weak:true)
== Wave-zero density, charge screening and fourth-order topology <tutorial-zeros>

*Separate dispersion curvature from broadening and check ultraviolet cutoffs.* Evaluate #name("zero_density_gaussian") (@Berry1978, pp. 28 and 34; @Azais2008, Theorem 6.2) on a broadened triad and compare cutoff scaling laws across deep-water, inverse-cascade, convergent, and affine regimes with #name("zero_density_cutoff") (@Majda1997, Eq. (2.3)).

#example("tut_zeros-1")

The mixed triad attributes `4.1` per cent of its spectral area to dispersion curvature, the unidirectional deep-water $k^(-5/2)$ law recovers exponent `0.25` and constant `1.5`, the two-sided $k^(-1)$ law recovers `0.7071`, and the affine branch yields zero density.

*Measure topological charge screening against the exact Berry--Dennis law.* Confirm exact agreement between isotropic and general four-by-four anisotropic charge correlations in #name("gaussian_charge_correlation") (@Berry2000, Eqs. (2.23)--(2.24) and (4.47); @Dennis2003, Eqs. (4.7)--(4.9); @Foltin2003, Eq. (59); @Wilkinson2004, pp. 6764--6766), and average empirical #name("singularity_correlations") over twenty synthetic Gaussian tori.

#example("tut_zeros-2")

The anisotropic and isotropic formulas match to $3.0 times 10^(-16)$, the empirical screening integral at radius $4$ (`-0.1605`) approaches $-1/(2 π) approx -0.1592$, and `92.5` per cent of nearest neighbours carry opposite charge.

*Catch the unguarded time-join trap and the radial flatness trap.* Compare wrapped versus guarded #name("zero_density_gaussian") on a time-sliced wave, and apply the zero-preserving radial map $ψ_"rad" = (1 + h abs(G)^2) G$ to expose the fourth-order cancellation inside #name("fourth_order_topology") (@Matsubara2003; @Matsubara2010; @Pogosyan2009; @Gay2012).

#example("tut_zeros-3")

Periodic wrapping across the open time slice inflates density from `0.1642` to `0.224` whereas `guard = 4` restores `0.166`. On the radially sharpened field, flatness climbs by `+0.417` and the naive intensity term rises by `+0.209`, yet the full four-term ratio moves by only `-0.032`.

*Diagnose slow-spectrum modulation and the local-exceeds-global reversal.* Compare a homogeneous field against a two-patch sea placing an energetic narrowband patch beside a quiet broadband patch using #name("local_spectral_decomposition") (@Horn2012, Theorem 7.8.21, p. 510).

#example("tut_zeros-4")

#drawing("local_decomp", placement:none, width:98%, caption:[The three-term Minkowski decomposition on the left shows negative power--bandwidth covariance reversing the density ratio above one on the two-patch field, while the right panel displays the four cumulant terms cancelling the radial flatness trap.]) <fig-local_decomp>

The homogeneous field stays below one (`0.9771`), whereas negative power--bandwidth covariance (`-0.0751`) lifts the two-patch ratio to `1.0732`. See @zeros-slow.

*Trace excursion Euler curves, fourth-order consistency and coherent offsets.* Sweep thresholds $Q in [0, 3.5]$ with #name("euler_characteristic_curve") (@Adler1981, Theorem 7.3.1; @Worsley1994, Corollary 3.6; @Adler2007, Theorem 15.10.1; @Fedele2012e), confirm exact $-e_4 (0) \/ ρ_G = "zero_ratio"$ in #name("fourth_order_topology"), and test noncentral-$χ^2$ coherent-offset suppression at $h = 1.2$ (@Taylor2006a, Lemma 5.1).

#example("tut_zeros-5")

#animation("excursion_sweep", placement:none, width:98%, caption:[Sweeping the amplitude threshold Q transforms dark zero holes near Q = 0 into connected ridges around Q = 1 and isolated extreme crests above Q = 2 while the marker traces the Euler characteristic curve below (and beside it on the online page).]) <fig-excursion_sweep>

#drawing("tut_zeros", placement:none, width:98%, caption:[Empirical topological charge screening matches the exact Berry--Dennis integral on the left, while the excursion Euler characteristic curve tracks the exact Gaussian and coherent-offset kinematic curves on the right.]) <fig-tut_zeros>

The Euler characteristic climbs from `-93.0` dark holes at $Q = 0.2$ to `+48.0` bright peaks, while adding a coherent offset $h = 1.2$ lifts the empirical $Q = 0.2$ Euler value to `-62.0` and suppresses the exact Gaussian zero density by $exp(-0.72) = 0.4868$. Always trim non-periodic boundaries with `guard`, inspect all four cumulants in #name("fourth_order_topology") before linking flatness to zero density, check #name("local_spectral_decomposition") on modulated fields, and pair #name("euler_characteristic_curve") with #name("singularity_correlations"). See @zeros-density, @zeros-screening, and @zeros-topology.
