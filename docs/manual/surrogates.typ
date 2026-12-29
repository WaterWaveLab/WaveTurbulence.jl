// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Can random phases explain the crests? <surrogates>

The waves on the cover share a spectrum. The missing information lies in the phases. When a second harmonic meets the crest of its parent it can lift the crest and flatten the trough. A change of phase breaks that alignment without changing the power of either wave.

== A test in forty records <trial>

Try a sea with angular frequencies near one. Use dimensionless amplitudes and times. The transformation $x = g + 0.1 g^2$ raises large positive values more than small ones. We therefore choose an upper-tail test of the third central moment divided by the cube of the standard deviation. The first comparison record is the lower trace in @fig-crests.

The test measures asymmetry. A nonlinear gauge response could produce the same result as the transformation in the example. No observation of skewness alone can distinguish that response from wave dynamics.

For a check by hand, let $g$ be a standard normal variable. Integration by parts against its density gives $E[g^(2j)] = (2j-1) E[g^(2j-2)]$ because the Gaussian tail kills the boundary term. Odd moments vanish by symmetry. For $x=g+a g^2$ the mean is $a$. Squaring $g+a(g^2-1)$ gives variance $1+2a^2$. Cubing and taking the mean gives $3a(3-1)+a^3 (15-9+3-1) = 6a+8a^3$. The predicted skewness at $a=0.1$ is about $0.590$. The sample need not hit it exactly.

== How a spectrum makes a sea <synthesis>

A gauge supplies $N$ equally spaced values, starting at zero. A gap changes the meaning of every frequency. Resolve gaps before passing a vector to the library. With step $Δ t$ define $Δ ω = 2π/(N Δ t)$ and $ω_j = j Δ ω$. Use the transform
$ X_j = sum_(l=0)^(N-1) x_l exp(-2π i j l / N), quad
  x_l = 1/N sum_(j=0)^(N-1) X_j exp(2π i j l / N). $ <transform-record>

The command #name("gaussian_signal") takes a nonnegative density $G$ per unit angular frequency and builds a stationary Gaussian sea by random-phase harmonic superposition, following the noise representation of @Rice1944, p. 328, Eqs. (2.8-1)–(2.8-2), the random moving-surface model of @Longuet-Higgins1957, pp. 325–327, Eq. (1.2.1), and the ocean-wave conventions in @Holthuijsen2007, pp. 34–35, Fig. 3.5. For each index $0 < j < N/2$ draw two independent standard normals $A_j,B_j$, independently across bins. Set
$ X_j = N/2 sqrt(G(ω_j) Δ ω) (A_j+i B_j), quad X_(N-j)=overline(X_j). $

The pair contributes $sqrt(G(ω_j) Δ ω) (A_j cos(ω_j t)-B_j sin(ω_j t))$ at time $t$. Its mean vanishes. Multiplying by the same term at $t+h$, taking expectations and using the cosine difference formula gives $G(ω_j) Δ ω cos(ω_j h)$. Independence makes cross terms vanish. We set $X_0=0$ so that every draw has zero average. For even $N$ the last frequency is its own reflection. Give it a single real coefficient $N sqrt(G(ω_(N/2)) Δ ω/2) A_(N/2)$, which contributes half a cell.

Thus the ensemble variance is the sum of the cell contributions at $h=0$. This is a quadrature on the resolved band. A finite record has a random sample variance. The synthesis repeats after $N Δ t$, whereas the last sample stands at $(N-1) Δ t$.

== Which features should survive? <nulls>

The comparison records are called surrogates. The distinction between a linear Gaussian process and a static transformation of it is set out by @Theiler1992, p. 81, Sections 2.2.3 and 2.2.4, and reviewed across Fourier-based null hypotheses by @Lancaster2018, pp. 10–17. Choose the constraint to match the question.

*Exchangeable samples.* A shuffle, `:shuffled`, permutes all the observations uniformly. The values remain unchanged. A large maximum survives every permutation, so it cannot test the order. The longest run above a level can.

*Random phases.* The default `:phases` multiplies the positive frequency coefficients by independent uniform turns. For a real record use opposite turns at opposite frequencies, keep the mean and choose a random sign at the even Nyquist bin. This conjugacy condition is essential in the construction of @Schreiber2000, p. 353, Eq. (8). To see what survives, substitute @transform-record into the circular covariance of the centred record. Summing the geometric series over the starting index makes the terms with unequal frequencies vanish. The result at lag $h$ in samples is
$ 1/N sum_(l=0)^(N-1) (x_l-macron(x))(x_((l+h) mod N)-macron(x))
  = 1/N^2 sum_(j=1)^(N-1) abs(X_j)^2 cos(2π j h/N). $

Only the moduli remain. Each Gaussian pair in @synthesis has a circularly symmetric density. Conditional on its radius its angle is uniform, and the conditional signs at Nyquist are fair. The observed record and all phase replacements therefore have the same conditional law and are independent under this periodic Gaussian hypothesis. After conditioning, a histogram need not look Gaussian. For instance, fixing the amplitude of a single sinusoid makes its values spend most time near the turning points.

*Distorted readings.* With `:adjusted`, give the ranks of the observations to a sorted Gaussian sample, breaking ties at random. Randomise the phases of that sample. Put the original sorted values in the resulting rank order. A monotone observation preserves ranks up to reversal, which motivates this construction. The last sorting can alter the spectrum.

The choice `:iterated` alternates two operations. Replace the Fourier moduli by the target moduli with the current phases, then restore the ranks as above. Stop when the order no longer changes or the requested iteration count is reached. The iteration of @Schreiber1996, second page, starts with a shuffle. Here the starting point is the adjusted record. Both variants end with the exact observed values and an approximate spectrum.

== What does a rank prove? <rank-test>

Let $M$ count the original and all replacements. Write $T_0$ for the chosen statistic of the original, and $T_j$ for the others. The upper and lower tail probabilities count equality against a discovery,
$ p_+ = (1 + sum_(j=1)^(M-1) bold(1)_(T_j gt.eq.slant T_0))/M, quad
  p_- = (1 + sum_(j=1)^(M-1) bold(1)_(T_j lt.eq.slant T_0))/M. $

The two-sided value is $min(1,2 min(p_+,p_-))$. The reported rank uses one plus the number strictly smaller than the observed value. With ties this is the first occupied position.

#proposition[
  Under exchangeability the chance that the chosen probability is at most $α$ is at most $α$ for $0 lt.eq.slant α lt.eq.slant 1$.
] <level-rank>
#proof[
  Break ties with independent uniform labels. Conditional on the unordered labelled sample, each of the $M$ positions belongs to the original with probability $1/M$. At most $floor(M α)$ positions give an upper-tail rejection. Restoring the ties can only increase the upper-tail count. The lower tail has the same bound by reversing the order. For two tails use the union bound with $α/2$ on each side.
]

For a test at five per cent the smallest useful numbers of replacements are therefore 19 and 39, respectively. See @Schreiber2000, p. 352, Section 3.3. A search over several levels, statistics or directions needs its own calibration. The adjusted and iterated constructions lack the conditional symmetry just proved for independent phases.

== Where to join the two ends <join-ends>

A cut from a longer record need not repeat smoothly. A jump at its join supplies spurious power at high frequencies. Scrambling phases spreads this power through the trace. The criterion in @Schreiber2000, pp. 357–358, Eqs. (16) and (17), compares the endpoint values and slopes, a boundary match also reviewed in @Lancaster2018, p. 10, Eq. (2). The first sample of the next copy is one step beyond the final sample. For a candidate interval $i,…,j$, put $b=x_j-x_(j-1)$ and extrapolate that step. The score of #name("matched_ends") is
$ ((x_j + b - x_i)^2 + (x_(i+1)-x_i-b)^2)/(sum_(l=i)^j (x_l-macron(x))^2). $
The mean here belongs to the candidate interval. The search keeps at least four samples and by default at least nine tenths of the record. It tries at most a thousand starting indices and all admissible ends for each start. Inspect the retained range. Selecting a cut from the same data can itself change the test level.

In forty synthetic records of 2,000 samples with about 80 samples per peak period, the median power ratio in the upper half of the frequency band fell from 15 to 1.01. The denominator was the prescribed band average. On a measured record that denominator is unknown. Compare the spectra before and after cutting to diagnose sensitivity. Comparing the endpoints directly gave 1.07.

An end correction has a price. A crest can disappear with the discarded observations. Compare the full and retained intervals, record the cut and check that it has not removed the event that motivated the measurement. For a short burst, the end effects may themselves be part of the physics.

*If the crest caught your eye first.* Suppose you chose the roughest minute of an hour, then compared its skewness with 39 random minutes. The selection favours an extreme observation. Instead specify how to select a minute, generate replacements of the whole hour and apply the same selection to each. For example, take the largest skewness over the same sixty one-minute windows in every record. The statistic is now the maximum over a search. If the selection itself was chosen after seeing the result, treat the rank as exploratory and use another hour for a planned test.

#pagebreak(weak:true)
== When a closer match misleads <false-alarms>

The next experiment concerns the iterated replacements, which also preserve the histogram. The opening test randomises phases alone. Here we use 600 records of each kind and 19 comparisons per record at a nominal two-sided level of ten per cent. Each record starts with 2,048 samples before the cut. Memory raises the absolute value of a Gaussian autoregression with coefficient 0.95 to power $3/2$, preserving its sign. Crests takes the exponential of half a scaled sea. Bound adds $0.15 g^2$ to a scaled sea $g$. Bursts takes the hyperbolic sine of a scaled broad spectrum signal. The quadratic map turns below $-1/0.3$, so that case also probes the limit of the monotone hypothesis.

#drawing("surrogates",width:97%,placement:none,caption:[Each curve represents one distortion of a linear record. Iteration preserves the observed values and reduces the relative Euclidean discrepancy of the Fourier moduli on the left. The right panel counts rejections by the fourth moment of the one-step differences divided by their mean square squared. The dotted line marks ten per cent. More iterations improve the spectrum and can worsen the test.]) <fig-surrogates>

At three iterations the four rejection rates on the right are $29.3$, $11.7$, $11.2$ and $13.3$ per cent in legend order. Their mean is about sixteen per cent, against fifteen at one iteration and about twenty-six at a hundred. Three iterations reduce the average spectral discrepancy by about two fifths from one iteration while keeping a similar average rejection rate. The Memory case remains poorly calibrated. The mean square of the finest differences alone rejects almost every record at this setting. Compare coarser increments and check the false alarm rate on a process that represents the experiment.

#notation(key:"surrogates")
