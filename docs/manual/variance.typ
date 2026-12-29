// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Does the variance wander? <variance>

A burst of high waves raises the variance estimated in a short window. A longer window reduces the scatter of that estimate, but may average the burst away. How long should the window be? How long does the burst last? These questions have different answers even in a simple synthetic sea.

#example("variance")

Read the four times in seconds. The signal decorrelates first. The window chosen for measuring local variance is shorter than the inferred decay time of log scale. Both fall below the imposed 100-second block duration. The second line estimates the variance of the log scale in two ways. Its prescribed value is $0.5^2$. The last line gives the window width in samples and the preferred law for the reciprocal variance, called the precision. Correlations affect all these estimates. In particular, the independent-sample errors of the mixture fit would be misleading here.

== Two clocks in a single trace <var-memory>

For $n$ equally spaced observations write $z_j=x_j-macron(x)$. At lag $k$ the function #name("correlation_time") divides the average of $z_j z_(j+k)$ over the $n-k$ available pairs by the mean square at zero lag, following the sample autocovariance and correlation-width definitions of @Percival2020a, pp. 72–73 and 166. It interpolates the first crossing of $1/e$ logarithmically between positive values and linearly otherwise. The integral uses trapezoids up to the first zero with a final triangle. A crossing outside the chosen lag range gives `nothing`. For a wave train the first crossing can measure a fraction of one period.

To measure slower changes, suppose $x(t)=m+σ(t)g(t)$ with fixed median $m$, a stationary centred Gaussian process $g$ of unit variance, and an independent stationary positive process $σ$ with square-integrable logarithm. Write $Y=ln abs(x-m)$ in fixed units. At two times separated by $τ$, let $s(τ)$ denote the mean product of the signs of $x-m$. Primes refer to the later time.

#block(breakable:false)[
#theorem[The covariance of the log scale is
$ "Cov"(ln σ, ln σ')="Cov"(Y,Y')-π^2/8 s(τ)^2. $ <eq-var-arcsine>
] <var-arcsine>
]

#proof[
Independence splits the observed covariance into the desired term and the covariance of the two Gaussian log magnitudes. Represent the Gaussian pair as $R cos θ$ and $R cos(θ-φ)$ with $cos φ=ρ$ their correlation, $0 lt.eq.slant φ lt.eq.slant π$. These are projections of a standard normal point in the plane. Its uniform angle is independent of its radius. Opposite signs occupy arcs of total length $2φ$, so $s=1-2φ/π$.

The variance of $ln R$ cancels if we subtract the value at $φ=π/2$, where the projections are independent. To compute the angular part, take the real part of the Taylor series of $ln(1+r exp(2i θ))$ for $0<r<1$ and let $r$ approach one. The coefficients are square summable. The series converges in mean square and its pointwise limit away from the zeros identifies that limit as
$ ln abs(2 cos θ)=sum_(j=1)^∞ (-1)^(j-1) cos(2j θ)/j. $
Orthogonality gives angular covariance $sum_(j=1)^∞ cos(2j φ)/(2j^2)$. Integrating the cosine coefficients of $t^2-t+1/6$ twice by parts on $[0,1]$ gives $1/(π^2 j^2)$, with zero mean and vanishing sine coefficients. The series converges absolutely. Substitution of $t=φ/π$ gives angular covariance $φ^2/2-π φ/2+π^2/12$. Subtract its value at $π/2$ to obtain $(φ-π/2)^2/2=π^2 s^2/8$. This proves the identity, including the endpoints.
]

The function #name("variance_memory") replaces the median by the sample median. At positive lags it assigns zero sign to ties. At zero lag the correction is exactly $π^2/8$ because a carrier equals itself. For ties the logarithm uses the smallest nonzero distance. Short records and heavy rounding can bias the result. The field `spread` estimates the covariance at zero. Sampling noise can make it negative. For a positive estimate the code seeks the first fall to `spread/e` after averaging lags from $0.8τ$ to $1.25τ$, clipped to the observed range. It returns the unsmoothed covariance too.

Suppose the scale is redrawn independently every $L$ samples with a uniformly random initial offset. Two samples $k$ steps apart belong to the same block with probability $max(1-k/L,0)$. Only those pairs contribute to the covariance. Thus the population decay to $1/e$ occurs at $(1-1/e)L$ samples. This conversion is specific to the block model.

== A mixture seen without the clock <var-mixture>

Shuffle the observations. We can still ask how broadly the local scale varies, although we have lost its duration. Write $u=σ_0 exp(λ Z) ξ$ for independent standard normals $Z,ξ$. The model of @Castaing1990, pp. 184–185, Eqs. (3.1)–(3.4), uses a Gaussian conditional density of standard deviation $σ$ with $ln σ$ Gaussian. In Eq. (3.2) the log variance parameter is $λ^2$ and $σ_0$ is the median scale.

Completing the square gives $E[exp(t Z)]=exp(t^2/2)$. Multiplication by the normal moments derived in @trial yields
$ E[u^(2j)]=(2j-1)!! σ_0^(2j) exp(2j^2 λ^2), quad
  (E[u^4])/(E[u^2]^2)=3 exp(4λ^2). $
Thus one can estimate $λ^2$ from flatness. The fourth moment is sensitive to a few large values. The function #name("lognormal_mixture") instead fits counts in bins of $ln abs(u)$ of width $0.05$ after removing the median and scaling by the root mean square. The first bin includes zeros. Its upper edge in magnitude is the largest of the first percentile rounded up to a sample, half the smallest positive magnitude and one millionth of the upper median. At least two cells must be occupied. A sample with more than half its values at the median is rejected.

*The likelihood derivatives.* Put $μ=ln σ_0$ in scaled units and $θ=λ^2$. The probability below a log threshold $t$ is
$ F(t)=E[G(t-μ-sqrt(θ) Z)], quad G(w)="erf"(exp(w)/sqrt(2)). $
This follows by conditioning on the scale. The normal kernel $K$ of mean $μ$ and variance $θ$ obeys $∂_θ K=(∂_μ^2 K)/2$, since both derivatives give $K((y-μ)^2/θ^2-1/θ)/2$. Its derivatives are dominated by integrable Gaussian tails locally for $θ>0$. Thus $F$ obeys the same identity. For $b=exp(w)$ we have $G'=sqrt(2/π)b exp(-b^2/2)$ and $G''=G'(1-b^2)$. These bounded derivatives give the right limit at zero.

Subtract successive values of $F$ to get probabilities $P_i$. For counts $n_i$, differentiation gives score $sum_i n_i nabla P_i/P_i$ and expected negative curvature $n sum_i (nabla P_i)(nabla P_i)^T/P_i$ because the probabilities, including the last tail, sum to one. The fit solves this linear system for an update, constrains $θ gt.eq.slant 0$ and shortens the step if necessary. It integrates over $-8 lt.eq.slant Z lt.eq.slant 8$ in double precision. The reported error comes from the inverse information.

The Gaussian comparison also fits its scale to these cells. To bracket the optimum, differentiate the normal density with respect to $ln σ$. Its logarithmic derivative at $u$ is $u^2/σ^2-1$. Integrating over each cell and dividing by its probability therefore gives the conditional mean of this quantity. At a root the resulting average of conditional second moments equals $σ^2$. The root mean squares of the occupied lower and upper edges, weighted by the counts, bracket $σ$.

With independent observations and regular nuisance parameters the one-sided boundary gives the half-tail approximation of @Self1987, p. 608, Case 5, derived in @comparison. The bin edges and centring are estimated too, so check calibration. In independent Gaussian samples of 300, 3,000 and 30,000 the rejection fractions at five per cent were 0.036, 0.052 and 0.050. For $λ^2$ from $0.1$ to $1.5$ the likelihood had the least root mean square error among the three estimators compared (likelihood, flatness, and variance of the logarithms). A mixture fit alone cannot establish memory. The observations here are the modulated signal itself. For a model of increments pass differences instead.

== Choosing a window by the crossing of three <var-kurtosis>

In each window of $w$ samples divide the fourth central moment by the square of the second, using averages in both. The function #name("local_kurtosis") averages these ratios over every sliding window with nonzero variance. The first upward crossing of three, interpolated linearly between the supplied widths and converted to time, gives #name("variance_time"). Without a crossing the result is `nothing`. This time-scale diagnostic builds on the superstatistical framework of @Beck2003, p. 269, Eq. (1), and is formulated by @Beck2005, p. 056133-3, Eqs. (8)–(9), with the averaging correction in @Beck2006, and by @VanderStraeten2009, p. 036108-2, Eqs. (6)–(9). The latter uses separate slices and a zero mean, and cautions on pp. 2–5 that a crossing of three alone does not prove wandering variance because finite samples of constant-variance noise can still fluctuate across three by chance.

*Why short windows fall below three.* For independent Gaussian values, subtracting the mean leaves an isotropic normal in the hyperplane perpendicular to the constant vector. Its dimension is $d=w-1$. A random direction there has fourth moment $3/(d(d+2))$ along a unit axis. Indeed the Gaussian coordinate has fourth moment three, independent radius and direction, and the fourth moment of the radius is $d(d+2)$ by expanding the square of the sum of squares. Each projected coordinate axis has squared length $1-1/w$. Multiplying by the $w$ coordinates and by $w$ for the ratio gives
$ E[κ(w)]=3(w-1)/(w+1). $

For a Gaussian carrier with absolutely summable correlations $ρ_k$, write $m_2=sum_(k=-∞)^∞ ρ_k^2$. The leading deficit becomes $6m_2/w$. To see this let $A,B$ be the second and fourth central moments in the window. For the uncentred moments the identities $"Cov"(g_i^2,g_j^2)=2ρ_(i-j)^2$ and $"Cov"(g_i^2,g_j^4)=12ρ_(i-j)^2$ follow by conditioning one normal on the other. Summing over pairs gives variance $2m_2/w$ for $A$ and covariance $12m_2/w$ for $A,B$ to first order.

Centring changes each moment by a term of root mean square order $1/w$. Indeed the sample means of the first and third powers have fourth norms of order $1/sqrt(w)$ by Gaussian pairing and summability. If $c=sum_k ρ_k$, the sample mean has variance $c/w+o(1/w)$. The mean residual variance is then $1-c/w+o(1/w)$ and each residual variance differs from one by $O(1/w)$. Each fourth moment is three times the squared residual variance, so $E[B]=3-6c/w+o(1/w)$. Expanding $B/A^2$ about $(1,3)$ cancels the terms in $c$ and gives $3+(9·2-2·12)m_2/w+o(1/w)$. For the remainder, centred averages of the Gaussian powers have even moments of order $2j$ bounded by $O(w^(-j))$. In a pairing every connected group has at least two sites and summing along a spanning tree costs at most a constant times $w$ per group. Thus the cubic remainder near one is negligible. Outside $abs(A-1)<1/2$ the sixth moment bound and $κ lt.eq.slant w$ suffice.

*Why long windows rise.* In the independent block model let $V$ be the variance of the log variance. For $w$ small compared with $L$ a fraction about $w/L$ of windows crosses a jump. If the two variances have ratio $r=exp(ℓ)$ and the second occupies fraction $t$, replacing sample moments by their population values gives excess
$ 3 ((1-t+t r^2)/(1-t+t r)^2-1). $
Integrating over $0<t<1$ by the substitution $z=1-t+t r$ yields $3(ℓ(r+1)/(r-1)-2)$. Its small-jump expansion begins with $ℓ^2/2$. Independent blocks give $E[ℓ^2]=2V$, so the mean excess is about $V w/L$ for weak jumps.

Balancing this excess with the deficit predicts $w_("opt") = sqrt(6 m_2 L/V)$. The same width minimises the leading mean squared error of the log variance. The derivative of the logarithm gives sampling variance $2m_2/w$. Fitting one log level across a jump adds $t(1-t)ℓ^2$ to first order in squared contrast. Averaging over $t$ and multiplying by the crossing fraction gives $V w/(3L)$. Differentiating their sum gives $w_("opt")$. This argument requires many effective samples per window, weak contrasts and $w_("opt") ≪ L$.

#drawing("variance",width:98%,placement:none,caption:[Each symbol is a mean over twelve synthetic records of 262,144 samples. Bars show one standard deviation. Each time is divided by the imposed block length $L$. The inferred length divides the measured memory by $1-1/e$ first. The parameter $V$ is the variance of log variance. The carrier has lag-one correlation zero or 0.9. For $L=100$ and $V=0.2$ on the right, even the best width is very uncertain.]) <fig-variance>

In seven of eight cases the average crossing width is within a third of the average best width. The eighth violates the separation of scales. Inferred block durations from the memory agree with $L$ to within five per cent in the averages. The bars show the scatter that a single record can hide.

== The distribution of precision <var-precisions>

The precision $β$ is the reciprocal of a local variance. The function #name("local_precisions") uses the divisor $w$ and reports infinity for a constant window. To interpret the spread, consider independent Gaussian observations of variance $σ^2$. In the residual subspace above the squared length divided by $σ^2$ is a sum of $w-1$ independent squared standard normals. Thus $w/(β σ^2)$ has a chi-square law with $w-1$ degrees of freedom. Its reciprocal already fluctuates in a perfectly steady sea.

The function #name("fit_precisions") compares a gamma law for $β$, a gamma law for $1/β$ and a normal law for $ln β$, corresponding to the three superstatistical universality classes introduced by @Beck2003, pp. 269–271, Eqs. (11)–(13), and estimated from time series by @Beck2005. Supply finite positive values. For either gamma variable $z$ put $a$ for shape and $r$ for rate. The log density is
$ a ln r-ln Γ(a)+(a-1)ln z-r z. $
For $z=1/β$ add $-2 ln β$ for the change of variable. Differentiation first in $r$ then in $a$ gives $r=a/macron(z)$ and
$ ln a-ψ(a) = ln macron(z) - macron(ln z), quad ψ(a)=(ln Γ(a))'. $
The left side decreases to zero because $ψ'(a)=sum_(j=0)^∞ (a+j)^(-2)>integral_0^∞ (a+x)^(-2) dif x=1/a$. It diverges at zero by the gamma recurrence. Distinct data make the right side positive by strict concavity. Bisection therefore gives a unique shape.

For the direct law the reported $k=2a$ and $β_0=a/r$. For the reciprocal law $k=2(a-1)$ and $β_0=r/(a-1)$ when $a>1$, by integrating the inverse moment. Otherwise the mean is infinite. The field `inverse_chi_square.rate` still gives the rate $r$ of the reciprocal law, for every $k>-2$. In the steady Gaussian example $k=w-3$. Counting smaller values of $k$ as intermittency without accounting for carrier correlation can be misleading.

For $n$ independent windows the information in $(a,r)$ is $n$ times the matrix with diagonal $ψ'(a),a/r^2$ and off-diagonal $-1/r$, by differentiating again. Invert it and apply the gradients of $k$ and $β_0$ to obtain their variances. For a lognormal law, completing the square fits the mean and variance of $ln β$ by the sample mean and mean squared deviation. The median is the exponential of that mean. Normal curvature gives standard errors $s/sqrt(n)$ for the log median and $s/sqrt(2n)$ for the log standard deviation parameter $s$ itself. The fit compares log likelihoods and reports the maximum distribution gap derived in @goodness. Dependence between windows compromises the nominal errors.

#notation(key:"variance")
