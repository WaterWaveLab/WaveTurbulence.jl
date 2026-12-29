// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= What is the slope? <slopes>

A steep spectrum can look almost straight on logarithmic axes. Should we fit that line by eye, by least squares, or by taking the statistics of each spectral estimate into account? We can test the last two choices on a synthetic sea whose high-frequency slope approaches the Kolmogorov exponent $-5/3$ discussed in @Frisch1995, pp. 58–59.

#example("slopes")

The first two lines give the fitted exponent, its standard error, the residual scatter and the number of points. The frequency band runs from $0.5$ to $5.5$ radians per second. The final check uses an exact power law across 32 orders of magnitude in density. Adding even a tiny constant before taking logarithms could flatten its tail.

== Fit the mean or the logarithm? <slopes-estimators>

The function #name("power_law") keeps $n gt.eq.slant 3$ points with $x_i>0$ in the chosen closed interval. Use fixed units. Put $c=macron(ln x)$, $ℓ_i=ln x_i-c$ and $D=sum_i ℓ_i^2>0$. Write the mean as $μ_i=A x_i^b=exp(a+b ℓ_i)$, so $A=exp(a-b c)$.

Suppose $y_i=μ_i X_i/ν$, where the $X_i$ are independent chi-square variables with $ν$ degrees of freedom. The density as a function of $y$ is proportional to $y^(ν\/2-1) μ^(-ν\/2) exp(-ν y\/(2μ))$ by a change of scale. The part of the negative log likelihood that depends on $a,b$, divided by $ν/2$, is
$ J(a,b)=sum_i (a+b ℓ_i+y_i exp(-a-b ℓ_i)). $
The common $ν$ drops out of the fit. This objective extends continuously to zero observations even though the model gives them probability zero.

#theorem[For nonnegative ordinates the objective has a unique finite minimiser exactly when some positive ordinate lies on each side of $exp(c)$.]
#proof[
For a given $b$, differentiation in $a$ gives $exp(a)=sum_i y_i exp(-b ℓ_i)/n$ unless all ordinates vanish, in which case $J=n a$. In the remaining cases the minimum over $a$ is $n(a(b)+1)$. Its derivative vanishes when
$ sum_(ℓ_i>0) ℓ_i y_i exp(-b ℓ_i)
    =sum_(ℓ_i<0) abs(ℓ_i)y_i exp(-b ℓ_i). $
If only one sum is positive the profile is strictly monotone. If both vanish it is constant. Otherwise let $g(b)$ be the logarithm of the left sum minus the logarithm of the right sum. Its derivative is the negative of the difference of the two weighted means of $ℓ_i$, using the summands as weights. Hence
$ 0<d_"min" lt.eq.slant -g'(b) lt.eq.slant d_"max", $
where the bounds are the smallest and largest separations between contributing points on opposite sides in log coordinates. The function crosses zero once. The profile derivative changes from negative to positive there.
]

The root lies between $g(0)/d_"min"$ and $g(0)/d_"max"$ by the mean value theorem. The computation brackets it there and takes Newton steps safeguarded by bisection. In every sum it subtracts the largest log term before exponentiation and restores it after taking the logarithm. This keeps small signals meaningful without prescribing a noise floor.

*The straight line alternative.* With strictly positive $y_i$, least squares on the logarithms gives $hat(a)=macron(ln y)$ and $hat(b)=sum_i ℓ_i ln y_i/D$ by the two normal equations. Multiplying every ordinate by the same constant changes only the intercept. Random multipliers change its interpretation.

For $k=ν/2$ the moment of order $t>-k$ of $X_i/ν$ is $Γ(k+t)/(k^t Γ(k))$ by the gamma integral. Differentiate its logarithm twice at zero to obtain the mean $ψ(k)-ln k$ and variance $ψ'(k)$ of $ln(X_i/ν)$, where $ψ=(ln Γ)'$. Differentiation is allowed because all powers of the logarithm are integrable against the gamma density locally in $t$. Thus the logarithmic slope is unbiased with variance $ψ'(k)/D$. The intercept estimates the logarithm of a geometric mean. At $ν=2$ the fitted level at the centre approaches about $0.561$ of the arithmetic mean as the sample grows. See @Percival2020a, p. 409, Eq. (409b).

The score, the gradient of the log likelihood, is $k sum_i (y_i/μ_i-1)(1,ℓ_i)^T$. The residuals have mean zero and variance $1/k$, so the information matrix has diagonal $k n,k D$ and zero off the diagonal. Under the model, with no single point dominating the fit, linearising the score gives slope variance about $1/(k D)$. For $k=1$, $ψ'(1)=sum_(j=1)^∞ 1/j^2=π^2/6$. To see the last equality, integrate the cosine coefficients of $t^2-t+1/6$ twice by parts on $[0,1]$. They are $1/(π^2 j^2)$, with zero mean and no sine terms. The series converges absolutely, so evaluating at zero gives the sum. The ratio of standard deviations approaches $π/sqrt(6)$ in favour of the likelihood fit. For large $k$ the sum $ψ'(k)=sum_(j=0)^∞ (k+j)^(-2)$ lies between $1/k$ and $1/k+1/k^2$ by integral comparison. The advantage then diminishes.

== How precise is the slope? <slopes-error>

For the likelihood take $u_i=y_i/hat(μ)_i-1$. For the straight line take the residual in log coordinates. The fields `scatter` and `error` are
$ s=sqrt((sum_i u_i^2)/(n-2)), quad "error"=s/sqrt(q D). $
For independent points $q=1$. A temporal spectrum supplies the fraction $q$ derived in @spectra-variance. This adjustment is approximate. For a common chi-square law, likelihood scatter should be close to $sqrt(2/ν)$. Curvature or a narrow peak can raise it. Choose a band independently of the fitted slope to avoid selecting a favourable fluctuation.

#drawing("slopes",width:98%,placement:none,caption:[Each point uses 1,000 independent fits to $y_i=X_i/(2i^2)$ at $x_i=i$ with two degrees of freedom. Spread is the sample standard deviation of the fitted exponent. Coverage counts intervals of radius 1.96 estimated standard errors containing $-2$.]) <fig-slopes>

With 200 points and two degrees of freedom the observed spreads are $0.0747$ and $0.0950$. At twenty degrees they narrow to $0.0236$ and $0.0243$. At six points, two fitted parameters leave only four residual degrees of freedom. In the first experiment the nominal 95 per cent intervals then cover only $82.9$ and $87.1$ per cent of the trials.

== Before calling it a cascade <slopes-kz>

There are two separate questions. Which quantity has a power law? What maintains it? Taking first differences multiplies Fourier power by $abs(exp(i ω Δ t)-1)^2=4 sin^2 (ω Δ t/2)$, a shift of two in the low-frequency exponent. Likewise a change from wavenumber to frequency requires the Jacobian if the ordinate is a density. For a free mode of positive frequency its wave action is its quadratic energy divided by frequency. A slope for action per mode cannot be compared directly with a slope for elevation per unit frequency.

The stationary Kolmogorov–Zakharov spectra of @Zakharov1967, pp. 37 and 39, @Zakharov1992, pp. 86 and 95, and @Nazarenko2011, p. 140, describe a constant flux through scales. By contrast, an equilibrium range limited by sharp crests also yields power-law spectra without weak-turbulence flux, as shown by @Phillips1958, p. 426, for wind-generated gravity waves. To test a cascade interpretation, locate the source and sinks, check stationarity and compare the measured flux with the expected sign through the proposed range. We do this for a simple exchange in @cascades.

#notation(key:"slopes")
