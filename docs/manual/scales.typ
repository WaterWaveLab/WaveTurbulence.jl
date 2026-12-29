// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= How rough is the path? <scales>

If the sampling interval doubles, how much larger is a typical change in elevation? The factor is $sqrt(2)$ for Brownian motion and can approach two for a smoother path. We measure this growth twice on the same record.

#example("scales")

For elevations `z` use `detrended_fluctuation(diff(z), widths)` on the increments and `structure_functions(z, lags)` on the path. Each of the first three pairs gives an estimate of $H=0.75$ and its standard error. The next four estimates use different moments of the same fluctuations. The last line gives the flatness at lag one. Its population value is three.

== A Gaussian path with known roughness <scales-fgn>

The scale of a path and its roughness play different roles. For fractional Brownian motion $B_H$ with $0<H<1$, the variance of a unit increment is $V_H$ in @Mandelbrot1968, equation (3.2). We take $B(t)=(B_H (t)-B_H (0))/sqrt(V_H)$. This centred Gaussian path has stationary increments with $E[(B(t)-B(s))^2]=abs(t-s)^(2H)$. Expanding the square gives
$ E[B(i)B(j)]=1/2 (i^(2H)+j^(2H)-abs(i-j)^(2H)), quad i,j gt.eq.slant 0. $
Put $a=2H$. Taking first differences in both arguments gives the covariance of the unit increments at lag $k$,
$ c_k=1/2 (abs(k+1)^a-2 abs(k)^a+abs(k-1)^a). $
At zero this is one. At positive lags concavity gives negative correlation for $H<1/2$ and convexity gives positive correlation for $H>1/2$. At $H=1/2$ the increments are independent.

For $k gt.eq.slant 8$ subtracting neighbouring powers can lose precision. Expand $(1±1/k)^a$ in the binomial series. The odd powers cancel and the code sums
$ c_k=k^a sum_(j=1)^∞ binom(a,2j) k^(-2j). $
For $k>1$ the ratio of consecutive terms after the first is bounded in magnitude by $1/k^2$. The leading term is $H(2H-1)k^(2H-2)$, so the positive tail is not summable for $H>1/2$.

*Simulating the increments.* The function #name("fractional_noise") uses the circulant construction in @DAVIES1987, pp. 95 and 100–101, and @Percival2020a, p. 601. For $n>1$ take the smallest power of two $h gt.eq.slant n-1$. Reflect $c_0,…,c_h$ around $h$ on a circle of length $2h$. The circular covariance agrees with the required one on the first $n$ sites. A single observation needs just one normal draw.

#theorem[The Fourier eigenvalues of this circle are nonnegative for every $0<H<1$.]
#proof[
Pairing opposite sites at $θ=π q/h$ gives the real eigenvalue
$ λ_q=c_0+2 sum_(k=1)^(h-1) c_k cos(k θ)+c_h cos(h θ). $
For $a<1$ the sum $2 sum_(k=1)^h abs(c_k)=1+h^a-(h+1)^a$ telescopes and is less than $c_0=1$. For $a=1$ every eigenvalue equals one.

For $1<a<2$, the sequence $c_k$ is positive, decreasing and convex. Indeed for $k>1$ its series is a positive sum of decreasing convex powers of $k$. The formula extends to $k=1$ by taking the limit from above using monotone convergence. At the origin $c_0>c_1$, and twice the first second difference is $7-4·2^a+3^a$. This decreases to zero at two since $3^a ln 3 < 4·2^a ln 2$, by $(3/2)^a lt.eq.slant 9/4$ and $3^9<2^16$.

Write $d_k=c_k-c_(k+1)$ for $0 lt.eq.slant k<h$ and set $d_h=0$. The sequence on $0 lt.eq.slant k lt.eq.slant h$ is a constant $c_h$ plus
$ sum_(j=1)^h (d_(j-1)-d_j) max(j-k,0), $
as is seen by taking first differences. Each triangular sequence reflected on the circle is the circular autocorrelation of $j$ consecutive ones, since the overlap at distance $k$ is $max(j-k,0)$. Its transform is the squared modulus of the transform of that indicator by expansion. All coefficients are nonnegative and the constant contributes only at zero.
]

For $0<q<h$ multiply $(U+i V)/sqrt(2)$ by $sqrt(2h λ_q)$ with fresh independent standard normals $U,V$. Use the conjugate at $2h-q$ and one real normal at each endpoint. The coefficients have diagonal covariance with entries $2h λ_q$ because $E[(U+i V)^2]=0$. Inverting the transform with divisor $2h$ gives a real Gaussian record with covariance $sum_q λ_q exp(i π q k\/h)/(2h)=c_k$. The proof concerns exact arithmetic. The computation clips negative roundoff before taking square roots.

== Moments of a change <scales-structure>

For a path $x$ define the empirical absolute moments and flatness by
$ S_p (ℓ)=1/(n-ℓ) sum_(i=1)^(n-ℓ) abs(x_(i+ℓ)-x_i)^p, quad
  K(ℓ)=(S_4 (ℓ))/(S_2 (ℓ)^2). $
For the role of these quantities in intermittency see @Frisch1995, pp. 58–59, 122 and 131–132, and the experimental study of gravity–capillary wave turbulence by @Falcon2007a, pp. 1–3, Figs. 3–4. Large orders give extra weight to rare jumps. A rise of flatness at small lags is worth investigating. Sampling and measurement errors can also produce it.

In our Gaussian example each difference has the law of $ℓ^H Z$ for a standard normal $Z$. Integrating over the positive half-line and substituting $u=z^2/2$ gives
$ E[S_p (ℓ)]=ℓ^(p H) 2^(p\/2) Γ((p+1)/2)/sqrt(π), quad p>-1. $
The moment exponent is $ζ_p=p H$ and the ratio of the fourth population moment to the squared second moment is three. A sample ratio need not have mean three. Avoid negative orders in the presence of exact zero increments.

For each order the function #name("structure_functions") fits $ln S_p$ against $ln ℓ$ with weights $1/ℓ$. A weighted regression of $v$ on $u$ with intercept has slope
$ (sum_i w_i (u_i-macron(u)_w)v_i)/(sum_i w_i (u_i-macron(u)_w)^2), quad
  macron(u)_w=(sum_i w_i u_i)/(sum_i w_i), $
by eliminating the intercept from the two normal equations. Long lags get less weight since their increments overlap over longer stretches. Only use lags with enough starting positions to populate each of the chosen parts and with positive moments.

== Detrending the running sum <scales-dfa>

For increments $x_i$ form $Y_i=sum_(j=1)^i (x_j-macron(x))$. For a path supply first differences. Fit a polynomial of degree $m gt.eq.slant 1$ to the profile in each window of $s gt.eq.slant m+3$ samples. Take all complete non-overlapping windows starting at the left and repeat from the right. If $s$ divides $n$ both partitions coincide. Average the squared residuals over all samples in all windows and take the square root to get $F_m (s)$. See @Peng1994, p. 1685, @Kantelhardt2001, pp. 442–447, and @Kantelhardt2002, pp. 88–90, Eqs. (3)–(5), for the method, the polynomial detrending order and the curvature seen at small widths.

Let $Q$ have orthonormal polynomial columns up to degree $m$ on the window. The matrix $R=I-Q Q^T$ removes their span. For fractional noise of unit variance put $M_s (H)=E[F_m (s)^2]$.

#theorem[The exact mean square at each width is
$ M_s (H)=-1/(2s) sum_(i,j=1)^s R_(i j) abs(i-j)^(2H). $]
#proof[
The starting level and the effect of subtracting the sample mean lie in the span of the constant and linear columns. The remaining profile has the path covariance above by stationarity of increments. Since $R^2=R=R^T$, the expected squared residual norm is the trace of $R$ times the covariance matrix. Every row and column sum of $R$ vanishes. Only the difference term survives. Linearity of expectation suffices even for overlapping windows.
]

For each positive lag, the sum over both corresponding diagonals of $R$ is minus twice the sum of autocorrelations of the columns of $Q$. Appending $s$ zeros prevents wraparound, so the squared Fourier moduli give these sums by the same autocorrelation argument as above. Subsequent trial exponents require only the lag powers.

*The white noise correction.* Readers using the default `:matched` fit can go straight to @scales-error after reading how the three fits are defined below. The following special case explains the small-window bend without simulating a reference record. Put $r=m+1$. Then
$ M_s (1/2)=r/(2(4r^2-1)) s (1-r^2/s^2). $ <scales-white>

#proof[
Index sites by $t=0,…,s-1$. Let $q_j$ be the degree $j$ orthonormal polynomial with positive leading coefficient $κ_j$. To compute that coefficient take the forward difference $Δ$ and form
$ P_j (t)=Δ^j [binom(t,j) binom(t-s,j)]. $
The product vanishes at $0,…,j-1$ and $s,…,s+j-1$. Moving the differences onto a test polynomial by shifting each finite sum therefore leaves no boundary terms. This gives orthogonality to degrees below $j$ and leading coefficient $(2j)!/(j!)^3$ by differencing the leading power. Moving the differences onto $P_j$ itself gives
$ sum_t P_j (t)^2=binom(2j,j) sum_(t=0)^(s-1) binom(t,j) binom(s-t+j-1,j)
    =binom(2j,j) binom(s+j,2j+1). $
The last sum counts choices of $2j+1$ sites among $s+j$ according to the middle site. Dividing the leading coefficient by the norm and taking ratios gives
$ A_j^2=(κ_(j-1)/(j κ_j))^2=(s^2-j^2)/(4(2j-1)(2j+1)), quad A_s=0. $

Write $C$ for the cumulative sum matrix. The coefficient of $q_i$ in $C^T q_j$ is the inner product of $q_j$ with $C q_i$. This vanishes for $i<j-1$, and gives $A_j$ for $i=j-1$ by leading powers. The tail sum $C^T q_j$ has degree $j+1$ with leading coefficient $-κ_j/(j+1)$, giving $-A_(j+1)$ for the next degree when present. The middle coefficient is $1/2$ since $C+C^T$ is the identity plus the all-ones matrix and $j gt.eq.slant 1$.

For independent increments, $s M_s (1/2)$ is the sum of $norm(C^T q_j)^2$ from $j=r$ to $s-1$. Each summand is $1/4+A_j^2+A_(j+1)^2$. Substituting the ratios gives the difference $T_j-T_(j+1)$ with $T_j=j(s^2-j^2)/(2(4j^2-1))$. Telescoping proves @scales-white.
]

The function #name("detrended_fluctuation") with `:plain` fits the slope of $ln F_m$ against $ln s$. With `:corrected` it first divides $F_m$ by $sqrt(1-r^2/s^2)$ as suggested by @scales-white. Both fits give each width equal weight. The correction is exact for the mean square of white noise, with no such guarantee for its logarithm.

The default `:matched` estimates $H$ between $0.001$ and $0.999$ by matching $ln F_m^2$ to $ln M_s (H)$ up to a common additive constant. This constant allows an unknown variance. For each trial $H$ subtract the weighted mean of the differences and minimise their weighted sum of squares with weights $1/s$. A fitted value near an endpoint calls for checking the input and the assumed model.

== Precision in a finite record <scales-error>

Split the available starting positions at each lag into $B$ consecutive parts for structure functions. For detrending, assign each window by its midpoint to a part of the record. The default is $B=16$. Omit one part at a time. For the matched fit the omitted estimates use a linearisation. Differentiate $ln M_s (H)$ numerically at the full estimate and regress the reduced log mean squares on this derivative with the original weights. The common offset cancels when comparing the slopes between omissions.

For omitted estimates $h_b$ the reported error is
$ sqrt((B-1)/B sum_(b=1)^B (h_b-macron(h))^2). $
For a mean of independent equal parts the omitted deviations are the negatives of the part deviations divided by $B-1$. Substitution gives exactly the usual estimated standard error of the mean. For a nonlinear statistic this jackknife relies on local linearity and sufficiently weak dependence. A width with no remaining window after omission can give `NaN`.

#drawing("scales",width:98%,placement:none,caption:[Root mean square errors for 200 synthetic records of 10,000 increments at each $H$. The detrending fits remove straight lines. The structure estimate divides the second-order exponent by two.]) <fig-scales>

At $H=0.9$ the matched estimate has root mean square error $0.00912$, against $0.0284$ for the structure estimate. Intervals extending 1.96 standard errors to either side cover the truth in $92.5$ and $51.5$ per cent of the trials respectively. A close alignment of the four moment estimates in the opening example gives little protection against a common fluctuation.

#notation(key:"scales")
