# Pair statistics and the moving right tail of the last unstable bubble modes

**PC-91342 · Partial result**

## 1. Result

Use the model of [Zhang and Cui, issue 11443](https://github.com/OpenRSI-Foundation/physics-commons/issues/11443). For the periodic radial motion with energy
$$
 \tfrac12 R^3\dot R^2+R^{-2}+R^2+R^3=E>3
$$
let $D_n$ be half the one-period trace for the absolute amplitude satisfying
$$
 \ddot f+3(\dot R/R)\dot f+
 \left(\beta(n)/R^3-(n-1)\ddot R/R\right)f=0,\qquad
 \beta(n)=(n-1)(n+1)(n+2).
$$
Write $G_n=1_{\{|D_n|>1\}}$, once per integer $n\ge2$. Put
$$
 A=7\sqrt2/2,\quad c=\pi/\sqrt A,\quad s_n=(n-\sqrt2 E)/\sqrt E,\quad
 t_n=cs_n-\tfrac12\log E-\log(2/(\pi c)).
$$
For $I=(a,b]$ allow $b=\infty$, and put
$$
 N(I)=\sum_n G_n1_I(t_n),\qquad \mu(I)=\int_I e^{-t}\,dt.
$$
Only $E$ is random, uniform on $[X,2X]$. Let $M$ be the supremum of the growing points, with empty supremum $-\infty$.

**Theorem.** For any two fixed such intervals $I,J$, including overlapping or unbounded intervals,
$$
 \mathbb E[N(I)N(J)-N(I\cap J)]
      =\mu(I)\mu(J)+O_{I,J}(X^{-1/12}(1+\log X)^6).                 \tag{1}
$$
In particular each variance tends to its Poisson value and all disjoint-window covariances tend to zero. The maximum is tight on the stated $t$ scale. Moreover, for any fixed $\epsilon>0$, if $a=a(X)\to+\infty$ and $a\le(1/6-\epsilon)\log X$, then
$$
 \Pr(M>a)\sim\Pr(N((a,\infty))=1)\sim e^{-a}.                    \tag{2}
$$
Here and below powers of logarithms in error bounds are deliberately loose.

The [original analysis](https://github.com/DelicateNorman/bubble-floquet-edge/blob/9870acf7c2055736f34df2116267ffcdb6eee324/proof.md) gives the far-tail mechanism. The [addendum](https://github.com/DelicateNorman/bubble-floquet-edge/blob/9870acf7c2055736f34df2116267ffcdb6eee324/edge-law.md) proves the fixed-threshold first moment and supplies the bounce normal form. A [revision comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/11443#issuecomment-8163810884) suggested second moments for the earlier location question. Here the shrinking targets require control of Fourier combinations with **nonzero** frequency sum even when both indices have order $\sqrt X$. The key is a signed derivative of the ratio of two phase speeds. Its leading contribution comes from the Gamma term of the Weber connection.

### Uniform version

Let $L=1+\log X$. Choose a common lower threshold $a$ and set $p=e^{-a}$. For
$$
 X^{-1/6}\le p\le X^{1/5},\qquad I,J\subseteq(a,\infty),
$$
including the entire tail itself, the bounds proved below are
$$
\begin{aligned}
 |\mathbb E N(I)-\mu(I)| &\ll L^6 X^{-1/6},\\
 |\mathbb E[N(I)N(J)-N(I\cap J)]-\mu(I)\mu(J)|
   &\ll L^6 X^{-1/12}(p^2+\sqrt p).
\end{aligned}                                                     \tag{3}
$$
The endpoints may vary with $X$. Both errors may also be multiplied by $1+\sqrt X/Y$ if the uniform energy is restricted to **any** subinterval of $[X,2X]$ of length $Y>0$. In particular (1) still has a vanishing error for $Y\ge X^{5/12+\epsilon}$, with the indicated factor. All proofs use ordinary one-dimensional integration.

For (2), take $Z=N((a,\infty))$. Then $\mathbb E Z\sim p$ and $\mathbb E[Z(Z-1)]=o(p)$ by (3). The difference between $\mathbb E Z$ and $\Pr(Z=1)$ is at most the second factorial moment. Also, conditional on $M>a$, the excess $M-a$ converges to a mean-one exponential variable. Apply (2) at $a+x$ and $a$ for each fixed $x\ge0$, using $\epsilon/2$ for the former. For fixed $a$, Cauchy–Schwarz, the union bound and the first two Bonferroni terms give
$$
 \max\{p/(1+p),p-p^2/2\}\le\liminf\Pr(M>a)
 \le\limsup\Pr(M>a)\le\min\{1,p\}.
$$
Sending $a$ to either end gives tightness. For example, with $p\to\infty$ in (3) one also gets $Z/p\to1$ in mean square on the original energy interval. For $a\le(1/18-\epsilon)\log X$, $a\ge0$, the second factorial moment of the tail is asymptotic to $p^2$.

These assertions leave open the fixed-window joint Poisson law and the fixed-threshold Gumbel limit. First and second factorial moment measures alone cannot identify the void probabilities, as illustrated in Section 6 of the addendum.

## 2. Inputs from the differential equation

[The analytic appendix](phase.md) derives the following estimates, including the changes to the original matching argument. All constants can depend on a sufficiently large fixed $C$. Retain a degree when
$$
 t_n>a,\qquad s_n\le C\log E.                                     \tag{4}
$$
On this band $s_n\asymp L$, including the smallest allowed $a$. Each $n$ ranges over an interval of energies of length $O(\sqrt X L)$, since $s_n$ and $t_n$ decrease with $E$ and $-s_n'\asymp X^{-1/2}$. Adding the test $t_n\in I$ still gives an interval. At any energy there are $O(\sqrt X L)$ retained degrees.

* The count $T$ beyond $s_n>C\log E$ satisfies $\mathbb E_{[X,2X]} T^2\ll X^{-10}$ after increasing $C$.
* For $w_n=e^{-cs_n}$, $\eta=X^{-2/3}$ and a smooth real phase $P_n=P(n,E)$, one has
$$
 1_{\{d_\pi(P_n)<w_n-\eta\}}\le G_n\le
 1_{\{d_\pi(P_n)<w_n+\eta\}},\qquad
 d_\pi(v)=\operatorname{dist}(v,\pi/2+\pi\mathbb Z).               \tag{5}
$$
* Write a prime for the energy derivative at fixed degree. Then $-P_n'\asymp X^{1/3}$ and $|P_n''|\ll X^{-2/3}$. For a retained pair $m=n+h$, $1\le h\ll\sqrt X L$, put
$$
 d=\sqrt{\beta(m)/\beta(n)}-1\asymp h/X,\qquad
 \theta=P_m'/P_n'-1.
$$
Uniformly on the common interval,
$$
 |\theta-d|\ll hX^{-4/3},\qquad
 -\theta'\asymp hX^{-11/6}L^{-2}.                                \tag{6}
$$
Here $d\asymp h/X$ follows from $(\log\beta)'=3/n+O(n^{-2})$ and $n\asymp X$. The sign and the lower bound in (6) matter. A separable leading phase would make $\theta$ constant.

The discarded count can be removed at the accuracy of (3). Indeed $\mathbb E T^2\ll X^{-10}X/Y$ on the restricted interval and $\mathbb E T\le\mathbb E T^2$ since it is an integer count. For pairs the loss is at most $\mathbb E[T^2+O(\sqrt X L)T]$. This also shows finiteness almost surely. An $o(1)$ bound on the probability of a nonempty discarded tail by itself would be inadequate.

## 3. Smoothing and the constant coefficients

On the circle of length $\pi$, convolve the indicator of an arc centered at $\pi/2$ of radius
$$
 b_n^+=w_n+2\eta\quad\text{or}\quad b_n^-=(w_n-2\eta)_+
$$
with a nonnegative smooth probability kernel supported in $[-\eta,\eta]$, obtained by scaling one fixed smooth compactly supported density. The resulting functions $F_n^\pm$ evaluated at $P_n$ bound $G_n$ from above and below on (4), by (5). They are nonnegative, so their pairwise products give bounds as well. All radii are small since
$$
 w_n=\frac{\pi c}{2\sqrt E}e^{-t_n}\ll W,\qquad W=p X^{-1/2},\qquad \eta\le W.
$$
For either choice write the series as $\sum_j a_{n,j}(E)e^{2ijP_n}$. The constant is $2b_n^\pm/\pi$. For $j\ne0$ the coefficient is
$$
 a_{n,j}=\widehat K_\eta(j)(-1)^j\frac{\sin(2j b_n^\pm)}{\pi j},
 \qquad |\widehat K_\eta(j)|\ll_B(1+\eta |j|)^{-B}.               \tag{7}
$$
It suffices to use $|j|\le H=\lfloor X^{3/4}\rfloor$. The omitted absolute sum is $O(X^{-12})$ by (7) with $B=168$ and $\eta H\asymp X^{1/12}$. Even after multiplication and summation over retained degrees this is negligible. On every allowed energy interval
$$
 \|a_{n,j}\|_\infty+\operatorname{Var}(a_{n,j})\ll W.              \tag{8}
$$
Indeed the radii are monotone with range $O(W)$ and the derivative of each coefficient with respect to the radius is bounded independently of $j$. Here $\operatorname{Var}$ denotes total variation of a function.

At fixed $E$ the numbers $t_n$ have spacing $c/\sqrt E$. Thus summing $2w_n/\pi$ over $I$ is a rectangle rule for $\mu(I)$ with error $O(p/\sqrt X)$ by monotonicity. The upper cut in (4) costs $O(X^{-10})$ on increasing $C$. The constant terms in either bound therefore sum to
$$
 \mu(I)+O(p/\sqrt X+\sqrt X L\eta+X^{-10})=\mu(I)+O(L X^{-1/6}).
$$
For pairs take the product of the two sums and delete the common diagonal, which has size $O(WpL)$. This gives an error $O(p L^2 X^{-1/6}+W p L)$ within (3). The deletion is necessary also for coincident windows.

We will use two elementary integral estimates. If the derivative of a real phase is monotone and has modulus at least $b>0$, the integral of its complex exponential on any subinterval is $O(1/b)$ by integration by parts. If the second derivative has modulus at least $b$, split off where the first has modulus at most $\sqrt b$, of length at most $2/\sqrt b$, then use the first estimate on both sides. This gives $O(1/\sqrt b)$. A weight costs at most its supremum plus total variation as a factor, by partial summation.

For a single degree change variable to $u=P_n(E)$, reversing endpoints if needed. The positive Jacobian $|1/P_n'|$ has supremum plus variation $O(X^{-1/3})$ by Section 2, since its $E$ derivative is $O(X^{-4/3})$ on an interval of length at most $X$. The sum of all nonconstant integrals for that degree is $O(WX^{-1/3}L)$ by (8) and the first estimate. There are $O(Y+\sqrt X L)$ possible $n$ on an energy interval of length $Y$, by (4). Dividing by $Y$ proves the first bound of (3).

## 4. Two-phase integrals

Take a distinct pair, relabeling the smaller degree as $n$. Work on its common energy interval, possibly further restricted to any subinterval. In the variable $u=P_n(E)$ put $V(u)=P_m(E)-P_n(E)$. Then
$$
 V'=\theta,\qquad V''=\theta'/P_n'\asymp h X^{-13/6} L^{-2}>0,   \tag{9}
$$
where the left derivatives are in $u$ and the right derivatives in the quotient are in $E$. For Fourier indices $j,r$ set $k=j+r$. The exponential is
$$
 \exp(2i(ku+rV(u))),\qquad |k|\le2H,\quad |r|\le H.
$$
In the following estimates divide each energy integral by $X^{-1/2}$. This normalization equals the nominal interval length $\sqrt X$ times $X^{-1}$, the product of two radii at the fixed edge. By (8) and the Jacobian estimate, the cost in this normalization is at most
$$
 O(p^2 X^{-5/6})                                                   \tag{10}
$$
times the corresponding unweighted oscillatory integral bound in $u$. We sum absolute bounds, without cancellation between different pairs.

### Zero sum and nonstationary indices

For $k=0,\ r\ne0$, the derivative has size $\gg |r|h/X$ by (6). The total normalized bound for this pair is
$$
 \ll p^2 X^{1/6} L/h.                                             \tag{11}
$$
Its harmonic dependence on $h$ will be summed explicitly.

For $k\ne0$ first remove all indices with $|k+rd|\ge |k|/2$. Then $|rd|\le 3|k+rd|$, and $\theta/d=1+O(X^{-1/3})$ implies $|k+r\theta|\gg |k|$. Their total cost is $O(p^2 X^{-5/6}H L)$. In the remaining range
$$
 |r|\asymp |k|/d,\qquad 1\le |k|\ll Hd.
$$
Choose a sufficiently large fixed $B_0$. Reserve as potentially stationary those satisfying
$$
 |k+rd|\le B_0 |k| X^{-1/3}.                                     \tag{12}
$$
For the others $|k+r\theta|\gg |k+rd|$ by (6). The derivative is monotone by (9). At each fixed $k$ the sum of the reciprocal lower bounds over $r$ is
$$
 \ll X^{1/3}/|k|+d^{-1}L.
$$
Indeed on each side of zero the values are spaced by $d$, and the first is separated from zero by the cut in (12). Summation over $1\le |k|\ll Hd$ costs $O((X^{1/3}+H)L)$. Including (10), all nonstationary terms with $k\ne0$ cost
$$
 \ll p^2 X^{-1/12} L.                                            \tag{13}
$$

### Near cancellation with nonzero sum

Write $q=|k|\ge1$. For each $q$ there are
$$
 O(1+qX^{2/3}/h)=O(qX^{2/3}/h)                                   \tag{14}
$$
possibilities in (12), including both signs. This follows by dividing the width by $d$ and using $h\ll\sqrt X L$. They satisfy $|j|\asymp |r|\asymp qX/h$, so $h\gg q X^{1/4}$ by the bound on $r$. By (9) the second derivative in $u$ has modulus $\gg q X^{-7/6} L^{-2}$. Bound (10) and the second derivative estimate now give a normalized cost per term of $O(p^2 X^{-1/4} L/\sqrt q)$.

A second bound is needed for summability and for small $p$. Where both radii are positive, expand both sines in (7) into exponentials. If a lower radius vanishes, drop the zero part of the integrand first. The set where both radii are positive is an interval by monotonicity. The phase inside the factor $2i$ becomes
$$
 ku+rV(u)\ \pm j b_n^\pm(E(u))\ \pm r b_m^\pm(E(u)),
$$
with independent choices of exponential signs. Differentiating $w_\ell$ for $\ell=n,m$ gives
$$
 |\partial_E w_\ell|\ll W X^{-1/2},\qquad
 |\partial_E^2 w_\ell|\ll W X^{-1}.
$$
The added constants in the radii have zero derivative. Since $|dE/du|\ll X^{-1/3}$ and $|d^2E/du^2|\ll X^{-5/3}$, each radius has second $u$ derivative $O(p X^{-13/6})$. The relative perturbation of the curvature in (9) multiplied by $r$ is therefore
$$
 O(p L^2/h)=o(1)
$$
by $p\le X^{1/5}$ and $h\gg X^{1/4}$. The second derivative estimate still applies and the coefficient product now costs $O(1/r^2)$ in place of $O(W^2)$. Combining the two bounds, with $z=h/\sqrt X$, gives per term
$$
 \ll X^{-1/4}L q^{-1/2}\min\{p^2,z^2/q^2\}.                       \tag{15}
$$
The moving endpoints cannot simply be treated as constants to obtain this gain.

Multiplying (15) by (14) and summing gives
$$
 \ll \frac{X^{-1/12}L}{z}
       \sum_{q\ge1}q^{1/2}\min\{p^2,z^2/q^2\}
 \ll X^{-1/12} L^{3/2}\sqrt p .                                  \tag{16}
$$
For $z\ge p$ split at $z/p$ to bound the sum by $O(z^{3/2}\sqrt p)$. For $z<p$ it is $O(z^2)$, which obeys the same bound. Use $z\ll L$ at the last step. The factor $X^{1/6}$ from counting close frequencies is thus overcome by the $X^{-1/4}$ from curvature.

### Summing degree pairs

There are $O(Y+\sqrt X L)$ choices of the smaller degree, $O(\sqrt X L)$ gaps, and at most two assignments of intervals to degrees. Restore the factor $X^{-1/2}$ and divide by $Y$. Bounds (13) and (16) then cost at most
$$
 O\left((1+\sqrt X/Y)L^4 X^{-1/12}(p^2+\sqrt p)\right).
$$
For (11) the sum over the gaps is harmonic and the cost is $O((1+\sqrt X/Y)p^2 X^{-1/3}L^3)$. Together with Section 3 and the discarded tail this proves (3), hence (1) and (2).

The argument controls one difference $V$ at a time. For three simultaneous degrees a Fourier combination can involve two such differences with opposite coefficients. Formula (9) gives no uniform curvature lower bound for that combination. In particular the proof does not justify factorizing the joint generating function.
