# The density noise graph at nonzero transverse wave numbers

This note evaluates **one specified diagram** with the two-point
functions of [Jentsch and Lee (JL), supplement (23)–(29), (66)–(69)](https://arxiv.org/pdf/2402.01316v1).
It isolates the connected Gaussian contraction of two insertions
of the density current $\bar c\,r^2$. Both internal lines carry
nonzero transverse momentum. There are two distinct limits even
at zero external frequency.

## 1. Setup and result

Use the dimensionless equal-field scaling of [section 3 of the main note](proof.md).
Write $n=d-1$, $K=\bar\kappa_1>0$, $v=|\bar\lambda_g|>0$,
$m=\mu_\perp^L/\mu_\perp>0$. Choose the sign of $x$ so the
advection coefficient is positive. Write $2D_{\rm s}$ for the strength
of the rescaled momentum noise. Take $m,D_{\rm s}$ fixed and positive.
The estimates are uniform on compact positive ranges of $m$ and
$D_{\rm s}$. For convergent parameters use their limiting values in the
asymptotic constants.
Use a finite transverse band

$$
 A=\{p\in\mathbb R^n:1\le |p|\le 2\},\qquad
 d\mu(p)=\frac{d^n p}{(2\pi)^n}.
$$

The longitudinal wave number $h$ ranges over the real line.
This is a finite-band Wick contraction, with parameters frozen at
the scale of the band. It does not prescribe a regulator for an
extended functional flow.

For $\alpha=|p|^2$ and $B=m\alpha+h^2$, the density spectrum is

$$
 C(p,h,\omega)=
 \frac{2D_{\rm s} K\alpha}
 {(K\alpha-\omega^2+vh\omega)^2+B^2\omega^2}. \tag{1}
$$

Indeed the density and momentum along $p$ have the inverse response
matrix

$$
 \begin{pmatrix}
 -i\omega&i\sqrt{K\alpha}\\
 i\sqrt{K\alpha}&B+i(vh-\omega)
 \end{pmatrix}.
$$

Only the second component is forced. Inverting gives (1).
The other momentum polarizations do not enter this particular
contraction.

Let $(P,Q)$ be external transverse and parallel wave numbers.
At zero external frequency the additional density **source covariance**
from this diagram, with the overall delta function suppressed, is

$$
 \begin{aligned}
 N(P,Q)&=2\bar c^{\,2} Q^2 I(P,Q),\\
 I(P,Q)&=\int_{p,p-P\in A} d\mu(p)
 \int_{\mathbb R^2}\frac{dh\,d\omega}{(2\pi)^2}
 C(p,h,\omega)C(p-P,h-Q,\omega).
 \end{aligned} \tag{2}
$$

Each divergence supplies an external $x$ derivative. Wick's two
cross pairings give the factor 2. Simultaneous reversal of momentum
and frequency leaves (1) unchanged. In particular $N(P,0)=0$.
We study $I$ also at the origin to extract the coefficient of $Q^2$.
With both nonlinearities present one could also have a mixed term
between the density curvature and the geometric current. We extract
only the coefficient quadratic in the density curvature itself.

Let $v,K\to\infty$ with $K/v^2\to0$, as on the proposed JL
trajectory. All asymptotic statements use fixed dimensionless
band edges. We prove the following results.

1. The coefficient at zero momentum obeys
   $I(0,0)\sim D_{\rm s}^2(v^2/K)F(0,0)$ with $F(0,0)>0$.
   The same order holds with a positive factor $F(q,s)$ for
   $vQ\to q$ and $vP\to s$ finite. This includes nonzero external
   transverse wave numbers tending to zero.
2. At **fixed** $0<|P|<1$ and $Q\ne0$,
   $I(P,Q)\sim D_{\rm s}^2(v/K)G(P,Q)$ with $G(P,Q)>0$.
   The powers differ by a full factor of $v$.
3. In the time-derivative units of the main note put
   $\delta=(d-1)/40$. Substitution of the tree power for
   $\bar c$ and the proposed powers for $K,v$ gives
   $\bar c^2 v^2/K\propto b^{4\delta}$ in the first coefficient,
   whereas $\bar c^2 v/K\propto b^{-10\delta}$ in the second.
   The source covariance in (2) also contains $Q^2$.
   Section 5 compares the graph to noise already transmitted
   through the momentum equation.

This is a diagnostic for the normalization problem. It retains the
linear sound and advection terms in every internal propagator. The
perturbed theory can also generate mixed response and noise terms,
changes in the poles and higher connected correlations.

## 2. An exact check at the origin

At any finite positive $K,v$, (1) restricted to the band is square
integrable, as the formula below shows. Translation continuity in
$L^2$ then gives $I(P,Q)\to I(0,0)$ at fixed parameters. To see
this directly, approximate the band-restricted spectrum in $L^2$
by continuous functions of compact support and use shift invariance
of the norm.

Set $a=\sqrt{K\alpha}$, $H=vh$ and
$$
 M=\begin{pmatrix}0&ia\\ia&B+iH\end{pmatrix}.
$$
Its eigenvalues have positive real parts. The Hermitian part is
$\operatorname{diag}(0,B)$, and a vector supported only on the first
entry cannot be an eigenvector since $a\ne0$. The stationary covariance
is $(D_{\rm s}/B)I_2$, as verified by multiplying it by $M$ on the left and
$M^\dagger$ on the right and adding. For positive time $t$ the
density correlation is therefore $(D_{\rm s}/B)(e^{-Mt})_{11}$.
With $E=\operatorname{diag}(1,0)$, put
$X=\int_0^\infty e^{-Mt}E e^{-M^\dagger t}\,dt$.
Direct substitution into $MX+XM^\dagger=E$ gives

$$
 X=\frac1{2B}\begin{pmatrix}
 1+(B^2+H^2)/a^2&(-H+iB)/a\\
 (-H-iB)/a&1
 \end{pmatrix}.
$$

Parseval on the two time half-lines gives

$$
 \int C^2\frac{d\omega}{2\pi}
 =\frac{2D_{\rm s}^2}{B^2}X_{11}
 =\frac{D_{\rm s}^2}{B^3}\left(1+\frac{B^2+v^2h^2}{K\alpha}\right).
 \tag{3}
$$

For $L=m\alpha$, integrate in $h$ to obtain

$$
 \frac{I(0,0)}{D_{\rm s}^2}
 =\int_A d\mu(p)\left[
 \frac{3}{16 L^{5/2}}+\frac{1}{2K\alpha\sqrt L}
 +\frac{v^2}{16K\alpha L^{3/2}}\right]. \tag{4}
$$

The integrals follow by differentiating
$\int dh/[2\pi(L+h^2)]=1/(2\sqrt L)$ and writing $h^2=B-L$.
The last term is positive and dominant along the proposed scaling.
A fixed-momentum estimate requires a separate calculation.

## 3. Two displaced spectra

Let $\beta=|p-P|^2$, $\Delta=\alpha-\beta=2p\cdot P-|P|^2$,
$B'=m\beta+(h-Q)^2$ and $e=K/v^2$. Change frequency variable to
$t=K/(v\omega)$ on the two half-lines, using the absolute Jacobian.
Here $t$ denotes inverse scaled frequency. Define

$$
 y_1=v(h-e/t+\alpha t),\qquad
 y_2=v(h-Q-e/t+\beta t)=y_1-v(Q+\Delta t).
$$

Factoring $\omega^2$ out of each denominator in (1) gives exactly

$$
 \frac{I(P,Q)}{D_{\rm s}^2}
 =\frac{v^3}{\pi^2 K}
 \int_{p,p-P\in A}d\mu(p)\int_{\mathbb R^2}
 \frac{\alpha\beta\, t^2\,dh\,dt}
 {(y_1^2+B^2)(y_2^2+(B')^2)}. \tag{5}
$$

For $vQ\to q,\ vP\to s$, replace $h$ by $y=y_1$ at fixed $p,t$.
Then $h=e/t-\alpha t+y/v\to-\alpha t$ almost everywhere.
Write $B_0=m\alpha+\alpha^2t^2$.
The limit of $K I/(D_{\rm s}^2 v^2)$ is

$$
 F(q,s)=\frac{2}{\pi}\int_A d\mu(p)\,\alpha^2
 \int_{\mathbb R}\frac{t^2\,dt}
 {B_0\big((q+2p\cdot s\,t)^2+4B_0^2\big)}. \tag{6}
$$

Here we used the elementary integral
$\int dy/[(y^2+B_0^2)((y-r)^2+B_0^2)]=2\pi/[B_0(r^2+4B_0^2)]$, obtained by residues at
$iB_0,r+iB_0$ and continuity at $r=0$. At zero shift,
$h=-\alpha t$ recovers the coefficient of $v^2/K$ in (4).

For **fixed** $P,Q$ as in part 2 of the result, write
$p=\rho P/|P|+w$ with $w\perp P$. Use $y_1,y_2$ in place of
$h,\rho$ at fixed $t,w$. Since $y_1-y_2=v(Q+\Delta t)$,
the absolute Jacobian is $2v^2|P|\,|t|$. At fixed $y_1,y_2$ the
limiting values are

$$
 \rho_0=\frac{|P|^2-Q/t}{2|P|},\qquad h_0=-\alpha_0 t,\qquad
 h_0-Q=-\beta_0 t,
$$

where subscript zero evaluates at $\rho_0$. The boundary of either
band has measure zero in $t,w$ since $Q\ne0$. In $n=1$ there is
no $w$ integral. Each $y_i$ integral gives $\pi$ divided by its
limiting damping. Finally undo $t\mapsto\rho_0$ on the two
half-lines. Since $t_{\rm r}=-Q/\Delta$ and
$|dt|/(2|P|)=|t_{\rm r}|\,|d\rho_0|/|\Delta|$, the limit of
$K I/(D_{\rm s}^2 v)$ is

$$
 G(P,Q)=\int_{p,p-P\in A} d\mu(p)
 \frac{\alpha\beta\,t_{\rm r}^2}
 {|\Delta|(m\alpha+\alpha^2t_{\rm r}^2)(m\beta+\beta^2t_{\rm r}^2)}. \tag{7}
$$

The integrand tends to zero at $\Delta=0$ and is positive elsewhere.
The overlap has positive volume for $0<|P|<1$ in either dimension.
This establishes positivity of the fixed-shift constant.

## 4. Justifying the limits

The following estimates concern the normalized integrals on the
left of (6) and (7), before the limit. Constants can depend on the
fixed output or the bounds on $vQ,vP$ in the shrinking case.

For bounded $|t|$, both dampings are at least $m$ on the overlap.
In the shrinking case the integrand after changing $h$ is dominated
by a constant times $t^2/(y^2+m^2)$ on a bounded $p$ band. In the
fixed case, after changing $h,\rho$, it is bounded by a constant
times $|t|/[(y_1^2+m^2)(y_2^2+m^2)]$ on $|w|\le2$.
This also covers the singular change of variables near $t=0$.

For sufficiently large $|t|$, first consider $|h|\ge |t|/3$.
Then $B,B'\gtrsim t^2$ since $Q$ is bounded. With $c_0>0$
independent of $v$, the respective bounds become

$$
 \frac{C t^2}{(y^2+c_0 t^4)t^4},\qquad
 \frac{C |t|}{(y_1^2+c_0 t^4)(y_2^2+c_0 t^4)} .
$$

The integrals over $y$ or $y_1,y_2$ are $O(|t|^{-4})$ and
$O(|t|^{-3})$ respectively. For $|h|< |t|/3$, return to (5).
Since $\alpha,\beta\ge1$ and $e$ stays bounded, both $|y_i|$
are at least a fixed multiple of $v|t|$. Together with the
damping terms, each denominator is bounded below by
$c_1[(v t)^2+h^4]$ for $c_1>0$. For the second denominator use
$|h-Q|\ge |h|/2$ when $|h|\ge2|Q|$ and the $y_2$ bound otherwise.
The larger of the two normalized prefactors is $O(v^2)$. Thus
after the $h$ integration the tail is bounded by

$$
 C v^2 t^2\int_{\mathbb R}\frac{dh}{((vt)^2+h^4)^2}
 =O(v^{-3/2}|t|^{-3/2}).
$$

The transverse band has finite volume. This proves uniform tail
control and justifies the limits, including the contributions from
large longitudinal momenta.

## 5. Which normalization?

For $P\ne0$, eliminating the longitudinal polarization from the
**linear** matrix at zero frequency transmits a source covariance

$$
 N_0(P,Q)=\frac{2D_{\rm s} K |P|^2}
 {(m|P|^2+Q^2)^2+v^2 Q^2}
$$

to the density equation in the same kinetic units. This is a
useful comparison because the bare density equation itself is
noiseless. At fixed $0<|P|<1,\ Q\ne0$, (7) implies

$$
 \frac{N}{N_0}\sim D_{\rm s}\,\bar c^2\frac{v^3}{K^2}
 \frac{Q^4}{|P|^2}G(P,Q).
$$

Along the tree substitution this ratio scales as $b^{-8\delta}$.
In contrast take $Q=q/v$ and $P=s/v^2$ with fixed nonzero $q,s$.
Using (6) with limiting transverse argument zero now gives

$$
 \frac{N}{N_0}\sim D_{\rm s}\,\bar c^2\frac{v^4}{K^2}
 \frac{q^4}{|s|^2}F(q,0).
$$

The corresponding power is $b^{6\delta}$. In the latter regime
$N$ itself is of order $\bar c^2/K$, and the linear forcing
transmitted to density becomes even smaller. Thus even a large
ratio in a narrowing angular sector needs careful interpretation.

These comparisons are for a single coefficient of a Gaussian
perturbation expansion at zero frequency. They do not include
variations of the linear response, the rest of the frequency
range, feedback of generated couplings, or connected four-point
functions of the interacting reduced theory. Neither the coefficient
in (4) nor either source ratio is an eigenvalue of a closed flow.
The stability question in PC-7787 remains open.

## 6. Independent frequency check

The program checks (1)–(7) without resolving the narrow frequency
peaks by sampling them on a mesh. With primes denoting the shifted
mode, solve $MX+X(M')^\dagger=E$ as in section 2. If
$u=B+i v h,\ w=B'-i v(h-Q)$, the upper left entry is

$$
 X_{11}=\frac{(u+w)uw+K\alpha u+K\beta w}
 {(K\alpha w+K\beta u)(u+w)+K^2(\alpha-\beta)^2}.
$$

This follows by eliminating the off-diagonal entries of the
two-by-two equation. The exact frequency integral of the product
of spectra is $2D_{\rm s}^2\operatorname{Re} X_{11}/(BB')$, by Parseval
and the covariance on each time half-line. The check compares a
finite instance against direct frequency integration. For an
additional test at fixed internal $p$ with $\Delta\ne0$, the
change $(h,t)\mapsto(y_1,y_2)$ has Jacobian $v^2|\Delta|$.
It yields the integrand of (7) for that slice, using the large
$|t|$ bounds above with numerator $t^2$ in place of $|t|$ in
the first region of section 4. The numerical comparisons are
diagnostics for the analytic argument.
