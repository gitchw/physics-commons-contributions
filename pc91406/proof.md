# The fourth-order law in density for PC-91406

## 1. Result and scope

Take the chain of [Physics Commons PC-91406](https://openrsi.foundation/openrsi-physics/commons/p/PC-091406/).
Thus $k=\pi/3$, $b(u)=\exp(1-1/(1-u^2))$ for $|u|<1$ and zero otherwise,
$f(\omega)=b(6(\omega-k)/\pi)+b(6(\omega+k)/\pi)$ on the frequency circle represented by $[-\pi,\pi]$.
With $h_j=\int f(\omega)e^{ij\omega}\,d\omega/(2\pi)$, let
$V_n=\sum_{j\in\mathbb Z} h_j\xi_{n-j}$. The independent $\xi$ have masses
$1/6,2/3,1/6$ at $-\sqrt3,0,\sqrt3$ respectively. Write

$$
 T_n(s)=\begin{pmatrix}1-sV_n&-1\\1&0\end{pmatrix},\qquad
 \gamma(s)=\lim_{N\to\infty}N^{-1}\mathbb E\log\|T_N(s)\cdots T_1(s)\|_2 .
$$

Here and below the norm on matrices is Euclidean operator norm and logs are natural.
Stationarity and subadditivity give this limit as the infimum, also for complex $s$.
All products defining this exponent use the full filter.

**Theorem.** Put

$$
 C=\frac1{18}\int_0^1\frac{b(u)^4}{(2\cos(\pi u/6)-1)^2}\,du .
$$

As $h\downarrow0$,

$$
 \frac1h\int_0^h\left|\frac{\gamma(s)}{s^4}-C\right|\,ds
 = O(h^{1/2}),\qquad
 \gamma(h)\le Ch^4+O(h^{9/2}).                                      \tag{1}
$$

In particular $\limsup_{s\downarrow0}\gamma(s)/s^4=C$. For each $\delta>0$,
the part of $(0,h)$ with absolute discrepancy above $\delta$ has Lebesgue measure
$O(h^{3/2}/\delta)$. Any failure of the proposed limit must involve downward
deviations on sets this small. **The pointwise lower limit remains open.**

[Zhang and Cui, fixed proposal note](https://github.com/DelicateNorman/filtered-chain-exponent/blob/1a5636b82478615f1cba27b1c4ea1c274af53fe3/proof.md)
established the upper limit inequality, a fixed rescaled length result and equality for
a growing finite cutoff. We use their flux coordinates, martingale reduction and
variance calculation, giving details for the estimates needed here. Our lower
estimate uses a different observation. In the variable $z=s^2$ a finite product
entry has a known mean normal derivative at zero. Subharmonicity transfers this
information to the entire diameter of a half-disk if we can match the growth on
the semicircle. This needs estimates also at imaginary coupling and inside the
complex sector. The transfer to infinite length is one-sided throughout.

## 2. Analytic reduction and its locality

Write $r=e^{ik}$, $d=r-\bar r=i\sqrt3$ and

$$
 P=\begin{pmatrix}1&1\\\bar r&r\end{pmatrix},\quad
 R=\mathrm{diag}(r,\bar r),\qquad A=d^{-1}\begin{pmatrix}-1&-1\\1&1\end{pmatrix}.
$$

Then $P^{-1}T_n(s)P=R\exp(sV_n A)$ by $A^2=0$. For real $s$ the conjugated steps
preserve $|v_1|^2-|v_2|^2$ and have determinant one. The real Lie algebra used
below consists of

$$
 B(u,m)=\begin{pmatrix}iu&m\\\bar m&-iu\end{pmatrix},\qquad u\in\mathbb R.
$$

All conjugations are first constructed with coefficients in this algebra, then
continued holomorphically in $s$. A bar on a coefficient never conjugates $s$.
Use $\mathcal F_n=\sigma(\xi_j:j\le n)$. Constants in estimates may change from
line to line and are uniform in small $s$, sites and lengths unless specified.

### Local coefficients

We use stationary coefficients representable as sums over $j\ge0$ of functions of
the symbols within distance $j$ of the site, with

$$
 \sum_j e^{c\sqrt j}\|Y^{(j)}\|_\infty<\infty
$$

for some $c>0$. Products have this property by taking the maximum radius. A
polynomial loss in $j$ or a fixed dilation of the radii is allowed by decreasing
$c$. For coefficients said to use only the past and present, the pieces use symbols
from $n-j$ through $n$.

For clarity, $f$ times any of the analytic multipliers used below on its two
closed bands has Fourier coefficients $O(e^{-c\sqrt{|j|}})$. In the bump variable
$u$ take a complex disk of radius $\eta(1-|u|)$, with a sufficiently small fixed
$\eta\le1/2$ so the multipliers are bounded. The decomposition
$1/(1-w^2)=((1-w)^{-1}+(1+w)^{-1})/2$ shows that the real part there is at least
$1/[3(1-|u|)]$ (the nearer pole suffices). Cauchy's estimate then bounds derivatives
of order $l\ge1$ by $K^{l+1}l!\,l^l$ after maximizing over the distance to the edge
and including the affine rescaling. Every fixed derivative vanishes at the edges.
Integrate by parts $l$ times with $l$ a sufficiently small constant times
$\sqrt{|j|}$ rounded down. This proves the assertion and the required locality
for linear filters.

### Normal form

Set $(\mathcal L X)_n=R^{-1}X_{n+1}R$. Solve $(\mathcal L-I)X=VA$ with upper
row responses

$$
 -\frac{f(\omega)}{d(e^{i\omega}-1)},\qquad
 -\frac{f(\omega)}{d(e^{i\omega}r^{-2}-1)} .
$$

They vanish off the bands, which miss all poles. The first gives imaginary
output for real noise. Complete the matrix in the algebra above. Advancing one
site multiplies a response by $e^{i\omega}$. The change
$M_n\mapsto e^{-sX_{n+1}}M_ne^{sX_n}$ cancels the linear term. After removing $R$
on the left, the order-two log coefficient is
$B_n^{\rm raw}=V_n[A,X_n]/2$, by multiplying the exponentials with generators
$-(X_n+V_nA),V_nA,X_n$ in this order.

We recall the shift argument in the proposal. Given a local algebra coefficient
$Y$, write $Y+(I-\mathcal L)U=D+M$, with $D$ its diagonal mean and $M$ a
martingale difference using only the past and present. On each radius-$j$ piece remove the
mean off-diagonal using a constant $U$ since $r^{-2}\ne1$. Decompose the
centered piece into its conditional expectation increments $Z_{n,l}$ at
$\mathcal F_{n+l}$, $-j\le l\le j$. Replace $Z_l$ by $\mathcal L^{-l}Z_l$,
using the correction $(\mathcal L^{-l}-I)/(I-\mathcal L)$ applied to $Z_l$.
This quotient is a finite Laurent sum of at most $|l|$ terms. The shifted
increment has conditional mean zero at the current site and uses only the
present and past. Radii at most double and the total norm cost per piece is
$O((1+j)^2)$. All operations respect parity under simultaneous sign reversal of
the symbols.

Apply this change with generators $s^q U_{q,n}$ in increasing orders
$q=2,3,4$ to the log after removal of $R$. The order-$q$ coefficient changes
by $(I-\mathcal L)U_q$ since cross terms have higher order. The exact transformed
steps $H_n(s)$ thus satisfy, with $z=s^2$, $t=|z|$,

$$
 H_n(s)=A_n(s)+E_n(s),\quad
 A_n(s)=R\exp\{z B_n+s^3 M_{3,n}+z^2 B_{4,n}\},\quad
 \|E_n(s)\|\le Kt^{5/2},                                             \tag{2}
$$

$$
 B_n=D_2+M_{2,n}=B(u_n,m_n),\quad B_{4,n}=D_4+M_{4,n},\qquad
 D_2=\mathrm{diag}(-ia,ia),\quad D_4=\mathrm{diag}(-i a_4,i a_4).
$$

Here $a,a_4$ are real, and the $M_{q,n}$ are bounded martingale
differences with the preceding summable localization in the past and present. Order $q$ has parity $(-1)^q$ by the construction, so $D_3=0$.
The exact steps are entire, unimodular, and $H_n(-s,\xi)=H_n(s,-\xi)$.
The log of a real-coupling step after removing $R$ lies in the indicated real Lie algebra by the conjugate row symmetry and determinant one. Local pieces can be projected onto the algebra by a fixed real-linear projection. The log computations use only a fixed small neighborhood of the identity where
the Taylor series converge uniformly. Conjugators and inverses are bounded
uniformly there and telescope, so the exponent is unchanged. In particular the
remainder in (2) can be anticipative. If the symbols outside a radius $L$ about
$n$ are set to zero when evaluating $H_n$, the change is bounded by
$K e^{-c\sqrt L}$, by the local estimates on every generator, the possible
one-site shift, and bounded derivatives of the matrix exponentials.

### Sign and normalization

The first raw diagonal entry is $-V_n\operatorname{Re}((X_n)_{12})/d$, where the real part
acts on the entry. The multiplier on $f$ in the upper right response has real part $\cot((\omega-2k)/2)/(2\sqrt3)$. Pairing it with the even $f$ gives

$$
 -a=\frac16\int f(\omega)^2\cot((\omega-2k)/2)\frac{d\omega}{2\pi}<0 .
$$

Indeed, the cotangents at opposite frequencies sum to
$\sin(-2k)/[\sin((\omega-2k)/2)\sin((-\omega-2k)/2)]$, negative on the bands.
In particular $a>0$, essential for damping in the upper half-plane.

For the raw upper right entry the commutator gives $V_n$ times the output of
the filter $fg$, with

$$
 g(\omega)=d^{-2}\left((e^{i\omega}r^{-2}-1)^{-1}-(e^{i\omega}-1)^{-1}\right)
 =\frac1{d(2\cos(\omega-k)-1)} .
$$

The sum of these entries weighted by $r^{-2n}$ differs from the corresponding
sum of $m_n$ by bounded endpoints by the shift equation. Dividing the expected
squared modulus by the length therefore gives $\mathbb E|m_n|^2$ in the limit
by martingale orthogonality. The constant mean contributes zero to that limit.
For the centered raw entry the symmetrized two-input kernel is

$$
 W(v,w)=f(v)f(w)(g(v)+g(w))/2 .
$$

The innovations have second and fourth moments $1,3$. Independence and zero
mean thus give exactly the three pairings at order four, even for a repeated
index. Centering removes one pairing, leaving covariance at lag $j$ equal to
$2\iint |W(v,w)|^2 e^{ij(v+w)}\,dv\,dw/(2\pi)^2$.
The Fourier coefficients are absolutely summable. The weighted squared sum
uses their triangular means at **positive** $2k$. Consequently

$$
 \tfrac12\mathbb E |m_n|^2
 =\int |W(v,2k-v)|^2\,\frac{dv}{2\pi}=C .                             \tag{3}
$$

Only the positive band contributes, since reflection of the negative band
lands near $\pi$. On the positive band both factors are unchanged by the
reflection. The factor $1/18$ follows from $|d|^2=3$, $dv/(2\pi)=du/12$
and evenness in $u=6(v-k)/\pi$.

## 3. A uniform estimate and the interior of the arc

Write $y=\operatorname{Im}z\ge0$. By sign symmetry
$\Lambda(z)=\gamma(s)$ is well defined. The harmonic comparison function will be

$$
 H(z)=ay+\operatorname{Re}((C-i a_4)z^2).
$$

We prove three bounds for small $t>0$,

$$
 \begin{aligned}
 \Lambda(z)&\le ay+Kt^2 &&(y\ge0),\\
 \Lambda(z)&\le H(z)+Kt^{2+1/4} &&(y\ge t^{5/4}),\\
 \Lambda(\pm t)&\le Ct^2+Kt^{2+1/4}. &&
 \end{aligned}                                                       \tag{4}
$$

We also need a finite-length estimate for the first entry without any endpoint
term, since we will integrate against a weight singular at the origin.

### Second moments

Scale both steps in (2) by $e^{-ay}$. Denote the scaled adapted step by
$G_n=e^{-ay}A_n$. Its leading deterministic part
$e^{-ay}R\exp(zD_2)$ has singular values $1,e^{-2ay}$. The centered linear
terms in $z,s^3$ have zero conditional mean. Hence

$$
 \mathbb E[G_n^*G_n\mid\mathcal F_{n-1}]\le(1+Kt^2)I .
$$

For a consecutive length $j$ this gives a conditional $L^2$ bound
$\exp(Kjt^2)$ for the norm of the product acting on a fixed unit vector, and
$\sqrt2\exp(Kjt^2)$ for its operator norm by summing columns. Products of
operator norms of disjoint adapted intervals obey the product of these bounds
in $L^2$, by conditioning from last to first.

Expand the scaled exact product of length $N$ in error positions. Before
conditioning, bound each error by $Kt^{5/2}$ in norm. Taking $L^2$ norms
by the triangle inequality gives for its difference from the scaled adapted
product the bound

$$
 \sqrt2 e^{KNt^2}\big((1+K't^{5/2})^N-1\big).                         \tag{5}
$$

For the action on the first coordinate vector, the term with no errors costs
only $e^{KNt^2}$. Absorbing the factor $\sqrt2$ for positive error counts into
$K'$ and using Jensen gives, with $S_N=H_N(s)\cdots H_1(s)$,

$$
 N^{-1}\mathbb E\log |(S_N)_{11}|\le ay+Kt^2,\qquad
 N^{-1}\mathbb E\log\|S_N\|\le ay+Kt^2+K/N .                          \tag{6}
$$

Thus also $\Lambda(z)\le ay+Kt^2$. These estimates require no independence of
the exact errors.

### Suppression of the second component

Suppose $y\ge t^{5/4}$ and choose $N=\lfloor t^{-2}\rfloor$. Write the rows of
$G_j$ as $(p_j,q_j)$ and $(w_j,d_j)$. In this paragraph all single-step moment
bounds hold conditionally on $\mathcal F_{j-1}$. Expansion of (2) gives

$$
 \begin{gathered}
 |q_j|+|w_j|\le Kt,\quad
 |\mathbb E(\bar p_j q_j)|+|\mathbb E(\bar d_j w_j)|\le Kt^2,\quad
 \mathbb E|d_j|^2\le e^{-4ay}+Kt^2\le1-cy,\\
 \mathbb E|p_j|^2\le1+Kt^2,\qquad \mathbb E |p_j|^{-2}\le1+Kt^2 .
 \end{gathered}
$$

For the inverse moment use that $p_j$ is a unit phase plus an $O(t)$
perturbation with conditional mean $O(t^2)$, and is bounded away from zero.
Let $(X_j,Y_j)$ be the image of either coordinate vector by the scaled
adapted product through $j$, and $P_j=\prod_{i=1}^j p_i$.
Both components have bounded second moments up to $N$. Applying the second row
and the mixed moment bound yields

$$
 \mathbb E|Y_j|^2\le e^{-cyj}|Y_0|^2+Kt^2/y .
$$

The difference $U_j=X_j-P_j X_0$ obeys
$U_j=p_jU_{j-1}+q_j Y_{j-1}$. Bounding the conditional cross term by
$Kt^2(|U_{j-1}|^2+|Y_{j-1}|^2)$ gives
$\mathbb E|U_N|^2\le Kt^2\sum_{j<N}\mathbb E|Y_j|^2\le Kt^2/y$.
Also $e^{-cyN}=O(t^2/y)$. Combining the two columns with (5),

$$
 \left(\mathbb E\left\|e^{-ayN}S_N-
          \mathrm{diag}(P_N,0)\right\|^2\right)^{1/2}
 \le K(t/\sqrt y+t^{1/2})=O(t^{3/8}).
$$

Since $\mathbb E|P_N|^{-2}\le e^{KNt^2}$, the triangle inequality,
$\log(1+x)\le x$ for $x\ge0$ and Cauchy-Schwarz give an upper bound
$\mathbb E\log|P_N|+O(t^{3/8})$ for the expected log norm of the scaled
product. The scalar logarithm has a particularly simple expansion,

$$
 \mathbb E\log|p_j|
 =-ay+\operatorname{Re}\left[-iaz+
 z^2(-ia_4+\tfrac12\mathbb E|m_j|^2)\right]+O(t^{5/2}).
$$

Indeed $(B_j^2)_{11}-(B_j)_{11}^2=|m_j|^2$ and the cubic mean vanishes.
Divide the block bound by $N$ and use subadditivity and (3) to obtain the
arc estimate in (4).

## 4. The two sides of the real diameter

Here $z=\pm t$ and $s$ can be real or imaginary. Cubic terms at imaginary $s$
need not preserve the flux. We use a smooth function close to the log of the
larger component and retain the cancellation of the second-order variance
near a tie.

### A block estimate for the full filter

Take
$N=\lfloor t^{-9/4}\rfloor$, $L=\lceil D t^{-1/2}\rceil$ with sufficiently large
fixed $D$. Let $J_n$ be $H_n$ evaluated using zeros outside the
radius $L$ about $n$, separately at each step. Thus $\det J_n=1$,
$\|J_n-H_n\|\le K e^{-c\sqrt L}$, and $\|J_n-A_n\|\le Kt^{5/2}$.
For this block only we can compare the two products without any continuity
assumption on their exponents. Expand each product about the same adapted steps
as in (5). In a term with $l\ge1$ error positions the telescoped difference
has $l$ choices for a difference factor of norm at most $K e^{-c\sqrt L}$,
and the other $l-1$ errors cost at most $(Kt^{5/2})^{l-1}$. The disjoint
interval estimate and the binomial sum give

$$
 \mathbb E\|S_N-J_N\cdots J_1\|
 \le K N e^{-c\sqrt L}\exp(KNt^2+KNt^{5/2})=o(1).                     \tag{7}
$$

The constants in the exponential can be taken independent of $D\ge1$ since the tail for $D=1$ is already $o(t^{5/2})$. Choose $D$ so $c\sqrt D$ exceeds the constant multiplying $Nt^2$.
Both product norms are at least one, so (7) also controls the difference of
expected log norms. No infinite product with $J_n$ will be used.

### One-step estimate

Choose an even integer $p\ge 8$ comparable to $t^{-1/4}$. For $v\ne0$ put

$$
 F_p(v)=p^{-1}\log(|v_1|^p+|v_2|^p),\qquad
 w_i=\frac{|v_i|^p}{|v_1|^p+|v_2|^p},\qquad
 Q_l(v)=w_1(v_2/v_1)^l+w_2\overline{(v_1/v_2)}^{\,l},\quad l=1,2.
$$

A weighted term with vanishing denominator is defined by continuity.
$F_p$ differs from $\log\|v\|_2$ by at most $\log\sqrt2$ and
$Q_l(Rv)=r^{-2l}Q_l(v)$. On a fixed annulus about the unit sphere the real
derivatives of $F_p$ of orders $j=1,2,3$ have norms $O(p^{j-1})$.
Indeed after division by the sum of powers each derivative of order $i$
of that sum costs at most $K_i p^i(\max |v_j|)^{-i}$.
Similarly the $Q_l$ are bounded with Lipschitz constant $O(p)$ on the unit
sphere, by differentiating their numerators and denominator, using $p\ge8$.

With $B_n=B(u_n,m_n)$ define
$W_n=zB_n+s^3M_{3,n}+z^2 B_{4,n}$. Uniformly for unit $v$,

$$
 \begin{aligned}
 F_p(J_n v)-F_p(v)
 \le{}& DF_p(v)[W_n v]\\
 &+t^2\left\{\frac{|m_n|^2}{2}
 -\operatorname{Re}\left(iu_n m_n Q_1(v)+\frac{m_n^2}2 Q_2(v)\right)\right\}
 +K t^{9/4}.
 \end{aligned} \tag{8}
$$

To see this, discard $R$ by invariance and use (2) and Taylor expansion of
$F_p(e^{W_n}v)$. All quadratic terms except those from $z B_n$ cost
$O(pt^{5/2})$, and the cubic remainder is $O(p^2t^3)$. Both fit the stated
error. For the remaining second derivative along $e^{x B_n}v$ with $x$ real,
differentiate the log of the sum of powers. With
$\ell_i(x)=\log|(e^{xB_n}v)_i|$, the coefficient of $x^2$ is

$$
 \tfrac12\sum_i w_i \ell_i''(0)
 +\tfrac p2 w_1w_2(\ell_1'(0)-\ell_2'(0))^2 .
$$

The first term gives exactly the braces in (8), using $B_n^2=(|m_n|^2-u_n^2)I$
and the conjugate form of the second row. For $\rho=|v_2/v_1|$ the difference
of the first derivatives is bounded by $|m_n|\,|\rho-\rho^{-1}|$.
The second term is $O(1/p)$ since
$w_1w_2\le e^{-p|\log\rho|}$ and
$|\rho-\rho^{-1}|\le 2|\log\rho| e^{|\log\rho|}$.
This gives $O(t^2/p)$ after multiplication by $z^2$. All formulas with a zero
component extend by continuity after weighting.

### The dependence of the entering vector

Start with any deterministic complex unit vector $v_1$ and put
$v_{n+1}=J_n v_n/\|J_n v_n\|_2$ (subscripts now denote time).
For $n>L$, $v_{n-L}$ uses only symbols through $n-1$.
Starting there, use normalized $A_j$ steps instead of $J_j$ for $L$ sites,
obtaining $v'_n$ measurable in $\mathcal F_{n-1}$. Each normalized map has
Lipschitz constant at most $1+Kt$ since the matrix is $R+O(t)$.
Indeed the distance after normalization of two images is at most their
distance divided by the geometric mean of their norms. The step replacement
costs $O(t^{5/2})$ and hence

$$
 \|v_n-v'_n\|_2\le K L t^{5/2}e^{KLt}.
$$

The mean linear term in (8) vanishes at $v'_n$ by conditional centering and
invariance of $F_p$ under diagonal phases, since $z,z^2$ are real. Substitution
costs $O(pt L t^{5/2})$ by the derivative bounds. The first $L$ sites cost
$O(t L/N)$ in the average. Both are $O(t^{9/4})$.

For either of the bounded coefficients $Y_n$ multiplying $Q_l$ in
(8), we have

$$
 \left|N^{-1}\sum_{n=1}^N\mathbb E[Y_n Q_l(v_n)]\right|
 \le K(1+L)(pt+1/N)=O(t^{1/4}).                                      \tag{9}
$$

In fact $Q_l(v_{n+1})=r^{-2l}Q_l(v_n)+O(pt)$.
For the mean of $Y$ sum this identity, using $r^{-2l}\ne1$ for $l=1,2$.
For each centered radius-$j$ piece go back $j+L$ steps and use the rotated
$Q_l(v_{n-j-L})$ instead, at cost $O((j+L)pt)$ times the norm of the piece.
That earlier vector is measurable through $n-j-1$ and independent of the
piece. The lost initial fraction is bounded by $(j+L)/N$. Summation with the
locality weights proves (9). The resonance $r^{-6}=1$ requires no division.

Because $F_p(cv)=\log|c|+F_p(v)$ for $c\ne0$, these increments telescope along normalized vectors.
Equations (3), (8) and (9) give for any fixed initial unit vector $v$

$$
 N^{-1}\mathbb E\log\|J_N\cdots J_1 v\|_2
 \le Ct^2+O(t^{9/4}+1/N).
$$

To pass to the operator norm, average $v$ uniformly on the complex unit sphere
in dimension two. Its squared projection onto a fixed top right singular
direction is uniform on $[0,1]$ (normalize two independent standard complex
Gaussians, whose squared moduli are independent exponentials). The average log
growth is thus at least the log operator norm minus $1/2$. This auxiliary
integration uses no change in the disorder law. Now apply (7) and subadditivity
to the original transformed product, proving the last line of (4).

## 5. Recovering a lower estimate from the free point

Fix $N$ for the moment. The scalar $g_N(s)=r^{-N}(S_N(s))_{11}$ is entire
and equals one at zero. The even entire function $g_N(s)g_N(-s)$ is entire in
$z=s^2$. Thus

$$
 U_N(z)=\frac1{2N}\mathbb E\log|g_N(s)g_N(-s)|
       =\frac1N\mathbb E\log|g_N(s)|
$$

is subharmonic. The second equality uses the sign symmetry, and local uniform
upper bounds on the log for fixed $N$ justify upper semicontinuity and the
submean inequality by reverse Fatou and integration. Near zero the entry is
uniformly nonzero for this fixed $N$, so $U_N$ is harmonic there. By (2) the
$s^2$ Taylor coefficient of $g_N$ is $\sum_{j=1}^N iu_j$. It follows that

$$
 U_N(z)=\operatorname{Re}(-iaz)+O_N(|z|^2).
$$

In particular $\Delta_N=U_N-H$ vanishes to second order there. Crucially (6)
gives $\Delta_N(z)\le K |z|^2$ on the entire small closed upper half-disk,
**uniformly in $N$**. We have only an upper bound, which is sufficient.

For any small radius $b_0>0$ apply the subharmonic boundary inequality in
the upper half-disk at $i\eta$, divide by $\eta$ and let $\eta\downarrow0$.
This gives

$$
 0\le \int_{-b_0}^{b_0} \Delta_N(x)(x^{-2}-b_0^{-2})\,dx
 +\frac2{b_0}\int_0^\pi \Delta_N(b_0 e^{i\theta})\sin\theta\,d\theta .       \tag{10}
$$

Here are the kernel details. With radius $b_0$, the boundary densities against
$dx$ and $d\theta$ are respectively

$$
 \frac{\eta}{\pi}
 \left(\frac1{x^2+\eta^2}-\frac{b_0^2}{b_0^4+\eta^2 x^2}\right),\qquad
 \frac{b_0^2-\eta^2}{2\pi}
 \left(\frac1{|b_0e^{i\theta}-i\eta|^2}
       -\frac1{|b_0e^{i\theta}+i\eta|^2}\right).
$$

For example, take the inward normal derivative divided by $2\pi$ of the disk
Green function
$\log |(b_0^2+i\eta z)/(b_0(z-i\eta))|$ minus its reflection with pole
$-i\eta$. It vanishes on both boundary pieces and has a unit log pole at
$i\eta$ in the domain. Green's formula gives the displayed densities for
harmonic extension. The maximum principle gives the inequality, first with
continuous boundary majorants, then by decreasing approximation of the
upper semicontinuous boundary values. Multiplying both densities by
$\pi/\eta$ gives the weights in (10) in the limit. Reverse Fatou applies
since the positive parts after weighting are bounded by integrable functions
using $\Delta_N(z)\le K |z|^2$, and $\Delta_N(i\eta)/\eta\to0$ for every fixed $N$.
As a normalization check, for the harmonic test function $\operatorname{Re}(z^2)$
the two terms on the right of (10) are $4b_0/3$ and $-4b_0/3$.

Now send $N$ to infinity at this **fixed** radius. Since the entry modulus is bounded by
the product norm, subadditivity gives
$\limsup_N \Delta_N(z)\le\Lambda(z)-H(z)$. The uniform upper bound again permits
reverse Fatou in (10), so (10) holds with $\Delta_N$ replaced everywhere by
$\Delta=\Lambda-H$. This direction needs neither convergence of entry logs nor
uniformity of the Taylor neighborhood in $N$.

Set $R_*=b_0$. On the semicircle outside $\sin\theta<R_*^{1/4}$, (4)
gives $\Delta\le K R_*^{2+1/4}$. On the omitted arcs $\Delta\le K R_*^2$ and the
integral of $\sin\theta$ is $O(R_*^{1/2})$. The whole arc term in (10)
is therefore bounded above by $K R_*^{1+1/4}$. On the diameter
$\Delta(x)=\Lambda(x)-Cx^2\le K|x|^{2+1/4}$, so the positive part of its
weighted integral has the same upper bound. By (10) this bounds the
weighted negative part as well. Since $x^{-2}-R_*^{-2}\ge 3/(4x^2)$
for $0<x<R_*/2$, we have obtained

$$
 \int_0^{R_*/2}\left|\frac{\Lambda(x)}{x^2}-C\right|\,dx
 \le K R_*^{5/4}.                                                    \tag{11}
$$

On each $h/2<s<h$, change variables $x=s^2$, so $ds\le dx/h$ there.
Taking $R_*=2h^2$ in (11) and summing the resulting geometric bounds over
successive halves proves the first assertion of (1). Its second assertion
is the positive real case of (4). The mean estimate forces values arbitrarily
close to $C$ at arbitrarily small positive couplings. The upper bound excludes
a larger upper limit. The exceptional measure estimate follows by integration
of the absolute discrepancy.

The lower estimate is for the infinite-length exponent itself. It controls
no individual exceptional coupling. In particular, it does not justify
interchanging the two limits in the question or transferring a lower bound
from a cutoff model.

## Appendix. Independent check of the proposed constant

The number is ancillary to the proof. The supplied verifier encloses $C$ by
the periodic trapezoid rule on $[-1,1]$ with $N=2048$ equally spaced points.
The integral in the question is the **mean** over this interval of the even
integrand $g(u)=b(u)^4/[18(2\cos(\pi u/6)-1)^2]$. Use the smooth periodic
extension with value zero at the joined endpoints.

For real $|u|<1$, set $\delta=1-|u|$. On the circle of radius $\delta/2$,
the real part of $1/(1-w^2)$ is at least $1/(3\delta)$ as in Section 2.
Also $\operatorname{Re}\cos(\pi w/6)\ge\sqrt3/2$ because
$|\operatorname{Re} w|\le1$. Thus $|g(w)|\le 9\exp(-4/(3\delta))$ on the
circle using the analytic interior formula. Cauchy's derivative estimate
and $\sup_{v>0}v^m e^{-v}=(m/e)^m$ give

$$
 \|g^{(m)}\|_\infty\le 9 m!(3m/4)^m=:D_m
$$

using $e>2$. Each nonzero Fourier coefficient of index $j$ is bounded
by $D_m/(\pi |j|)^m$ by integration by parts. The mean over the grid retains
only multiples of $N$. At $m=24$, the resulting absolute error is therefore
at most $4D_m/(3N)^m$, using $\sum_{j\ge1}j^{-m}\le2$.

The program uses integer outward rounding at scale $10^{60}$ and rational
arithmetic. It brackets $\pi$ by the alternating arctangent series in
$16\arctan(1/5)-4\arctan(1/239)$ (the identity follows by the tangent
addition rule and quadrant). For arguments in $[0,1]$ use the adjacent
partial sums through indices 30 and 31 of the cosine and negative exponential
series, starting at index zero. For $x=4u^2/(1-u^2)<80$ evaluate
$\exp(-x/128)$ then square seven times. Above that cutoff use
$0\le\exp(-x)\le(3/8)^{80}$. Monotonicity of cosine on this range and
positivity of the denominator justify the interval divisions. The resulting
certificate confirms the interval in the proposal by a different quadrature,

$$
 0.022288361236347016663240<C<0.022288361236347016663241 .
$$
