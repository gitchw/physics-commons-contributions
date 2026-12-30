# A density threshold for extensive tangential rings in the stationary disk equations

## 1. Result and scope

Consider the continuum equations (2) of [Fava, Ginelli and Mahault, v3](https://arxiv.org/pdf/2604.24232v3) (FGM). Work in their zero-flux tangential sector, Eqs. (C2) with odd $k$. The radius $R$ grows with illuminated area fraction $\gamma=\pi R^2/L^2$ fixed. All continuum coefficients below are fixed. The object of interest is order occupying a nonvanishing fraction of the disk. A microscopic light-edge layer alone does not count.

Write $m$ for the limiting mean density **inside** the illuminated disk. Define

$$
D=D_\rho+v_0\pi_0/\alpha,\qquad
a=\frac{v_0\pi_2}{2\alpha D},\quad
b=\frac{\pi_1D_\rho}{v_0},\quad
K=D_Q+ab,\quad
w^2=\frac{2\mu a^2}{\xi},\qquad
\rho_M=\rho_c-\frac{2w^2}{9}.
$$

Here $w$ denotes FGM's coefficient $\varpi$. Take $D,v_0,\alpha,a,D_Q,\mu,\xi>0$, $b\ge0$. The following results hold under the precise boundedness, sign and equation hypotheses below.

* **Exclusion and selection.** Every extensive limiting tangential ring requires $m>\rho_M$ and $\rho_M\ge0$ for nonnegative density. Its macroscopic disordered core has density $\rho_M$. Across the inner front the density increases by $2w^2/3$ and the nematic amplitude by $2w^2/(3a)$. There is just one ordered interval in the limiting radial profile. No monotonicity, single-front ansatz or strong convergence of the input profiles is required.
* **Density determines the width on that branch.** Let $Y>2/3$ be the unique solution of $m=\rho_c+w^2(Y^2-Y)$. The core radius divided by $R$ is
  $$
  s=\sqrt{3Y/2}\,\exp(2/3-Y).
  $$
  The fractional width $1-s$ refers to the support of limiting order. At fixed coefficients,
  $$
  1-s=\frac{3(m-\rho_M)}{4w^2}
  +O\big(((m-\rho_M)/w^2)^2\big)\qquad(m\downarrow\rho_M).
  $$
  Thus finite local contrast and continuously vanishing area are compatible.
* **Finite disk and sharpness.** In the unforced interior there is an explicit finite-radius exclusion estimate (§4). For fixed amplitude trace $y(1)=2/3$ and fixed $m,\rho_M>0$, regular interior solutions exist for sufficiently large radii, and every nonnegative family is extensive exactly for $m>\rho_M$. With $y(1)=1/3$ and $-2/9<(m-\rho_c)/w^2<-1/6$, one can instead have both a macroscopic ring and an edge layer of vanishing relative width at the very same data (§5). The light layer and exterior must still select traces in the full problem.
* **Global restriction.** Even with no exterior model beyond nonnegative mass, $\rho_0\ge\gamma m$. Section 6 strengthens this inequality for the FGM light field and bounded exterior anisotropy. It also gives a test of compatibility with the noise in the particle update.

These are necessary conditions on stationary profiles and an interior existence result. They do not identify the microscopic $\beta$ with $a$, $\kappa$ or any other coefficient, prove dynamical stability, or establish an onset value or transition type for the stochastic rods.

## 2. Exact reduction and hypotheses

Use $x=r/R$. Denote density by $\rho$ and the signed tangential component by $S=-2Q_{rr}$. For a tangential vortex $Q=(S/2)(e_\phi e_\phi^T-e_r e_r^T)$, $S\ge0$, in the amplitude convention of FGM. For now let primes in the next display mean derivatives in physical radius. With $\zeta=\kappa v_0/(\alpha D)$, the equations are

$$
(\rho-aS)'=2aS/r-\zeta g_R\rho,\qquad
D_Q(S''+S'/r-4S/r^2)+b(\rho''-\rho'/r)
 +[\mu(\rho-\rho_c)-\xi S^2/2]S=0. \tag{1}
$$

Indeed $p_r=D_\rho\rho'/v_0$ by zero flux, $(\nabla\cdot Q)_r=-S'/2-S/r$, and $-2$ times the radial component of the symmetric traceless velocity gradient is $-(p_r'-p_r/r)$. The tensor Laplacian has angular mode two. These identities give both signs and the factor of two in (1) directly from FGM (2).

From here on primes mean $x$ derivatives. Put

$$
y=\frac{aS}{w^2},\qquad h=\frac{\rho-aS-\rho_c}{w^2},\qquad
\epsilon^2=\frac{K}{\mu w^2R^2},\qquad
\mathcal L y=y''+y'/x-4y/x^2,\qquad f(y,h)=y(h+y-y^2).
$$

In the unforced disk the crucial identity is $\rho''-\rho'/x=w^2\mathcal L y$. Both gradient terms in (1) survive inside a front. With the light field the scaled equations are

$$
h'=2y/x+d,\qquad \epsilon^2\mathcal L y+f(y,h)=u,\quad
d=-\zeta R g_R(Rx)\rho/w^2,\qquad
u=-\frac{ab}{K}\epsilon^2(d'-d/x). \tag{2}
$$

The normalization also gives the exact running mass identity

$$
\big[x^2(\rho_c+w^2 h)\big]'=2x\rho+w^2x^2d . \tag{3}
$$

In particular at $d=0$, $\rho-aS$ equals the area mean up to that radius. An edge value measured *through* the light layer need not equal this mean.

**Bulk hypotheses.** Consider a sequence $\epsilon\to0$ of classical profiles on $0<x<1$, uniformly bounded in $y,h$, with $\rho\ge0$ and $y\ge0$ on compact subintervals for all sufficiently large radii. We allow (2) with general errors satisfying, on every such interval $I$,

$$
\|d\|_{L^1(I)}+\epsilon^{-1}\|u\|_{L^1(I)}\longrightarrow0. \tag{4}
$$

This includes the exact unforced interior, a field supported in a shrinking relative layer and the fixed physical width Gaussian of FGM Supplemental Material V when interior density derivatives grow at most polynomially in $R$ on these intervals. The latter follows by direct Gaussian tail bounds. No control of residuals in a vanishing relative neighborhood of the light edge or origin is used. Bounded profiles there prevent a singular concentration of mass.

One may also use **circular averages** of a stationary solution. Denote the local density and tensor by $\rho_{\rm loc}, Q$, let $S_{\rm loc}=-2Q_{rr}$, and take $\rho=\langle\rho_{\rm loc}\rangle_\phi$, $S=\langle S_{\rm loc}\rangle_\phi$. Angular derivatives of periodic polar components integrate to zero, the averaged radial flux vanishes by regularity and stationarity, and the same linear terms result. For example the radial tensor Laplacian contains $\partial_\phi^2 Q_{rr}-4\partial_\phi Q_{r\phi}-4Q_{rr}$ in its angular part. The second equation of (2) then has the additional term

$$
-\frac{a}{\mu w^4}
\left(
\left\langle[\mu(\rho_{\rm loc}-\rho_c)-\xi\,{\rm Tr}(Q^2)] S_{\rm loc}\right\rangle_\phi
 -[\mu(\rho-\rho_c)-\xi S^2/2]S
\right)
$$

on its right. Condition (4) must be checked for the total error. It is a strong closure requirement for nonradial states. The same caution applies to time averages if nonlinearities fluctuate. Stationarity of the mean alone gives no such estimate.

Pass to subsequences when necessary. Call a limit extensive if $\liminf 2\int_0^1 x y\,dx>0$ on the subsequence. The next argument classifies every subsequential profile, including those with zero integral.

## 3. Classification on the growing disk

### 3.1 A corrected energy

Let

$$
F(y,h)=hy^2/2+y^3/3-y^4/4,\quad E=\epsilon^2(y')^2/2+F,\quad
H=E+\epsilon^2 yy'/x-\epsilon^2 y^2/x^2 .
$$

Differentiating and using (2) gives

$$
H'=\frac{y^4-hy^2}{x}+\frac{6\epsilon^2 y^2}{x^3}
 +(y'+y/x)u+\frac12 y^2 d . \tag{5}
$$

In fact $E'=-\epsilon^2(y')^2/x+4\epsilon^2 yy'/x^2+y^3/x+y'u+y^2d/2$. The correction cancels the first two terms while replacing $y^3$ by $y^3-y f$.

On compact subintervals $\epsilon y'$ is uniformly bounded. To see this, rescale about any interior point $z$ by $x=z+\epsilon t$ and write $v(t)=y(x)$. Then

$$
\frac{d}{dt}(x\dot v)=x(u-f)+4\epsilon^2 v/x.
$$

On any fixed $t$ interval the integral of $|u|$ tends uniformly to zero by (4). An initial derivative bound somewhere on a unit interval follows from bounded $v$ and the mean value theorem. Integrating the last display propagates the bound throughout any fixed interval. It also gives equicontinuity along the sequence for $\dot v$ since the total error tends to zero.

Now $H-E=o(1)$ locally uniformly and the last two terms of (5) tend to zero in local $L^1$. Equations (2) and (5) give subsequential locally uniform convergence of $h,H,E$ to $h_*,E_*,E_*$, with locally Lipschitz limits. Indeed the increments are bounded by a constant times interval length plus a uniform $o(1)$ on each compact interval. In particular $h_*$ is nondecreasing. For any $z_j\to z\in(0,1)$ the preceding rescaling and diagonal compactness give, on a further subsequence, a bounded nonnegative entire solution

$$
\ddot v+f(v,h_*(z))=0,\qquad
\dot v^2/2+F(v,h_*(z))=E_*(z). \tag{6}
$$

The convergence is local in $C^1$ in $t$. The differential equation follows in integral form first, then classically.

### 3.2 No negative limiting energy

Set $p=h_*(z)$ and $e=E_*(z)$. For an entire orbit in (6), its infimum $l$ and supremum $U$ satisfy

$$
e=F(l,p)=F(U,p),\qquad f(l,p)\le0,\qquad f(U,p)\ge0 .
$$

This follows by translating sequences approaching each extremum to time zero and taking limits. Equation (6) bounds both derivatives needed for compactness. If $p\ge0$ and $l>0$, then $l\ge1$ by the sign at the minimum, and $f(v,p)<0$ for $v>l$. Hence $U=l$, $p=l^2-l$ and $e=l^3(3l-2)/12>0$. If $l=0$, then $e=0$. Thus a negative $e$ would require $p<0$.

Suppose $E_*(z)<0$. On $(0,z]$ we have $h_*\le p<0$, so (5) makes $E_*$ nondecreasing there. In particular $E_*\le E_*(z)<0$ throughout. Since $E\ge F\ge-Cy^2$ with a fixed $C$ by boundedness, for each $0<\delta<z$ this gives $y\ge c>0$ on $[\delta,z]$ eventually, with $c$ independent of $\delta$. Integrating (2) and passing to the limit gives $h_*(z)-h_*(\delta)\ge2c\log(z/\delta)$, contradicting boundedness. This proves $E_*\ge0$.

### 3.3 The two regions

If $e>0$, then $l>0$ and $p\le l^2-l$. Consequently

$$
0< e=F(l,p)\le l^3(3l-2)/12,
$$

so $l>2/3$. Again $f(v,p)<0$ for all $v>l$, forcing $U=l$. Every rescaling there is constant at the same upper root. On the open set $E_*>0$ we therefore have locally uniform convergence to

$$
y_*=\frac{1+\sqrt{1+4h_*}}2>2/3,\quad
h_*=y_*^2-y_*,\quad E_*=\frac{y_*^3(3y_*-2)}{12},\quad
h_*'=2y_*/x. \tag{7}
$$

Uniformity follows by applying (6) at any proposed sequence of discrepant points. On each component $y_*$ and hence $E_*$ increase strictly. No component can end inside $(0,1)$ on the right. Nor can a component start at zero, by the logarithmic divergence in $h_*$. Thus the positive set is empty or a single interval $(s,1)$ with $0<s<1$.

On the interior of the zero set, take any compact interval where $h_*\le0$. Integrating (5), using the uniform convergence of $h$ and bounded $y$, gives $\int y^4\,dx\to0$ there. Where $h_*>0$, an entire solution with $e=0$ is identically zero. Indeed a positive maximum limit $U$ would give $U^2\le p+U$, hence $F(U,p)\ge pU^2/4+U^3/12>0$. These two arguments cover the zero set up to endpoints since $h_*$ is nondecreasing. Boundedness gives local $L^1$ convergence to zero on its interior, and (2) makes $h_*$ constant there.

This proves convergence of $y$ and $\rho$ in every finite $L^p(0,1)$ along the extracted subsequence, by discarding arbitrarily small neighborhoods of the endpoints and front. If the positive set is empty the limiting density is constant. Otherwise continuity of $E_*$ and (7) force $y_*(s+)=2/3$, $h_*(s)=-2/9$. In the core the limiting density is therefore $\rho_M$. In the annulus it is $\rho_c+w^2 y_*^2$, with $S_*=w^2 y_*/a$. These statements concern the macroscopic limit. They do not require pointwise convergence at a defect or exclude isolated microscopic spikes.

### 3.4 Integrating the ordered branch

Equation (7) gives $(2y_*-1)y_*'=2y_*/x$, hence

$$
\log(x/s)=y_*(x)-2/3-\tfrac12\log(3y_*(x)/2),\qquad s<x<1. \tag{8}
$$

This fixes the integration constant of the large-radius branch in FGM (C4)–(C6) by resolving the missing inner matching condition. The limit at $1-$ is finite by boundedness. Calling it $Y$, we obtain the radius formula in §1. As $\rho_*=\rho_c+w^2(h_*+y_*)$ and $h_*'=2y_*/x$ almost everywhere, integration gives

$$
m=2\int_0^1 x\rho_*(x)\,dx=\rho_c+w^2 h_*(1-)
 =\rho_c+w^2(Y^2-Y). \tag{9}
$$

Here $1-$ is taken in the limiting **bulk** solution. In particular the contrast from core to bulk rim is $w^2(Y^2+2/9)>2w^2/3$. Differentiating the formulas at $Y=2/3$ gives the stated width expansion. The high-peak interpolation in FGM (5) assumes $\rho_R-\rho_c\gg w^2$. Its extension down to the core would miss the finite front contrast. The coexistence constants themselves have a planar precedent in [Bertin et al., §4](https://arxiv.org/pdf/1305.0772v1). Here curvature, the center and our identity (5) force their selection and a nonlinear mass law.

## 4. A finite-radius exclusion test

In §§4–5 set $d=u=0$ on the whole interior, $y\ge0$, $y=O(x^2)$, $y'=O(x)$ at zero and $h$ bounded. Take continuous traces at $1$ and put

$$
h_M=-2/9,\quad B=h(1),\quad M=\max_{[0,1]}y,\quad
A=2\int_0^1 xy(x)\,dx,\qquad m_R=\rho_c+w^2 B .
$$

The last equality with the disk mean follows from (3). Then for any $\delta>0$,

$$
A\le (B-h_M+\delta)_+ + 2M\epsilon\sqrt{3/(2\delta)}.
\tag{10}
$$

In particular $A\le (B-h_M)_++3(3M^2\epsilon^2/2)^{1/3}$ by taking $\delta=(3M^2\epsilon^2/2)^{1/3}$ for $M>0$. If $B<h_M$ take $\delta=h_M-B$ in (10) to obtain an $O(\epsilon)$ bound for a fixed deficit and bounded $M$.

To prove this, discard the trivial solution. Then $y>0$ in $(0,1)$ by uniqueness at an interior zero, and $h$ increases. On the initial interval $h\le h_M$ we have $H(0)=0$ and $H'\ge0$. Complete squares to get

$$
H=\tfrac12\epsilon^2(y'+y/x)^2-\tfrac32\epsilon^2 y^2/x^2
 -\tfrac12(h_M-h)y^2-\tfrac14 y^2(y-2/3)^2. \tag{11}
$$

Thus $y'+y/x$ never vanishes there and is positive since $xy$ starts at zero and is positive. In particular $xy'\ge(\sqrt3-1)y$. On the smaller initial interval $h\le h_M-\delta$ we have

$$
y'/y\ge\sqrt{3/x^2+\delta/\epsilon^2}-1/x
\ge\sqrt{2\delta/3}/\epsilon
$$

by minimizing in $1/x$. Integration up to its right endpoint bounds the contribution to $A$ by the second term of (10), even if the interval fills the disk. On the rest use $2xy=x^2h'\le h'$ to obtain the first term. Empty intervals contribute zero.

The exponent $2/3$ here is an upper-bound rate and no optimality is asserted. This estimate also applies after cutting an exactly unforced subdisk out of a larger system, using that subdisk's radius and mean. A Gaussian of nonzero tails requires the asymptotic error analysis instead.

## 5. Sharpness and nonuniqueness at fixed interior data

Prescribe $y(1)=J\ge0$ and $h(1)=B$, so the disk mean $m_R=m=\rho_c+w^2B$ is fixed. Use regularity at the center as in §4. This is the interior part of (1), with prescribed amplitude and mass. Here $J$ is a scalar rim amplitude, distinct from the physical flux vector in FGM. There is no imposed slope or matching to a dark state. Define

$$
J_0=\min(J,2/3),\qquad B_c(J)=h_M+\tfrac12(J_0-2/3)^2. \tag{12}
$$

For nonnegative amplitudes and fixed $J,B$, the following hold.

1. When $B\le h_M$, every family has vanishing macroscopic order.
2. When $B>h_M$, an extensive family exists for all sufficiently small $\epsilon$. If $J\ge2/3$ or $B>B_c(J)$ with $J>0$, every family is extensive in this regime.
3. For $0<J<2/3$ and $h_M<B<B_c(J)$ there are **two distinct families at identical data**. One has the bulk ring (8). In the other $A=O(\epsilon)$ and order is confined near the edge. For $J=0$ the zero solution always exists alongside the ring when $B>h_M$.

For example $J=1/3$ gives coexistence throughout $-2/9<B<-1/6$. The claim at $B=B_c(J)$ for $0<J<2/3$ is only existence of the extensive family. The sign of density for the constructed families is addressed below. Multiplicity of stationary solutions does not imply stability of either one.

### 5.1 A common existence argument

Choose $P\ge\max(1,J)$ with $P^2-P\ge B$. For $v\in C[0,1]$ let $t$ be $v$ clipped pointwise between continuous obstacles $0\le l\le U\le P$, initially $l=0$, $U=P$. For $x>0$ put

$$
p_t(x)=B-2\int_x^1 t(r)\,\frac{dr}{r},\qquad
G_t=-\epsilon^{-2} f(t,p_t).
$$

Define a map by

$$
(Tv)(x)=J x^2-x^2\int_x^1 z^{-5}\int_0^z r^3G_t(r)\,dr\,dz,\qquad
(Tv)(0)=0 . \tag{13}
$$

Writing $Tv=x^2 q$ gives $(x^5q')'=x^3G_t$, hence $\mathcal L(Tv)=G_t$. For fixed $\epsilon,P,B$ we have $|G_t|\le C(1+|\log x|)$ and differences satisfy the same bound multiplied by $\|v_1-v_2\|_\infty$ after increasing $C$. Thus $T$ is continuous, $Tv=O(x^2(1+|\log x|^2))$ and $(Tv)'=O(x(1+|\log x|^2))$ uniformly in the input. Its image is relatively compact by equicontinuity and lies in a closed ball mapped into itself. [Schauder's theorem, Laugesen Thm. 1.17](https://publish.illinois.edu/rlaugesen/files/2023/07/554-Lectures.pdf#page=23) gives a fixed point $y$.

Require the boundary values $0,J$ to lie between the obstacles at the respective endpoints. It suffices that for every clipped input

$$
\epsilon^2\mathcal L l+f(l,p_t)\ge0,\qquad
\epsilon^2\mathcal L U+f(U,p_t)\le0 .
$$

Indeed at a negative interior minimum of $y-l$, $\mathcal L(y-l)>0$ but $t=l$ there and the equation gives $\mathcal L(y-l)\le0$. The upper obstacle follows by reversing signs. Upward corners of $l$ cause no problem since $y-l$ cannot have a minimum where its derivative jumps down. For $0,P$ the signs hold since $p_t\le B$. Clipping is therefore inactive. Set $h=p_y$. The estimate at zero makes $h(0)$ finite. Substitution back into (13) gives $G_y=O(x^2(1+|\log x|^2))$, hence $y=O(x^2)$ and $y'=O(x)$, with constants here allowed to depend on $\epsilon$.

All regular solutions with $y\ge0$ obey $y\le P$ by the same maximum argument. Put $B_0=\min(B,h_M)$. If $h(0)<B_0$, integrate $xy'\ge(\sqrt3-1)y$ from §4 up to $h=B_0$, using $h'=2y/x$. This yields $h(0)\ge B_0-2P/(\sqrt3-1)$. Thus both profiles are bounded independently of $\epsilon$. Section 3 uses only boundedness of $\rho$ for the classification itself, so it applies before checking its sign.

### 5.2 Forcing or excluding a ring

For $B\le h_M$, (10) gives $A\to0$. Otherwise the compactness of $h,H,E$ in §3 extends up to $x=1$ here. For the bound on $\epsilon y'$ use the same rescaling on a left interval. Suppose there is a subsequence with zero limiting order. Then $h\to B$ and $E\to0$ uniformly on every $[c,1]$, $0<c<1$. Since $y$ converges to zero in integral on $[c,1]$ and reaches $J$ at $1$, for $J>0$ it must take the value $J_0$ somewhere in that interval. But

$$
F(J_0,B)=\tfrac12 J_0^2 [B-B_c(J)] .
$$

When positive, this contradicts $E\ge F$. Hence every such family is extensive. The bulk value $Y$ in (9) can differ from $J$.

### 5.3 An extensive family for every supercritical mass

Let $B>h_M$, even if the rim amplitude is zero. Choose $h_M<p<B$ and $c<1$ sufficiently close to one that $B+2P\log c>p$. Consider the even pulse $W$ satisfying

$$
W''+f(W,p)=0,\qquad W(0)=2/3,\quad W'(0)=0.
$$

It reaches zero at finite times $\pm T_p$ with nonzero slope. Indeed $F(2/3,p)>0$, $f(2/3,p)>0$ and $F(v,p)<F(2/3,p)$ for $0\le v<2/3$. For the last inequality, $p+v-v^2$ is concave and positive at $2/3$, so $F$ first decreases then increases, or increases throughout. The energy quadrature has only an integrable inverse square-root singularity at the peak.

Use $U=P$ and set $l(x)=k(x)W((x-c)/\epsilon)$ for $|x-c|\le\epsilon T_p$, zero elsewhere, with $k=\sqrt{c/x}$. For sufficiently small $\epsilon$ this pulse is interior, has upward corners and is bounded by $P$. On its support,

$$
\epsilon^2\mathcal L l+f(l,p_t)
=kW\left[p_t-p+(k-1)W-(k^2-1)W^2-\frac{15\epsilon^2}{4x^2}\right].
$$

Here $p_t\ge B+2P\log x$ and $k\to1$ uniformly on the support. The bracket is positive. Section 5.1 gives $y(c)\ge2/3$ and $h(c)\ge B+2P\log c>h_M$. If any subsequence had zero limiting order, it would have $h\to B$ and $E\to0$ on compact intervals. Integral convergence gives a point in $[c/2,c)$ with $y<2/3$, hence a crossing of $2/3$ on $[c/2,c]$, impossible since $F(2/3,B)>0$. Thus all subsequential limits have the same extensive profile.

### 5.4 A family confined to a boundary layer

Take $0<J<2/3$ and $B<B_c(J)$. Choose $B<p<B_c(J)<0$. Since

$$
F(v,p)=\tfrac12v^2[p-h_M-\tfrac12(v-2/3)^2]<0\qquad(0<v\le J),
$$

the increasing solution $W'=\sqrt{-2F(W,p)}$ with $W(0)=J$ exists on $(-\infty,0]$, satisfies $W''+f(W,p)=0$ and decays exponentially at $-\infty$. Indeed $W'/W$ is bounded above and bounded away from zero. Use $l=0$ and

$$
U(x)=x^2 W((x^2-1)/(2\epsilon)).
$$

Direct differentiation yields, for $0<x<1$,

$$
\frac{\epsilon^2\mathcal L U+f(U,p_t)}{x^2W}
=p_t-x^2p+x^2(1-x^2)W^2+6\epsilon W'/W .
$$

The first difference is at most $B-p<0$. The last two terms are uniformly $O(\epsilon)$ by exponential decay. Thus this is an upper obstacle for small $\epsilon$. For the resulting solution $A\le2\epsilon\int_{-\infty}^0 W(t)\,dt$ by change of variables. Combined with §5.3 this proves coexistence.

### 5.5 Density at the center

For the extensive and vanishing-order families just constructed, $h(0)\to h_M$ for an extensive family and $h(0)\to B$ for a family of vanishing order. Write $B_*$ for the corresponding target, which is negative for the nontrivial cases of vanishing order in §§5.2 and 5.4. For the latter family §5.4 even gives $B-h(0)=2\int_0^1 y/x\,dx=O(\epsilon)$.

For the remaining cases choose $z$ strictly inside the limiting core, which fills the disk for vanishing order. Then $h(z)\to B_*$ and $H(z)\to0$ by §3 and (3), and $h\le B_*/2<0$ on $[0,z]$ eventually. By (5),

$$
H(z)\ge (-B_*/2)\int_0^z y^2\,dx/x .
$$

If $h(0)\le B_*-\delta$ for fixed $\delta>0$ along a subsequence, $h$ reaches $B_*-\delta/2$ before $z$. In these remaining nontrivial cases $B_*\le h_M$. Up to that point $dy/dh\ge(\sqrt3-1)/2$ by (11) for a nontrivial solution. Hence $\int y^2\,dx/x=\tfrac12\int y\,dh$ on that interval is at least $(\sqrt3-1)\delta^2/32$, a contradiction. Monotonicity gives the other inequality. The identically zero solution has $h=B$ directly.

Thus for $\rho_c+w^2B_*>0$ the constructed densities are positive throughout the disk for sufficiently large $R$. Even $S\le\rho$ holds if $\rho_c+w^2B_*>w^2(1/a-1)_+P$, by $\rho-S=\rho_c+w^2h+w^2(1-1/a)y$. For the coexistence example one can take $P=1$ and the coefficients of §7. These results concern the interior. Slopes and the dark extension may discriminate between solutions sharing the same amplitude and mass.

### 5.6 A fully specified finite window

For $B=-1/5$, $J=1/3$, $P=1$ and **every** $0<\epsilon\le10^{-5}$ the two constructions give different solutions, already at finite radius. The bound is deliberately conservative. It certifies separation and does not estimate a minimum physical radius.

* In §5.3 take $p=-21/100$, $c=499/500$. Since $F(v,h_M)\le0=F(2/3,h_M)$, the energy difference from the peak dominates $(p-h_M)((2/3)^2-v^2)/2$. Thus $T_p\le\pi/(2\sqrt{p-h_M})<20$. The support lies in $[0.997,0.999]$, $|x-c|\le0.0002$ and $|k-1|\le|k^2-1|<0.001$. Hence $l\le1$ and $p_t-p\ge0.01-2(1-x)/x>0.003$. The two terms involving $k-1,k^2-1$ cost less than $0.002$ in total, and the curvature term costs less than $0.001$. The first solution has $y(c)\ge2/3$.
* In §5.4 take $p=-9/50$. The factorization there gives $1/10\le W'/W\le1/2$. Thus $(1-x^2)W^2\le(1-x^2)e^{-(1-x^2)/(10\epsilon)}/9\le10\epsilon/9$. The error in the upper obstacle is at most $(10/9+3)\epsilon<1/50=p-B$. The second solution has $y(c)\le1/3$.
* For either solution $h(0)>-9/10$. Otherwise $dy/dh\ge(\sqrt3-1)/2>0.36$ until $h=h_M$. Since $h\le-1/5$, (5) gives $H'\ge y^2/(5x)$. Integrating in $h$ through this increase of more than $2/3$ gives $H>0.36(2/3)^2/20=0.008$ from then on. On $[0.995,1]$ we have $h\ge B+2\log x\ge B-2(1-x)/x>h_M$. For $y\le3/4$, $F(y,h)\le y^2/90\le1/160$, and for $y\ge3/4$ it decreases since $h+y-y^2<0$. By (11), $|y'+y/x|>0.05/\epsilon$ on this interval. The derivative of $xy$ has constant sign and magnitude greater than $0.995\cdot0.05/\epsilon$, forcing a change larger than one, impossible. Thus both profiles satisfy $\rho>S\ge0$ for the coefficients in §7, since $1-w^2(9/10+1/50)>0$.

All decimal bounds in this argument are terminating rationals.

## 6. Global density and experimental tests

### A bound with leakage

Let $T=L/(2R)>1$ so $\gamma=\pi/(4T^2)$. Consider circular means on the inscribed disk $x<T$ in the square, in the convention of §2. For the exterior estimate we need only the first equation of (1) on a neighborhood of the edge and out to $T$, with $\zeta\ge0$, $G(x)=R g_R(Rx)\ge0$ and $\int_0^T G\,dx\le1+o(1)$. Assume that throughout $x_0\le x<T$ for some fixed $x_0<1$ the measured component satisfies

$$
|a S|\le \lambda\rho,\qquad 0\le\lambda<1 . \tag{14}
$$

For example $a<1$ and $|S|\le\rho$ suffice with $\lambda=a$. This is an explicit hypothesis on moment realizability. A truncated continuum dynamics need not preserve it. No nematic equation or angular symmetry is needed in the dark region. With these assumptions,

$$
\rho_0\ \ge\ \gamma m
\left[1+ e^{-\zeta/(1-\lambda)}
       \left(T^{2/(1+\lambda)}-1\right)\right]. \tag{15}
$$

In particular an extensive ring requires **strictly more** than the right hand side evaluated at $m=\rho_M$. If (14) cannot be justified, the unconditional mass test for nonnegative density is simply $\rho_0\ge\gamma m$.

For the proof write $q=\rho-aS$. Then $(1-\lambda)\rho\le q\le(1+\lambda)\rho$. The exact averaged flux gives

$$
q'=2(\rho-q)/x-\zeta G\rho
\ \ge\ -\left(\frac{2\lambda}{(1+\lambda)x}+
                  \frac{\zeta G}{1-\lambda}\right)q .
$$

Starting at any fixed $x_1\in(x_0,1)$, the integrating factor bounds $q(x)$ for $1<x<T$ from below by

$$
q(x_1)(x_1/x)^{2\lambda/(1+\lambda)}
\exp[-\zeta(1+o(1))/(1-\lambda)] .
$$

Use $\rho\ge q/(1+\lambda)$, integrate $2\gamma x\rho$ on $[1,T)$, first take the growing-system limit, then $x_1\uparrow1$. The starting pressure tends to $m$ by (9). The integral of $2x^{1-2\lambda/(1+\lambda)}/(1+\lambda)$ equals $T^{2/(1+\lambda)}-1$. Adding the disk and dropping the nonnegative mass in the four corners proves (15). The bound can be weak for $\lambda$ close to one.

For density scans, let $C$ be the multiplier of $m$ in (15), or $\gamma$ if only the disk is used. A ring requires $\rho_0/C>\rho_M$. Inverting (9) gives

$$
Y\le Y_{\max}=\frac{1+\sqrt{1+4(\rho_0/C-\rho_c)/w^2}}{2},
\qquad
1-s\le 1-\sqrt{3Y_{\max}/2}\,\exp(2/3-Y_{\max}).
$$

This makes the bound testable without obtaining a derivative of a noisy radial profile. It is one-sided and $\rho_0/C$ need not be attained. Changes of $\beta$ can also change the coefficients.

### A particle-level compatibility check

The synchronous microscopic update FGM (1) yields a separate constraint. Write $\eta$ for its uniform angular noise parameter, $v_0$ for its fixed step, and $\sigma=|\sin(2\pi\eta)/(2\pi\eta)|$ with value one at zero noise. For any smooth nonnegative radial weight $\psi$ supported in a compact subannulus of $0<x<1$, let $\rho,S$ now denote stationary **particle** density and signed tangential moment, averaged on circles. In any weak macroscopic limit,

$$
\left|\int \psi S x\,dx\right|\le\sigma\int \psi\rho x\,dx . \tag{16}
$$

Indeed, the signed particle weight is $-\cos(2\theta-2\phi)$, unchanged by a reversal. Replace the spatial test $\psi(r/R)e^{-2i\phi}$ at the new position by the one at the old position. Its Lipschitz constant is $O(1/R)$, giving error $O(v_0/R)$ per particle. Conditioning on the pre-noise update angle multiplies its second harmonic by $\sin(2\pi\eta)/(2\pi\eta)$. Taking absolute values, summing and dividing by $2\pi R^2$ proves (16) since $N/R^2$ stays fixed and the density is stationary. The argument uses no independence among neighboring pre-noise directions.

If the same limiting profiles are claimed for the rods and the continuum, (16) therefore requires

$$
\max_{2/3\le t\le Y}\frac{w^2 t}{a(\rho_c+w^2 t^2)}\le\sigma . \tag{17}
$$

The maximum lies at $\sqrt{\rho_c}/w$ clipped to the displayed interval. This is a conditional consistency test. Neither the gradient equation for $S$ nor the flux law (1) has been derived exactly from the rods. In particular (16) cannot be substituted into (14) at a microscopic light layer.

## 7. Example and interpretation

FGM Fig. 4 takes $v_0=\alpha=\mu=\pi_2=\rho_c=1$, $\pi_0=\pi_1=1/2$, $\xi=2$, $D_\rho=D_Q=1/100$ and $R/L=1/4$. In this normalization

$$
a=50/51,\quad w^2=2500/2601,\quad
\rho_M=18409/23409,\quad
\rho_*(s+)=33409/23409,\quad S_*(s+)=100/153 .
$$

For a disk mean of one, (9) gives $Y=1$ and $s=\sqrt{3/2}\exp(-1/3)$. This example fixes the **disk** mean separately from the global densities used for the figures. No coefficient was fitted to the microscopic runs. The predicted core in this stationary sector is below $\rho_c$ even for an extensive annulus. A persistent discrepancy can test the use of this sector, the scale separation, or the averaging error. It would not invalidate a finite-size observation.

To test selection in a growing system, record the disk mean, the signed tensor along the tangent, the extrapolated bulk profiles away from the light layer and the fraction of the disk occupied by order. Compare (8)–(9) on successively larger disks at fixed $\gamma$. A finite-width annulus below the bound, two separated macroscopic annuli, or a limiting core above $\rho_M$ would contradict the joint hypotheses. Profiles of a uniformly oriented band or an aster need not satisfy the tangential equation. Winding alone cannot distinguish a continuous loss of area from a discontinuity of local order. A microscopic torque law, branch stability and stationary selection as functions of $\beta,\rho_0$ remain open.
