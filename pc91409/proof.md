# What an unsigned decomposition must hide about a CLE₄ loop

## 1. Result and scope

Fix $1<\alpha<\sqrt 2$. Use the unit disk, the zero-boundary GFF $\phi$ with Green function $\log |(1-z\bar w)/(z-w)|$, and the local circle-average limit $X=X_\alpha$ in [PC]. Write

$$
\beta=\alpha^2/2,\qquad b=2-\beta,\qquad d=3/2,\qquad
q=2/b,\qquad N_h=h^{-d},\quad v_h=h^b,\quad S_h=N_h v_h .
$$

In particular $1/2<\beta<1$, $4/3<q<2$, and $S_h=h^{1/2-\beta}\to\infty$. Mesh sizes are dyadic and tend to zero.

Assume a representation **with all the hypotheses of PC-91409**, on the original field. Write $\mathcal U$ for its unsigned data. Thus the positive finite $\mu_j$ are determined by their respective disjoint connected $C_j$, the family is finite above each positive diameter, $\mathbb E\sum_j\mu_j(D)^2<\infty$, and the signs are conditionally independent fair coins given $\mathcal U$. The data are measurable in $\phi$ and the signed sum equals $X$ in the stated local Sobolev sense for each permitted ordering. Use an unsigned enumeration throughout. We take one permitted ordering of the almost sure $H^s_{\rm loc}(D)$ series, $s<-1$. Evaluation on any countable family of tests is simultaneous, and finite linear combinations of these evaluations may then have random coefficients. All tests below are smooth with compact support in the disk.

Take the canonical **first layer** $A_{-\pi,\pi}(\phi)$ of this same field. For a fixed deterministic interior point, let $O$ be the loop interior containing it and $\Gamma=\partial O$. The point lies in such a component almost surely, by the CLE coupling and conformal invariance (the gasket has zero area by [ALS, Proposition 2.8]). The conclusions hold simultaneously for the countably many loops by using a dense set of target points.

For a deterministic open dyadic square $W$ with $\overline W\subset D$, let $P_h(W)$ be the bit pattern on its mesh-$h$ descendants. A bit equals one exactly when the **closed** cell lies in $O$. Take $W$ half-open for indexing its cells. In addition to $\mathcal U$ one may reveal all signs of sets of diameter at least a fixed $\delta>0$ and all signs of sets not contained in $W$ (using the open square). Denote this enlarged information by $\mathcal H$. A weaker disclosure selects the latter signs by $\mu_j(D\setminus W)>0$ if working only with measures. The statements apply also with just $\mathcal U$. In each case the revealed index set must be unsigned-measurable.

**Theorem 1 (conditional geometric information).** Write $p_h$ for the conditional probability of the *realized* pattern, i.e. the probability mass function given $\mathcal H$ evaluated at $P_h(W)$. Almost surely on $\Gamma\cap W\ne\varnothing$,

$$
\liminf_{h\downarrow0} h^{3/2}\log(1/p_h)>0. \tag{1}
$$

For windows whose intersection with the loop in $\overline W$ is covered by a compact subarc of finite upper $3/2$-dimensional Minkowski content, the corresponding limsup is finite. Such windows occur inside every open window hit by the loop. The constants may depend on the realization. The scale here is pointwise conditional information, with natural logarithms.

More generally, for any fixed sequence of lists based on $\mathcal H$ with $\log(\text{list size})=o(h^{-3/2})$, almost surely on a hit there are only finitely many meshes at which any entry gives the correct pattern. The same failure holds for lists approximating $x\mapsto\operatorname{dist}(x,O^c)$ uniformly on $W$ to error $h$. This includes Hausdorff approximation of $\overline D\setminus O$ at that precision. Independent auxiliary randomness in constructing the lists is harmless.

In particular no such decomposition can make a first-layer loop recoverable from the unsigned data, even on an event of positive probability. Nor can it leave the signs fair and independent given the unsigned data **and** that loop. More precisely the conditional sign law given the unsigned data and the loop is almost surely singular to the product coin law.

**Theorem 2 (mass and connectivity near the loop).** In every $W$ hit by $\Gamma$, there is a smaller window with compactly supported tests $0\le f_h\le1$ specified in Section 3, selected by the loop geometry alone. Their supports lie inside $O\cap W$ at distances between $h$ and $300h$ from $\Gamma$. Let $\sigma\pi$ be the CLE height in $O$, with $\sigma=\pm1$. Almost surely there are $c,a,B,\rho,C>0$ with $a<B$ such that for all sufficiently small meshes, with

$$
I_h=\{j:\ a v_h\le\mu_j(f_h)\le B v_h,\quad
                 \operatorname{diam}(C_j)\ge \rho h\},
$$

we have

$$
-\sigma\sum_{j\in I_h}\xi_j\mu_j(f_h)\ \ge\ c S_h,\qquad
(c/B)N_h\le |I_h|\le C N_h . \tag{2}
$$

In particular at least $(c/B)N_h$ distinct connected excursions with sign $-\sigma$ contribute at least $a h^{2-\alpha^2/2}$ each in this inner band and extend over distance at least $\rho h$. These are lower bounds on diameter and on mass in a test, with no upper bound on diameter relative to $h$. They do not say that an excursion crosses the loop. The sign is reversed because $\sin(\pi\alpha)<0$.

These are necessary conditions. The question does not require that $\mathcal U$ determine any GFF loop. Neither theorem rules out a representation whose signs carry the required microscopic information.

## 2. A local piece of the loop

We give details of the geometry used below, since the Hausdorff dimension alone would not give the required inner area estimate.

By [ALS, Sections 2.1–2.3, Theorems 2.4 and 2.6], $2\lambda=\pi$, the loops are simple, and conditionally on the local set and heights, the field in $O$ is an independent zero-boundary field there plus $\sigma\pi$. For the geometric statements alone use the radial exploration of [ASW, Sections 4.1–4.2] targeted at the chosen point. Its surrounding loop is traced on a driving Brownian excursion between consecutive levels of $\pi\mathbb Z$, up to the closing point.

Here is the local transfer to ordinary chordal SLE. At any deterministic rational time strictly inside a driving excursion the force point and tip in disk coordinates are distinct. Given the exploration up to that time, the continuation until collision follows radial $\mathrm{SLE}_4(-2)$ with this force point. We use the chordal description stated explicitly in [ASW, Section 4.1, property (1)]. With $\kappa=4$, the force weight is $\kappa-6$. Sending the force point to infinity gives chordal $\mathrm{SLE}_4$ up to time change by [SW, Theorem 3 and the observation just before it]. In the half-plane the force at infinity has no effect. One can stop on compact intervals before collision. We apply almost sure chordal properties at every such rational start **before** selecting the excursion that surrounds the target, with no conditioning on future success. Compact subarcs strictly inside the remaining excursion are in the interior of the chart, away from its endpoints and the earlier exploration. This uses the simple-loop and no-past-touch properties in [ASW]. A conformal change of target from zero makes no difference on these compact patches.

For a chordal trace $\eta$ in the upper half-plane, [LR, Theorem 1.1] gives finite positive $3/2$-dimensional Minkowski content for every nontrivial compact time subarc. By [PS, Theorem 1.1, Theorem 3.1 and Corollary 3.2], on **either** side the measures

$$
u^{-1/2}{\bf1}_{\{\operatorname{CR}(z,\mathbb H\setminus\eta)<u\}}
 {\bf1}_{\{\text{chosen side}\}}\,d^2 z
$$

converge vaguely almost surely to a positive constant times the natural occupation measure. The conformal radius is taken in the component containing $z$. In particular a compactly supported nonnegative continuous cutoff charging a subarc yields, by subtracting the limits at $u$ and $2u$, area at least a positive constant times $\sqrt u$ on that side with radius in $[u,2u]$. The occupation measure charges every neighborhood of an interior subarc by strict increase in [LR].

Consequently on a hit of $W$ we may select a dyadic square $V$ compactly inside $W$, with $\Gamma\cap V\ne\varnothing$, so that the following hold for all sufficiently small $h$.

* All of the loop close to $\overline V$ is part of one compact connected subarc $J$ compactly contained in $D$. The area of its $r$-neighborhood is at most $C\sqrt r$ for small $r$. In particular at most $C' r^{-d}$ grid cells of side $r$ meet $J$. Those cells form a connected set for corner-or-edge adjacency.
* Inside a compact subset of $V$ the area in $O$ with distance to $O^c$ between $10h$ and $200h$ is at least $c_0\sqrt h$.

Indeed choose a point of the arc away from the closing point and grid lines, then localize by simplicity. If a whole nontrivial compact subarc lay in the countable union of grid lines, Baire's theorem would put a nontrivial subarc on a single line, contradicting positive $3/2$-content after a locally bi-Lipschitz chart change. For the upper bound use local bi-Lipschitz maps on compact subarcs. For the lower bound restrict the half-plane chart to a small ball where distances are changed by factors in $[3m/4,5m/4]$ for some $m>0$, possible by continuity of the nonzero derivative. Localize the cutoff strictly inside that ball, where the relevant side maps into $O$. Other portions of either trace stay away there, after shrinking about the chosen point. The Koebe bounds $\operatorname{dist}\le\operatorname{CR}\le4\operatorname{dist}$ with $u=80h/m$ give image distances in $[15h,200h]$ as required. Area changes by bounded positive factors. We need only the local distances, with no identification of the two global slit domains.

All subsequent assertions for qualifying $V$ are obtained simultaneously over deterministic dyadic windows, integer upper bounds and positive rational lower bounds. The auxiliary exploration proves a property of the loop geometry. No additional randomness is used to define the decomposition.

## 3. The field in an inner band

Take a fixed smooth nonzero $0\le\zeta\le1$ supported in the ball of radius $1/4$ at zero. Use centers $x$ of mesh-$h$ cells in $V$ and put $\zeta_x(z)=\zeta((z-x)/h)$. Write $r(x)=\operatorname{dist}(x,O^c)$. Let $\psi$ be continuous piecewise linear, equal to one on $[6,210]$, zero outside $[3,250]$, and linear on the two intervening intervals. Use both tests

$$
 f_h=\sum_x {\bf1}_{\{6\le r(x)/h\le210\}}\zeta_x,\qquad
 g_h=\sum_x\psi(r(x)/h)\zeta_x .
$$

Bumps are disjoint. In both cases at least $c_1 N_h$ weights are one and at most $C_1 N_h$ are nonzero, by Section 2 and the Lipschitz property of distance. The same upper count holds for the larger band $2\le r(x)/h\le251$. Indeed the lower-area set is covered by cells whose centers have weight one. Each center in the larger band has its entire cell in the $253h$-neighborhood of $J$ for small enough $h$. For either test $F$,

$$
-\sigma X(F)\ \ge\ c_2 S_h \quad\text{eventually almost surely}. \tag{3}
$$

To verify this, first condition on the first layer and heights. On compact subsets of $O$ the local limit is the shifted chaos there. For precision, take a deterministic subsequence of the original approximations converging almost surely on all the countably many grid bumps. For almost every conditioning this still holds almost surely. Consider the bumps supported inside $O$. Under the conditional law the small circles then lie in $O$, where the shifted approximations converge in probability to the local chaos by [ALS, Section 2.2]. Uniqueness gives the assertion simultaneously. No independence of the excursion signs under this conditioning is being used.

Let $R(z)=\operatorname{CR}(z,O)$ and $G=G_O$. The mean density on the supports is $\sigma\sin(\pi\alpha)R^{-\beta}$. The covariance kernel after centering is

$$
(R(z)R(w))^{-\beta}
\left[\cos^2(\pi\alpha)\sinh(2\beta G(z,w))
 +\sin^2(\pi\alpha)(\cosh(2\beta G(z,w))-1)\right].
$$

These formulas follow by Gaussian exponentiation or [ALS, Section 2.2], since the centered cosine and sine have zero cross covariance. The bracket is bounded by $\sinh(2\beta G)$ for $G\ge0$. On the supports $R\asymp h$, so the mean after multiplication by $-\sigma$ is at least $c_3 S_h$.

We bound the variance directly. With $L=|z-w|$, the hyperbolic metric of curvature $-1$ has density $2/R$ and distance $s$ satisfying $e^{-G}=\tanh(s/2)$. See also [JSW, before Proposition 3.9]. Integrating along any path from $z$ and using that the distance to the boundary increases at most by arclength gives

$$
s\ge\tfrac12\log(1+L/(C h)).
$$

It follows that for $L\le h$ the bracket is at most $C(h/L)^{2\beta}$, and for $L\ge h$ at most $C(h/L)^{1/2}$. Indeed $\tanh(s/2)$ is bounded below by a constant times $L/h$ in the first range, and $-\log\tanh(s/2)\le C e^{-s}$ for $s$ bounded away from zero in the second. For fixed $z$, the integral of this bound over $L<\sqrt h$ is $O(h^2+h)$ since $2\beta<2$. Elsewhere it is bounded by $C h^{1/4}$ times the area of the support, which is $O(\sqrt h)$. Thus the variance divided by $S_h^2=h^{1-2\beta}$ is $O(h^{1/2}+h^{1/4})$. This is summable on dyadic meshes. Conditional Chebyshev and Borel–Cantelli prove (3). In particular we have not extended the domain monotonicity of [ALS, Theorem 4.3(ii)] past its stated range.

## 4. An area bound uniform over test shapes

For any fixed compact $K\subset D$, real $F\in C_c^\infty(D)$ with $|F|\le1$ supported in a set of area $m$ in $K$, and real $t$,

$$
 \mathbb E e^{tX(F)}\le C\exp(C m |t|^q). \tag{4}
$$

Constants may depend on $K,\alpha$. The exponent agrees with the moment growth of [JSW, Theorem 3.12]. We prove the area dependence because a constant varying with the shape of a thin set would be insufficient. The proof uses the circle version of the electrostatic bound underlying [JSW, Section 3.2].

For even $p\ge2$, expand the product of $p$ regularized sines into charges $\pm1$ with sum of absolute coefficient weights one. For distinct centers $z_i$ put $d_i=\min(r_0,\min_{j\ne i}|z_i-z_j|/3)$ with $0<r_0<\operatorname{dist}(K,\partial D)$. At regularization radius $\epsilon<r_0$, increase each circle radius to $s_i=\max(\epsilon,d_i)$. Whenever one radius changes, that circle is disjoint from all the others before and after enlargement. By harmonic averaging the cross covariances involving it do not change. The diagonal variance decreases by $\log(s_i/\epsilon)$. Nonnegative variance of the new signed sum therefore bounds the absolute normalized Gaussian expectation for any charges by $\prod_i s_i^{-\beta}\le\prod_i d_i^{-\beta}$.

Here are details of the integration. Take $m$ equal to the actual area of the supporting set, assuming $0<m\le |D|$, and put $u=\sqrt{m/p}$. Take independent uniform points there, and let $D_i$ be the nearest-neighbor distance. Up to a fixed factor per vertex,

$$
d_i^{-\beta}\le C u^{-\beta}\big(1+{\bf1}_{D_i<u}(u/D_i)^\beta\big).
$$

Expand the product. For $k$ active vertices draw their outgoing edges to their nearest neighbors. Except on a null set distances have no ties, so the only possible cycles are mutual pairs, by strict decrease around any longer cycle. With $l$ such pairs the number of graphs for fixed active vertices is at most $p^k/(2^l l!)$, by choosing the pairs and then arbitrary targets for the remaining active vertices. For each graph drop the nearest-neighbor constraints and keep the edge cutoffs. Integrate leaves first. Each directed tree edge costs at most $C u^2/m=C/p$, integrating in a disk around the parent. Each mutual pair costs at most $C/p$ as well, since its exponent is $2\beta<2$. Remaining roots have probability mass one. The graph thus costs at most $(C/p)^{k-l}$. Summing uses $\sum_l p^l/l!\le e^p$ and at most $2^p$ choices of active vertices. This proves

$$
\mathbb E |X(F)|^p\le \big(C m^{1-\beta/2}p^{\beta/2}\big)^p
$$

by integrating on the supporting set and passing to the local limit by Fatou. The case $m=0$ is immediate. Symmetry and the even exponential series now give (4). Explicitly its terms are bounded by $(C |t|m^{1/q}/p^{1/q})^p$ using $p!\ge(p/e)^p$. Beyond $p=(2C|t|m^{1/q})^q$ they sum geometrically, and the preceding sum is bounded by $C\exp(Cm|t|^q)$ by maximizing the logarithm of a term.

## 5. Uniform bounds conditional on the unsigned data

For a nonnegative test $F$ with values at most one use the nonnegative weights and function

$$
a_j(F)=\mu_j(F)/v_h,\qquad
L_h(F,\lambda)=\sum_j\log\cosh(\lambda a_j(F)).
$$

For each deterministic test, $\exp L_h(F,\lambda)$ is the conditional exponential moment of $X(F)/v_h$ at $\lambda$ given $\mathcal U$. Indeed square summability gives conditional convergence and the finite products at $2\lambda$ uniformly bound the conditional second moments of the exponentials for each fixed unsigned realization with square-summable masses, since $\log\cosh x\le x^2/2$. Consequently (4) gives

$$
\mathbb E\exp L_h(F,\lambda)\le C\exp(Cm h^{-2}\lambda^q),\qquad\lambda>0, \tag{5}
$$

using $bq=2$. Crucially $L_h$ increases under **pointwise** enlargement of the test by positivity. We only use (5) for deterministic envelopes. Tests chosen from the actual loop may depend on all signs.

Hereafter restrict to patches of Section 2 with fixed bounds on the number of grid cells meeting the connected subarc at every sufficiently fine dyadic scale and on the counts in Section 3. These bounds can be arbitrarily large integers. Work in a fixed compact neighborhood of $\overline V$ inside $W$ for tests and envelopes.

For a dyadic integer $M\ge 512$ fixed while $h\to0$, there is a deterministic family of envelopes $0\le E\le1$ such that each possible band of bumps in Section 3, including the larger band, lies where some $E=1$. They have

$$
\#\{E\}\le\exp(C_4 M^{-d}N_h),\qquad
|\operatorname{supp}E|\le C_5 M^{2-d}N_h h^2. \tag{6}
$$

Indeed the mesh-$Mh$ cells meeting $J$ form a connected set of at most $C(Mh)^{-d}$ cells. Count by choosing a starting cell in a bounded box and a walk traversing a spanning tree twice with eight choices per step. The polynomial factor in $(Mh)^{-1}$ is absorbed for small $h$. Add a fixed number of neighbor layers and take smooth cutoffs, for instance one minus the product of one minus each cell cutoff, multiplied by a fixed cutoff equal to one near $\overline V$. This explains both bounds with constants independent of $M$. Only sufficiently fine scales are used. At any one fixed such $M$ there are also at most $\exp(C_6 N_h)$ possible binary tests $f_h$, since each cover contains at most $C N_h$ eligible centers. The same count, with a changed constant, covers arbitrary choices of coefficients in $\{-1,0,1\}$ on those centers.

**Small parameter bound.** For every fixed $\eta>0$ one can choose a fixed $M$ and $\lambda_0>0$ such that almost surely eventually, simultaneously for all envelopes in (6),

$$
L_h(E,\lambda_0)\le \eta\lambda_0 N_h. \tag{7}
$$

Take $\lambda_0=k M^{-(2-d)/(q-1)}$, with $k>0$ small enough for $C C_5 M^{2-d}\lambda_0^q\le \eta\lambda_0/4$. Since

$$
 (2-d)/(q-1)=1/\beta-1/2<3/2=d,
$$

$M$ can be taken so large that $C_4 M^{-d}\le\eta\lambda_0/4$. Apply (5), Markov's inequality, a union bound and Borel–Cantelli. The eventual bound depends only on unsigned data and applies also to any nonnegative test dominated by such an envelope. It is here that the strict lower endpoint matters.

**Large parameter bound.** At any fixed coarse factor, say $M=512$, for each fixed $\Lambda\ge1$, almost surely eventually

$$
L_h(E,\Lambda)\le C_7\Lambda^q N_h \tag{8}
$$

for all those envelopes. This follows the same way, taking $C_7$ larger than the constants in (5) and (6) combined, independently of $\Lambda$. All parameter choices in uses of these bounds may be restricted to countable sequences.

Finally, for the actual field, almost surely eventually on every such fine cover,

$$
\sum_{x\ \mathrm{eligible}} |X(\zeta_x)|\le C_8 S_h. \tag{9}
$$

Here use $M=512$, allowing all centers in its enlarged cover near $V$. The sum is the maximum over the signed bump tests counted after (6). Apply (4) at $1/v_h$ and a union bound with $C_8$ large. This assertion uses the unconditional field law alone.

## 6. Proof of Theorem 1

Fix $V$, the integer geometry bounds and a positive rational lower bound $s$ for the constant in (3). We work on the event where these bounds hold eventually, **without conditioning on that event**. Use (7) with $\eta<s/8$. Of the signs revealed in passing from $\mathcal U$ to $\mathcal H$, only finitely many can contribute to tests supported in $\overline V$. Indeed a set reaching both $\overline V$ and outside $W$ has diameter at least $\operatorname{dist}(\overline V,W^c)>0$. The sum of all relevant revealed masses is almost surely finite and hence $o(S_h)$.

The remaining signs are product coins given $\mathcal H$, since the revealed indices were chosen from the unsigned data. For any $\mathcal H$-chosen nonnegative combination $F$ of these grid bumps supported in $\overline V$ and bounded by an envelope with (7), conditional Chernoff gives, when the revealed mass bound is at most $s S_h/8$,

$$
\mathbb P\big\{|X(F)|\ge s S_h/2\mid\mathcal H\big\}
  \le 2\exp(-\lambda_0 s N_h/4). \tag{10}
$$

Indeed one may omit any factors from the product of coshes, and the remaining threshold is at least $3s S_h/8$. Here and below we may discard candidates failing the support or envelope check, which is determined before observing the remaining signs. All tests used in (10) are finite linear combinations of the fixed grid bumps, so the identification with the distribution holds simultaneously by linearity. Auxiliary randomness independent of the original variables can be conditioned on throughout.

Suppose a list proposes functions $\widehat r$ with uniform error at most $\epsilon$ on $W$. Use the mesh $h=T\epsilon$ for a fixed large dyadic factor $T$ and form the proposed $g_h$ by replacing $r$ with $\widehat r$. For a successful proposal all relevant centers are in the larger band of Section 3. Its test passes the envelope check, and by (9) its evaluation differs from $X(g_h)$ by at most $C_8\operatorname{Lip}(\psi) S_h/T$. Take $T$ so large that this is at most $s S_h/2$. Thus a successful proposal forces a large evaluation in (10).

The same argument applies when a list proposes $P_\epsilon(W)$. For each entry take the union of its closed one-cells and use distance to the complement of that union. For the true entry this distance on $V$ is at most $r$ and at least $\min(r,\operatorname{dist}(\overline V,W^c))-2\epsilon$. This follows because a point more than $2\epsilon$ from both complements belongs to a closed cell inside $O$ in $W$. More precisely the same inclusion holds on the ball about each $x\in V$ of radius $\min(r(x),\operatorname{dist}(\overline V,W^c))-2\epsilon$ if positive. The possible truncation is irrelevant for the weights since $250h+2\epsilon<\operatorname{dist}(\overline V,W^c)$ eventually. Increase $T$ for this factor two.

In particular any fixed sequence of $\mathcal H$-based lists of length at most $\exp(\kappa N_\epsilon)$ for $\kappa<\lambda_0 s T^{-d}/4$ has only finitely many successes on the specified event. To see this, apply the union bound in (10) on the $\mathcal H$-measurable good events for (7) and revealed masses. The resulting probabilities are summable. Almost surely these good events eventually hold, and the geometric and field estimates are used only for the implication from success to a large evaluation. This also handles subexponential lists by truncation. For (1) list all patterns of conditional probability at least $\exp(-\kappa N_\epsilon)$. There are at most $\exp(\kappa N_\epsilon)$ of them. Taking a countable union over the bounds and patches proves the lower bound and list assertions.

For the upper bound, take windows as specified in Theorem 1. The cells meeting the covering subarc, which may extend outside the window, are connected and number at most $C N_h$. The choice of those cells and their bits in the window costs at most $\exp(C' N_h)$ possibilities by the walk count. The remaining cells have constant bit on each edge-connected component, since they avoid $\Gamma$. Removing $k$ vertices from the square grid inside the window leaves at most $1+4k$ such components. Thus with any fixed integer bound $C$ the entire code lies eventually in a deterministic family of size at most $\exp(C''N_h)$. The probability of realizing a member of that family with conditional mass below $\exp(-(C''+1)N_h)$ is at most $\exp(-N_h)$, by summing conditional probabilities. This proves the asserted finite limsup, also for random finite upper bounds by countable union.

For the singularity assertion, take $\mathcal H=\mathcal U$ and compare the true law of unsigned data, signs and loop with the law that keeps the joint unsigned data and loop but samples fresh product signs. Under the latter law reconstruct the field of the signed series on the countable grid bumps. The series exists there since the marginal on unsigned data and signs is unchanged. Conditional on the unsigned data and loop, the actual loop tests now pass the envelope check eventually and (10) applies with no revealed signs. Hence under this law the event $|X(g_h)|\ge sS_h$ eventually on any qualifying patch for any positive rational $s$ has probability zero. Under the true law the union of these events has probability one by (3). The absolute value avoids any need to know the CLE label. These are measurable events, using the finite envelope families, bump counts and a countable choice of parameters. Disintegrating this separating event over the common marginal proves singularity. This argument needs no recovery of $\phi$ from $X$.

## 7. Proof of Theorem 2

Use the binary test $f_h$ and abbreviate $a_j=a_j(f_h)$. As before fix the geometric bounds and $s>0$ for (3). Then $-\sigma\sum_j\xi_j a_j\ge sN_h$ eventually. We remove three classes of contributions.

**Large weights.** Use (7) with $\eta=s/16$. Since $\log\cosh x\ge x/2$ for $x\ge2$, taking $B=2/\lambda_0$ gives
$\sum_{a_j>B}a_j\le sN_h/8$.

**Small weights.** From (8) and $\log\cosh x\ge x^2/4$ for $0\le x\le1$,

$$
\sum_{a_j<1/\Lambda}a_j^2\le 4 C_7\Lambda^{q-2} N_h,\qquad
\#\{a_j\ge 1/\Lambda\}\le C_7\Lambda^q N_h/\log\cosh(1).
$$

For each possible deterministic binary test, the small-weight subset is unsigned-measurable. Given the unsigned data, the tail bound for its signed sum at $sN_h/4$ is at most

$$
2\exp\big(-s^2\Lambda^{2-q}N_h/(128 C_7)\big)
$$

on the good event for (8), by $\cosh x\le e^{x^2/2}$. Choose $\Lambda$ large enough to beat the $\exp(C_6N_h)$ choices of binary tests, possible since $q<2$, and with $a=1/\Lambda<B$. A conditional union bound and Borel–Cantelli show that even the actual selected test has small-weight signed sum of absolute value at most $sN_h/4$ eventually. This uses fixed-test conditional independence before selection. The complementary set of weights is finite, of cardinality at most $C_9 N_h$ with $C_9$ fixed. Removing those finitely many terms agrees with the convergent original series.

**Small diameters among the remaining weights.** We give the detail since an estimate for weights alone would not yield a diameter bound. For $0<\rho<1$ dyadic, any at most $C_9 N_h$ sets of diameter below $\rho h$ contributing positive mass to this test can be covered by the same number of mesh-$\rho h$ anchor cells and a fixed number of neighbor layers. Choose each anchor at a point of the set in the support of the test. All anchors lie in an enlargement of the fixed-factor cover of Section 5. There are at most $C_{10}\rho^{-2} N_h$ possible anchor cells per cover. Choose an unordered subset of at most $C_9 N_h$ of them. The number of choices, including that of the cover, is at most

$$
\exp(C_{11}(1+\log(1/\rho))N_h).
$$

This follows from $\binom nk\le(en/k)^k$, or by summing with a weight $\rho^{2k}$. The smooth envelopes $E'$ equal to one on the covered sets can be taken in a fixed compact neighborhood, with area at most $C_{12}\rho^2 N_h h^2$, by the same cutoff construction. Constants here are independent of small $\rho$.

Apply (5) at $\lambda=1/\rho$. The log of its right side is bounded by $\log C+C C_{12}\rho^{2-q}N_h$. Markov and the last counting bound give, for a sufficiently small fixed $\rho$, almost surely eventually

$$
 \max_{E'} L_h(E',1/\rho)\le (s/8)\rho^{-1}N_h .
$$

Indeed $\rho^{-1}$ dominates both $1+\log(1/\rho)$ and $\rho^{2-q}$. Decrease $\rho$ in the choice so that $a/\rho\ge2$. Each selected set of weight at least $a$ contributes at least $a_j/(2\rho)$ to this log product, by support and positivity. Thus the total weight removed from $[a,B]$ on account of small diameter is at most $sN_h/4$. This proof works for any choice of the anchor cells, including choices using all signs.

The three losses total at most $5sN_h/8$. This gives (2), for example with $c=s/4$ and $C=C_9$. The count for negative relative sign follows by bounding every favorable weight by $B$. Connectedness is retained throughout. The estimates use only support and diameter here and remain necessary even if the shapes are allowed to be disconnected.

## 8. Comparison and limits

* [PC] asks for exclusion of **every** representation and observes the two-test covariance identity. The bounds here use high moments, the original GFF coupling and concentration under the conditional coin law. They give exclusions without assigning any CLE label to an excursion or postulating that the excursion sets are local sets.
* [ALS, Theorem 1.2 and Section 3.2] starts the subunit construction with the same CLE layer. [ASW, Proposition 2] rules out a two-valued bounded-type thin local set with height gap below $2\lambda$. In this normalization the critical gap $\pi/\alpha$ falls below $\pi$ for $\alpha>1$. That fact alone gives neither (1) nor (2). Here even revealing arbitrary exterior signs and all large signs leaves the stated information cost. A loop independent of the signs conditionally on the unsigned data is excluded by singularity.
* [PS] and [LR] provide the geometric content, and [JSW] supplies the relevant moment context. The steps specific to the present argument are the one-sided shifted sine test, uniform control by positive coarser envelopes, and the two counting arguments. The neighboring Ising coupling [ALHL] and the gasket correlations [AL] concern other observables.
* At $\alpha=1$ the shifted sine mean vanishes and the strict exponent comparison in (7) becomes equality. [ALS, Remark 3.3] discusses that endpoint separately. At $\alpha=\sqrt2$ the mutual-pair integral used here ceases to be finite. There is no endpoint claim. No limit of tests on the boundary of the disk or on the loop is identified with a measure.
* The bounds leave open the case of genuinely sign-dependent geometry with sufficiently many contributing excursions. In particular no general implication from measurability in $\phi$ to measurability in $\mathcal U$ is assumed.

## References

[PC] [Physics Commons PC-91409](https://openrsi.foundation/openrsi-physics/commons/p/PC-091409/) and [Xiaotian Li's proposal, issue 13675](https://github.com/OpenRSI-Foundation/physics-commons/issues/13675).

[ALS] T. Alcalde López and A. Sepúlveda, [Excursion decomposition of the XOR-Ising model](https://arxiv.org/pdf/2602.06011v2).

[ASW] J. Aru, A. Sepúlveda and W. Werner, [On bounded-type thin local sets of the two-dimensional Gaussian free field](https://arxiv.org/pdf/1603.03362v3).

[SW] O. Schramm and D. B. Wilson, [SLE coordinate changes](https://arxiv.org/pdf/math/0505368v3).

[LR] G. F. Lawler and M. A. Rezaei, [Minkowski content and natural parameterization for the Schramm-Loewner evolution](https://arxiv.org/pdf/1211.4146v2).

[PS] E. Powell and A. Sepúlveda, [An elementary approach to quantum length of SLE](https://arxiv.org/pdf/2403.03902v2).

[JSW] J. Junnila, E. Saksman and C. Webb, [Imaginary multiplicative chaos: Moments, regularity and connections to the Ising model](https://arxiv.org/pdf/1806.02118v2).

[ALHL] T. Alcalde López, L. Heeney and M. Lis, [The Ising magnetisation field and the Gaussian free field](https://arxiv.org/pdf/2602.05886v1).

[AL] J. Aru and T. Lupu, [Renormalised two-point functions of CLE₄ gaskets](https://arxiv.org/abs/2604.15146).
