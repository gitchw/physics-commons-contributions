# A last-exit bound for the high-dimensional Poisson vacant set

## Result and scale

Let the obstacles be closed balls of volume one with Poisson intensity $\Phi$, as in [PC-91578](https://openrsi.foundation/openrsi-physics/commons/p/PC-091578/). Write $r_d=\kappa_d^{-1/d}$, with $\kappa_d$ the Euclidean unit ball volume. Multiply lengths by $\sqrt d/r_d$. In these coordinates the obstacle radius is $\sqrt d$ and, at $\Phi=Cd$, the point process has intensity

$$
\lambda=\frac{Cd}{\kappa_d d^{d/2}}.
$$

Let $V$ be the open vacant set in these coordinates. Write $A(s)$ for the event of a continuous path in $V$ from zero to distance $s$.

**Theorem.** For $C=179/40$ there exist absolute $d_0,c,s_0>0$ such that for $d\ge d_0$ and $s\ge s_0$,

$$
\Pr_{Cd}(A(s))\le \exp(-cds).
$$

Consequently $\Phi_p(d)\le (179/40)d$ for all sufficiently large $d$. Indeed, open connected sets in Euclidean space are path connected, so an unbounded component at zero would give all these crossings. Adding Poisson points can only shrink $V$. In particular

$$
\limsup_{d\to\infty}\frac{\Phi_p(d)}{d}\le 4.475 .
$$

This improves the upper coefficient 5 in Charbonneau and Michelen, [arXiv:2611.07196v1](https://arxiv.org/pdf/2611.07196), Remark 2 and Appendix A.1 (CM below). The argument builds on their nearest-point count, Voronoi separation and integration over perturbed path samples. Three changes matter here.

* A last exit from a **union** of balls joins the next half of a block to a single member of the preceding half. The joining length equals the required separation, independently of the diameters of the two halves.
* Within a fixed block, slicing the test balls controls the displacement toward each nearby Voronoi face. The shift toward a near face is at most the squared perturbation radius divided by the pair distance, up to an arbitrarily small tolerance.
* A step directed toward old points can increase cap losses. Its component perpendicular to the earlier affine span then has less volume available. We charge these effects together.

All constants are for the original infinite-space problem. No assumption about critical exponents or numerical extrapolation enters the proof.

## 1. Last exits and the test integral

Use the constants

$$
\begin{aligned}
u&=11/20,\qquad v=613/1000,\qquad J=7,\qquad R_*=25/2,\\
(L_1,\ldots,L_7)&=(4.40,5.16,6.16,7.00,7.80,8.65,9.40),\\
R_j&=\sqrt{L_j^2-2u^2}\quad (1\le j\le J),\\
R_{J+1+i}&=R_*+i\quad(i\ge0).
\end{aligned}
$$

For $n=2^K$, $K\ge J$, label the leaves of a complete ordered binary tree by $0,\ldots,n-1$ from left to right. Height $j$ means a contiguous aligned block of $2^j$ leaves. Write $h(i,k)$ for the height of the smallest common block of distinct leaves. Every leaf has $2^{j-1}$ partners at height $j$.

**Extraction.** Set $B=\sum_{j\ge1}2^{-j}R_j<\infty$. A path in $A(2Bn)$ gives points $y_i$ in path order, $y_0=0$, with

$$
|y_i-y_k|\ge R_{h(i,k)} .
$$

For each internal node of height $j$, the first leaf of its right half is at distance exactly $R_j$ from some leaf of its left half. Call the latter its parent for the purpose of attaching points. Every leaf except zero has exactly one such attachment, to an earlier leaf. There are $n2^{-j}$ attachments of height $j$.

To see this, use a finite path ending at radius $2Bn$. Start a block with a point already chosen, recurse to construct its left half, and take the **last** time on the remaining path in the union of the closed radius-$R_j$ balls about the left-half points. The current point is in the union. The distance from zero to any chosen point is at most the sum of the attachment lengths used so far. Adding the pending length $R_j$ still gives at most the full sum $n\sum_{h=1}^K 2^{-h}R_h\le Bn$, so the endpoint is outside the union. Thus the last time is a boundary point, at distance at least $R_j$ from every left point and exactly $R_j$ from one. Start the right half there and recurse on the remaining path. All its later points stay outside that union. The single-leaf recursion requires no action. This proves both properties, even for paths with many returns. The number of choices of parents has logarithm at most $n\sum_{j\ge1}2^{-j}(j-1)\log 2=n\log 2$.

Fix a small $\epsilon>0$. For each parent choice integrate in test centers $z_0,\ldots,z_{n-1}$, using Lebesgue measure divided by $\kappa_d u^d$ at each point. Impose the following domain restrictions, with $D_{ik}=|z_i-z_k|$.

1. $|z_0|\le u$.
2. For $j=h(i,k)\le J$, require $D_{ik}\ge L_j-\epsilon$, and also $D_{ik}\le L_j+\epsilon$ for an attachment.
3. For $j>J$, require $D_{ik}\ge R_j-2u$, and also $D_{ik}\le R_j+2u$ for an attachment.

For each leaf $i$ require a witness $x$ in $V$ with $|x-z_i|\le u$ and

$$
\left|\left\langle x-z_i,\frac{z_k-z_i}{D_{ik}}\right\rangle\right|
 \le \frac{u^2}{D_{ik}}+\epsilon
 \qquad (h(i,k)\le J,\ k\ne i). \tag{1}
$$

Let $X$ be the sum over parent choices of the integral of the indicator that **every** leaf has a witness. These tests are measurable. A witness can be moved slightly toward its center to make the inequalities strict while staying vacant, and then approximated by a rational point.

On $A(2Bn)$ we have

$$
X\ge(1-o_d(1))^n \tag{2}
$$

uniformly in $K$ for fixed $\epsilon$. In fact take $z_i=y_i+\eta_i$ with each $\eta_i$ uniform in the radius-$u$ ball. In each height-$J$ block retain perturbations with squared norms within $\delta$ of $u^2$, with projections of magnitude at most $\delta$ onto the original pair directions incident to that leaf, and with pairwise inner products of magnitude at most $\delta$. At each successive choice only a bounded number of directions is involved. The retained fraction is at least $1-o_d(1)$ by radial concentration and the coordinate variance $u^2/(d+2)$, uniformly over preceding retained choices. All original distances within such a block are bounded by the sum of its finitely many edge lengths. Hence there

$$
D_{ik}^2=|y_i-y_k|^2+2u^2+O(\delta),\qquad
\langle y_i-z_i,z_k-z_i\rangle=u^2+O(\delta).
$$

Taking $\delta$ small enough proves the near restrictions and (1) with $x=y_i$. The distant restrictions follow from the triangle inequality. The normalized integral for this choice of parents alone proves (2).

## 2. The cost of one test, with projections fixed

Partition space into the Voronoi cells of the fixed $z_i$, breaking ties measurably. Test leaf $i$ using only Poisson points in its cell. This enlarges the event and makes the tests independent. Translate $z_i$ to zero and denote its cell by $W$. Let $F_d(t)$ be the probability that $\sqrt d$ times the first coordinate of a uniform unit-ball point is at least $t$. Put $Q(t)=\Pr(N(0,1)\ge t)$.

Let $H$ span the directions in (1), $E=H^\perp$, $m=\dim E$, so $d-127\le m\le d$. Round the projection of a witness onto $H$ to a point $w$ of a $d^{-2}$-net of its radius-$u$ ball. Such a net has at most $(1+2ud^2)^{127}$ points by maximal packing. Keep only $w$ satisfying (1) with error increased by $d^{-2}$. With $R=\sqrt d-d^{-2}$, the rounded point in $w+E$ has distance at least $R$ from every retained process point and is within distance $u$ of $w$.

In each such plane count the closest feasible point to $w$, using closed constraints of distance at least $R$. For the plane obtained by rounding an actual witness, such a minimum exists and lies within distance $u$ of $w$. For **any** such candidate $x$, its displacements in the near directions are exactly those of $w$. To bound the full displacement by $u+d^{-2}$, use the following cutoff when counting candidates.

$$
|x-w|\le b_w=\min\{u,\sqrt{(u+d^{-2})^2-|w|^2}\}.
$$

The rounded witness meets this cutoff, and so does a closest point. Thus the fraction of the radius-$R$ ball about a counted point lying outside $W$ is bounded by

$$
\begin{aligned}
e_i={}&
\sum_{k\ne i,\, h(i,k)\le J}
 F_d\left(D_{ik}/2-u^2/D_{ik}-\epsilon-d^{-2}\right)\\
&+\sum_{j=J+1}^{K}2^{j-1}F_d(R_j/2-2u-d^{-2}).
\end{aligned} \tag{3}
$$

This is a union bound over faces at distances $D_{ik}/2$ from the test center. All arguments are positive for small $\epsilon$ and large $d$, and the factor $\sqrt d/R\ge1$ in the exact cap argument can be dropped.

We show that the probability of the single-cell test is at most

$$
\exp\{d[-C+G+Ce_i+o_d(1)]\}. \tag{4}
$$

Here $G$ is defined below. We include the slice calculation because restricting to a plane changes both the normals and the dimension in CM's count.

### Candidate count

Let $P$ be orthogonal projection onto $E$. Almost surely at each intersection of $k$ active sphere boundaries in this plane, $k\le m$ and their projected normals are independent. One way to see this is to reveal centers successively. The first section is a sphere or empty except for tangency, and each further section of the existing sphere is a lower-dimensional sphere or empty except at a critical value of squared distance. For a positive-dimensional sphere, tangency requires the new center's distances to its nearest or farthest point on the sphere to equal $R$. These level sets have measure zero, as is seen by resolving the center along its affine span and orthogonal complement. A zero-dimensional section is a finite set which no new boundary hits almost surely. This applies to all tuples by local finiteness and absolute continuity.

For a closest point $x$ let the active centers be $p_l=x-Rn_l$, where $n_l$ are unit normals, $1\le l\le k$, and write $N$ for their row matrix. At a minimum

$$
x=w+PN^\top b,\qquad b_l\ge0 .
$$

Indeed any direction in $E$ with nonnegative inner products against the normals is feasible for a short straight step by the squared distance formula. Inactive constraints stay slack locally. Duality of finite-dimensional cones gives the representation. If $k<m$, take a nonzero tangent vector and a curve in the active intersection with that velocity. Differentiating the active equations twice shows that the second derivative of half the squared objective along this curve is the squared speed times $1-\sum_l b_l/R$, so $\sum_l b_l\le R$. If $k=0$, the candidate is $w$.

Put $H_N=NPN^\top$, $\beta=\sum_l b_l$. For $k<m$ put $D_k(b)=(1-\beta/R)_+^{m-k}$ and for $k=m$ put $D_m(b)=1$. On the allowed domain, the map $(n_l,b_l)_{l=1}^k\mapsto(p_l)_{l=1}^k$ has absolute Jacobian

$$
R^{k(d-1)}\det(H_N)D_k(b).
$$

For detail, adjoin $x$ varying in $w+E$ and append the output $x-w-PN^\top b$ in $E$. Eliminating $x$ by this last output has unit determinant. In the other elimination order, resolve each $dp_l$ along the tangent space at $n_l$ and its normal. Eliminating tangent variables gives the factor $R^{k(d-1)}$. The normal outputs on $dx$ are $N|_E$, and the appended output on $db$ is $-PN^\top$. Its coefficient on $dx$ after elimination is

$$
(1-\beta/R) I_E+ R^{-1}\sum_l b_l (Pn_l)(Pn_l)^\top .
$$

Splitting $E$ into the projected normal span and its complement gives the two normal determinants with product $\det H_N$ and the stated tangent power.

Use the equal-dimensional area formula, counting all preimages with the cutoff, and the Poisson factorial moment formula for unordered $k$-tuples (equivalently condition on the Poisson count in a bounded region containing all relevant balls and integrate the independent uniform points). For each preimage the remaining process must avoid the intersection of $W$ with the open radius-$R$ ball about $x$. Since $\lambda\kappa_d R^d=Cd(1-o(1))$, its avoidance probability is at most $\exp\{d[-C+Ce_i+o(1)]\}$ uniformly, using $\max(0,1-e_i)$ as a lower bound on the inside fraction. After taking out this factor we can discard cell restrictions on active centers and relax $b_w$ to $u$. The finite net gives a factor $\exp(o(d))$. The Jacobian is with respect to surface area on each unit sphere, of total area $d\kappa_d$. As $\lambda d\kappa_d R^{d-1}\le Cd\,(d/R)$, the remaining sum is bounded by

$$
\sum_{k=0}^m\frac{(Cd)^k}{k!}(d/R)^k
 \mathbb E\left[\det H_N
 \int_{b\ge0,\ |PN^\top b|\le u}D_k(b)\,db\right], \tag{5}
$$

with independent uniform normals and zeroth term one.

### Exponential rate

Write $(m)_k=m!/(m-k)!$. Successive orthogonal projection of independent normals gives $\mathbb E\det H_N=(m)_k/d^k$. For $k<m$ split at $\beta=vR$. On the lower piece drop the norm constraint. Integrating the simplex sections gives

$$
\int_{b\ge0,\ \beta\le vR} (1-\beta/R)^{m-k} db
 =\frac{R^k}{(m)_k}\Pr(\mathrm{Bin}(m,v)\ge k)
$$

for $k\ge1$, by the beta integral. Thus the lower piece of this term in (5) is at most $(Cd)^k\Pr(\mathrm{Bin}(m,v)\ge k)/k!$.

On the upper piece bound $D_k$ by $(1-v)^{m-k}$ and drop the sum restriction. Use this bound for the whole term when $k=m$. Averaging all row sign changes gives $2^{-k}$ times the full ellipsoid volume, since the determinant is invariant. By Cauchy-Schwarz this yields at most

$$
\frac{(Cd)^k}{k!}(d/R)^k(1-v)^{m-k}
 \kappa_k (u/2)^k \sqrt{(m)_k/d^k}.
$$

For $\alpha=k/d$, Stirling's formula and the binomial Chernoff bound now give the two rates

$$
\begin{aligned}
I_0(\alpha)&=\alpha\log(Ce/\alpha)
 -\mathbf 1_{\alpha>v}\left[\alpha\log(\alpha/v)
 +(1-\alpha)\log((1-\alpha)/(1-v))\right],\\
I_1(\alpha)&=\alpha\log(Cu)+\alpha+\tfrac{\alpha}{2}\log(\pi/2)
 -\tfrac{3\alpha}{2}\log\alpha-\tfrac{1-\alpha}{2}\log(1-\alpha)
 +(1-\alpha)\log(1-v).
\end{aligned}
$$

The endpoints are by continuity. The error in the log divided by $d$ is uniform since $d-m\le127$, the factorial errors are $O(\log d)$ and the entropy functions are uniformly continuous. There are only $O(d)$ terms. Differentiating on $[0,1]$ gives the maxima at the unique interior roots

$$
(1-v)a_0^2=Cv(1-a_0),\qquad
2(1-v)^2a_1^3=\pi(Cu)^2(1-a_1)
$$

with $a_0>v$ as $C>1$. Thus (4) holds for

$$
G=\max\left\{a_0+\log\frac{1-v}{1-a_0},
\quad a_1+\log\frac{1-v}{\sqrt{1-a_1}}\right\}. \tag{6}
$$

## 3. Integrating the overlaps and the step directions

We bound $\mathbb E X$ by first fixing the centers, using (4) independently in each cell, then integrating. The density of $\sqrt d$ times the first coordinate of a uniform unit-ball point is proportional to $(1-t^2/d)_+^{(d-1)/2}$. Normalization and dominated convergence give uniform convergence of $F_d$ to $Q$ and a bound $F_d(t)\le A\exp(-t^2/8)$ for $t\ge0$ with an absolute $A$ for large $d$.

The distant part of $C\sum_i e_i/n$ is therefore bounded in the limit by

$$
T_E=C\sum_{i\ge0}2^{J+i} Q((R_*+i)/2-2u).
$$

This use of convergence is uniform in $K$ by summability of the dominating series. Each distant attachment can use the full ball of its allowed upper radius, giving cost per leaf at most

$$
T_H=\sum_{i\ge0}2^{-(J+1+i)}\log\frac{R_*+i+2u}{u}.
$$

Here and below a cost is a logarithm divided by $d$, with per-leaf averages also divided by $n$.

For near pairs define the decreasing function

$$
p(D)=2C\, Q(D/2-u^2/D).
$$

Charge the pair once, when its later point is inserted. This includes both directed terms of (3). On the near domain the error per leaf in replacing these terms by $p(D)$ tends to zero as first $d\to\infty$ and then $\epsilon\downarrow0$, uniformly in $K$, since there are at most 127 near partners.

### One insertion

Within a height-$J$ block, insert the centers in order. For an attachment of height $j\le J$, let $z$ be the new point, $z_p$ its parent, $t=L_j$, and $M$ the linear span of previous centers of this block translated by $-z_p$. Put

$$
a=\frac{|\operatorname{proj}_M(z-z_p)|}{|z-z_p|}\in[0,1].
$$

The parent pair costs at most $p(t)+o_\epsilon(1)$. To describe all other earlier points, label a new leaf by its zero-based index $b$ within this block, $1\le b<2^J$. Its attachment height $j$ is one plus the number of trailing zero bits of $b$.

* The parent lies in the preceding half of size $2^{j-1}$. For every $1\le k<j$ this half contains $2^{k-1}$ partners of the parent at height $k$. Their height relative to the new point is $j$.
* For $k>j$ an earlier sibling block of size $2^{k-1}$ occurs exactly when bit $k-1$ of $b$ is one (bit zero is least significant). Its points are at height $k$ from both the parent and the new point.

For either group put $w=L_k$. An earlier point of that group is at distance $q\ge w-\epsilon$ from the parent and at least $\max(t,w)-\epsilon$ from the new point. If $l=|z-z_p|$, its squared distance to $z$ is also at least $l^2+q^2-2lqa$, by orthogonal projection. Thus its distance is at least $D_{jk}(a)-o_\epsilon(1)$, uniformly, where

$$
D_{jk}(a)=\sqrt{\max\{t^2,w^2,t^2+w^2-2twa\}}. \tag{7}
$$

Indeed at zero tolerance the quadratic is minimized over $q\ge w$ at $\max(w,ta)$. If $ta>w$ the third entry in the maximum is already below $t^2$. The perturbed bound follows by continuity on bounded parameter sets, since these blocks have bounded diameter.

For the interval $a\in[A,B']$, the conditional normalized volume of the step has cost at most

$$
\log((t+\epsilon)/u)+\tfrac12\log(1-A^2)+o_d(1)
$$

for fixed $A<1$. To see this, integrate the projection in a ball of radius $t+\epsilon$ in $M$, and the perpendicular part in a ball of radius $(t+\epsilon)\sqrt{1-A^2}$. The dimension of $M$ is at most 127, so the unit-volume factors relative to $\kappa_d$ cost $O(\log d)$ in the unscaled logarithm. This bound is uniform over the preceding centers, including degenerate spans.

### Angular intervals and averaging

Let $S$ be the subset of $\{j+1,\ldots,J\}$ with the indicated bits set. For $r=0,\ldots,99$ take $A=r/200$ and $B'=(r+1)/200$. Extend the last interval to $1$ for the volume estimate, retaining $B'=1/2$ for the cap estimate. This is valid since (7) is constant once $a\ge1/2$. Set

$$
\begin{aligned}
W_{j,S}&=\max_{0\le r<100}\Big\{
\tfrac12\log(1-A^2)+p(L_j)\\
&+\sum_{k\in\{1,\ldots,j-1\}\cup S}2^{k-1}p(D_{jk}(B'))\Big\},\\
H_j&=2^{-j}\left(\log(L_j/u)+
 2^{-(J-j)}\sum_{S\subseteq\{j+1,\ldots,J\}}W_{j,S}\right).
\end{aligned} \tag{8}
$$

The maximum is an upper bound because the volume bound uses the left endpoint and the cap bound the right. The sum of at most 100 interval integrals adds at most $(\log100)/d$ per insertion. Every subset occurs exactly once for that height in each block of $2^J$ points. In particular, averaging the **maxima** in (8) counts all the insertion costs.

In the product of the single-cell bounds (4), assign each near-pair exponential factor to the later variable. Integrate out the variables in reverse order. Each bound just obtained is uniform in the earlier positions. Distant attachments, which introduce the first point of a height-$J$ block, have no earlier near neighbor. The very first point has normalized volume one. The parent-choice factor contributes at most $(\log 2)/d$ per leaf. This proves

$$
\limsup_{\epsilon\downarrow0}\limsup_{d\to\infty}
\sup_{K\ge J}\frac{\log\mathbb E X}{dn}
\ \le\ -C+G+\sum_{j=1}^{J}H_j+T_H+T_E . \tag{9}
$$

## 4. A strict gap and infinite distance

Jensen's inequality with weights $2^{-1-i}$ gives $T_H\le 2^{-J}\log((R_*+2u+1)/u)$. Put $x=R_*/2-2u$. For $y\ge x$, translating the normal integral bounds $Q(y+1/2)/Q(y)$ by $\exp(-x/2-1/8)$. Twice this last number is below $1/6$, giving $T_E\le (6/5)C2^JQ(x)$.

The rational bounds proved below give

$$
G+\sum_{j=1}^{J}H_j+T_H+T_E
 \le 4.471825387 < 179/40 .
$$

By (9) choose $\epsilon$ sufficiently small, then $d$ sufficiently large. From (2) and Markov's inequality, uniformly in $K\ge J$,

$$
\Pr_{Cd}(A(2Bn))\le \exp(-0.001dn).
$$

Here the logarithmic loss from (2) divided by $dn$ tends to zero. For $s\ge 2B\,2^J$ choose $n$ the largest power of two with $2Bn\le s$. Then $n>s/(4B)$ and a crossing to $s$ includes one to $2Bn$. This proves the theorem.

## 5. Reproducing the scalar certificate

Run `python -B verify.py` from this directory and compare with [check_output.txt](check_output.txt). The [code](verify.py) uses integers and rational numbers. The following details specify its rounding directions.

1. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ with 12 and 13 terms of the alternating series gives $3.14159<\pi<355/113$. In (6) use the upper endpoint for the second root, then 50 bisections for both roots. The polynomials increase through zero and the rate expressions in (6) increase in the roots.
2. For a log argument at least one, divide by powers of two to obtain $1\le y\le2$. With $z=(y-1)/(y+1)$ sum $2\sum_{i=0}^{15}z^{2i+1}/(2i+1)$ and add $2z^{33}/(33(1-z^2))$ as a tail bound. This also evaluates $\log 2$. For the angular penalty, $-\tfrac12\sum_{k=1}^{12}A^{2k}/k$ is an upper bound.
3. For a pair, round $D$ down at scale $10^{14}$ using integer square root, then round $D/2-u^2/D$ down at that scale. This increases the upper bound on $Q$. For $s>0$ define $M_k(s)=\int_0^\infty t^k e^{-st-t^2/2}\,dt$. Then $Q(s)=e^{-s^2/2}M_0(s)/\sqrt{2\pi}$. Integration by parts gives $M_0=1/(s+M_1/M_0)$ and $M_k/M_{k-1}=k/(s+M_{k+1}/M_k)$ for $k\ge1$. Setting $M_{17}/M_{16}$ to zero increases the estimate of $M_0$, since there are 17 decreasing maps including the outer reciprocal. Use a lower square root for $\sqrt{2\pi}$ and a lower bound for $\exp(s^2/2)$ from terms 0 through 60, rounding the positive recurrence down at each step.
4. For every $j$ the code constructs all subset sums in (8) by doubling the list once per higher bit. It maximizes separately for each subset and then averages. For the distant caps the degree-five lower Taylor polynomial of $\exp(x/2+1/8)$ already exceeds 12.
5. The comparison is between the sum of rational upper bounds and $179/40$. Only afterwards are printed values rounded up to nine places. The negative tests check rejection of a missing term, smaller or equal budgets, an incomplete angular grid and a nonpositive normal argument.

The arithmetic certificate checks the inequality in Section 4. The probability, geometry and passage to unbounded distance require the preceding proof.
