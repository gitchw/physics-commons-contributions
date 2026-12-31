# A common set of close approaches at a prescribed irrational elliptic point

## 1. Statement

Write $\mathbb T=\mathbb R/\mathbb Z$, use normalized length on it, and let $\|x\|$ denote distance to $0$ on the circle. For $A\subset\mathbb Z$ put

$$
d^*(A)=\limsup_{L\to\infty}\ \sup_{m\in\mathbb Z}
\frac{\#(A\cap [m,m+L))}{L},
$$

with positive integer lengths. A gauge $h$ is continuous, nondecreasing, positive on positive arguments and zero at zero. We use diameters for Hausdorff measure $\mathcal H^h$.

**Theorem.** Fix **any** Liouville number $\alpha$ in advance. Fix any gauge with $h(r)/r^2\to\infty$ as $r\downarrow0$. On the standard area sphere there are a smooth area-preserving diffeomorphism $f$, a fixed pole $p$ at which $f$ and the rotation $R_\alpha$ have the same infinite jet, and a compact set $E$ bounded away from $p$ with the following properties.

1. The set $E$ has zero area, Hausdorff dimension two and $\mathcal H^h(E)=\infty$. It consists of full radial segments over a Cantor set of angles in a polar chart. It lies in a compact connected invariant set $K$ containing $p$. Outside $K$ all points lie on smooth invariant circles or are the opposite pole. In particular $K$ is exactly the statistical basin of $p$, meaning the set of points with forward empirical measures tending weakly to the point mass at $p$.
2. For each $\epsilon>0$ define the **common** exceptional times
   $$
   B_\epsilon=\{n\in\mathbb Z \mid \max_{z\in E}d(f^n z,p)\ge\epsilon\}.
   $$
   The closure of $\{n\alpha\bmod 1:n\in B_\epsilon\}$ has length zero. In particular $d^*(B_\epsilon)=0$. At every remaining time the entire image of $E$ lies inside the $\epsilon$-ball. The null-closure conclusion also holds with any nonempty compact subset of $K\setminus\{p\}$ in place of $E$. In fact there is a single length-zero subgroup $\Lambda\subset\mathbb T$ such that whenever $n_k\alpha\to t\notin\Lambda$, the maps $f^{n_k}$ converge to $p$ uniformly on compact subsets of $K\setminus\{p\}$. On all of $K$ the individual exceptional frequencies tend to zero uniformly in the initial point and the starting time.
3. Given **any** function $g\colon \mathbb N_0\to[1,\infty)$ tending to infinity, one can choose a single $B\subset\mathbb Z$ such that
   $$
   \lim_{\substack{|n|\to\infty\\ n\notin B}}\max_{z\in E} d(f^n z,p)=0,
   \qquad
   \lim_{L\to\infty}\ \sup_{\substack{m\in\mathbb Z\\g(|m|)\le L}}
   \frac{\#(B\cap[m,m+L))}{L}=0.
   $$
   Here $f,E$ are independent of $g$. The same $B$ works for convergence on every compact subset of $K\setminus\{p\}$. For every such $B$, even just requiring convergence off $B$ in positive time for one $z\in E$, the positive part of $B$ contains arbitrarily long intervals. The unrestricted upper Banach density of that part is one.
4. The only periodic points are the two poles. The map has a sequence of uniform returns to the identity, so no nonfixed orbit tends to $p$. It is not topologically mixing.

Thus the estimate on growing windows in part 3 comes arbitrarily close, in the choice of $g$, to a deletion criterion equivalent to true convergence. The equivalence is proved in Section 7. Part 2 puts the maximum **inside** the exceptional-time test. Uniform bounds on the number of exceptions for each separate point do not imply this.

The example has one fixed rotation number throughout. It gives partial progress on the second question of [Physics Commons PC-15846](https://openrsi.foundation/openrsi-physics/commons/p/PC-015846/). It does not decide if a different smooth map admits an ordinary asymptotic orbit.

## 2. Area coordinates and a local map

On the unit sphere away from its poles use $(x,y)\in\mathbb T\times(0,1)$ with longitude $2\pi x$ and third coordinate $1-2y$. Normalized area is $dx\,dy$, $p$ is the north pole and $R_t(x,y)=(x+t,y)$. The cap $y\le a$ includes $p$ and has geodesic radius $\arccos(1-2a)$. Use

$$
D=8,\qquad a_j=\tfrac12 D^{-j},\qquad
\eta_j=2^{-j-6}\quad (j\ge1),\qquad H_0=\mathrm{id}.
$$

In coordinates $(u,v)$ take the time-one map $P$ of the Hamiltonian

$$
-(\log D)\,uv\,\chi(u)\psi(v)
$$

with equations $\dot u=\partial_v H$, $\dot v=-\partial_u H$. Take smooth cutoffs supported in $(-1,1)$ and $(1/(8D),7/8)$ respectively and equal to one on $[-1/2,1/2]$ and $[1/(4D),3/4]$ respectively. On the rectangle $|u|\le1/2$, $1/(4D)\le v\le3/(4D)$,

$$
P(u,v)=(u/D,Dv).
$$

Indeed the path $(D^{-t}u,D^t v)$ stays in the region where both cutoffs are one. The field is smooth of compact support and has zero divergence. Its flow and inverse are global, preserve area, and are the identity off the support.

For an integer $q=q_j$ to be chosen, copy $P$ in each of the $q$ sectors $\|x-k/q\|<\eta_j/q$ using

$$
u=\frac{q}{\eta_j}(x-k/q),\qquad v=y/a_{j-1}.
$$

Take the local representative of the angular difference. Extend by the identity. Call this map $h_j$ and put

$$
H_j=H_{j-1}h_j,\qquad f_j=H_j R_\alpha H_j^{-1},\qquad f_0=R_\alpha .
$$

Composition acts from the right. The coordinate change multiplies area by a constant. Thus $h_j$ preserves area and commutes with $R_{b/q}$ for every integer $b$. It is supported in $a_j/8<y<7a_{j-1}/8$. It preserves the cap $y\le a_{j-1}$ and shifts the angle by at most $2\eta_j/q_j$, also for its inverse. In particular $H_{j-1}$ is the identity on $y\le a_j$ since $a_{j-1}/8=a_j$. This last identity will prevent a small height from being enlarged by earlier factors.

## 3. Choice of denominators and the limiting diffeomorphism

We may impose arbitrary finite lower bounds on $q_j$ known at step $j$. Always require $q_j\ge 2q_{j-1}$ for $j>1$. The additional size requirements in Section 4 involve only previous choices and the given gauge. We explain why we can simultaneously impose smooth convergence.

For $j$ fixed, all derivatives of $h_j^{\pm1}$ up to any fixed order $r$ are bounded by $C_{j,r}q^r$ for $q\ge1$ and $r\ge1$ in fixed smooth charts, increasing constants as needed. In the sector coordinates this follows by differentiating the affine rescalings of the same $P^{\pm1}$. The varying part stays in a fixed closed band away from the poles for this $j$. Sector boundaries have identity collars and the number of sectors does not multiply a supremum. For either sign, the two families

$$
H_{j-1}h_j R_{\pm t}h_j^{-1}H_{j-1}^{-1},
\qquad H_{j-1} R_{\pm t} H_{j-1}^{-1}
$$

agree at $t=b/q$. Differentiating once in $t$ and up to $j$ times in space gives bounds polynomial in $q$ by the chain rule, with earlier maps fixed. One may measure differences in the ambient $\mathbb R^3$ with a finite atlas on the domain. The mean value bound for the difference at $\alpha$ is therefore $C_j' q^{M_j}|\alpha-b/q|$ in $C^j$, for some constants independent of $b,q$. Arbitrarily large denominators making this as small as desired exist by the Liouville property. They need not divide one another.

Specifically, after forming $f_i$ choose a positive $\delta_i$ so that any diffeomorphism $F$ within $\delta_i$ of $f_i$ in uniform distance has

$$
\sup_z d(F^{t_i}z,z)<2^{-i}
$$

for some already selected integer $t_i>t_{i-1}$, with $t_0=0$ and $i\ge1$. This is possible by taking a return of the rotation conjugated by $H_i$ within $2^{-i-1}$, then using continuity of a fixed finite iterate on the compact sphere. At step $j$ make the differences of the maps and inverses in $C^j$ less than

$$
2^{-j}\min(1,\delta_1,\ldots,\delta_{j-1}),
$$

including uniform geodesic distance in this bound. There is no dependence on a future choice. Summation gives smooth limits $f$ and $f^{-1}$, mutually inverse by uniform convergence. Area preservation passes to the limit, as does agreement of all jets with $R_\alpha$ at the poles. In particular the eigenvalues at $p$ are $e^{\pm2\pi i\alpha}$. The tails after step $i$ are strictly below $\delta_i$, proving the claimed rigidity. Disjoint open balls with positively separated closures witness failure of topological mixing at these times.

We will exclude all further periodic points using the angular coordinate in Section 5.

Define $D_j=H_j\{y\le a_j\}$ and $K=\bigcap_{j\ge0}D_j$. These are nested closed disks before intersection, by preservation of the preceding cap. Their intersection is compact and connected, contains $p$, and has area zero since the areas are $a_j$. For $N\ge j$ the image under $H_j^{-1}$ of $D_N$ lies in $y\le a_j$. For $z\in K$, $f_N^n z$ lies in $D_N$ for every integer $n$. Passing to the limit for each fixed $n$ gives invariance of $K$.

If $z\notin K$, choose $j$ with $z\notin D_j$. In the $H_j$ coordinates this means height greater than $a_j$. All later factors and their inverses are the identity above that cap. Thus $f_N=f_j$ throughout the complement of $D_j$ for every $N\ge j$, and $f=f_j$ there. Apart from the opposite pole, such a point lies on the $H_j$ image of a latitude circle carrying the irrational rotation. Its orbit stays a positive distance from $p$.

## 4. Retaining many initial conditions

Start with the interval $I_0=[1/4,1/2]$, $\ell_0=1/4$, and put $X_0(x)=x$. At step $j-1$ each retained interval $I$ has length $\ell_{j-1}$ and $X_{j-1}$ is affine there with slope $D^{j-1}$. Its image has length $L_{j-1}=D^{j-1}\ell_{j-1}$. In the middle half of this image use every grid point $k/q_j$ as a center. Retain its closed interval of radius $\eta_j/(2Dq_j)$ in the image coordinate, pulled back to $I$. Require $q_j L_{j-1}\ge16$. The children lie inside the parent, are disjoint, and number at least $q_j L_{j-1}/4$ per parent by counting lattice points. Define on each child

$$
X_j(x)=k/q_j+D(X_{j-1}(x)-k/q_j),\qquad
\ell_j=\frac{\eta_j}{q_j D^j}.
$$

This is the new affine coordinate and the new child length. All image intervals stay inside $I_0$, so real coordinates suffice. Let $C$ be the resulting Cantor set and take

$$
E=C\times [a_0/4,3a_0/4].
$$

For $z=(x,y)\in E$, induction using the linear region of $P$ gives

$$
H_j^{-1}z=(X_j(x),y/D^j),\qquad
\|q_j X_j(x)\|\le\eta_j/2 .
$$

Indeed the proposed input to $h_j$ has $|u|\le1/2$ and $v=y/(D a_0)$, in the stated rectangle. Thus $E\subset K$, at positive distance from $p$.

Here are details at **all** metric scales for the size assertion. Share probability equally among the children of each interval. The resulting probability $\mu$ on $C$ can equivalently be obtained from the random descending path of intervals, whose lengths go to zero. Set

$$
A_0=4,\qquad A_j=(4D/\eta_j) A_{j-1}.
$$

Each level $j$ interval has mass at most $A_j\ell_j$. In fact the child bound before simplification is $4 A_{j-1}/(q_j D^{j-1})$. For an interval of length $r$ with $\ell_j\le r\le\ell_{j-1}$ at most two parents meet it. In a parent the child centers are spaced by $s_j=1/(q_jD^{j-1})$, so at most $2+r/s_j$ children meet it. If $r\ge s_j$, use the child bound $4A_{j-1}s_j$. If $r<s_j$, use $A_j\ell_j$. In both cases

$$
\mu(I')\le 24 A_j r \qquad (|I'|=r).
$$

On the compact starting rectangle the coordinate chart is bi-Lipschitz. Fix $c\ge1$ so a set of spherical diameter $r$ meets this rectangle in a set with each coordinate range at most $cr$. For the product probability $\nu$ of $\mu$ and normalized length on the height interval it follows that

$$
\nu^*(U)\le (48 c^2/a_0) A_j r^2,\qquad
r=\operatorname{diam} U,\quad \ell_j\le cr\le\ell_{j-1},
$$

where the star denotes outer measure. At each step $i\ge1$ demand in addition

$$
\frac{h(r)}{r^2}\ge i A_{i+1}
\quad\text{and}\quad r^{-1/i}\ge i A_{i+1}
\qquad(0<r\le\ell_i).
$$

These are finite lower-bound requirements on $q_i$ because the $A_i$ are fixed independently of all denominators. Taking $i=j-1$ in the last display shows $\nu^*(U)=o(h(r))$ uniformly as $r\to0$, and likewise $o(r^s)$ for every fixed $0<s<2$. Points have zero mass by the branching bound. Summing the small-set estimates over arbitrary countable covers of $E$ proves infinite measure for all these gauges, hence dimension two. This argument does not require a doubling condition on $h$. Area zero follows from $E\subset K$.

## 5. Simultaneous control at every integer time

For $z\in K\setminus\{p\}$ write $x_j(z)$ for the angle of $H_j^{-1}z$. At any fixed level $j$ and any $N\ge j$ put $G=h_{j+1}\cdots h_N$ (empty product allowed). In the $H_j$ coordinates the iterate is $G R_{n\alpha}G^{-1}$. The angular errors from $G$ and $G^{-1}$ together are at most

$$
4\sum_{k>j}\eta_k/q_k \le \frac{4\eta_j}{3q_j},
$$

since the successive ratios are at most $1/4$. The bound does not grow with $n$. The height of $H_j^{-1} f_N^n z$ is at most $a_j$ by nesting. Passing to the limit gives the same height bound and angular error relative to $x_j(z)+n\alpha$ for $H_j^{-1}f^n z$. This step uses only fixed-iterate convergence for each integer $n$. No interchange of a limit and a supremum over time is needed.

If $y(f^n z)>a_j$, the angle of $H_j^{-1}f^n z$ must lie inside a step $j$ sector. Otherwise $h_j$ fixes this point, and $H_{j-1}$ is the identity on the cap of height $a_j$. Consequently

$$
y(f^n z)>a_j\quad\Longrightarrow\quad
\|q_j(x_j(z)+n\alpha)\|\le (1+4/3)\eta_j .
$$

For $z\in E$ the center estimate in Section 4 removes the dependence on $z$. In particular

$$
\max_{z\in E}y(f^n z)>a_j\quad\Longrightarrow\quad
\|q_j n\alpha\|\le 3\eta_j. \tag{1}
$$

For each fixed $\epsilon>0$ choose $J$ with $\arccos(1-2a_J)<\epsilon$. The closure of phases from $B_\epsilon$ is contained in the **closed** set

$$
\bigcap_{j\ge J}\{t\in\mathbb T \mid \|q_jt\|\le3\eta_j\}.
$$

The $j$th set has length $6\eta_j\to0$. This proves the null-closure assertion for $E$.

**An independent angular description.** On the open cylinder, let $x_j$ now denote the angular component of $H_j^{-1}$ everywhere. These functions converge uniformly to a continuous circle-valued map $\Phi$ because $x_{j+1}$ differs from $x_j$ by at most $2\eta_{j+1}/q_{j+1}$. In particular

$$
\|\Phi(z)-x_j(z)\|\le 2\eta_j/(3q_j),\qquad
\Phi(fz)=\Phi(z)+\alpha.
$$

For the identity, pass to the limit in $x_j(f_j z)=x_j(z)+\alpha$, using continuity of $\Phi$ at $fz$. Both poles are fixed, so the open cylinder is invariant. A periodic point of period $m$ there would force $m\alpha=0$ in $\mathbb T$ by the identity for $\Phi$. This proves the assertion about periodic points. For $z\in K$ with $y(z)>a_j$, the input $H_j^{-1}z$ lies in the cap of height $a_j$ and must be in a sector, by Section 2. Hence $\|q_j\Phi(z)\|\le 5\eta_j/3$. In particular

$$
\Phi(K\setminus\{p\})\subset\Lambda
=\{t\in\mathbb T \mid \|q_jt\|\to0\}.
$$

This Borel subgroup has zero length. For any $0<b<1/2$ its elements eventually belong to the sets $\|q_jt\|\le b$ of length $2b$. The union over starting indices of the corresponding tail intersections has length at most $2b$ by continuity from below.

If $z,f^nz\in K$ both have height greater than $a_j$, subtract the two phase estimates to get

$$
\|q_j n\alpha\|\le 10\eta_j/3 . \tag{2}
$$

For a compact starting set away from $p$ and any fixed positive distance threshold at the end, (2) applies at all sufficiently large levels, **uniformly** over the starting set. Thus the exceptional phases have closure contained in a closed null subset of $\Lambda$, by the same tail-intersection argument. This proves the compact-subset conclusion, including convergence along every sequence whose phases tend to a point outside $\Lambda$. It also gives a second proof of (1), since on $E$ the initial bound for $\|q_j\Phi(z)\|$ improves to $(1/2+2/3)\eta_j$.

For any fixed $j$, averages along $q_j n\alpha$ of a continuous function converge to its circle integral uniformly in the starting angle and starting integer. For a nonconstant Fourier mode of index $k\ne0$ the absolute average is at most $2/(L|1-e^{2\pi i k q_j\alpha}|)$ by the geometric sum. Uniform trigonometric approximation gives the assertion. Majorizing the closed arc $\|t\|\le3\eta_j$ by continuous functions of integrals arbitrarily close to its length bounds the limiting upper frequency by $6\eta_j$. Let $j\to\infty$. This proves the upper Banach density claim for the union over $E$ and, using the preceding point-dependent estimate, proves

$$
\lim_{L\to\infty}\sup_{z\in K,\,m\in\mathbb Z}
\frac1L\#\{m\le n<m+L:d(f^n z,p)\ge\epsilon\}=0.
$$

The pole itself is immediate. By uniform continuity of each continuous observable, the estimate gives convergence of the forward empirical measures to $\delta_p$ on $K$. Together with Section 3 this identifies the statistical basin exactly. Integrating shows that $\delta_p$ is the unique invariant probability on $K$. There is no corresponding union estimate over all of $K$, since $f^n K=K$.

## 6. One exceptional set for slowly growing windows

Let $B_j'$ be the times $n$ for which some $z\in K$ has both $d(z,p)\ge1/j$ and $d(f^nz,p)\ge1/j$. This is an increasing family. By (2) and the circle averaging argument, $d^*(B_j')=0$ for every $j$. Choose increasing positive integers $M_j$ so that for **all** $L\ge M_j$ and all starts, the fraction in $B_j'$ is at most $1/j$. Choose strictly increasing integers $T_j\ge2M_j$ such that $g(u)\ge M_j$ whenever the integer $u\ge T_j/2$. Put

$$
B=\bigcup_{j\ge1}\{n\in B_j': |n|\ge T_j\}.
$$

For $|n|\ge T_j$ outside $B$, every point of $K$ initially at distance at least $1/j$ is sent within $1/j$ of $p$. For each fixed compact subset away from $p$, this includes the whole subset for large $j$. In a window $[m,m+L)$ with $L\ge g(|m|)$ take the largest $j$ with $T_j\le |m|+L$. If there is none the window misses $B$. Otherwise all its exceptions belong to $B_j'$. Either $L\ge T_j/2$ or $|m|\ge T_j/2$. Both imply $L\ge M_j$, so the exceptional fraction is at most $1/j$. As $L\to\infty$ this index tends to infinity uniformly in $m$. This proves part 3, including ordinary density zero by using start zero.

## 7. Where true convergence would begin

For **any** continuous map fixing $p$ on a compact metric space, convergence of $f^n z$ to $p$ in positive time outside a fixed set $B$ with $d^*(B)<1$ implies ordinary convergence. Indeed $B$ has bounded runs, so every sufficiently late $n$ is at a bounded forward offset from a preceding good time. Continuity at $p$ of the finitely many forward iterates gives convergence. The converse uses the empty set. The argument also applies to uniform convergence on a set of starting points.

In our construction $f^{t_i} z\to z$ for every $z$. For any $z\ne p$ and any positive integer $b$, the points $f^{t_i+k}z$ for $0\le k<b$ stay a positive distance from $p$ for large $i$, since the finitely many limits $f^kz$ all differ from $p$. Thus convergence off one set forces it to contain arbitrarily late blocks of every length. Such a fixed $B$ even has dense rotation phases, since it contains translates of arbitrarily long initial pieces of the irrational rotation. This also explains why a separate null exceptional set for each tolerance, even with (1), cannot be used as a single Banach-null deletion.

## 8. Scope and priority

- [Fayad and Krikorian, Question 17](https://webusers.imj-prg.fr/~bassam.fayad/ICM_FayadKrikorian-cor.pdf#page=6) separates mixing and convergence. [Fayad, Marco and Sauzin, Theorem A and introduction](https://webusers.imj-prg.fr/~bassam.fayad/FMS_Yoccoz.pdf) obtain true convergence in real dimension six and explain the recurrence obstruction in rigid examples.
- [Fayad and Saprykina, Theorem 1.1](https://arxiv.org/pdf/math/0502067) give the fixed Liouville angle framework for weak mixing. Our small supported changes use the same general approximation-by-conjugation idea. We do not use their weak mixing theorem in the proof.
- [Berger, Theorems B and C](https://arxiv.org/pdf/2402.15303) give transitive analytic examples. [Avila, Fayad, Le Calvez, Xu and Zhang, Theorem B](https://webusers.imj-prg.fr/~bassam.fayad/AFLXZ_revised.pdf#page=5) give local rigidity for analytic disk pseudo-rotations. An orbit converging to the center would eventually enter that rigidity neighborhood, where the return subsequence forces it to equal the center. This argument does not cover arbitrary smooth area maps.
- The [Wang, Yu and Zhou preprint, v2, Theorem C and Table 1](https://arxiv.org/abs/2612.39671v2) reports area mixing on the sphere for angles satisfying its condition (1.1). Area has full support, so mixing gives positive intersection measure for all sufficiently late times for any two nonempty open sets. They expressly leave convergence aside. We claim no mixing result and use no part of that proof.
- The [adjacent PC-15847 submission by Huai-Ming Yu, Sections 1, 4–5 and 7](https://github.com/hmyuuu/OP/blob/cc5d8b3/problems/pc-015847-real-analytic-hamiltonian-flows-nonresonant-orbit/proof.md) addresses individual uniform-in-window estimates in analytic Hamiltonian examples with a specially constructed frequency, including a return-map variant. Its nesting and recurrence comparison motivates the distinction here. Our additions on the sphere are the prescribed Liouville angle, the gauge-size bound and, for each tolerance, a null phase closure controlling the **union** of excursions of this whole family. We make no claim of analytic regularity.
