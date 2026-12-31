# A growth test on a single path for global analytic conjugacy

## Statement

Let $D$ be the closed unit disk. Assume the hypotheses of [PC-15842](https://openrsi.foundation/openrsi-physics/commons/p/PC-015842/). Thus $f$ is an orientation and area preserving real analytic diffeomorphism up to the boundary, its only periodic point is $0$, and the boundary rotation number $\alpha$ satisfies

$$
\|k\alpha\|_{\mathbb R/\mathbb Z}\ge c |k|^{-\tau}\qquad (0\ne k\in\mathbb Z),\qquad \tau\ge1.
$$

We may take $\tau=\max(1,t-1)$ in the notation of the question. All angles are in turns. Use the following deliberately large differentiability order and small exponent.

$$
d=\lceil\tau\rceil+2,\quad r=2400d,\quad P=10^6r^3,\qquad
\eta=\frac{1}{6dPr}.
$$

At a single point define

$$
L_N(x)=\max\left(1,\ \max_{0\le n\le N,\ 1\le j\le r}\|D^j f^n(x)\|\right).
$$

These are the full spatial derivatives in Cartesian coordinates. A path used below need only be continuous.

**Theorem.** Either there is a real analytic conjugacy on the entire closed disk to $R_\alpha$, or for every sufficiently large integer $N$ there is an invariant analytic Jordan curve $\Gamma_N$ surrounding $0$ in the interior, on which $f$ is analytically conjugate to the circle rotation, such that

$$
\min_{x\in\Gamma_N} L_N(x)\ \ge\ C_f N^\eta .
\tag{1}
$$

Here $C_f>0$ may depend on the chosen arithmetic constants as well. The curves can be chosen in the union of invariant disks carrying the central analytic circle action. Both the curve and the maximizing time in $L_N$ may vary, the time even with the point.

**Path criterion.** Global analytic conjugacy is equivalent to

$$
\liminf_{N\to\infty} N^{-\eta}\sup_{x\in E} L_N(x)=0
\tag{2}
$$

for some path image $E$ joining $0$ to $\partial D$. In particular one radius suffices. In the conjugate case all orders of spatial derivatives are uniformly bounded on $D$, by differentiating the conjugated circle action. Conversely, every such path meets every curve in (1). This also upgrades any global $C^r$ diffeomorphic conjugacy to the existence of a global analytic one. The given conjugating map need not itself be analytic.

This is a partial result. It does not establish (2) for an arbitrary pseudo-rotation. The point of (1) is the quantifier over **every point of one inner curve**, with no hypothesis on the rest of the disk. The proof needs a polynomial estimate at finite regularity. A compactness statement without a rate would not suffice.

## 1. The central action

By [Avila, Fayad, Le Calvez, Xu and Zhang](https://webusers.imj-prg.fr/~bassam.fayad/AFLXZ_revised.pdf), sections 1.1 and 1.3 (Theorem 3, attributed to Rüssmann), the linear rotation number at the fixed point is the boundary number, and the germ is analytically conjugate to a rotation. Indeed the Diophantine bound implies the Brjuno condition and there is no accumulation of periodic points. Choose the orientation of the chart consistently with the given orientation.

Consider closed Jordan disks about $0$ compactly contained in the open unit disk, carrying on an open neighborhood a real analytic circle action $H_s$, $s\in\mathbb T=\mathbb R/\mathbb Z$, with $H_\alpha=f$. Require the action to be the central rotation action in the small chart, free off $0$, with the boundary a single orbit. We can take the neighborhoods to be invariant open disks. Such disks exist by the germ result. At any common point the actions agree by equality at $s=n\alpha$ and continuity. Each noncentral orbit is a simple closed curve surrounding the origin, by deformation from a small circle in the punctured neighborhood. Any two such curves that meet coincide, by density of the orbit of $f$ in each. Hence the disks are nested and their union $U$ is open, since each boundary has an invariant collar in its neighborhood. For example an invariant metric obtained by averaging gives such a collar by the normal exponential map. We have a single analytic action on $U$, preserving area by density.

Fix one small central disk $D_0$. For any disk $V$ of this exhaustion containing $D_0$ put

$$
M(V)=2+\max_{x\in V,\ s\in\mathbb T,\ 1\le j\le r}\|D^jH_s(x)\|.
$$

All intermediate disks bounded by orbits are admissible. The values of $M$ vary continuously as the boundary runs out through these orbits. For clarity, one can label orbits by enclosed area. In each local collar that label is a strictly increasing smooth coordinate in the outward direction. Within any one disk the orbit space is an interval, as is also seen by following an outward unit normal for an invariant metric. The maximum over nested compact subdisks varies continuously in these coordinates.

We prove three estimates or implications.

1. The parametrizations $\gamma(s)=H_s(x)$ outside the small disk have $C^r$ norm and reciprocal minimum speed bounded by $C M(V)^{22r}$ for $x\in V\setminus\operatorname{int}D_0$.
2. On each such orbit the two phase derivatives of $D^j H_t(\gamma(s))$, meaning the first derivatives in $s$ and in $t$, are bounded by $C M(V)^P$ for $1\le j\le r$.
3. If $M$ stays bounded, the action extends to the entire disk including its boundary and gives the required coordinates.

Constants denoted by $C$ are uniform in the exhausted disk and the orbit. They can depend on $f$, the arithmetic bounds, the fixed inner disk and the finite orders just specified.

## 2. Spatial bounds give a bound on the speed

Write $M=M(V)$ and average the Euclidean metric,

$$
g=\int_{\mathbb T} (D H_t)^T D H_t\,dt.
$$

Then $M^{-2}I\le g\le M^2 I$ by the inverse action. The metric coefficients through order two are $O(M^2)$. The Christoffel symbols are $O(M^4)$ and their first derivatives $O(M^8)$ by differentiation of the inverse matrix. Lowering an index and dividing by $\det g\ge M^{-4}$ in the curvature formula gives $|K_g|\le C M^{14}$.

Let $X$ be the infinitesimal generator and $a=|X|_g$. The period is one, so $a$ equals the metric length of the orbit. In local coordinates given by outward unit normal distance $u$ and action phase $s$, the metric is $du^2+a(u)^2 ds^2$. This follows by transporting the normal geodesic by isometries. Equivalently its velocity stays orthogonal to the Killing field $X$. The integrated geodesic curvature with positive orientation is $a'(u)$. Gauss–Bonnet on the enclosed disk and $\operatorname{area}_g(V)\le\pi M^2$ give

$$
|a'|\le 2\pi+\int_V |K_g|\,dA_g\le C M^{16}.
$$

Since the enclosed metric area increases at rate $a$, the derivative of $a^2$ with respect to that area is $2a'$. Starting from zero at the centre gives $a\le C M^9$. In the orthonormal polar frame $\|\nabla X\|_g=|a'|$. Converting back to Cartesian coordinates, including the Christoffel term, gives

$$
|X|\le C M^{10},\qquad \|DX\|\le C M^{18}.
$$

Consequently $\|\partial_t D H_t\|\le C M^{19}$. Average $H_t$ in Euclidean target coordinates against a nonnegative smooth bump of integral one supported in $|t|\le c_0 M^{-20}$, scaled from one fixed bump. Call the resulting map $b$. For $c_0$ small, $\|Db-I\|\le 1/2$ on $V$, and all derivatives through order $r$ are bounded by $M$. On the other hand $b(\gamma(s))$ is a convolution in phase of a bounded function, so its $j$th derivative is bounded by $C_j M^{20j}$. Differentiating the composition and solving for $\gamma^{(j)}$ gives

$$
\|\gamma^{(j)}\|_\infty\le C_j M^{21j-1},\qquad 1\le j\le r.
$$

Indeed a term involving $k\ge2$ lower derivatives of total order $j$ costs at most $C M^{1+21j-k}$. Finally the orbits considered enclose $D_0$, so the maximum speed is bounded below by a fixed positive constant. The identity $\gamma'(s+t)=D H_t(\gamma(s))\gamma'(s)$ compares any two speeds by a factor at most $M$. This proves the first estimate. No Euclidean thickness of the collar was used.

## 3. A quantitative collar calculation

Here we give the analytic step, including the uniqueness argument at finite regularity. It is useful that only a parametrized immersion is needed to set up the estimates. No inverse bound for pairs of distant phases is required.

Suppose $\gamma:\mathbb T\to D$ has class $C^{r-1}$,

$$
f\gamma(s)=\gamma(s+\alpha),\qquad
\|\gamma\|_{C^{r-1}}+1/\min|\gamma'|\le B .
$$

Increase $B$ to at least a fixed $B_0$ depending on $f,d,c$. Put $h=1/\lceil B^{1000}\rceil$ and $\rho=h^{800d}$. The map $f$ extends holomorphically to a fixed complex neighborhood of $D$ by compactness, with determinant one there by analytic continuation. Sup norms on complex strips below use the imaginary part of the phase and the modulus of the transverse coordinate. All estimates for small $h$ are uniform in $\gamma$.

### 3.1. An approximate symplectic chart

Truncate the Fourier series of $\gamma$ to $|k|\le h^{-1}$, obtaining $p$. Its derivatives through order four on $|\operatorname{Im}s|\le 20h$ are $O(B)$ by the coefficient bound $C B |k|^{1-r}$ for nonzero $k$. On the real line the error is $O(B h^{r-2})$ in sup norm. The complex values of $p$ lie within $O(Bh+B h^{r-2})$ of $D$ by the derivative and tail bounds. Thus the defect $f(p)-p(\cdot+\alpha)$ is bounded on the $20h$ strip and $O(B h^{r-2})$ on the real line. The three-lines inequality on each half strip bounds it by $C B h^{(r-2)/2}$ on the $10h$ strip.

Let $J$ denote positive quarter turn and use a bilinear scalar product without complex conjugation. Set

$$
v=\frac{Jp'}{p'\cdot p'},\qquad
W(s,y)=p(s)+v(s)w,\qquad
w+\tfrac12\det(v',v)w^2=y
$$

with the root near zero. Then $\det DW=1$ since $\det(p',v)=1$. On $|\operatorname{Im}s|,|y|\le 9h$ we have $\|DW\|,\|D^2W\|,\|(DW)^{-1}\|\le h^{-1}$. Here are details on the margins. On the real line $|p'|\ge(2B)^{-1}$ by the differentiated tail. The change in $p'\cdot p'$ across the strip is $O(hB^2)$. Differentiating its reciprocal up to order three therefore costs at most $C B^{14}$, giving a bound $C B^{15}$ for $v$ through order three. The coefficient $\det(v',v)$ through order two is $O(B^{30})$. The small root is $y$ times an analytic function of $y\det(v',v)$ near zero. Two differentiations of this formula cost at most $C B^{60}$, more than enough for the stated bounds. In dimension two inversion at determinant one preserves the Euclidean operator norm.

For $|\operatorname{Im}s|\le 4h$, $|y|\le h^6$ there is a degree-one lift of a branch $F$ satisfying

$$
W F(s,y)=f W(s,y),\qquad
\|F(s,0)-(s+\alpha,0)\|\le h^{2r/5},\qquad
\|DF\|\le h^{-3}.
\tag{3}
$$

Here and below a lift is equivariant under integer shifts of the first coordinate. To see existence, invert $W$ about $(s+\alpha,0)$ on a parameter ball of radius $h^3$. Preconditioning by the inverse linear part gives derivative variation at most $C h$ on that ball and hence an inverse on a target ball of radius $h^4/3$ by contraction. The target displacement is bounded by the defect above plus $C h^{-1}|y|$. This also proves the first estimate in (3), and differentiation gives the second. The branches are coherent by the local uniqueness in these moving balls, with solutions strictly inside. The lifted map has determinant one. On $|\operatorname{Im}s|\le3h$, $|y|\le h^6/2$, Cauchy estimates give $\|D^2 F\|\le h^{-10}$.

The true curve also lifts through the branch of $W$ near $(s,0)$ to $K_*(s)=(s,0)+O(h^{r-4})$ on the real line. It solves $FK_*=K_*(\cdot+\alpha)$ by the same local uniqueness. This use of local branches remains valid even if disjoint portions of the curve come very close. Rephase by a constant so the mean angular displacement is zero. The mean second coordinate $a_*$ then satisfies $|a_*|<\rho/4$.

### 3.2. The translated family

Write $T s=s+\alpha$ and use a plus subscript for composition with $T$. For $|a|<\rho$ we construct a holomorphic family on $|\operatorname{Im}s|<h$ satisfying

$$
F K_a=(K_a)_+ +\lambda(a),\qquad
\langle K_a(s)-(s,0)\rangle=(0,a),
\tag{4}
$$

where brackets denote the phase mean. Both real coordinates of the translation are allowed to vary. This is why no twist hypothesis is needed. The estimates will give

$$
\|K_a-(s,a)\|+\|K'_a-(1,0)^T\|\le h^{500d}.
\tag{5}
$$

The moving frame used below is the automatic reducibility idea of [de la Llave, González, Jorba and Villanueva, section 4](https://empslocal.ex.ac.uk/people/staff/mag208/publications/LlGJV-nl.pdf). We include the estimates and argument needed here.

On periodic functions let $R=(I-T^*)^{-1}(I-\langle\cdot\rangle)$ with zero output mean, where $T^*u=u_+$. For strips of widths $w,w-\delta$ and for real $C^j$ norms,

$$
\|Rb\|_{w-\delta}\le C\delta^{-d}\|b\|_w,\qquad
\|Rb\|_{C^j}\le C_j\|b\|_{C^{j+d}}.
\tag{6}
$$

Both follow by dividing the nonzero Fourier coefficients by $1-e^{2\pi i k\alpha}$ and using $d>\tau+1$.

At an approximate pair $(K,\lambda)$ put $E=FK-K_+-\lambda$. Assume $h\le w\le2h$ and the left side of (5) is at most $h^{100d}$ for $K$. Define

$$
Q=[K',JK'/(K'\cdot K')],\quad B_+=Q_+^{-1},\quad
A=B_+ DF(K)Q,\quad S=A_{12},\quad
A_0=\begin{pmatrix}1&S\\0&1\end{pmatrix}.
$$

Here $B_+$ denotes a matrix, unrelated to the size bound $B$. The first column of $A$ is $(1,0)^T+B_+E'$. Since $\det A=1$, on a strip narrowed by $\delta$ we have

$$
\|A-A_0\|\le C h^{-3}\delta^{-1}\|E\|_w
\tag{7}
$$

whenever the first column error is smaller than $1/2$. We used $\|S\|\le C h^{-3}$.

We detail the inverse for the triangular system

$$
A_0\xi-\xi_+-B_+\mu=b,\qquad \langle Q\xi\rangle=0.
\tag{8}
$$

For $c_1,c_2$ and $\mu$ constant let

$$
\xi_2=c_2+R(b_2+(B_+\mu)_2),\qquad
\xi_1=c_1+R(b_1+(B_+\mu)_1-S\xi_2).
$$

The remaining equations impose the normalization and the two means of (8). Explicitly set $\langle Q\xi\rangle=0$ and $\langle B_+\mu-(S\xi_2,0)^T\rangle=-\langle b\rangle$. With $Q=B_+=I$ and the same $S$, the homogeneous matrix maps $(c,\mu)$ to $(c,\mu_1-\langle S\rangle c_2,\mu_2)$, with inverse norm $O(h^{-3})$. Its perturbation is $O(h^{100d-2d-6})$. Indeed each entry changing from that matrix contains a factor $Q-I$ or $B_+-I$, at most two applications of $R$ and at most two factors $S$. For these averages one may always spend two strip losses of $h/4$ regardless of the requested output strip. The inverse thus has norm at most $C h^{-3}$. The right side for the constants costs at most $C h^{-2d-6}\|b\|_w$. Substitution, using two losses of $\delta$ for the variable parts, gives for $0<\delta\le h/4$

$$
\|\xi\|_{w-2\delta}+|\mu|\le \delta^{-12d}\|b\|_w.
\tag{9}
$$

In particular the estimate includes the two adjustable means even when the average shear vanishes.

Start with $K=(s,a),\lambda=0$. Its error is at most $h^{600d}$ by (3). At each step use (8) for $b=-B_+E$ and add $(Q\xi,\mu)$ to $(K,\lambda)$. Equations (7)–(9) and the second derivative bound for $F$ show, after losing $3\delta$ of strip, that the correction including its first phase derivative is bounded by $\delta^{-15d}\|E\|_w$, and

$$
\|E_{\rm new}\|_{w-3\delta}\le\delta^{-40d}\|E\|_w^2 .
\tag{10}
$$

Indeed the linear error is $Q_+(A-A_0)\xi$, the remaining error is Taylor quadratic in $Q\xi$. Take $\delta_j=h2^{-j-3}$ starting at $w=2h$. For small $h$ induction gives $\|E_j\|\le h^{600d}2^{-80dj}$ by (10). The corrections sum to less than $h^{500d}$, keeping the maps inside the domain of (3), the first column errors small and the working assumption valid. This proves (4) and (5), with holomorphic dependence by uniform convergence and reality by construction.

### 3.3. Matching the actual curves

For an exact corrected solution $K=K_a$ the matrix in (7) is exactly triangular. For a real periodic vector $u$ with mean zero, the same inverse gives

$$
\|u\|_0+|\mu|
\le h^{-30d}\|DF(K)u-u_+-\mu\|_{C^{2d}}.
\tag{11}
$$

Indeed put $u=Q\xi$ and multiply the equation by $B_+$. The homogeneous constant matrix is the one already inverted. For the real inhomogeneous terms, (6) uses $d$ derivatives for each of the two solves. The $C^{2d}$ norms of $Q,B_+,S$ are bounded by $h^{-4d}$ by Cauchy on the $h$ strip. More explicitly, if the right hand norm before its factor $h^{-30d}$ is $G$, the transformed data have $C^{2d}$ norm at most $C h^{-4d}G$. With zero provisional constants the second component costs $C h^{-4d}G$ in $C^d$ and the first costs $C h^{-8d}G$ in sup norm. Taking the means and applying the constant inverse costs at most another $C h^{-6}$. For the homogeneous contributions of the resulting constants use the analytic estimates with two losses of $h/4$, costing at most $C h^{-2d-3}$. These bounds imply (11).

Compare with a normalized real exact lift $\widetilde K$ of the same mean $(0,a)$ relative to $(s,0)$. Suppose $\widetilde K$ is the lift of $\gamma$ above, or of any sufficiently $C^{r-1}$-close parametrized invariant curve in the same branches. Write $u=\widetilde K-K_a$. We have

$$
\|u\|_0\le 2h^{500d},\qquad \|u\|_{C^{8d}}\le h^{-100d}.
$$

For the latter bound, derivatives of order $j\le8d$ of the local inverse chart cost $C_j h^{-4j}$ by Cauchy on the target balls in section 3.1, using their inner halves. Compose with a curve of norm at most $2B$ and use (5) for the analytic lift. The phase normalization is by a constant shift and preserves derivative bounds. These estimates apply to nearby curves because for fixed $h$ we can take them arbitrarily close. For clarity the lift of a nearby curve is obtained by the same local inversion about each $(s,0)$, followed by the mean angular shift. The lift equation follows because the two proposed lifted images are in the same uniqueness ball about $(s+\alpha,0)$ before the shift.

Real interpolation gives $\|u\|_{C^{4d}}\le h^{150d}$ and $\|u\|_{C^{2d}}^2\le C\|u\|_0\|u\|_{C^{4d}}$. These sup norm inequalities follow, for example, by estimating derivatives by finite differences with Taylor remainder and optimizing the step. Apply (11) with $\mu=-\lambda(a)$. The right hand data are the negative Taylor remainder for $F$ at $K_a$, bounded in $C^{2d}$ by $h^{-30d}\|u\|_{C^{2d}}^2$. In fact derivatives of $F$ up to order $2d+2$ on the relevant real neighborhood cost at most $C_d h^{-3-6(2d+1)}$ by (3), and the derivatives of both lifts through order $2d$ are bounded by a constant by (5) and interpolation. Thus

$$
\|u\|_0\le C h^{90d}\|u\|_0 .
$$

It follows that $u=0$ and $\lambda(a)=0$. This establishes the matching assertion even for a limiting curve of finite regularity.

Suppose now that $\gamma$ is approached in $C^{r-1}$ by parametrized invariant curves of pairwise distinct images with the same angle. Their normalized mean parameters tend to $a_*$ and are distinct by matching. The analytic identity theorem gives $\lambda\equiv0$. Put $\Psi(s,a)=W(K_a(s))$. We have

$$
f\Psi(s,a)=\Psi(s+\alpha,a).
\tag{12}
$$

For real $|a|\le\rho/2$, $\det D\Psi=\det(K'_a,\partial_a K_a)$ is independent of $s$, by (12), area preservation and irrationality. Its mean differs from one by at most $C h^{500d}(1+h^{500d}/\rho)$, since $\langle\partial_a K_a\rangle=(0,1)^T$ and (5) gives the parameter derivative bound by Cauchy. This tends to zero. In particular $|\det D\Psi|\ge1/2$. When the matched curve is embedded, compactness and local invertibility give an embedded analytic collar after shrinking the real interval about $a_*$. A constant phase shift in this representation is immaterial.

### 3.4. The quantitative consequence for the action

For a curve in $U$ the approaching curves always exist. One may take $H_s(x_i)$ for $x_i$ on nearby, distinct orbits converging to $x$. The action agrees locally with

$$
H_t=\Psi\circ ((s,a)\mapsto(s+t,a))\circ\Psi^{-1}
\tag{13}
$$

by density of powers in (12). For this assertion we can shrink to curves contained in $U$. All inverse derivatives at the curve are local, so the size of this last shrinking does not enter.

Here are explicit margins for the phase estimates. Cauchy on the $h$ strip and the parameter disk of radius $\rho$, using boundedness of $\Psi$, gives $\|D^j\Psi\|\le h^{-rj}$ at real $|a|\le\rho/2$ for $1\le j\le r+1$. The first inverse derivative has norm at most $2h^{-r}$. Differentiating the inverse identity gives

$$
\|D^j\Psi^{-1}\|\le C_j h^{-r(4j-3)}.
$$

Indeed the induction for order $j$ costs one first inverse derivative, one order-$k$ forward derivative and $k$ lower inverse derivatives of total order $j$. In units of $r$ the exponent is $1+k+4j-3k\le4j-3$ for $k\ge2$. In (13), take $j$ spatial derivatives and then evaluate at $\Psi(s,a_*)$. One more differentiation in $s$ or $t$ uses at most one more inverse or forward derivative and, for evaluation, at most one factor $D\Psi$. For example a spatial derivative of order $l$ in (13) has exponent at most $r(k+4l-3k)=r(4l-2k)$ for a term with $k$ inverse factors. Taking $l=j+1$ and adding $r$ for evaluation covers the $s$ derivative. The $t$ derivative uses $l=j$ and adds $r$ for an extra outer derivative. Hence either first phase derivative is bounded by $h^{-10r^2}$ for $1\le j\le r$. Choose $B=C M^{22r}$ from section 2. Since $h^{-1}\le 2B^{1000}$, we have proved

$$
\max_{j\le r,\ j\ge1}
\left(\|\partial_s D^jH_t(\gamma(s))\|+\|\partial_t D^jH_t(\gamma(s))\|\right)
\le C M^{P}.
\tag{14}
$$

The estimate on the fixed inner disk is automatic by analyticity there. The role of the translated family is to bound variation of the **highest** spatial derivative being sampled, without assuming a bound of order $r+1$ for the action.

## 4. Continuation and global coordinates

Suppose $M$ stays bounded. Take an exhaustion with increasing distinct boundaries and write their parametrizations as $\gamma_i(s)=H_s(x_i)$. Section 2 and compactness give a subsequence converging in $C^{r-1}$ to a regular curve $\gamma$, staying outside the interior of $D_0$. The limit still satisfies the rotation equation and has winding number one about $0$. If two different phases coincide, their difference is a period by applying $f^n$ and using density. A nonconstant periodic loop with a nontrivial phase stabilizer factors through a covering of degree at least two, impossible by the winding number. Thus $\gamma$ is embedded.

The curve misses $U$, since each compact subset of $U$ eventually lies strictly inside the exhausting disks. Its interior equals $U$ by winding number convergence off the curve. If it touches $\partial D$, invariance and density put all of it in $\partial D$, hence it is that boundary. Section 3 applies to the limit with the approaching sequence just constructed. It gives a genuine analytic collar on both sides, using the analytic extension of $f$ also in the boundary case. Its phase action agrees with the existing action on the inner side by (12) and density. An interior limiting curve would give a larger admissible disk, a contradiction. In the boundary case we obtain an analytic action on a neighborhood of $D$.

We now construct a single global coordinate system. Use the invariant analytic metric $g$ obtained by averaging on this neighborhood. In an oriented orthonormal tangent frame at $0$ the linear action is rotation by $2\pi s$ by the central chart. The exponential map there is analytic and equivariant. Extend a radial unit geodesic outward. Its velocity is orthogonal to $X$ since the inner product with a Killing field is constant along a geodesic. Away from the centre it crosses the orbits outwards, with enclosed metric area increasing at rate $a>0$ as in section 2. On the compact region outside any small central disk $a$ has a positive minimum. Consequently it reaches the boundary in finite length $\ell$ and meets each orbit exactly once. All rotated rays have the same length. The map $z\mapsto\exp_0^g(\ell z)$ is therefore bijective from $D$ onto $D$. It has invertible derivative at zero, and elsewhere by the transverse radial velocity and nonzero angular field, including at the boundary. It extends analytically across the boundary by the geodesic equation. Its inverse gives the required global analytic conjugacy.

**A qualitative consequence.** In this continuation argument it already suffices that one exhausting sequence of the parametrizations $s\mapsto H_s(x_i)$ has bounded $C^r$ norms. Indeed compactness still gives a $C^{r-1}$ limit of winding one. A zero of its derivative would propagate to a dense set by differentiating the rotation equation, making the limit constant. This recovers regularity and the same collar argument applies. In particular a failure of conjugacy would force the $C^r$ phase norms to tend to infinity at the frontier, even though every inner orbit has analytic phase coordinates.

## 5. Sampling from one point per circle

Assume no global analytic conjugacy exists. By section 4 and continuity, for all sufficiently large $N$ we may choose a subdisk $V$ with

$$
M=M(V)=N^{1/(2dP)}.
$$

The maximum defining $M-2$ occurs at some order $j$, time $t$ and point on a noncentral orbit $\Gamma_N$ outside $D_0$, since the fixed inner disk has bounded derivatives. Let $x$ be **any** point of this orbit and write the maximizing point as $H_s(x)$.

The phases $n\alpha$, $0\le n\le N$, form a $C N^{-1/d}$ net of $\mathbb T$. In fact for consecutive convergent denominators $q\le N<q'$ we have $c q^{-\tau}\le\|q\alpha\|<1/q'$. The first $q$ phases lie within $1/q'$ of a permuted $1/q$ grid. Choose $m,n$ in this range approximating $s$ and $s+t$, respectively, so that $(m\alpha,(n-m)\alpha)$ approximates $(s,t)$ with at most twice the net error. By (14) the sampled derivative has norm at least

$$
M-2-C M^P N^{-1/d}\ \ge\ M/2 .
$$

At $f^m x$ this is the derivative of order $j$ of $f^n\circ(f^m)^{-1}$. Both forward jets are measured at $x$. Put $L=L_N(x)$. The first inverse derivative has norm at most $L$ by the two-dimensional determinant-one condition. Higher inverse derivatives of order $i$ are bounded by $C_i L^{3i-2}$ by induction in the inverse identity. Here **each** outer derivative of $f^m$ costs only $L$, so the exponent in a term with $k\ge2$ factors is at most $2+3i-2k\le3i-2$. The composition thus costs at most $C_r L^{3r}$. This proves (1) with the asserted $\eta$. The construction of $\Gamma_N$ preceded the choice of $x$, and uses no estimates on or beyond the possible outer frontier of $U$.
