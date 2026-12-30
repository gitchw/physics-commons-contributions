# A quadratic perimeter gap for hyperbolic triple bubbles

## 1. Statement

Let $M_h$ be the simply connected three-space of sectional curvature $-h^2$, including Euclidean space at $h=0$. We use the ball chart

$$
g_h=(1-h^2 |x|^2/4)^{-2}dx^2,\qquad |x|<2/h.
$$

At $h=1$ the substitution $x=2y$ gives the metric in PC-91356. A cluster is a measurable partition modulo null sets with finite perimeters, labeled $0,1,2,3$. Label 0 denotes the exterior. Write

$$
P(E)=\tfrac12\sum_{i=0}^3\operatorname{Per}(E_i),\qquad
d(E,F)=\tfrac12\sum_{i=0}^3 |E_i\triangle F_i|.
$$

Thus $d$ is the volume of the set of changed labels. Each interface contributes once to $P$. We use the metric in force for both functionals. Write $S(h,u)$ for a standard bubble with prescribed positive finite volumes $u=(u_1,u_2,u_3)$, and put

$$
D(E)=\inf_{I\in\operatorname{Isom}(M_h)}d(E,I S(h,u)).
$$

No relabeling is used. The infimum is attained. Indeed a sequence of isometries escaping compact sets takes the bounded finite chambers off every compact set, so $d$ tends to twice the total finite volume. One can do strictly better by overlapping finite chambers of the same label on a set of positive measure. Here we use properness of the isometry action, or equivalently compactness of orthonormal frames over a compact ball. In particular $D=0$ gives congruence modulo null sets.

**Theorem.**

1. On every compact subset of $[0,\infty)\times(0,\infty)^3$ in $(h,u)$ there are $c,\delta>0$ such that every cluster of those volumes satisfies

   $$
   P(E)-P(S(h,u))\ \ge\ c D(E)^2\qquad\text{if }D(E)<\delta.
   $$

2. For every compact $K$ in the open simplex $\{u_i>0,\ \sum u_i=1\}$ there are $c_K,V_K>0$ with the following property in curvature $-1$. For $V=\sum v_i\in(0,V_K)$ and $v/V\in K$, **every** cluster of volumes $v$ satisfies

   $$
   P(E)-P(S(1,v))\ \ge\ c_K V^{2/3}\left(\frac{D(E)}{V}\right)^2.
   $$

Consequently the answer to the question is affirmative throughout this small-volume range, with the requested equality cases. For instance one may take $K=\{u_i\ge 1/100,\ \sum u_i=1\}$. The constants are existential. No uniformity is asserted as a proportion vanishes. At general volumes part 1 gives a local result.

The key step is a weighted spectral gap on six fixed spherical faces. The trace-free Hessian of a weak kernel element has a divergence identity whose boundary flux cancels at triple edges. A separate estimate at the two vertices makes that cancellation legitimate. The nonlinear perimeter estimate uses a flux comparison and oriented swept volumes. Selection and compactness then allow arbitrary measurable partitions.

The main inputs from the literature are the Euclidean classification of Milman and Neeman [MN, Theorem 1.13], the standard-family result of Wang [W, Lemma 3.1 and Theorem 3.2] and the improved convergence theorem of Leonardi and Maggi [LM, Theorem 1.3]. References are listed at the end. We use standard BV facts, in particular compactness, lower semicontinuity, slicing, Gauss–Green and the two-sided reduced-interface representation for a finite partition.

## 2. Fixed faces and varying metrics

Put $s_i=-a_i/\sqrt{8/3}$ for the simplex vertices in the question, $n_{ij}=s_i-s_j$, $l_i(p)=s_i\cdot p$ on the unit $S^3$. The $n_{ij}$ are unit vectors. The standard cells $C_i$ minimize $l_i$ strictly, so they implement the prescribed maximum rule. Denote their six common faces by $\Sigma_{ij}$, with outward spherical normal $n_{ij}$ from $i$ to $j$. We include edges when taking closures or traces. Set $U=\operatorname{span}\{n_{i0}:1\le i\le3\}$ and choose a unit $e\perp U$. The two vertices are $\pm e$. In coordinates $p=\cos\theta\, e+\sin\theta\, z$, $z\in S^2\cap U$, each face is a round lune with metric

$$
d\theta^2+\sin^2\theta\,d\phi^2,\qquad 0<\theta<\pi,\quad 0<\phi<L,\quad L=\arccos(-1/3).
$$

Indeed on the link the triple rays point toward the normalized sites of the missing labels, and each pair spans the shorter arc. The link is the complete graph on four vertices. At a triple edge the three outward unit conormals within the faces sum to zero.

A Möbius chart from the sphere into the ball model pulls the metric back to $w^{-2}g_{S^3}$ on $\{w>0\}$, where

$$
w(p)=a+b\cdot p,\qquad a^2-|b|^2=-h^2 .
$$

For the basic stereographic coordinates $x=p_{\rm sp}/(1-p_4)$ the denominator is $(1-p_4)-h^2(1+p_4)/4$. For precomposition, the projective Lorentz action $(p,1)\mapsto \lambda(p)(p',1)$ has round length factor $1/\lambda$, as is seen by differentiating the null vector. Thus the new denominator is $\lambda w(p')$, still affine with the stated invariant. This is the usual Möbius representation, also used in [W, §3]. A chart is used to compute the metric, with no assumption that a general Möbius transformation preserves hyperbolic volumes.

In any admissible standard representative $w$ is strictly positive on the closed finite cells. Indeed each such open cell is connected and meets $\{w>0\}$. A first zero in its interior for $h>0$ gives infinite volume on the positive side of a smooth zero surface. In the Euclidean case the stereographic pole likewise gives infinite volume. Once the cell is contained in the positive set, even contact of its closure with a zero gives infinite volume by an interior cone and $w(p)\le C\,\operatorname{dist}(p,p_0)$ there. In particular $a>|b\cdot e|$ and $a>0$. This observation identifies the problem's family with the bounded standard family in [W, §3] after scaling to curvature $-1$ and using the hemisphere model. The latter is obtained by stereographic coordinates on the unit ball with hemisphere height $(1-|y|^2)/(1+|y|^2)$. Section 3 of [W] applies in arbitrary dimension in its stated range, including three finite cells in dimension three. It gives existence and uniqueness **within the family**. At $h=0$ we use [MN].

Representatives can be chosen smoothly locally in $(h,u)$, including at $h=0$. Start at a fixed chart and precompose by small conformal flows on the sphere with generators $\nabla(d\cdot p)$ for $d\in U$, keeping the ball model and varying $h$ as well. At the base point the derivative of each finite volume in the chart variation is

$$
\sum_{j\ne i}(d\cdot n_{ij})\int_{\Sigma_{ij}}w^{-3}\,dA.
$$

This is the flux of the generating field. The three differences $d\cdot n_{i0}$ give coordinates on $U$, and the matrix in these coordinates is a positive definite grounded graph Laplacian. Smoothness follows by integrating the smoothly varying volume densities over fixed compact cells. Apply the implicit function theorem. All the following local arguments may therefore use converging charts, with $w$ bounded away from zero on a common neighborhood of the closed finite cells. Unless specified otherwise derivatives and area elements on faces are round.

## 3. The form on the six lunes

Let $\mathcal H$ be the closed subspace of the direct sum of the six $H^1$ spaces with the following convention and trace condition,

$$
f_{ji}=-f_{ij},\qquad f_{ij}+f_{jk}+f_{ki}=0
\quad\text{on each }ijk\text{ edge}.
$$

Use the sum of the unweighted squared $H^1$ norms. Let $\mathcal C$ denote the three-dimensional space of constants $f_{ij}=c_i-c_j$. With sums over unordered faces define

$$
Q_w(f)=\sum_{i<j}\int_{\Sigma_{ij}}
   \left(w^{-2}|\nabla f_{ij}|^2-2a w^{-3}f_{ij}^2\right)dA,\qquad
(f,g)_w=\sum_{i<j}\int_{\Sigma_{ij}}w^{-3} f_{ij}g_{ij}\,dA .
$$

We prove that $Q_w$ has index three and its bilinear kernel is precisely the six-dimensional space $\mathcal K_w$ of round normal components of ambient Killing fields for $w^{-2}g_{S^3}$. In particular there is a uniform gap

$$
Q_w(f)\ge \gamma\|f\|_{H^1}^2\quad
\text{on } \mathcal H\cap(\mathcal C+\mathcal K_w)^{\perp_w}.
\tag{1}
$$

Uniformity in (1) is on compact sets of the coefficients in the admissible region. The proof works for any $a>0$ with $w$ positive on the closed faces. This allows a path from $w=1$.

### 3.1. Angular spectrum

Consider the sum of interval Dirichlet energies $\int_0^L |g'|^2$ on the six link arcs, with the same cyclic trace condition and free derivatives determined by the form. Its zero space is $\mathcal C$ by the triangle relations. Every positive eigenvalue is $\mu^2$ with $\mu\ge1$.

Orient the arcs and change the sign of each scalar component if necessary so that the vertex relation becomes the signed incidence sum of endpoint values equal to zero. This is possible by orienting the four triangles of the boundary of a tetrahedron coherently. Each label pair appears with opposite signs on its two incident triangles, and these triangles are the endpoints of the corresponding link arc. Take incidence $-1$ at the start and $+1$ at the end. Integration by parts shows that the oriented derivatives $g'$ agree at a vertex. For a positive mode, $G=g'$ is therefore continuous on the graph, solves $-G''=\mu^2G$, and its outward derivative sum is zero since $g''=-\mu^2g$. It is nonzero. If $\sin(\mu L)=0$ then $\mu\ge\pi/L>1$. Otherwise solving on each interval gives

$$
\sum_{j\sim i}G(j)=3\cos(\mu L)G(i).
$$

The vertex values cannot all vanish. The adjacency eigenvalues are $3,-1$, so $\mu L\ge L$. The angular form has a complete orthonormal eigenbasis by compactness on the finite intervals.

At $w=1$, separate these modes in $\theta$. On each zero angular mode the energy of a function orthogonal to constants is at least twice its squared norm by the round $S^2$ Poincaré inequality for axisymmetric functions. For $\mu\ge1$, the radial energy is at least

$$
\int_0^\pi \big(|u'|^2+|u|^2/\sin^2\theta\big)\sin\theta\,d\theta
\ \ge\ 2\int_0^\pi |u|^2\sin\theta\,d\theta .
$$

Apply the same inequality to $u(\theta)\cos\varphi$ on the full sphere. The finite-energy expressions give $H^1$ functions across the poles by removability of points for finite Dirichlet energy. Separation follows by Fubini and the angular form expansion on truncated bands followed by exhaustion. This proves index three at $w=1$.

### 3.2. Regularity at the vertices

A weak kernel element satisfies, on each face with $\Delta=\operatorname{div}\nabla$ and with the second relation on cyclically oriented faces at an edge,

$$
w\Delta f=2\nabla w\cdot\nabla f-2af,\qquad
\partial_{\nu_{ij}} f_{ij}
=\partial_{\nu_{jk}} f_{jk}
=\partial_{\nu_{ki}} f_{ki}.
\tag{2}
$$

Here $\nu$ is the outward conormal. Indeed one can test the weighted equation with $w^2$ times an arbitrary compatible test function to get an unweighted Poisson system with $L^2$ data and the natural derivative condition. Near an open edge identify the three round half-disks by isometries fixing the edge. The sum component has Dirichlet data and the two orthogonal components have homogeneous Neumann data. Odd and even reflection give $H^2$ up to this edge, and ordinary boundary regularity applied successively to the smooth lower-order system gives smoothness there.

Here are details giving facewise $H^2$ at either vertex. Stereographic flattening about the vertex gives six Euclidean sectors with the same angle $L$ and the same radial metric factor. Dirichlet energy in dimension two is unchanged. Localize with a common radial cutoff, equal to one near zero and supported in a small disk. The resulting unweighted negative Laplacian has $L^2(r\,dr\,d\phi)$ data, the trace condition and natural derivative condition unchanged. Extend by zero at large $r$. Each angular coefficient satisfies

$$
-u''-u'/r+\mu^2u/r^2=F,\qquad
\int_0^\infty(|u'|^2+\mu^2|u|^2/r^2)r\,dr<\infty .
$$

By the polar orthonormal frame and orthogonality of the angular eigenfunctions and of their derivatives, the squared Hessian integral for a finite angular projection is the sum over its modes of

$$
\int_0^\infty \left[
 |u''|^2+2\mu^2 |u'/r-u/r^2|^2+
 |u'/r-\mu^2u/r^2|^2
\right]r\,dr .
\tag{3}
$$

For $\mu\ge1$ this is at most $\int |F|^2r\,dr$. First solve with smooth data compactly supported away from zero and infinity in the finite-energy class. In $s=\log r$ the equation is $-u_{ss}+\mu^2 u=r^2F$, which uniquely determines the solution in $H^1(\mathbb R,ds)$. The end behaviors are multiples of $r^\mu$ at zero and $r^{-\mu}$ at infinity. Subtracting (3) from the squared Laplacian integral gives the endpoint difference of

$$
|u'|^2-2\mu^2 u'u/r+\mu^2 u^2/r^2 .
$$

Both limits vanish, including at $\mu=1$ where the linear term cancels exactly. Approximate the actual data with supports uniformly bounded above in $r$. Convergence in $L^2(r\,dr)$ implies convergence of $r^2F$ in $L^2(ds)$, hence convergence of the energy solutions and the bound by lower semicontinuity on annuli. At $\mu=0$, $ru'=-\int_0^r tF(t)\,dt$ by finite energy. Thus $u'\to0$ at zero by Cauchy–Schwarz, and the same endpoint identity applies directly on annuli since $u$ vanishes at large $r$. Summing the estimates for finite angular projections and passing weakly to the limit proves the claimed $H^2$ regularity.

### 3.3. Kernel and index

Write $t=\Delta f/2$ and $B=\nabla^2 f-tg$ on a round face, with $g$ its round metric. The crucial identity is

$$
\operatorname{div}(B/w)=0 .
$$

Indeed $\operatorname{div} B=\nabla(t+f)$ by curvature one. Differentiate $wt=\nabla w\cdot\nabla f-af$ and use $\nabla^2 w=-(w-a)g$ to get $w\nabla(t+f)=B\nabla w$. Test the divergence identity with $\nabla f$ and sum. On an edge with common unit tangent $\tau$, the quantities $B(\nu,\tau)$ agree because they are tangential derivatives of the common conormal derivative along a geodesic. They multiply tangential derivatives whose cyclic sum is zero. The cyclic sum of $t$ also vanishes by (2), since the three conormals sum to zero. Thus $\sum B(\nu,\nu)=-\sum B(\tau,\tau)=0$ by twice differentiating the trace relation along the geodesic. These terms multiply the common conormal derivative. All edge fluxes cancel.

For a justification at the two vertices, cut out radii of order $2^{-j}$ with common radial cutoffs supported away from the vertices, with derivative bounded by $C2^j$ on the transition annuli $A_j$ of radii $2^{-j}$ to $2^{1-j}$. On each sector an $H^1$ function $z$ satisfies
$2^j\|z\|_{L^2(A_j)}\le C(1+\sqrt j)\|z\|_{H^1}$.
Indeed the difference of averages on adjacent annuli is bounded by the gradient norm on their union times a fixed constant by scaled Poincaré. Telescope and use Cauchy–Schwarz, then Poincaré again. Apply this to first derivatives of $f$. Since $\sum_j\|B\|_{L^2(A_j)}^2<\infty$ over both vertices together, along a subsequence $\sqrt j\|B\|_{L^2(A_j)}\to0$. This kills the cutoff errors. We obtain

$$
\sum_{i<j}\int_{\Sigma_{ij}} |B|^2/w\,dA=0 .
$$

Consequently $t+f$ is constant on each face and the round Hessian equation gives

$$
f_{ij}(p)=c_{ij}+v_{ij}\cdot p,\qquad
v_{ij}\perp n_{ij},\qquad a c_{ij}=b\cdot v_{ij}.
\tag{4}
$$

For example, subtract the constant $t+f$ and differentiate the ambient vector equal to the spherical gradient of the remainder plus the remainder times $p$. It is constant. The last equation in (4) follows by substitution into (2).

On an edge the trace relation gives $\sum c_{ij}=0$ and $\sum v_{ij}$ orthogonal to the plane of the edge circle, with cyclic sums understood. The conormal derivative condition implies that $v_{ij}\cdot\nu_{ij}$ is common. In the orthogonal two-plane to the edge circle plane, $n_{ij},\nu_{ij}$ are an orthonormal basis for each incident face. Hence the projection of $\sum v_{ij}$ there is the common derivative times $\sum \nu_{ij}=0$. Thus $\sum v_{ij}=0$. There is a linear map from $U$ to $\mathbb R^4$ taking $n_{i0}$ to $v_{i0}$ and therefore all $n_{ij}$ to $v_{ij}$. Its bilinear form on $U$ is skew by testing the quadratic form on the three basis vectors and their pairwise differences. It extends uniquely to a skew map $A$ on $\mathbb R^4$ since $U$ has codimension one.

Conversely every such $A$ gives (4) with $v_{ij}=A n_{ij}$. The cyclic trace condition holds, and $(A n_{ij})\cdot\nu_{ij}$ is common since in the edge normal two-plane the three cyclic normals are carried to the three conormals by the same quarter-turn. Explicitly the inequality $l_i\le l_k$ on face $ij$ gives $\nu_{ij}=(n_{ij}+2n_{jk})/\sqrt3$, and cyclically. Equation (2) and integration by parts give the weak kernel property. These are precisely the round normal components of

$$
Y_A(p)=-Ap+\nabla_{S^3}(d_A\cdot p),\qquad d_A=-Ab/a.
$$

In fact $Y_A(w)=-w(d_A\cdot p)$ and its round infinitesimal length factor is $-d_A\cdot p$, so it generates isometries of $w^{-2}g_{S^3}$ preserving the positive domain. The six fields have independent normal data by (4), exhausting the dimension of the space of Killing fields in dimension three.

Along $w_s=1-s+sw$ the kernel thus has constant dimension six. Compactness of the facewise $H^1$ embedding in $L^2$ gives discrete spectrum in unweighted $L^2$. Each ordered eigenvalue varies continuously by min-max, since adding a common large multiple of the squared $L^2$ norm gives uniformly equivalent $H^1$ forms continuous in operator norm on $\mathcal H$. Thus the index is locally constant and stays three. Constants $\mathcal C$ are strictly negative and $Q_w(f,c)=-2a(f,c)_w$ for $c\in\mathcal C$ by polarization. Their weighted orthogonal complement is nonnegative with null space precisely $\mathcal K_w$, which is itself orthogonal to $\mathcal C$. This proves (1) by compactness. Indeed a unit $H^1$ sequence violating the gap, with weights in a compact admissible family, has a weak limit after passage to a subsequence, strong in $L^2$. The explicit kernel basis passes to the limit. The limit must be zero by nonnegativity and orthogonality, forcing the gradient norms to vanish too. This proves uniformity.

## 4. From the form to a perimeter inequality

We give estimates uniform along any converging sequence of the charts in Section 2. Suppose that the interface complex of a competitor $F$ is given by a homeomorphism $T$ from the reference complex, preserving incident labels and sides, $C^1$ on closed faces and approaching the identity in those norms. Work in the sphere coordinates. Assume here that both clusters have bounded finite chambers contained in a common compact part of the chart and matching volumes. Define

$$
f_{ij}(p)=n_{ij}\cdot T(p)\quad (p\in\Sigma_{ij}),\qquad
\epsilon=\max_{i<j}\|T-\mathrm{Id}\|_{C^1(\Sigma_{ij})}.
$$

In particular $f\in\mathcal H$ exactly, even for moving edges. Compose the competitor and $T$ by a small isometry so that $f\perp_w\mathcal K_w$. Indeed the derivative at the identity reference of the six inner products, using the flows from Section 3.3 and their normal data, is their invertible Gram matrix. Apply the implicit function theorem with $T$ as parameter, using a fixed skew basis. The adjusted maps still converge in $C^1$. In what follows $\epsilon$ refers to these adjusted maps.

### 4.1. Swept volumes

Use the common interpolation
$T_t(p)=((1-t)p+tT(p))/|(1-t)p+tT(p)|$, $0\le t\le1$.
Write $J_t$ for its signed round volume Jacobian on a face times the time interval, positive for outward velocity from $i$ to $j$. Uniformly on a face,

$$
n_{ij}\cdot T_t=t f_{ij}(1+O(\epsilon)),\qquad
J_t=f_{ij}+O\big(\epsilon(|f_{ij}|+|\nabla f_{ij}|)\big).
\tag{5}
$$

Indeed with $q=(1-t)p+tT(p)$ the four-dimensional determinant of $q$, two spatial derivatives of $q$ in an oriented orthonormal frame, and $T-p$, divided by $|q|^4$, gives $J_t$ with the outward sign. Expanding along $n_{ij}$ gives entries $tf,t\nabla f,f$. All cofactors except that of the last entry contain $T-p$, and the last cofactor is $1+O(\epsilon)$.

For each finite label the difference of its two integration currents is the sum of the oriented sweeps of its faces. To see this, their boundaries agree by the homotopy formula, since swept edge terms cancel and the oriented endpoint faces give the chamber boundaries. A compactly supported top-dimensional cycle in the connected noncompact chart vanishes, as its multiplicity has distributional gradient zero. Equivalently this argument follows by Stokes on the face prisms, with signed multiplicity for overlaps. Thus (5) applies to volume integrals even when a sweep folds. Total variations give

$$
D(F)\le d(F,S)\le C\|f\|_{H^1},\qquad
|(f,c)_w|\le C\epsilon\|f\|_{H^1}\|c\|_{H^1}\quad(c\in\mathcal C).
\tag{6}
$$

For the second estimate integrate $w(T_t)^{-3}J_t$ on each incident face and in time. Each finite-label sum is zero by the prescribed volumes. The exterior contributes the negative of the sum of the finite changes.

### 4.2. Flux and tilt

On the round sphere take $X_i=w\nabla_{S^3}l_i$, viewed in the metric $g_w=w^{-2}g_{S^3}$. The differences have $g_w$-norm at most one and are the outward unit normals on the reference faces. Directly,

$$
\operatorname{div}_{g_w} X_i
=w^3\operatorname{div}_{S^3}(w^{-2}\nabla l_i)
=-(w+2a)l_i-2b\cdot s_i.
\tag{7}
$$

Use $X_i-X_0$ on finite cells, and zero on the exterior. Comparing the fluxes on $F$ and $S$, the constant terms cancel by the volumes. The remaining flux change is

$$
-\sum_{i<j}\int_{\Sigma_{ij}}\int_0^1
 (w(T_t)+2a)\,(n_{ij}\cdot T_t)\,w(T_t)^{-3}J_t\,dt\,dA
=
-\tfrac12\sum_{i<j}\int_{\Sigma_{ij}}
 (w+2a)w^{-3}f_{ij}^2\,dA
+O(\epsilon\|f\|_{H^1}^2).
\tag{8}
$$

The perimeter minus flux on $S$ is zero. On a moving face with outward round unit normal $N$, the difference integrand with respect to physical area is $1-n_{ij}\cdot N$. Orthogonally decomposing $n_{ij}$ along $T(p)$, $N$, and the moving tangent plane gives

$$
1-n_{ij}\cdot N\ge
\tfrac12\big(f_{ij}^2+|\nabla_{T(\Sigma_{ij})}(n_{ij}\cdot p')|^2\big),
$$

where the gradient is round at $p'=T(p)$. Pull back this estimate by $T$. Both the round induced metric and its area density differ from the reference ones by $O(\epsilon)$, and the physical area factor is $w(T)^{-2}$. Adding (8) gives

$$
P(F)-P(S)\ \ge\ \tfrac12 Q_w(f)-C\epsilon\|f\|_{H^1}^2 .
\tag{9}
$$

In particular the factor $w^{-2}f^2/2$ from tilt cancels the corresponding negative part of (8). No estimate of a tangential displacement by the normal displacement has been used.

By (6), the weighted projection onto $\mathcal C$ has $H^1$ norm $O(\epsilon\|f\|_{H^1})$. The kernel projection vanishes by the isometry choice. Apply (1) after subtracting the constant projection. For all sufficiently close maps this proves

$$
P(F)-P(S)\ \ge\ c_1\|f\|_{H^1}^2\ \ge\ c_2 D(F)^2.
\tag{10}
$$

## 5. Removing all regularity assumptions on the competitor

Suppose part 1 fails on a compact parameter set. After extraction $(h_m,u_m)\to(h_*,u_*)$. Choose the smoothly converging representatives $S_m\to S_*$ of Section 2. Apply ambient isometries to competitors $E_m$ so that, writing $P_m,d_m$ for their own metric and often suppressing the subscript,

$$
0<\alpha_m=D(E_m)=d_m(E_m,S_m)\to0,\qquad
P_m(E_m)-P_m(S_m)\le \alpha_m^2/m .
\tag{11}
$$

Clusters with $D=0$ already give equality. We replace $E_m$ by uniformly almost-minimizing clusters while retaining sufficient control of their distance.

### 5.1. Selection and local comparisons

There is a common $C$ with $P(F)\ge P(S_m)-C d(F,S_m)$ for every competitor. Multiply the fields $X_i-X_0$ of Section 4 by a common smooth cutoff in $[0,1]$ equal to one near the entire reference complex, supported compactly in the chart, and extend by zero. Pairwise norm bounds and reference saturation persist. The divergences are uniformly bounded, proving the assertion by Gauss–Green.

Fix $M>C+1$ and on clusters of the prescribed volumes minimize approximately the functional

$$
J(F)=P(F)+M(d(F,S_m)-2\alpha_m)_+ +\alpha_m d(F,E_m).
$$

There exists $F_m$ such that

$$
J(F_m)\le J(E_m),\qquad J(F_m)\le J(G)+d(G,F_m)
\tag{12}
$$

for every equal-volume $G$. Here is the short variational argument. Start with $Z_0=E_m$. In the closed descent set $\{Z:J(Z)+d(Z,Z_j)\le J(Z_j)\}$ choose $Z_{j+1}$ within $2^{-j}$ of its infimum of $J$. The sets are nested, distances telescope against decreases of $J$, and the limit exists by $L^1$ completeness for measurable labeled partitions of fixed volumes, taking infinite perimeter to cost infinity. Lower semicontinuity places the limit in every set. Any further descent point belongs to every set and has cost at least the limiting cost, hence coincides with the limit. This gives (12).

By the bound just proved and (11)–(12), $d(F_m,S_m)=O(\alpha_m)$, and $P(F_m)$ is bounded. Further, for a modification $G$ of $F_m$ supported compactly inside any metric ball of sufficiently small fixed radius $r_0$, with no volume constraint, we have

$$
P(F_m)\le P(G)+\Lambda d(G,F_m)
\tag{13}
$$

for a common $\Lambda$. To verify this, choose two disjoint collections of three smooth vector fields near the limit cluster, each collection independently changing all three volumes. Use separate small balls on the three exposed faces, testing against their outward normals, with all six closures disjoint in a compact region. In each collection the derivative matrix for the limit is diagonal nonsingular. For $F_m$ the same matrices converge, by the divergence formula and local $L^1$ convergence in ball coordinates. The small-flow volume maps have uniformly bounded second derivatives by integrating smooth Jacobians, so their inverses exist on a uniform neighborhood of zero with a uniform Lipschitz bound. Choose $r_0$ small enough that the change ball avoids one collection and the volume errors are in that neighborhood. Correct $G$ there using flow parameters $O(d(G,F_m))$. The perimeter cost is bounded by a constant times that size by the area formula and the perimeter bound for $F_m$ on the untouched collection. The volume of changed labels under this correction is bounded the same way, by integrating absolute normal speeds along the transported reduced boundaries, or by the BV translation estimate in flow coordinates. Applying (12) to the corrected cluster and using the uniform Lipschitz constants of the penalties yields (13). The same proof applies to $S_*$ in the Euclidean chart metric $dx^2$, since its finite chambers there form a bounded Euclidean standard bubble minimizing for their Euclidean volumes by [MN].

### 5.2. Confinement and conversion to Euclidean almost-minimality

The finite chambers of $F_m$ are confined, modulo null sets, to a fixed compact subset of the limiting ball chart for large $m$. Here is a uniform clearing estimate. Let $A$ be their union and $z(r)=|A\cap B(x,r)|$ in the metric of $M_{h_m}$. Fill the ball with exterior and apply (13) for almost every $r<r_0$ (using a slightly larger comparison ball). The new cut costs $z'(r)$, so

$$
P(F_m;B(x,r))\le z'(r)+\Lambda z(r),\qquad
z(r)^{2/3}\le C(2z'(r)+\Lambda z(r)).
$$

For the latter use $\operatorname{Per}(A\cap B)\le P(F_m;B)+z'(r)$ and the Euclidean isoperimetric inequality in charts centered at $x$, uniformly comparable for small balls and bounded $h_m$. Since $z(r)\le C'r^3$, absorb the last term at small radii. At every density point of $A$, integration of $(z^{1/3})'\ge c$ gives $z(r)\ge c' r^3$. A fixed small ball disjoint from all reference finite cells cannot satisfy this for large $m$ by $d(F_m,S_m)\to0$. The reference cells lie in a common compact set, whose sufficiently small metric neighborhoods stay compactly inside the limiting chart. This proves confinement.

Now view these clusters in $\mathbb R^3$ by extending the exterior. On a slightly larger compact neighborhood the perimeter density is
$\rho=(1-h_m^2|x|^2/4)^{-2}$, with uniform positive bounds and Lipschitz constant. For changes supported in small Euclidean balls meeting the confined region, (13) gives, with Euclidean perimeter measures and changed-label set $B$,

$$
\mu(\mathbb R^3)\le C|B|_{\rm Eucl},\qquad
\mu=\rho(dP_{\rm Eucl}(F_m)-dP_{\rm Eucl}(G)).
$$

The signed measure is taken on the neighborhood and vanishes outside the change ball. To remove the weight, also use (13) for the competitor taking $G$ on $\{\rho<t\}$ and $F_m$ elsewhere within the ball. BV slicing gives for almost every $t$

$$
\mu(\{\rho<t\})\le C|B|_{\rm Eucl}+t\,\mathcal H^2_{\rm Eucl}(B\cap\{\rho=t\}).
$$

The last term is the single interface cost at a changed trace. If $0<b_0\le\rho\le b_1$ on the neighborhood, integrate using

$$
1/\rho=1/b_1+\int_{b_0}^{b_1}{\bf1}_{\rho<t}\,dt/t^2 .
$$

The cut term is bounded by $C|B|_{\rm Eucl}$ by coarea. Constant density needs no slicing. We have proved the Euclidean $(\Lambda',r'_0)$ comparison of [LM, (1.1)] uniformly. Balls missing the confined region are immediate. We may decrease $r'_0$ to keep every finite cell positive under a change, since Euclidean volumes stay bounded below.

Thus in Euclidean coordinates $F_m$ converge in $L^1$ to the bounded Euclidean standard cluster $S_*$, with a common almost-minimality bound for the sequence and limit. The limit is an isoperimetric cluster of the regularity specified in [LM, Remark 1.2]. In particular, the face extensions used in the proof of that theorem are available directly here. In [LM, §5, (5.6)–(5.8)] take the entire supporting sphere, or a larger bounded open planar disk for a flat face. Intrinsic distances are bounded by $\pi/2$ times chord length on the sphere, and the normal field is a restriction of an affine field in both cases. The edge arcs extend smoothly as well. This directly supplies the extension step without relying on a choice of signs or Taylor coefficients in the Whitney conditions printed in [LM, (1.7)]. By [LM, Theorem 1.3] the boundary complexes admit facewise $C^1$ diffeomorphisms from the limit approaching the identity in $C^1$. The faces and sides correspond with their labels. Indeed each open face has an interior patch with a single sheet, whose sides are identified by $L^1$ convergence, and the adjacent labels continue along the connected sheet. Transferring by the smoothly converging charts gives exactly the maps required in Section 4 from the fixed spherical complex.

It follows that $P(F_m)-P(S_m)\ge c_2 D(F_m)^2$. Inserting this into (12) gives

$$
c_2 D(F_m)^2+\alpha_m d(F_m,E_m)\le\alpha_m^2/m.
$$

But $\alpha_m\le D(F_m)+d(F_m,E_m)$, a contradiction. This proves part 1, including competitors that have arbitrarily small components far from the main cluster.

## 6. Globalization for small volumes

We first prove a compactness assertion. If $h_m\to0$, $u_m\to u$ in the positive unit simplex and clusters $E_m$ of those volumes satisfy

$$
\limsup_m P_m(E_m)\le P_0(S(0,u)),
\tag{14}
$$

then $D(E_m)\to0$. We include the tightness argument because there is no a priori diameter bound.

Take a maximal unit-separated net in each $M_{h_m}$. Its open unit balls cover, with overlap bounded by a uniform constant by disjoint half-ball packing and bounded volumes of balls of radius two. Rank the balls with positive mass of the union $A_m$ of finite cells in decreasing order of this mass $z_{mj}$, padding a finite list by zeros. Uniformly,

$$
\sum_j z_{mj}^{2/3}\le C,\qquad
\sum_{j>N} z_{mj}\le C' (N+1)^{-1/2}.
\tag{15}
$$

Indeed $|A_m|=1$ and the unit balls have volume at least $4\pi/3$. Apply relative isoperimetry on each ball, uniform by centered coordinates, and sum using bounded overlap and $\operatorname{Per}(A_m)\le P_m(E_m)$. The first estimate gives $z_{mj}\le(C/j)^{3/2}$ and the second follows, with a changed constant.

Pass diagonally to limits of the ranked masses and of the mutual distances in $[0,\infty]$ for all indices of positive limiting mass. Group those indices by finite limiting distance. In each group recenter at a representative by an isometry and use centered ball charts. Local BV compactness on increasing balls and another diagonal extraction give Euclidean limit clusters $G^a$ of positive total finite mass, allowing individual zero volumes. Their volume vectors $u^a$ and perimeters obey

$$
\sum_a u^a=u,\qquad
\sum_a P_0(G^a)\le\liminf_m P_m(E_m).
\tag{16}
$$

For the upper bounds take finitely many representatives and fixed large radii. These balls eventually separate, their chart metrics converge smoothly to the Euclidean metric on compact sets, and lower semicontinuity applies. Then exhaust. For the reverse volume bound, among the first $N$ balls those of zero limiting mass carry $o(1)$ together and the others lie in balls of some fixed radius depending on $N$ around the finitely many corresponding representatives. The omitted mass is bounded by (15). Take limits and then $N\to\infty$ to obtain total mass one, hence equality label by label.

Replace each limit cluster by a Euclidean minimizer of its nonzero volumes, dropping empty labels and preserving all other labels. Such bounded minimizers exist by the single-ball theorem and [MN, Theorem 1.13]. Place them by translations in mutually separated balls escaping to infinity if necessary, with gaps at least one. Their union label by label is an admissible Euclidean competitor of volumes $u$ with perimeter the sum of the individual minima, by local finiteness and additivity. Equations (14) and (16) make it a Euclidean minimizer. There can be only one group. Indeed the support of the finite mass in the Euclidean standard triple is connected, since the closed finite cells are connected and share vertices. This support is invariant under null changes, whereas two or more groups have separated supports. The single original limit $G^a$ must itself be a Euclidean minimizer by the same inequalities.

Thus, up to one recentering and a fixed Euclidean rigid motion in the limit, the local limit is $S(0,u)$ by [MN]. Its full mass is one, so convergence is tight. Choose the local representatives of $S(h_m,u_m)$ from Section 2 starting at this very Euclidean limit. Their finite chambers stay in a common compact set and converge there. Local convergence and tightness give $D(E_m)\to0$ in the varying metrics. This extraction applies on every subsequence, proving the assertion.

Apply part 1 on $[0,1]\times K$. For all sufficiently small $h>0$ and $u\in K$ there is a uniform positive lower bound for $P(E)-P(S(h,u))$ whenever $D(E)\ge\delta$. Otherwise one could take $h_m\to0$ and such competitors with deficit at most $1/m$, extract convergent $u_m$, and use smooth convergence of the standard areas to obtain (14), a contradiction. As $D\le2$ at unit total volume, this bound and part 1 give the quadratic inequality globally for these $h$.

Finally rescale lengths in curvature $-1$ by $V^{-1/3}$. The new curvature is $-V^{2/3}$, so $h=V^{1/3}$. Volumes and changed-label distance divide by $V$, and perimeters divide by $V^{2/3}$. The standard family is unchanged under this change of units. This proves part 2.

## References used in the proof

- [MN] E. Milman and J. Neeman, [The Structure of Isoperimetric Bubbles on $\mathbb R^n$ and $\mathbb S^n$](https://arxiv.org/pdf/2205.09102v4), Euclidean conjecture in the introduction and Theorem 1.13.
- [W] Z. Wang, [Triple bubbles in the hyperbolic plane](https://arxiv.org/pdf/2611.01367v1), Section 3, especially Lemma 3.1 and Theorem 3.2. Only the general standard-family statements are used.
- [LM] G. P. Leonardi and F. Maggi, [Improved convergence theorems for bubble clusters. II. The three-dimensional case](https://arxiv.org/pdf/1505.06709v1), equation (1.1) and Theorem 1.3.
