# A power remainder in the edge law for Robinson triangles

## 1. Result and scope

Take the density of states $\nu$ **per triangle** in Physics Commons PC-7508 and $F(t)=\nu((-\infty,t])$. We use the legal four-colour Robinson substitution of Damanik, Embree, Fillman and Mei [1, Definitions 2.3–2.4]. The whole-side tile graph is model T1 of [2, §6.1]. The sign $L=D-A$ follows the question and [1, §1.2]. The summands appear with reversed sign in [1, (2.1)].

**Theorem.** The edges are $0,6$, and reflection $t\mapsto6-t$ preserves $\nu$. There exist $a>0$, $\delta>0$ and $C<\infty$ such that for every interval $I\subset[0,r]$, with **any** endpoint convention, and all sufficiently small $r>0$,

$$
 \left|\nu(I)-\frac{|I|}{4\pi a}\right|\le C r^{1+\delta}.
 \tag{1}
$$

The same holds for $I\subset[6-r,6]$. In particular,

$$
 F(t)=\frac{t}{4\pi a}+O(t^{1+\delta}),\qquad
 1-F(6-t)=\frac{t}{4\pi a}+O(t^{1+\delta})\qquad(t\downarrow0).
 \tag{2}
$$

The constant has converging two-sided finite variational bounds. The included exact calculation gives

$$
                   2.046415\ \le\ 1/a\ \le\ 2.084038 .
 \tag{3}
$$

Thus there is a uniform two-energy Lipschitz bound for spacings $h\ge r^{1+\delta}$ in an edge layer of depth $r$. For any $0<\eta<\delta$, the secant slopes for $h\ge r^{1+\eta}$ converge uniformly to $1/(4\pi a)$ there. Within the layer each atom has mass $O(r^{1+\delta})$, and each interval of zero mass has length $O(r^{1+\delta})$. For an interval crossing the edge use its intersection with $[0,6]$ in (1).

This is a **partial result** for Question 8.7 via 8.6 in [1] and part 3 of [3]. The derivatives are one-sided from inside the spectral range. The error in (1) can exceed the main term for very small spacings. We do not decide unrestricted neighbourhood Hölder or Lipschitz continuity, or exclude atoms accumulating at an edge. The neighbourhood questions at opposite ends are equivalent for each exponent.

The first step is a contraction of the difference between two cell energies after a fixed number of inflations. It uses rotation mixing of second-rank tensors, a mean-gradient identity and nonconcentration of the normalized difference at the boundary. The second step compares whole trial spaces on the exact graph and on continuum squares. The estimates are uniform in the size of the square. We need neither numerical eigenvalue extrapolation nor a heat-kernel Tauberian remainder.

## 2. Geometry, hierarchy and reflection

Put $\phi=(1+\sqrt5)/2$, $s=\sin(36^\circ)$. Scale the equal legs to 1. The acute and obtuse shapes $A,O$ have respective base lengths $\phi^{-1},\phi$ and areas $s/2,\phi s/2$. In an ordered triangle $(t,b,c)$, $t$ is the apex and $b,c$ are the ordered base endpoints. In the drawing in [1, p. 7], take $b$ on the left and $c$ on the right for each of the four parent tiles. The sign of $\det(b-t,c-t)$ is positive in the top row and negative in the bottom row.

Here are the ordered children in parent coordinates, before rescaling their legs to 1. Write $[u,v]_\lambda=(1-\lambda)u+\lambda v$.

* For $A$, set $x=[t,c]_{\phi^{-1}}$. The children are $A(b,c,x)$ and $O(x,b,t)$.
* For $O$, set $x=[t,b]_{\phi^{-2}}$, $y=[b,c]_{\phi^{-1}}$. The children are $O(x,y,b)$, $A(y,t,x)$ and $O(y,c,t)$.

Here, for example, $A(b,c,x)$ has apex $b$ and base ordered from $c$ to $x$. The signs relative to the parent are $(+,-)$ and $(-,+,+)$ respectively. These formulas encode the cuts and colours of Definition 2.4 on both hands. They can be checked with $b=(0,0)$, $c=(\text{base length},0)$ and $t=(c_1/2,\pm s\phi)$ for $A$, $t=(c_1/2,\pm s)$ for $O$, using $s^2=(3-\phi)/4$. The children have legs $\phi^{-1}$.

For seam compatibility call the directed base $b\to c$ by $S$ for $A$, $L_b$ for $O$. Call the two directed legs $U,V$, respectively $t\to b,t\to c$ for $A$ and $t\to c,b\to t$ for $O$. Internal sides are paired with identical label and direction, $V$ in $A$, and $V,U$ in $O$. The boundary words along the labelled arrows are

$$
 S\mapsto U,\qquad L_b\mapsto(-L_b)(-V),\qquad
 U\mapsto -L_b,\qquad V\mapsto(-U)(-S).
$$

A minus sign reverses the child arrow. These words follow by reading the ordered triples. Already matched sides receive identical subdivisions, including their order. Induction and legality give an edge-to-edge triangulation. In particular, the graph is cubic. The central vertex of the seed in [1, Figure 6] has ten sectors. The seed alone would not prove a statement about all vertex stars.

A parity check independent of the hand labels works at every primal vertex. In units of $36^\circ$ the incident angles sum to 10. The number of odd angles is even. Every even angle is an acute triangle's base angle, and these angles occur in pairs across the uniquely short base. The total valence is even. The planar dual is bipartite, since a simple dual cycle bounds a finite union of even faces. This agrees with the directed-side parity correction to the withdrawn five-cycle argument discussed in [4]. No five-cycle estimate is used.

Let $J$ multiply by the two signs of a bipartition. Then $JLJ=6I-L$. Positivity and the norm bound give $\Sigma\subset[0,6]$, while indicators of growing disks have Rayleigh quotient $O(1/R)$ by the uniform area and diameter bounds. This proves the edge assertion. Compressions with diagonal 3 have the exact reflection, and their difference from induced graph Laplacians has rank at most the boundary size. Passing to the limit gives reflection of measures, in particular $F(6-t)=1-F(t-)$, including jumps. A positive-exponent continuity bound on an open interval precludes jumps there, so it transfers verbatim to the reflected interval.

A level-$n$ cell has legs $\ell=\phi^n$ and the unit mesh of its $n$-fold subdivision. For any fixed $n$ we may partition a legal plane tiling into such cells. Indeed, growing disks with a collar occur in arbitrarily high legal supertiles by Definition 2.3 and the primitive four-colour matrix. In the induced decompositions, every fixed tile has only finitely many possible level-$n$ parents with its specified position in the subdivision. A diagonal subsequence gives a global partition. The argument works for any finite stack of levels. We need no uniqueness of decomposition.

The count matrix on shapes is $\left(\begin{smallmatrix}1&1\\1&2\end{smallmatrix}\right)$ with eigenvalues $\phi^2,\phi^{-2}$. Consequently, on either level-$n$ cell $Q$,

$$
 \frac{\#\{\text{unit triangles of }Q\}}{|Q|}
 =\rho+O(\ell^{-4}),\qquad
 \rho=\frac{2(1+\phi)}{s(1+\phi^2)} .
 \tag{4}
$$

This follows by projecting onto $(1,\phi)$, the area vector up to scale. It gives the density $\rho$ in large squares by discarding the cells meeting the boundary at fixed $n$ and then taking $n\to\infty$. We use the DOS limit specified in the question on squares. Both induced and zero-exterior restrictions have this same weak limit.

## 3. The exact energy on side midpoints

For a union of mesh triangles let $V$ consist of functions affine separately on each triangle and single-valued at side midpoints (the Crouzeix–Raviart space). Write $\nabla_h$ for the trianglewise gradient. The integral of a trace on a side is its length times its midpoint value. Thus internal traces cancel in the integrated gradient formula.

With $z_e$ the midpoint values and $\bar z_T$ their average on $T$, put

$$
 \mathcal E(z)=2\sum_T\sum_{e\subset\partial T}(z_e-\bar z_T)^2
   =\int \nabla_h z\cdot M_T\nabla_h z,\qquad
 M_T=\frac{2}{|T|}\sum_e(m_e-g_T)(m_e-g_T)^t ,
 \tag{5}
$$

where $m_e$ and $g_T$ are the side midpoint and centroid. The two shapes give uniform bounds $\lambda I\le M_T\le\Lambda I$ by noncollinearity. Denote the polarized energy by $\mathcal E(z,v)$. For a finitely supported real graph function $f$ on the full plane,

$$
 G(f)=\sum_{T\sim T'}^{\rm unordered}(f_T-f_{T'})^2
     =\min_z 2\sum_T\sum_{e\subset\partial T}(f_T-z_e)^2 .
 \tag{6}
$$

Each minimizing $z_e$ is the average of the two incident values. Conversely the best $f_T$ for given $z$ is $\bar z_T$. In particular, the first lift satisfies $\mathcal E(z)\le G(f)$ and $\sum_T|f_T-\bar z_T|^2\le G(f)/6$. The reverse map gives $G(\bar z)\le\mathcal E(z)$. We keep the mass on the graph and compare norms in Section 6.

## 4. Cell matrices and their mixing

For a cell $Q$, define positive symmetric matrices $D_Q,B_Q$ by

$$
 p\cdot D_Qp=|Q|^{-1}\min_{z=p\cdot x\ {\rm at\ boundary\ midpoints}}\mathcal E_Q(z),
\quad
 q\cdot B_Qq=|Q|^{-1}\max_{z\in V(Q)}
 \left(2q\cdot\int_Q\nabla_h z-\mathcal E_Q(z)\right).
 \tag{7}
$$

Write $u_Q(p),v_Q(q)$ for the optimizers, fixing a free additive constant for $v$. The Dirichlet mean gradient is $p$ by trace cancellation. The free equation is $\mathcal E_Q(v,z)=q\cdot\int_Q\nabla_h z$ for all $z$. By polarization the free mean gradient is $B_Qq$. Both optimizers are harmonic against zero-boundary-midpoint tests. The matrices are uniformly bounded and coercive by (5), Jensen's inequality and affine competitors (for $B$ test with an optimized affine function). In particular

$$
 |Q|^{-1}\mathcal E_Q(u_Q(p)-v_Q(q))=
 p\cdot D_Qp+q\cdot B_Qq-2p\cdot q .
 \tag{8}
$$

Under any subdivision into descendant cells $P$, both matrices satisfy $H_Q\le\sum_P |P|H_P/|Q|$ in quadratic-form order, for $H=D,B$. More precisely the directional defect, multiplied by $|Q|$, equals

$$
 \sum_P\mathcal E_P(u_Q(p)-u_P(p))\quad\text{or}\quad
 \sum_P\mathcal E_P(v_Q(q)-v_P(q)),
 \tag{9}
$$

respectively. For $D$ the affine-boundary child solutions glue, and their difference from the parent optimizer has zero boundary midpoints. For $B$ restrict the parent to each child and complete the square using its free equation. This is the paired variational idea of [5, §1.4] in a deterministic, nonconforming space.

Rotate a cell to the reference position with base pointing right. For each level and each $H$, keep four matrices indexed by shape and sign. Let $\mathcal P$ map a tuple to its child area averages, conjugating each child tensor into the parent frame. Explicitly, $(\mathcal P H)_i=\sum_{P\text{ child of }i} (|P|/|Q_i|) R_P H_{i(P)} R_P^t$, where $Q_i$ is the reference parent, $i(P)$ is the signed child type, and the rotation $R_P$ sends the positive horizontal direction to the ordered base direction of $P$. On scalar matrices the transition weights are child area fractions. They sum to 1, and the four-state chain is primitive. Every state has a loop, $A_\sigma$ leads to $O_{-\sigma}$, and $O_\sigma$ leads to $A_\sigma,O_{-\sigma}$. Its stationary weights are

$$
 \pi_{A_\pm}=\frac{1}{2(1+\phi^2)},\qquad
 \pi_{O_\pm}=\frac{\phi^2}{2(1+\phi^2)} .
$$

Indeed the shape weights are proportional to the squared coordinates of the area vector, and reflection exchanges the signs. Define $\langle H\rangle=\sum_i\pi_i\,\mathrm{tr}(H_i)/2$. Put $d_n=\langle D_n\rangle$, $b_n=\langle B_n\rangle$. Both are nonincreasing by (9). Their scalar gap

$$
             g_n=d_n-1/b_n\ge0
 \tag{10}
$$

is nonincreasing, since both averages are nonincreasing. Nonnegativity follows by averaging (8) over the two coordinate directions and states with $q=p/b_n$. In particular $1/d_n\le b_n$.

**Mixing.** In a fixed tuple norm, for some $\theta<1$,

$$
 \|\mathcal P^j H-\langle H\rangle I\|
     \le C\theta^j\|H-\langle H\rangle I\| .
 \tag{11}
$$

For traces this follows from primitivity. On traceless symmetric matrices identify $\left(\begin{smallmatrix}x&y\\y&-x\end{smallmatrix}\right)$ with $x+iy$. Conjugation by a rotation of angle $\omega$ acts by $e^{2i\omega}$. The signed states use only rotations. For an eigenvector with eigenvalue of modulus one, a coordinate of maximum modulus forces equality in the triangle inequality and, by irreducibility, equal moduli throughout. Thus every self-loop would have the same phase, the eigenvalue. For the positive $A$ parent the self-child base points from $c$ to $x$ at $108^\circ$. For the positive $O$ parent it points from $c$ to $t$ at $144^\circ$. The doubled phases differ. This rules out the unit circle, and finite dimensionality proves (11).

For $h_n=\langle H_n\rangle$, the defect $\mathcal P H_n-H_{n+1}$ is componentwise positive semidefinite and has norm at most $C(h_n-h_{n+1})$ by positivity of every weight. Iteration gives, for $k\ge n$,

$$
 \|H_k-h_k I\|\le C\theta^{k-n}\|H_n-h_n I\|+C(h_n-h_k).
 \tag{12}
$$

Here and below isotropic matrices on the right denote constant tuples. We will need a sharper starting bound for $B_n$. For any cell and any $p$, (8) with $q=p/b_n$ is at most $C g_n|p|^2$ at level $n$. Indeed the nonnegative quadratic forms have weighted half-trace $g_n$. Jensen applied to the mean gradient of the difference gives

$$
                        \|B_n-b_nI\|\le C\sqrt{g_n}.
 \tag{13}
$$

The estimates are independent of the spatial orientation of a cell.

## 5. A uniform contraction

**Lemma.** There are an integer $m\ge1$ and $0<\tau<1$ with $g_{n+m}\le\tau g_n$ for every $n$.

Suppose otherwise. There are windows $[n,N]$ along a sequence with $N-n\to\infty$, $g_n>0$ and $g_N/g_n\to1$. Indeed, take length $j$ and ratio greater than $1-1/j$. Throughout this argument $o(1)$ refers to this sequence. Since the two drops in (10) have the same sign and $b$ is uniformly bounded above and below,

$$
                 d_n-d_N+b_n-b_N=o(g_n).
 \tag{14}
$$

Set $\beta=1/b_N$ for each window. For a fixed coordinate unit vector $p$ in the parent frame and for any cell $P$ in the window, use **the same spatial vectors** $p,\beta p$ and put $w_P=u_P(p)-v_P(\beta p)$. In any orientation, for $P$ of level $k\in[n,N]$,

$$
 |P|^{-1}\mathcal E_P(w_P)\le C g_n,\qquad
 \left|\operatorname{avg}_P\nabla_h w_P\right|
 \le C\theta^{k-n}\sqrt{g_n}+o(g_n).
 \tag{15}
$$

For the first bound use (8), positivity and its weighted half-trace $d_k+\beta^2 b_k-2\beta=g_N+o(g_n)$. For the second use $p-\beta B_Pp$, (12)–(14), and $\beta b_N=1$. For a level-$N$ parent $Q$ partitioned at level $k$, (9) and (14) imply

$$
          \sum_{P\subset Q}\mathcal E_P(w_Q-w_P)
              \le |Q|\,o(g_n).
 \tag{16}
$$

Indeed, a descendant optimizer uses the affine boundary data in the original spatial coordinates. Translating the origin changes the Dirichlet solution only by a constant. The positive defect tuple $\mathcal P^{N-k}H_k-H_N$ has weighted half-trace $h_k-h_N$, so the bound holds even for a specified parent and direction. In (16) constants in the free solutions are immaterial.

For each window choose a state and a coordinate direction with $\mathcal E_Q(w_Q)/|Q|\ge g_N$ by (8) and averaging. Pass to a subsequence fixing both. By translation and dilation $R=\phi^N$, represent $Q$ on its fixed unit reference triangle $\Omega$. Subtract the mean and put

$$
        W(y)=\frac{w_Q(Ry)-\operatorname{avg}_Q w_Q}{R\sqrt{g_n}} .
$$

Translations of coordinates are suppressed. Its mesh size is comparable to $\epsilon=1/R$. Its mean is zero, and its squared gradient integral is bounded above and bounded away from zero by (5) and the choice of $Q$. It is discrete harmonic on $\Omega$, meaning that the polarized form in (5) vanishes against all zero-boundary-midpoint tests. Its coefficient matrix on each scaled triangle is the original scale-invariant $M_T$. In particular, $\mathcal E_\Omega(W)=\mathcal E_Q(w_Q)/(R^2g_n)\ge |\Omega| g_N/g_n$.

We record three consequences in detail.

**(i) Compactness and weak gradients.** On a shape-regular mesh of size comparable to $\epsilon$ on $\Omega$, replace a midpoint-continuous affine function $Z$ at each vertex by the average of its incident traces, and interpolate continuously to obtain $Z^c$. Then

$$
 \|Z-Z^c\|_2\le C\epsilon\|\nabla_h Z\|_2,\qquad
 \|\nabla Z^c\|_2\le C\|\nabla_h Z\|_2 .
 \tag{17}
$$

Indeed, two incident triangles sharing an edge agree at its midpoint, so their values at the common vertex differ by at most $C\epsilon$ times the sum of their gradient magnitudes. Chain within the vertex fan, which has bounded size, and scale the affine norm estimates on each triangle. Summing uses bounded overlap. The same construction applies on the plane. Thus the ordinary Poincaré and Rellich theorems give $L^2$ precompactness of $W$. Along any strongly convergent subsequence a weak limit of the broken gradients is the distributional gradient of the strong limit. In integration by parts against a smooth compactly supported test, the interior jump on each edge has zero integral. Subtracting the midpoint test value bounds the sum of jump terms by $C\epsilon\|\nabla_h W\|_2$ times the supremum of the test gradient on this fixed domain, by the same affine bounds and Cauchy–Schwarz.

For any fixed depth $j$, partition $\Omega$ by its depth-$j$ children, corresponding to $k=N-j$. The average of $\nabla_h W$ on each of them tends to zero by (15)–(16), since the area fractions are fixed and $k-n\to\infty$. These partitions have diameters tending to zero as $j\to\infty$. Thus every weak gradient limit vanishes, by testing first against cellwise constants and then against continuous functions. The mean condition gives $W\to0$ strongly in $L^2$.

**(ii) Interior decay.** For a smooth cutoff $\chi$ compactly supported in $\Omega$, use the midpoint interpolant of $\chi^2 W$ as a harmonic test. On a mesh triangle put $c=\chi$ at its centroid and $K=\|\nabla\chi\|_\infty$. The gradient of the test differs from $c^2\nabla_h W$ in local $L^2$ norm by at most

$$
                 C(|c|K+\epsilon K^2)\|W\|_{L^2(T)} .
$$

Indeed, at each midpoint the multiplier differs from $c^2$ by at most $C\epsilon(|c|K+\epsilon K^2)$, and the affine inverse estimate costs $C/\epsilon$. Ellipticity, summation and absorption yield

$$
 \sum_T c_T^2\|\nabla_h W\|_{L^2(T)}^2
 \le C K^2\|W\|_2^2+C\epsilon K^2\|\nabla_h W\|_2\|W\|_2 .
$$

It follows that the gradient energy tends to zero on every compact subset of the interior.

**(iii) Boundary control.** For fixed $j$, take the union of all closed depth-$j$ cells touching the boundary. Its area is $O(\phi^{-j})$ by the diameter bound. The normalized energy there is at most $C\phi^{-j}+o(1)$ by (15)–(16), using $\mathcal E(w_Q)\le2\mathcal E(w_P)+2\mathcal E(w_Q-w_P)$ on each child, with the forms restricted to that child. Every remaining closed child lies in the interior. Apply (ii) first for fixed $j$, then let $j\to\infty$. This contradicts the positive lower bound for the total normalized energy. The lemma follows.

Consequently $g_n\le C e^{-cn}$ for some $c>0$, including the case when it reaches zero. The limits $d_\infty=a$ and $b_\infty=1/a$ satisfy

$$
 \frac1{d_n}\le \frac1a\le b_n,\qquad
 0\le d_n-a\le g_n,\qquad 0\le b_n-1/a\le Cg_n .
 \tag{18}
$$

Apply (12) from $\lfloor n/2\rfloor$ to $n$ with the uniform matrix bounds. For some $\gamma>0$, uniformly over level-$n$ cells of leg $\ell=\phi^n$,

$$
 \|D_Q-aI\|+\|B_Q-a^{-1}I\|\le C\ell^{-\gamma}.
 \tag{19}
$$

Only the existence of $\gamma$ is asserted. Estimate (18) gives a computable enclosure independently of an explicit value of $\gamma$.

## 6. Uniform comparison of trial spaces

All functions here live on the plane with compact support, and constants are independent of the support size. Write $\|\cdot\|_2$ for Lebesgue norm, $\|\cdot\|_G$ for counting norm. Choose a partition into cells of leg $\ell=\phi^n$ and let $P_\ell$ denote averaging on each cell. Let $S_H$ be convolution with a nonnegative smooth function of integral 1 supported in a disk of radius $H$, obtained by dilation of a fixed kernel. Assume $H\ge\ell\ge1$.

### 6.1. Norm conversion

For a midpoint function $z$, its triangle mean equals $\bar z_T$. Write $\mathcal M z=(\bar z_T)_T$. Uniformly on the plane,

$$
 \left|\|\mathcal M z\|_G-\sqrt\rho\|z\|_2\right|
 \le C\ell\|\nabla_h z\|_2+C\ell^{-4}\|z\|_2 .
 \tag{20}
$$

Indeed, $\|z-P_\ell z\|_2\le C\ell\|\nabla_h z\|_2$ by (17) on each cell at unit mesh size and ordinary Poincaré on the cell. The averaging map from triangle functions to triangle means is bounded from Lebesgue to counting norm by the lower bound on triangle area. For $P_\ell z$ apply (4) directly. This proves (20).

### 6.2. Graph to continuum

Given a graph function $f$, lift by (6) and put $U=S_H z$. We claim

$$
 \begin{aligned}
 \sqrt a\|\nabla U\|_2
     &\le (1+C(\ell^{-\gamma}+\ell/H))\sqrt{G(f)},\\
 \left|\sqrt\rho\|U\|_2-\|f\|_G\right|
     &\le C H\sqrt{G(f)}+C\ell^{-4}\|f\|_G .
 \end{aligned}
 \tag{21}
$$

For the norm use (20), the lift error in (6), and $\|S_H z-z\|_2\le CH\|\nabla_h z\|_2$. The latter follows by (17) on the plane and the translation bound on its continuous companion. Also $\|z\|_2\le C(\|f\|_G+\sqrt{G(f)})$ by trianglewise affine norm equivalence and (6).

For the energy, optimize the right side of (7) in $q$ for the test $z$ to obtain

$$
 \mathcal E_Q(z)\ge |Q|\,m_Q\cdot B_Q^{-1}m_Q,\qquad
 m_Q=|Q|^{-1}\int_Q\nabla_h z.
$$

Thus (19) controls $\sqrt a\|P_\ell\nabla_h z\|_2$ by $(1+C\ell^{-\gamma})\sqrt{\mathcal E(z)}$ for large $\ell$. The error in replacing $S_H\nabla_h z$ by $S_H P_\ell\nabla_h z$ is at most $C(\ell/H)\|\nabla_h z\|_2$ in $L^2$. Test by duality and use cell Poincaré on the adjoint-smoothed test function, whose gradient norm is at most $C/H$ times the original norm.

Finally $\|\nabla S_H z-S_H\nabla_h z\|_2\le C H^{-1}\|\nabla_h z\|_2$. To see this, the jump across each unit-mesh side has zero mean and $L^1$ norm at most a constant times the sum of the two adjacent gradient magnitudes. In the convolution of the distributional jump subtract the kernel at the side midpoint. The result at $x$ is bounded by

$$
 C H^{-3}\int_{|y-x|\le H+C}|\nabla_h z(y)|\,dy .
$$

Young's inequality gives the asserted bound. The coefficient of the leading term is preserved since $S_H$ is an $L^2$ contraction. This proves (21). The support of $U$ expands from the graph centroids by at most $H+C$.

### 6.3. Continuum to graph

For a compactly supported $u\in H^1(\mathbb R^2)$ set $v=S_H u$. In each $Q$ let $l_Q$ be the affine function with the mean and mean gradient of $v$. Write $p_Q=\nabla l_Q$. Let $I_h$ interpolate a smooth function at the unit side midpoints. Define

$$
 z|_Q=l_Q+u_Q(p_Q)-p_Q\cdot x+ I_h(v-l_Q),\qquad f=\mathcal M z .
 \tag{22}
$$

At every boundary midpoint the result is the value of $v$, so $z$ is admissible. This linear map has support expansion at most $H+C\ell$. It satisfies

$$
 \begin{aligned}
 \sqrt{G(f)}
   &\le \sqrt a(1+C(\ell^{-\gamma}+\ell/H))\|\nabla u\|_2,\\
 \left|\|f\|_G-\sqrt\rho\|u\|_2\right|
   &\le CH\|\nabla u\|_2+C\ell^{-4}\|u\|_2 .
 \end{aligned}
 \tag{23}
$$

Here are details of the interpolation and boundary errors. On any unit triangle, affine interpolation at the three midpoints gives
$\|I_h v-v\|_{L^2(T)}+\|\nabla_h(I_hv-v)\|_{L^2(T)}\le C\|D^2v\|_{L^2(T)}$.
Indeed subtract an affine function matching the mean and mean gradient, apply Poincaré twice, then use the bounded point evaluations on $H^2$ in dimension two on the two fixed shapes. By cell Poincaré for $\nabla v$, the sum of the squared gradient norms of the last terms in (22) is bounded by $C\ell^2\|D^2v\|_2^2\le C(\ell/H)^2\|\nabla u\|_2^2$. The other terms in (22) have total energy at most $(a+C\ell^{-\gamma})\sum_Q |Q|\,|p_Q|^2\le(a+C\ell^{-\gamma})\|\nabla u\|_2^2$ by (19). Use the triangle inequality for the square root of the energy and (6).

For the norm, a function with zero boundary midpoint values on $Q$ has $L^2$ norm at most $C\ell$ times its broken gradient norm. In (17) one may set the companion's boundary vertices to zero since the incident boundary triangles have zero trace at the boundary midpoints, and the same fan estimate applies. Then use ordinary Dirichlet Poincaré. Apply this bound to $u_Q(p_Q)-p_Q\cdot x$. The sum of its squared gradient norms is at most $C\|\nabla u\|_2^2$ by the affine competitors. Hence $\|z-I_hv\|_2\le C\ell\|\nabla u\|_2$. Combining with the interpolation bound, $\|v-u\|_2\le CH\|\nabla u\|_2$ and (20) proves (23).

### 6.4. Counting and the volume limit

Let $t>0$ be small. Choose $\ell=\phi^n$ comparable to $t^{-1/6}$ and $H=t^{-1/3}$. With $\delta=\min\{\gamma,1\}/6$ the four relative errors

$$
             \ell^{-\gamma},\qquad \ell/H,\qquad
             H\sqrt t,\qquad \ell^{-4}
$$

are $O(t^\delta)$. On each trial space of Rayleigh quotients at most $t$ the appropriate map (21) or (23) is injective by its norm bound. The continuum quotient here is $a\|\nabla u\|_2^2/(\rho\|u\|_2^2)$. Each map increases the upper bound on the quotient by a factor at most $1+C_0t^\delta$ for a fixed $C_0$.

Let $N_G(R,t)$ count eigenvalues at most $t$ for graph functions supported on centroids in a square of side $R$, extended by zero. Let $N_c(R,t)$ count Dirichlet eigenvalues of $-(a/\rho)\Delta$ on the same square. For $D=C_1(H+\ell+1)$ large enough to allow a strict support margin, and $R>2D$, min–max gives

$$
 N_c(R-2D,t/(1+C_0t^\delta))\ \le\
 N_G(R,t)\ \le\ N_c(R+2D,t(1+C_0t^\delta)).
 \tag{24}
$$

The lower comparison uses zero extension of the smaller square's Dirichlet space before smoothing. The upper comparison lands in the larger square's Dirichlet space. In particular (24) requires no control of a free graph boundary.

At fixed $t$ let $R\to\infty$. The continuum count at energy $x$ divided by $R^2$ tends to $\rho x/(4\pi a)$ by counting positive integer pairs in the quarter disk of radius $(R\pm2D)\sqrt{\rho x/a}/\pi$. The graph count is normalized by $\rho R^2+o(R^2)$ by (4), so the density cancels. At every continuity point of $F$ we obtain

$$
 \frac{t}{4\pi a(1+C_0t^\delta)}
     \le F(t)\le
 \frac{t(1+C_0t^\delta)}{4\pi a}.
 \tag{25}
$$

Approach any positive $t$ from either side through continuity points to get the same bounds for both $F(t)$ and $F(t-)$. Letting $t$ decrease to zero gives $F(0)=0$. Subtraction proves (1) at the lower edge with all endpoint conventions, and reflection proves (1) at the upper edge and (2). This finishes the analytical argument.

## 7. Reproducing the enclosure

The finite calculation uses (18), independently of all rate constants. In the coordinates $(X,Y)$ representing the physical point $(X,sY)$, every vertex lies in $\mathbb Q(\phi)^2$ by Section 2. Let $K$ be the side matrix of (5). Each triangle contributes a complete graph on three midpoint unknowns with edge coefficients $2/3$, since twice the sum of the three squared deviations from the mean is $2/3$ times the sum over the three squared pair differences.

Let $A_2=2|Q|/s$. For the two boundary columns $X,Y$ taken at midpoints, write $d_X,d_Y$ for the costs after minimizing over the interior. These are computed by the Schur complement of $K$ on the boundary. For each counterclockwise oriented boundary segment form the two load columns with entries $\Delta Y,-\Delta X$. They are the Cartesian integrated outward normals with the first column divided by $s$. Internal sides cancel exactly. Write $b_X,b_Y$ for their respective inverse quadratic forms using $K$ with one midpoint pinned. Both loads sum to zero, so the chosen pin does not affect the form. By (7),

$$
 s\,\mathrm{tr}(D_Q)/2=(d_X+s^2d_Y)/A_2,\qquad
 s\,\mathrm{tr}(B_Q)/2=(s^2b_X+b_Y)/A_2 .
$$

The two hands have identical traces by reflection. Weight the two shapes by $1,\phi^2$ and divide by $1+\phi^2$ to get $d=s d_n,\ b=s b_n$. At $n=8$ the two shapes have 1597 and 2584 unit triangles. The exact checks are

$$
 (2046415/10^6)^2 d^2 \le s^2,\qquad
 b^2\le (2084038/10^6)^2 s^2 .
$$

All terms are in $\mathbb Q(\phi)$ and all unsquared quantities are positive. These two inequalities and (18) imply (3). Moving either endpoint inward by $10^{-6}$ fails the corresponding finite check. This tests the rounding of this enclosure, without claiming optimality for the limiting coefficient. See [check.py](check.py) and [check_output.txt](check_output.txt).

## 8. Relation to earlier results and remaining question

The discontinuities at 2 and 4 in [1, Theorem 1.5 and Figures 7, 26] lie outside the edge layers under consideration. We use the corrected symmetry from [4] as prior work and give a second geometry check. The heat-kernel and invariance results in [6] concern a walk with transition probability $1/4$ to each neighbour. The continuum functional in [7] is also different from (6). The variational structure in [5] motivates (7)–(9). Its stochastic convergence theorem is not invoked. The ingredients specific to the present estimate are the exact midpoint reduction, the deterministic contraction for this substitution, and the two trial-space maps with the per-tile normalization.

For clarity, (1) also gives a restricted bound of exponent $\alpha\in(0,1)$ down to spacings $h\ge r^{(1+\delta)/\alpha}$, since there $r^{1+\delta}\le h^\alpha$. It does not give such a bound at all spacings for fixed $r$. A simple logical check is the auxiliary probability measure placing mass $1/(j(j+1))$ at $1/j$, $j\ge1$. Telescoping gives cumulative mass $1/\lceil1/t\rceil=t+O(t^2)$ for $0<t\le1$, yet every right neighbourhood of zero contains jumps. This measure only illustrates the limitation of a remainder estimate. Whether the Robinson DOS has a positive Hölder exponent or is Lipschitz throughout any edge neighbourhood remains open here.

## References

1. D. Damanik, M. Embree, J. Fillman and M. Mei, [Discontinuities of the Integrated Density of States for Laplacians Associated with Penrose and Ammann–Beenker Tilings](https://arxiv.org/pdf/2209.01443v1), especially [Definition 2.4](https://arxiv.org/pdf/2209.01443v1#page=7), [Figure 6](https://arxiv.org/pdf/2209.01443v1#page=15) and [Questions 8.6–8.7](https://arxiv.org/pdf/2209.01443v1#page=33).
2. M. J. Colbrook, M. Embree and J. Fillman, [Computing Spectral Size: Rigorous Algorithms and the Limits of Computation](https://arxiv.org/pdf/2407.20353v2#page=32), §6.1.
3. [Clopen OP-00027](https://clopen.solutions/OP-00027/), part 3, and [Physics Commons PC-7508](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7508).
4. [Correction of Physics Commons #13933, PC-7509](https://github.com/gitchw/physics-commons-contributions/blob/ddf58b6fbd48c669286be77ec3f0227c3cf2a2bd/pc7509/proof.md), direct two-colouring and the two edges. The [original issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/13933) was withdrawn.
5. S. Armstrong, T. Kuusi and J.-C. Mourrat, [Mesoscopic higher regularity and subadditivity in elliptic homogenization](https://arxiv.org/pdf/1507.06935v3#page=6), §1.4, particularly (1.8)–(1.11).
6. A. Telcs, [Diffusive limits on the Penrose tiling](https://arxiv.org/pdf/0910.4296v2#page=4), §§1–2.
7. A. Braides, G. Riey and M. Solci, [Homogenization of Penrose tilings](https://cvgmt.sns.it/media/doc/paper/1007/BRS.pdf), §§1–2.
