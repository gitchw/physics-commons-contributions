# Linear growth of the compact TT index on covers of gravitational instantons with infinite fundamental group

## 1. Result and scope

Let $(M,g)$ be a connected, smooth, oriented, complete, noncompact Ricci-flat four-manifold without boundary. Use the convention $R(X,Y)=[\nabla_X,\nabla_Y]-\nabla_{[X,Y]}$, $R_{ijkl}=\langle R(e_i,e_j)e_l,e_k\rangle$. Write $E=\nabla^*\nabla-2\mathring R$, where $(\mathring Rh)_{ij}=R_{ikjl}h^{kl}$. Thus on compactly supported symmetric tensors

$$
Q(h)=\int \bigl(|\nabla h|^2-2R_{ikjl}h^{ij}h^{kl}\bigr)\,dV
=\int\langle Eh,h\rangle\,dV.
$$

Let $i_c$ be the supremum of dimensions of negative definite subspaces for this form on **smooth compactly supported transverse-traceless tensors** (TT means zero divergence and zero trace).

**Theorem.** Suppose $M$ is nonflat, $\pi_1 M$ is infinite and $\int_M|\mathrm{Rm}|^2<\infty$. There are constants $a>0$, $A_1>0$ and $C<\infty$ depending on $M,g$ such that every connected finite Riemannian cover $Y\to M$ of degree $n$ satisfies

$$
a n-C\ \leq\ i_c(Y)\ \leq\ A_1 n.
$$

In fact the negative directions in the lower bound can be taken with pairwise disjoint supports and Rayleigh quotients bounded above by a fixed negative constant. Every infinite-sheeted connected cover has infinite compact TT index. The upper bound holds for the index on all smooth compactly supported symmetric tensors. The statement also holds with quadratic curvature decay in place of finite energy.

**Consequence for PC-8607.** In each such tower every sufficiently high degree member fails the stated semistability test. All finite covers still meet the geometric and decay assumptions. In particular this applies to all sufficiently large cyclic covers of the hexagonal periodic example of Ozuch [Hex, Theorem 7.5]. There is no hypothesis of a Killing field, staticity or special holonomy in the proof. Infinite covers are used also as auxiliary spaces. They need not satisfy the curvature conditions in the question.

This is a partial result. A perturbation on a cover need not descend. The argument gives no sign for the one-period hexagon, no uniform threshold across different base metrics, and no general result for finite fundamental group or for mere curvature decay without the energy or quadratic bound. It does not identify the full domain of finite-form perturbations with the closure of compactly supported ones.

On an oriented Ricci-flat four-manifold the induced connections on $\Lambda^\pm$ have curvature given by the corresponding Weyl blocks. If one vanishes, an oriented parallel orthogonal frame of that bundle on a simply connected small ball, with two-form norms $\sqrt 2$ and the appropriate ordering, gives the quaternionic triple. Conversely a parallel triple trivializes such a connection locally. A nonzero global parallel spinor on a spin manifold would have a nonzero parallel chiral component. The corresponding $\mathrm{SU}(2)$ factor of $\mathrm{Spin}(4)$ acts freely on unit vectors in its defining complex two-dimensional representation, so that component forces the corresponding Weyl block to vanish. The converse at the global level needs a spin structure and suitable lifted holonomy. Monodromy may obstruct descent even of the local parallel frame. In the nonflat Kasner ends below both Weyl blocks are nonzero. Indeed the curvature operator of the model is diagonal in coordinate planes with complementary sectional curvatures equal and a nonzero radial sectional curvature of order inverse distance squared. The error is smaller in both blocks.

References in square brackets are listed in the [source guide](README.md). The only end classification input is [LZ, v3]. The proof of the lower bound starts with a single slowly varying mode on a cyclic cover. Its sign comes from a boundary term. The scalar-curvature error has to be controlled separately. The upper bound in Section 7 uses a different argument on the end.

## 2. Two variational facts

Use positive Laplacians $\Delta=\nabla^*\nabla$ on functions and one-forms (the latter agrees with the Hodge Laplacian here). Put

$$
T=\operatorname{tr}h,\quad D_j=\nabla^ih_{ij},\quad
J=D-dT,\quad B=D-\tfrac12dT,\qquad
A(h)=Q(h)-2\|B\|_2^2-\tfrac12\|dT\|_2^2 .
$$

We use the first-derivative density in this definition even on a subdomain. For compact support $A(h)=2\int\langle G'(h),h\rangle$, where $G=\operatorname{Ric}-\tfrac12\mathrm{Scal}\,g$. Indeed, with $\mathcal L_vg$ denoting the Lie derivative by the dual vector of a one-form $v$,

$$
2\operatorname{Ric}'(h)=Eh+\mathcal L_Bg,\qquad
\mathrm{Scal}'(h)=\operatorname{div}J .
$$

These follow by varying the connection by $(\nabla_i h_j{}^k+\nabla_j h_i{}^k-\nabla^k h_{ij})/2$ and commuting derivatives. Integrate once by parts. On a subdomain the difference between $A$ and the integral of $2\langle G'(h),h\rangle$ equals the integral of

$$
\langle\nabla_\nu h,h\rangle-2 h(\nu,B^\sharp)+T J(\nu)
$$

over its boundary, with outward unit normal $\nu$. In particular $A$ is invariant under compactly supported Lie derivatives, since the same integration with a second test in place of the paired $h$ gives a symmetric bilinear expression, and $G'$ kills Lie derivatives by naturality.

**Gauge estimate.** On a complete infinite-volume Ricci-flat manifold let $\Pi$ be the $L^2$ projection onto the closed span of gradients of smooth compactly supported functions. If a smooth compactly supported trial tensor satisfies

$$
A(h)+2\|\Pi J(h)\|_2^2<0, \tag{1}
$$

then some smooth compactly supported tensor has negative $Q$.

In fact choose compactly supported smooth one-forms $v_j$ with $\Delta v_j\to B(h)$ in $L^2$. The range is dense since an element of its orthogonal complement is smooth by elliptic regularity, harmonic, hence parallel by testing with distance cutoffs, and then zero by infinite volume. Explicitly, testing with $\chi^2 v$ bounds $\|\chi\nabla v\|_2^2$ by $4\||d\chi|v\|_2^2$ with $|d\chi|\leq C/R$ on the cutoff annulus. For $h_j=h+\mathcal L_{v_j}g$ one has $B(h_j)=B(h)-\Delta v_j$ and $\Pi J(h_j)=\Pi J(h)$ since the added $J$ is $-d^*dv_j$. As $dT_j/2=\Pi B(h_j)-\Pi J(h)$, the limit of $Q(h_j)$ is the left side of (1).

**Compact TT conversion.** Suppose additionally curvature tends to zero, its derivatives through order five are bounded and there are exhausting smooth cutoffs equal to one on increasing compact sets with uniformly bounded derivatives through order five. A compact negative $Q$ test gives a compact negative TT test of the form $\mathcal P V$ with $V$ smooth, compactly supported and trace-free.

Here are details to keep track of support. Minimize $Q$ on the $L^2$ unit sphere in the $H^1$ form domain. The infimum $\mu$ is negative and finite. A minimizing sequence is bounded in $H^1$, and the curvature term converges along a weakly convergent subsequence by local Rellich compactness and uniform decay on the tails. Its limit $u$ satisfies $\mu\|u\|_2^2\le Q(u)\le\mu$, so has norm one and solves $Eu=\mu u$. Elliptic regularity gives smoothness. Trace and divergence commute with $E$ into the respective $\Delta$ operators. The trace identity is immediate, and the divergence identity follows by taking the divergence of the displayed linearization and using the contracted Bianchi identity at a Ricci-flat metric. Both trace and divergence are in $L^2$, and the cutoff argument above rules out a negative eigenvalue on either. Thus $u$ is TT.

Use the following normalization of the fourth-order TT construction of Delay [TT, Del]. For trace-free $V$, put $v=\operatorname{div}V$, $L_0w=\mathcal L_wg-\tfrac12(\operatorname{div}w)g$ and

$$
\mathcal P V=E^2V+L_0\big(\Delta v+\tfrac13 d\operatorname{div}v\big).
$$

It preserves support and produces TT tensors. Indeed $\operatorname{div} L_0 w=-\Delta w+\tfrac12d\operatorname{div}w$ and $\operatorname{div}d=-\Delta$ on functions, so the second term cancels $\Delta^2 v$. In particular $\mathcal P u=\mu^2u$.

For clarity, $\nabla^j u\in L^2$ through order five. Commuting $\nabla^*\nabla$ past $j$ derivatives of the equation gives a sum of bounded coefficients times derivatives through order $j$ (commutators use curvature and its derivatives through $j$). If these derivatives are in $L^2$, testing against $\chi^2\nabla^j u$ and absorbing the cross term bounds $\|\chi\nabla^{j+1}u\|_2$ uniformly. Induction proves the claim without an injectivity radius bound. For the stated cutoffs $\chi_R$, the product rule gives $\chi_Ru\to u$ in $H^5$. Thus $\mathcal P(\chi_Ru)\to\mu^2u$ in $H^1$, proving the assertion. On the ends in use, cutoffs at radial distance scale $R$ have the required derivative bounds by the differentiated model estimates.

## 3. Geometric reduction

We use [LZ, §1.1, Theorems 1.2 and 10.1, Corollary 10.2 and its proof]. For finite energy, quadratic decay also follows directly by applying their (A.5) on balls of radius half the distance to a fixed point far out. Their conclusions in our case give a single end asymptotic with all derivatives to a finite isometric quotient of a nonflat Kasner model and a virtually infinite cyclic group $\Gamma=\pi_1 M$. The end group maps onto $\Gamma$ as in the proof of Corollary 10.2. The estimates hold on finite covers. Equivalently, one can retain the Kasner end and the group conclusions of these results as explicit hypotheses for the index argument below.

We recall the group reduction explicitly. Take a normal infinite cyclic subgroup of finite index by intersecting the finitely many conjugates of one of finite index. Its centralizer $\Gamma_+$ has index at most two. Write this cyclic subgroup as $\langle l\rangle$. Left multiplication by $g\in\Gamma_+$ on representatives $r_i$ for $\Gamma_+/\langle l\rangle$ has $g r_i=r_{\sigma(i)}l^{m_i}$. The sum of the $m_i$ is an integer homomorphism, nonzero on $l$, with finite kernel $F_{0}$ (at most one element per coset). Every torsion element maps to zero, and the kernel is finite. Thus it consists of the torsion elements of $\Gamma_+$ and is normal in $\Gamma$. Hence $\Gamma_+/F_{0}$ is infinite cyclic. If the index is two, conjugation by an outside element inverts this cyclic quotient. The square of the outside element, modulo $F_{0}$, belongs to that quotient and is fixed by inversion, hence is the identity there. Thus $\Gamma/F_{0}$ is infinite cyclic or infinite dihedral.

On $N=\widetilde M/\Gamma_+$ use the primitive homomorphism to $\mathbb Z$ with kernel $F_{0}$. Represent it by a smooth circle-valued function $\theta$ with the period rescaled below. This is possible by taking a closed representative of the integral cohomology class and integrating it modulo its period. On a torus cover of the end its differential may be taken constant in the linear Kasner coordinates. Indeed take the constant representative on the torus, invariant under the finite holonomy by uniqueness, then correct the original closed one-form by a cutoff exact form on the end. The constant form has nonzero component on the shrinking vector. Otherwise the class would have a bounded closed representative, excluded by the bounded-form argument in [LZ, proof of Theorem 10.1 and (10.5)]. This uses only the nonflat metric and the finite cover, regardless of whether the kernel of the homomorphism is trivial.

In arc distance $s$ the Kasner powers are $p_z<0<p_1,p_2$, with sum and sum of squares one. Change variable by $dr/ds=s^{-p_z}$, taking $r=s^{1-p_z}/(1-p_z)$, and absorb fixed constants into the coframe and a constant $A_0>0$. The model becomes

$$
g_0=A_0^2 r^{2c}(dr^2+dz^2)+r^{2m_1}dx_1^2+r^{2m_2}dx_2^2,\qquad
m_i=\frac{p_i}{1-p_z},\quad b=m_1-m_2,\quad
c=\frac{p_z}{1-p_z}=\frac{b^2-1}{4}.
$$

Here $m_1+m_2=1$, $|b|<1$, $\lambda=m_1^2+m_2^2=1+2c$, and $s$ is proportional to $r^{1+c}$. In particular $dV_0=A_0^2 r^{2c+1}\,dr\,dz\,dx_1\,dx_2$. The difference from the model and its $j$-th covariant derivatives are $O(r^{-\epsilon-j(1+c)})$ in model norm for some $\epsilon>0$, by [LZ, Theorem 1.2]. All the arguments below take place away from the fictitious tip $r=0$.

Rescale the phase so that on the end

$$
d\theta=dz+\ell_1 dx_1+\ell_2 dx_2,\qquad \theta\in\mathbb R/L\mathbb Z .
$$

The finite holonomy preserves the radial coordinate and each exponent space. This also follows from the nonconstant model curvature norm proportional to $s^{-2}$ and the family of flat slice metrics. Invariance of $d\theta$ fixes $dz$, and if $m_1=m_2$ we choose the anisotropic term $U$ below to vanish. Distinct expanding exponents allow only sign changes on their individual lines. Thus the formulas descend even for a skew lattice and finite holonomy. No product splitting of the cross-section is required.

Work on the cyclic cover $N_n$ where $\theta$ lifts modulo $nL$, and put $k=2\pi/(nL)$, $q=\cos(k\theta)$, $y=\sin(k\theta)$. Normalize all integrals, including squared norms, by dividing by $nV_*/2$, where $V_*$ is the coordinate volume of a cross-section in $N$ for $|dz\,dx_1\,dx_2|$. For $n>2$ summing over the sheets gives mean squares $1/2$ and zero mean product, even in the interior. In particular in normalized slice integrals both $q^2$ and $y^2$ count as one. These conventions do not change signs or orthogonal projections.

## 4. The model calculation

Components below are in the orthonormal coframe of $g_0$ in order $r,z,x_1,x_2$. Use a symmetric block $\left(\begin{smallmatrix}p&w\\w&v\end{smallmatrix}\right)$ followed by the diagonal $u,-u$. Set $d_0=p-v$, $T=p+v$. First calculate using only the $r,z$ derivatives of coefficients. Section 5 estimates the omitted derivatives in the $x_i$ directions.

For verification, with $D=\operatorname{div} h$ the corresponding covector components in **coordinate** differentials are

$$
D_r=p_r+w_z+(c d_0+p-bu)/r,\qquad
D_z=w_r+v_z+\lambda w/r,\qquad D_{x_i}=0 .
$$

In units of $A_0^{-2}r^{-2c-2}$ the coordinate-plane sectional curvatures in the orthonormal frame are

$$
K_{rz}=c,\quad K_{ri}=m_i(1+c-m_i),\quad
K_{zi}=-cm_i,\quad K_{12}=c.
$$

For example the orthonormal radial frame is parallel in the radial direction. In a tangential direction $j$ its connection rotates the $r,j$ plane, sending $e_r$ to $\alpha_j e_j/(A_0 r^{1+c})$ with $\alpha_j=c,m_1,m_2$ respectively. These coefficients give both displays and a diagonal curvature operator on plane forms.

Write $\mathcal A$ for the density of $A$ against $dr\,dz\,dx_1\,dx_2$. Its expansion is

$$
\begin{aligned}
\mathcal A={}&2r(u_r^2+u_z^2)-\lambda d_0(d_0)_r-4\lambda w w_r
-(T-2bu)(d_0)_r\\
&-2r(d_0)_r w_z+2r(d_0)_z w_r
+2(d_0)_z w-(2d_0+2T-4bu)w_z .
\end{aligned} \tag{2}
$$

To see the cancellation, put $a=c/r$. After removing $|dT|^2/2$, the gradient contribution divided by $r$ is

$$
2(u_r^2+u_z^2)+\tfrac12(d_0)_r^2+2w_r^2
+\tfrac12((d_0)_z-4aw)^2+2(w_z+a d_0)^2
+\frac{2}{r^2}\{\lambda(p^2+w^2+u^2)-2bpu\}.
$$

Add $-4c(pv-w^2+b d_0 u-u^2)/r^2$ for curvature and subtract $2[(D_r-T_r/2)^2+(D_z-T_z/2)^2]$. The purely algebraic terms cancel and multiplication by $r$ gives (2).

Take $t=kr$ and write primes for $t$ derivatives. Choose smooth profiles $f,U,P$ and set

$$
p=P(t)q,\quad v=(P(t)+2 f(t))q,\quad
w=f'(t)y,\quad u=U(t)q. \tag{3}
$$

Here $f$ equals one near zero and zero for $t\ge 2$. Set $U=-b$ near zero and zero for $t\ge 1$, with

$$
2\int_0^\infty t\big((U')^2+U^2\big)\,dt < (1-b^2)/2 .
$$

Such profiles exist. Bring $U$ from $-b$ to zero on $[\delta e^{-H},\delta]$ by a fixed smooth step in the rescaled logarithmic variable. The derivative cost is $O(b^2/H)$ and the other cost is $O(b^2\delta^2)$. For $b=0$ take $U=0$. Finally solve

$$
P''-P=-b U'/t,\qquad P(0)=-\lambda,\qquad P(\infty)=0. \tag{4}
$$

For instance add to $-\lambda e^{-t}$ the integral of $\sinh(\min(t,\xi))e^{-\max(t,\xi)} bU'(\xi)/\xi$ over positive $\xi$. The source is supported away from zero, so $P$ is smooth up to zero and decays exponentially with its derivatives at infinity.

**Sign.** Write $\langle\cdot\rangle$ for the normalized slice integral. Since $(d_0)_r+2w_z=0$, integration by parts in $z$ in (2) gives

$$
\langle\mathcal A\rangle=
2r\langle u_r^2+u_z^2\rangle+
\partial_r\left\langle
\frac{1-\lambda}{2}d_0^2-2\lambda w^2-2r d_0 w_z
\right\rangle. \tag{5}
$$

Indeed the two terms containing mixed first derivatives integrate to $-2r\partial_r\langle d_0 w_z\rangle$. The remaining terms linear in $w_z$ after extracting that derivative reduce to $-2\langle d_0 w_z\rangle=\langle d_0(d_0)_r\rangle$. Integration by parts is valid for a constant vector field on a flat torus whether or not its orbits close. The bracket at $t=0$ is $2(1-\lambda)=1-b^2$, and at infinity it is zero. Hence the limiting model integral is

$$
\mathcal I=b^2-1+2\int_0^\infty t((U')^2+U^2)\,dt<0. \tag{6}
$$

**Scalar error.** In the same calculation, $J=D-dT$ has

$$
r J_r=F(t)q,\qquad r J_z=t(f''+\lambda f'/t+P)y,\qquad
F=-t f'-2cf+P-bU-tP'.
$$

Now $F(0)=-2c-\lambda+b^2=0$ and (4) gives $F'=-t(f''+\lambda f'/t+P)$. Thus $F=O(t^2)$ at zero. In particular

$$
(r J_r,r J_z)=(\partial_z\psi,-\partial_r\psi),\qquad
\psi=k^{-1} F(kr)y. \tag{7}
$$

Here $F(t)$ is a scalar profile. These two components form a divergence-free vector density. The factor $r$ comes from raising an index and multiplying by the model volume. The trace profile $P$ does not affect (6), but (4) is essential to this error estimate.

## 5. Matching to the interior and estimating errors

The notation $O$ in this section is uniform in the covering degree for fixed profiles. Use a smooth vector field $X$ on $N$ which is $r\partial_r$ far out and vanishes off the end near the compact core. Put

$$
H=g-\mathcal L_X g,\qquad H_0=g_0-\mathcal L_{r\partial_r}g_0 .
$$

Then $G'(H)=0$ by scaling and diffeomorphism invariance. The constant diagonal of $H_0$ in the model frame is $(-\lambda,2-\lambda,-b,b)$, exactly the zero-frequency values of (3) with $q=1$. One has $D(H_0)=0$ and $dT(H_0)=0$, as follows also from the formula for $F(0)$. Although $H_0$ is generally not parallel, its radial covariant derivative vanishes. The model density of $A(H_0)$ is zero by (2).

Write $H_k^0$ for (3) on the end, including the actual phase $\theta$. Let $R$ be large and let $\chi=\chi(r/R)$ be zero up to $R$ and one from $2R$ on, with derivatives on the scale $R$. Use

$$
h_{k,R}=(1-\chi)q H+\chi H_k^0 .
$$

For each fixed $k$ this tensor can be cut off smoothly at arbitrarily large radius with convergence in $H^1$, since all remaining profiles decay exponentially. Thus (1) can be used if its strict sign holds before this last cutoff, by continuity of $Q,B,J$ in the form norm and contractivity of the projection. The following limits use **first** $k\to 0$ through the indicated cyclic covers at fixed $R$, **then** $R\to\infty$.

$$
\lim_{R\to\infty}\limsup_{n\to\infty}
|A(h_{k,R})-\mathcal I|=0,\qquad
\lim_{R\to\infty}\limsup_{n\to\infty}\|\Pi J(h_{k,R})\|_2=0. \tag{8}
$$

Here and below norms squared and integrals carry the same normalization as in Section 3. We give the estimates since terms that persist over a large range of radii could otherwise change the sign.

**Interior and overlap for the action.** On the fixed inner region $r\le R$ (including the core), the terms differentiating $q$ tend to zero. Averaging over the sheets gives the integral for $H$ on $N$ divided by $V_*$. The flux in Section 2 is $O(R^{-\epsilon})$ after integration. Indeed $H-H_0=O(r^{-\epsilon})$ with the first derivative smaller by a factor $r^{-1-c}$, by the differentiated asymptotics and $|X|_0=O(r^{1+c})$. Each model boundary term vanishes, and the slice area is $O(R^{1+c})$ per sheet. On $[R,2R]$ the tensor tends in this same sense to $q[(1-\chi)H+\chi H_0]$. The difference from $qH_0$ costs $O(R^{-\epsilon})$ in the integrated first-derivative density, using $|d\chi|_0=O(R^{-1-c})$. The limiting model density vanishes.

**Outer comparison.** In the model frame $H_k^0$ is uniformly bounded. Its first covariant derivative is $O(r^{-1-c})$ since the profiles and their derivatives multiplied by $t$ are bounded. The contribution to that derivative from differentiating the phase in either expanding direction is bounded by

$$
C k r^{-m_i} (|P|+|f|+|f'|+|U|)
\le C' r^{-1-c}r^{-(m_i-c)} .
$$

With $\gamma=\min(\epsilon,m_1-c,m_2-c)>0$, the aggregate error in (2) from these derivatives and from replacing the model metric by $g$ is bounded in absolute value after integration by

$$
C\int_R^\infty r^{-2-2c-\gamma} r^{2c+1}\,dr=O(R^{-\gamma}).
$$

This uses the metric estimates through one derivative for the connection difference and through two for curvature, with curvature of order $r^{-2-2c}$. Formula (5) integrated from $2R$ gives (6) in the limit $k\to0$. This proves the first part of (8).

**Interior projection.** By the formula for Lie derivatives, $J(H)=d^*dX^\flat$. Write $\Omega=dX^\flat$. Its model value on the far end is zero since $A_0^2 r^{1+2c}dr$ is closed, so $|\Omega|=O(r^{-\epsilon})$ there. Subtract $d^*((1-\chi)q\Omega)$ from $J(h_{k,R})$. This subtraction has zero projection. Relative to $(1-\chi)qJ(H)$ the error has norm at most $O_R(k)+O(R^{-\epsilon})$, by differentiating the two scalar factors. In expanding $J(h_{k,R})$ the other inner errors are from $dq$ on a fixed compact region and from $d\chi$ times $H_k^0-qH$ on the overlap. Their norms are also $O_R(k)+O(R^{-\epsilon})$ since $H_k^0-qH_0=O_R(k)$ there. For example the normalized integral of $|d\chi|^2$ on the overlap stays bounded.

**Outer projection.** For the remaining $\chi J_g(H_k^0)$ use the following exact comparison. Define a covector $\omega$ by prescribing its metric-dual vector density in the same coordinates.

$$
\sqrt{\det g}\,(\omega^\sharp)^j
=\big(\partial_z(\chi\psi),-\partial_r(\chi\psi),0,0\big)^j .
$$

Extend it by zero inside. It descends, is square integrable for fixed $k$, and annihilates compactly supported gradients by commutation of partial derivatives. This holds even when $\psi$ depends on the $x_i$. By (7) this agrees with the model density for $\chi J$ except for the cutoff derivative and the previously omitted phase derivatives. The metric and omitted derivative errors in covector norm are $O(r^{-1-c-\gamma})$ before integration, hence $O(R^{-\gamma})$ in normalized $L^2$. The extra density component $-(\partial_r\chi)\psi$ has size $O(kR)$ on the overlap since $F(t)=O(t^2)$ there for small $k$. Its squared covector norm after integration is bounded by a constant times $\int_R^{2R}(kR)^2\,dr/r$. All errors have the required limits. Orthogonal projection is contractive, proving (8).

Choose $R$ and then a finite cyclic degree large enough. By (6) and (8), (1) holds strictly, also after the final cutoff. Section 2 gives a negative compact TT tensor $\mathcal P V$ on one such finite cyclic cover. All analytic hypotheses there follow from completeness, the volume density and the differentiated estimates in Section 3.

## 6. From one mode to the index bound

Let $Z=\widetilde M/F_{0}$. Its deck group over $M$ is $\mathbb Z$ or the infinite dihedral group, with translation generator $\tau$ over $N$. The phase on $Z$ lifts to a real function with $\theta\circ\tau=\theta+L$ after choosing the generator. Lift the compactly supported potential $V$ from the successful cyclic cover $Z/\langle\tau^n\rangle$ to $Z$. Its lift is periodic and supported over a compact part of $N$. Multiply it by a smooth function of the lifted phase which is one for $|\theta|\le j n L$, zero beyond $(j+1)nL$ in absolute value, with fixed translated transition profiles. Apply $\mathcal P$ **after** multiplication. This produces compact TT tensors. Compactness follows because over a compact subset of $N$ a bounded phase interval meets only finitely many translates of a compact set of lifts. Over the central periods the integral is $2j Q(\mathcal P V)$, by periodicity, using unnormalized integrals. One may translate the endpoints to regular levels, or use half-open fundamental strips. The two transition costs are bounded independently of $j$. Fix a resulting nonzero compact TT tensor $W$ on $Z$ with $Q(W)<0$.

We spell out the counting for possibly nonnormal covers. Let $S=\operatorname{supp}W$. By proper discontinuity only finitely many deck transformations can send $S$ to meet itself. Choose an integer $B_0\ge1$ so that each such translation $\tau^i$, or reflection $\tau^i\sigma$ for a fixed reflection $\sigma$ when present, has $|i|\le B_0$.

For $Y=\widetilde M/H'$ let $K$ be the image of $H'$ in $\Gamma/F_{0}$. If the degree is finite, its translation subgroup is $\langle\tau^m\rangle$ for some $m\ge1$, and

$$
n_Y=[\Gamma:H']=[\Gamma/F_{0}:K]\,[F_{0}:F_{0}\cap H']\le 2m |F_{0}|.
$$

Consider the translates $\tau^iS$ modulo $K$, with $i$ modulo $m$. For $m>2B_0+1$ there are no self-intersections from nonidentity translations. If $K$ contains reflections their exponents are a single residue $j_0$ modulo $m$. A reflected self-intersection requires $j_0-2i$ to be congruent to some integer of absolute value at most $B_0$. Discard at most $2(2B_0+1)$ such residues $i$. For each remaining $i$ an intersection with the projected support for $i'$ requires $i'-i$ or $j_0-i-i'$ to be within $B_0$ of zero modulo $m$ (omit the second test in the absence of reflections). Greedy selection therefore retains at least

$$
\frac{m-2(2B_0+1)}{2(2B_0+1)}
$$

pairwise disjoint embedded supports. Each tensor projects by the local isometry on a neighborhood of its support and extends by zero. Pull them back along the finite covering $Y\to Z/K$. Both $Q$ and the squared norm scale by the same degree, the TT equations persist and disjoint supports give a negative definite subspace. For example $a=1/[4|F_{0}|(2B_0+1)]$ and $C=2$ suffice, including small degrees. If $K$ has infinite index it is trivial or generated by a single reflection. The same selection on the integers gives infinitely many disjoint tests and the map $Y\to Z/K$ still has finite degree.

This proves the lower bound. In particular, [Hex, Theorem 7.5] gives a complete smooth nonflat finite-energy example with $\pi_1=\mathbb Z$ and Kasner powers $(-1/3,2/3,2/3)$. Here $b=0$, $U=0$ and $\mathcal I=-1$. The value $-1$ measures the limiting normalized auxiliary form in (6). No eigenvalue is computed here. The compact TT tests on its sufficiently large cyclic covers violate precisely the inequality asked for in PC-8607.

## 7. A matching upper bound

We bound the index even on arbitrary smooth compactly supported symmetric tensors. Split the integral at a fixed large model distance $s_0$. Permit independent boundary values on each side. This gives an upper bound, since restriction is injective and preserves the sum of the two forms. All constants below may depend on the fixed base.

The compact part costs $O(n)$ dimensions. For example, split it into finitely many simply connected Lipschitz pieces by a finite smooth triangulation. Each lifts to $n$ copies. Each piece has finite index with free boundary values by compactness of $H^1\hookrightarrow L^2$ and bounded curvature. Indeed an infinite orthonormal family in a negative subspace would have bounded $H^1$ norm, and compactness bounds even the size of any such finite family uniformly.

On the end pass to a translation torus cover. More precisely, for the cross-section group with fixed translation lattice $\Lambda$, intersect the subgroup for the lifted end with $\Lambda$. The resulting lattice $\Lambda'$ has index at most $n$ in $\Lambda$, and the torus pullback preserves the index inequality because the integrated form scales by the positive degree. If there are several lifted ends the same argument uses their respective degrees, which sum to $n$.

In arc distance and fixed linear coordinates $x_j$, $1\le j\le 3$, the model is $ds^2+\sum s^{2p_j}dx_j^2$ after absorbing constant factors into the lattice. Here we relabel the three powers, including the negative one. Let $\tau=\log(s/s_0)$ and write $h$ by its symmetric matrix in the orthonormal frame with index $0$ radial. The model measure is $s\,ds\,dx$, and covariant derivatives multiplied by $s$ are $\partial_\tau$ and $s^{1-p_j}\partial_j+C_j$. Here $C_j$ acts on matrices by commutator with the skew rotation sending $e_0$ to $p_j e_j$ and $e_j$ to $-p_j e_0$. The algebraic part is nonnegative by the following identity.

$$
\begin{aligned}
\sum_j|C_j h|^2-2s^2\langle\mathring R_0 h,h\rangle
={}&2\left|h_{00}-\sum_j p_j h_{jj}\right|^2\\
&+2\sum_j (1+p_j)^2|h_{0j}|^2
+2\sum_{i<j}(p_i-p_j)^2|h_{ij}|^2 .
\end{aligned} \tag{9}
$$

The last sum uses tangential indices. To check, the curvatures times $s^2$ are $p_j(1-p_j)$ on radial planes and $-p_i p_j$ on tangential planes. In the diagonal sector the connection contributes $2\sum p_j^2|h_{00}-h_{jj}|^2$. For one off-diagonal entry the connection coefficient is $2+6p_j^2$ in the radial case and $2(p_i^2+p_j^2)$ in the tangential case. Curvature adds four times the scaled sectional curvature to each off-diagonal coefficient. Mixed terms between these sectors vanish by frame sign symmetries. This proves (9) also with Hermitian norms.

For a character $\exp(i\xi\cdot x)$ of the translation torus write $v_\xi(\tau)$ for the matrix coefficient and put

$$
\rho_\xi(\tau)=\left(\sum_j \xi_j^2 s^{2(1-p_j)}\right)^{1/2}.
$$

Up to the common coordinate volume factor, the actual form on the end is bounded below by the sum over characters of

$$
\int_0^\infty
\left\{\tfrac12 |v_\xi'|^2+
\left(\tfrac12\rho_\xi^2-C_1\rho_\xi-C_2e^{-\eta\tau}\right)|v_\xi|^2\right\}\,d\tau \tag{10}
$$

for fixed positive constants. Indeed the model form has derivative coefficients one, the nonnegative part (9) and cross terms bounded in absolute value by $C_1\rho_\xi |v_\xi|^2$ after Fourier expansion. In passing to the true metric, the absolute error in the density against $d\tau\,dx$ is bounded by

$$
C s^{-\eta}\left(|\partial_\tau h|^2+\sum s^{2(1-p_j)}|\partial_j h|^2+|h|^2\right)
$$

by the metric, connection and curvature estimates in Section 3. Take $s_0$ sufficiently large and use Parseval on this bound. This comparison needs no translation symmetry of the true metric.

Here is a uniform bound on the index of (10), including frequencies arbitrarily close to zero. Choose $D$ so large that its potential is nonnegative whenever $\rho_\xi\ge D$. For $\xi\ne0$ with $\rho_\xi(0)<D$, let $l$ be the time of crossing $D$. Since $\delta=\min_j(1-p_j)>0$, one has $\rho_\xi(\tau)\le D e^{-\delta(l-\tau)}$ up to $l$. Impose $v_\xi(0)=v_\xi(l)=0$, at a cost of at most twenty complex dimensions. In a negative subspace subject to those conditions, orthonormalize any finite basis $v_j$ in the derivative norm. By integrating from the nearer endpoint and applying Bessel's inequality to the derivative vectors against interval indicators in each component,

$$
\sum_j |v_j(\tau)|^2\le 10\min(\tau,l-\tau)\qquad (0\le \tau\le l).
$$

Summing the strict negative inequalities bounds half the dimension by $10(C_1D/\delta^2+C_2/\eta^2)$, independent of $l$. For the zero character just impose the condition at zero and use $10\tau$ with only the decaying $C_2$ term. These arguments use compact support at large $\tau$ and allow arbitrary boundary values before imposing the finite set of constraints.

Only frequencies in a fixed bounded set can contribute. The frequency lattice for $\Lambda'$ consists of $[\Lambda:\Lambda']$ cosets of the fixed base frequency lattice, each meeting that set in a uniformly bounded number of points by separation. This gives $O(n)$ for the sum of indices. Formally, for each of the finitely many relevant modes one can impose orthogonality under its form to a maximal negative space, making that mode nonnegative. The resulting total codimension is at most the sum of the indices. Complexification does not decrease the real index. This proves the upper bound and completes the proof.
