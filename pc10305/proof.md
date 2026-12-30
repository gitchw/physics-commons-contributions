# Analytic completion of a prescribed billiard arc at a Brjuno two-bounce orbit

曹皓玮 | 广州工商学院 | | gitchw | solver

## The result

Fix an irrational $0<\omega<1/2$. Put $\beta=\pi\omega$, $\lambda=e^{i\beta}$, $c=\cos\beta$, $d=\sin\beta$, and define

$$
 \Omega(N)=\max\left(1,\max_{1\le j\le N}|1-\lambda^{2j}|^{-1}\right),
 \qquad
 \mathcal B=\sum_{n\ge0}2^{-n}\log\Omega(2^{n+2}).
 \tag{1}
$$

We require $\mathcal B<\infty$, the dyadic Brjuno condition on the **return** multiplier. Compare [Reppekus, Remark 24](https://doi.org/10.1007/s40574-023-00362-y). Replacing $N-1$ by $N$ in a dyadic maximum is bounded by shifting the dyadic index by one, the positive part of the logarithm only changes a bounded contribution, and a fixed index shift does not affect finiteness. All estimates below use (1) directly.

**Theorem.** Place the impacts at $(1,0)$ and $(-1,0)$. Prescribe a real analytic support germ $p$ at the left impact, in outward normal angle relative to $\pi$, with

$$
 p(0)=1,\quad p'(0)=0,\quad p''(0)=b>-1,\qquad
 \frac{b-1}{b+1}\notin[0,c^2].
 \tag{2}
$$

There exists a real analytic support germ $q$ at the right impact, with $q(0)=1$, $q'(0)=0$, $q''(0)=a$, where

$$
 \frac{a-1}{a+1}\frac{b-1}{b+1}=c^2,\qquad a>-1.
 \tag{3}
$$

The germs extend to a bounded smooth strictly convex planar table with positive curvature. On a full open neighborhood of the right impact state its second collision iterate is analytically conjugate to rotation by $2\pi\omega$. All higher coefficients of $p$ are free subject to analyticity, including odd ones. Conversely, (2) is necessary for a completion with positive curvature at both impacts and this return angle. The converse concerns the curvature restriction for a fixed Brjuno angle.

In particular take $p\equiv1$. Then $a=(1-c^2)/(1+c^2)>0$. One arc is circular and the two curvature radii are unequal. An ellipse cannot have these unequal radii at a double normal since the points with opposite normals on an ellipse are antipodal. Section 8 gives an explicit Liouville value of $\omega$ satisfying (1). This proves existence in [PC-10305](https://openrsi.foundation/openrsi-physics/commons/p/PC-010305/). No global analytic continuation of the table is asserted.

### Relation to earlier work

[Treschev](https://doi.org/10.1016/j.physd.2013.04.003) introduced the symmetric formal construction. [Bialy and Mironov](https://arxiv.org/pdf/2008.03566v4), §2, give the direction generating function. [Wang and Zhang](https://arxiv.org/pdf/2211.03182v1), Lemma 2.2, §§3–6 and Appendix A, use the reduced cosine form, first correct the mean action and obtain Gevrey bounds. [Koval](https://arxiv.org/pdf/2403.14448v1), Theorems 1–4 and Appendix B, studies a different inverse problem with symmetry relating the impacts. In particular prescribing the odd part of a *single shared* support germ does not prescribe an independent second arc.

The earlier [PC-13023 submission by Yue Ma, #13398](https://github.com/OpenRSI-Foundation/physics-commons/issues/13398) already proposes analytic convergence and conjugacy for the double-reflection-symmetric Diophantine case. We use its [pinned manuscript](https://github.com/yuema137/physics-commons-tasks/blob/43f1c43e8b2ba23a02202d79c019f273e482a638/results/pc-013023-symmetric-treschev/manuscript.txt), especially the angular endpoint estimate, diagonal preconditioning and two-column Jacobi calculation in §§2–4. That case alone would give the existential conclusion. The additional results here are completion with one prescribed arc and convergence under (1). We give the estimates in full. The moving scalar coordinate in §3 handles unequal, potentially nonsymmetric arcs. Its transport term in §6, the alternating equation in §5 and the order-dependent radius product in §7 are essential to this extension.

## 1. The two physical reflections

Write $e(t)=(\cos t,\sin t)$ and $J e(t)=(-\sin t,\cos t)$. Write $q_0=q$, $q_1=p$. The point on arc $i$ at relative normal angle $t$ is

$$
 X_i(t)=(-1)^i\{q_i(t)e(t)+q_i'(t)J e(t)\}.
$$

Let the incoming and outgoing velocities there be $(-1)^i e(u)$ and $(-1)^{i+1} e(v)$. Reflection holds precisely at $t=(u+v)/2$ locally, by the direction of their difference. Set

$$
 L_i(u,v)=q_i((u+v)/2)\cos((u-v)/2).
$$

Taking the scalar product of $X_i$ with $J e(v)$ gives $2(-1)^i\partial_2 L_i(u,v)$. The next point $X_{1-i}$ gives $2(-1)^{1-i}\partial_1 L_{1-i}(v,v')$ in the same projection. Thus the flight equation is

$$
 \partial_2 L_i(u,v)+\partial_1 L_{1-i}(v,v')=0.
 \tag{4}
$$

The flight has positive length in the outgoing direction by continuity from length two. Also $\partial_{12}L_i(0,0)=(1+q_i''(0))/4>0$, so the next direction is locally unique. The pair $(u,v)$ is a local analytic chart for the collision state since $(u,v)\mapsto ((u+v)/2,v)$ is invertible and the radii of curvature are positive.

### Checking the curvature range

For $a_0=a,\ a_1=b$, the derivative of the update $(u,v)\mapsto(v,v')$ from (4) is

$$
 D_i=\begin{pmatrix}
  0&1\\
  -(1+a_i)/(1+a_{1-i}) & (2-a-b)/(1+a_{1-i})
 \end{pmatrix}.
$$

Multiplication gives $\det(D_1D_0)=1$ and
$\operatorname{tr}(D_1D_0)=4(a-1)(b-1)/((a+1)(b+1))-2$.
A rotation through $2\beta$ has trace $4c^2-2$. Thus (3) is necessary. The function $a\mapsto(a-1)/(a+1)$ maps $(-1,\infty)$ bijectively onto $(-\infty,1)$. Hence (3) admits a positive-radius partner precisely for (2), including the entire branch $-1<b<1$. This calculation tests the return angle independently of the analytic construction. The necessity argument makes no claim about a flat impact, where the normal angle may fail to be a chart.

## 2. Scaled variables and the linear solution

Use a scale $\delta>0$ and set

$$
 P_i(x)=\frac{q_i(\delta x)-1}{\delta^2},\qquad
 S_i(u,v)=P_i(X)\cos(\delta Y)+\frac{\cos(\delta Y)-1}{\delta^2},
 \quad X=(u+v)/2,\quad Y=(u-v)/2 .
 \tag{5}
$$

This subtracts a constant and rescales (4). Write $P=P_0$, with $P_1$ already prescribed. Use independent complex variables $z,w$ and, on circles, $z=r e^{is}, w=r e^{-is}$. Take $R=\operatorname{diag}(\lambda,\lambda^{-1})$. For a pair of functions define

$$
 h_i^\pm(z,w)=h_{1-i}(R^{\pm1}(z,w)).
$$

Here $h_i^\pm$ denotes component $i$ of the shifted pair. Products and derivatives of pairs act componentwise. The outgoing direction functions $F=(F_0,F_1)$ in scaled units must satisfy

$$
 E_i=\partial_2 S_i(F_i^-,F_i)+\partial_1 S_{1-i}(F_i,F_i^+)=0 .
 \tag{6}
$$

Take real values on $w=\bar z$ and impose the reversal relation

$$
 F_1(r,s)=F_0(r,-s-\beta).
 \tag{7}
$$

In particular $F_0^-(r,s)=F_0(r,-s)$. The involution $(\mathcal I h)_i(r,s)=h_{1-i}(r,-s-\beta)$ interchanges the two edges in (6), reversing their arguments. Since each $S_i$ is symmetric in its arguments, $E(\mathcal I F)=\mathcal I E(F)$ for fixed physical supports. This symmetry expresses time reversal and requires no symmetry of either arc.

Let $k=(a-1)d/(2c)$. Condition (2) gives a unique finite $a>-1$ by (3), and $k\ne0$. Set

$$
 F_0^*(r,s)=r(\cos s+k\sin s),\quad F_1^*(r,s)=F_0^*(r,-s-\beta),
 \qquad P^*(t)=a t^2/2 .
$$

The quadratic part of $S_i$ is $(q_i''(0) X^2-Y^2)/2$. In $2E_0/r$ the linear solution gives

$$
 a\cos s-k\sin s+b(c-kd)\cos(s+\beta)-(d+kc)\sin(s+\beta).
$$

The coefficients in the shifted basis are $(a+b)c+(1-b)kd$ and $(a-1)d-2kc$. Both vanish by (3) and the choice of $k$. Equation (7) gives cancellation at the other component. In the sequel $F-F^*=O_2$ and $P-P^*=O_3$, where $O_j$ means vanishing of all degrees below $j$. Thus $E=O_2$ initially. A shift twice acts on the phase by $R^2$, with no remaining exchange of arcs.

## 3. A moving coordinate for one unknown arc

Define one-variable series and a midpoint by

$$
 G(r)=F_0(r,0)=r+O_2,\qquad Q=P\circ G,\qquad
 M=(F_0^-+F_0)/2,\qquad H=G^{-1}\circ M.
 \tag{8}
$$

The unknowns stored in the iteration are $F,Q$. No evenness of $G$ or oddness of $F$ is required. In fact $G$ can have even powers, and $M(r,\pi)=G(-r)$ need not equal $-G(r)$. We first justify all operations at the same normalized radius.

### Norms

For $h=\sum_j r^j h_j(s)$, where $h_j$ has frequencies $-j,-j+2,\ldots,j$, use

$$
 |h|=\sup_{s\in\mathbb R}\sum_j |h_j(s)|,\qquad
 \|h\|=\sum_j (j+1)^4\sup_s |h_j(s)|.
$$

For scalar series omit the angular variable, and sum norms for arrays. At fixed $s$, write $|h|_s$ for the absolute scalar coefficient sum. These are algebra norms. For example the first bound for a product follows by convolution at each $s$. A frequency coefficient of $h_j$ is bounded by $\sup_s|h_j(s)|$. Consequently these series define holomorphic functions on the open unit bidisk when the first norm is finite, by summing $(j+1)|h|t^j$ on any smaller bidisk of radius $t$. The strong norm bounds two angular derivatives in the first norm, by summing at most $j+1$ frequencies with factors at most $j^2$. It also bounds first $z,w$ derivatives and scalar derivatives through order four. Scalar composition is bounded in the first norm if the inner series has zero constant and first norm at most one. Let $T_N$ keep degrees through $N$. We will use

$$
 \|T_N h\|\le (N+1)^5 |h|.
 \tag{9}
$$

For each step assume

$$
 \|F-F^*\|+\|Q-P^*\|\le\eta,\qquad 0<\delta\le\delta_0 .
 \tag{10}
$$

Here $\eta,\delta_0$ are sufficiently small in terms of the fixed data. Constants $C$ below do not depend on degree or on the step. Choose a fixed $L>2+2\|F^*\|$. Since $p$ is analytic, $\delta_0$ can be chosen so $P_1$ and its first two derivatives have uniformly bounded absolute series norms at radius $L$, with differences from the quadratic model and its derivatives $O(\delta)$ there. This covers the entire prescribed edge, whose midpoint need not satisfy a unit bound.

### Normalized endpoint estimate

We claim at every real phase

$$
 |H/r-\cos s|_s\le C\eta\sin^2 s,\qquad
 |H/r|_s\le 1-\tfrac14\sin^2 s .
 \tag{11}
$$

Indeed $M(r,s)-G(r\cos s)$ and its first angular derivative vanish at $0,\pi$ by (7), the homogeneous parity at $\pi$, and reflection in $s$. After division by $r$, the second angular derivative has scalar norm at most $C\eta$. The linear parts cancel identically, and the remaining estimate follows from (10) and differentiating each $\cos^j s$ twice. Integrate twice from the nearer endpoint, using periodicity. This bounds the difference divided by $r$ by $C\eta\sin^2 s$.

Write $G(t)=t+g(t)$. In the scalar absolute series algebra solve for $h=H/r$ by

$$
 h=\cos s+\frac{M-G(r\cos s)}r-\frac{g(rh)-g(r\cos s)}r.
$$

On the unit ball the last term is Lipschitz in $h$ with constant $\sum j|g_j|\le\eta$ by telescoping powers. The ball centered at $\cos s$ of radius $2C\eta\sin^2 s$ lies inside the unit ball for small $\eta$ since $1-|\cos s|\ge\sin^2s/2$. The map preserves this smaller ball and contracts there. The scalar solution times $r$ agrees coefficientwise with the formal composition in (8) by uniqueness. Hence $H$ has the stipulated homogeneous frequency structure. The quotient $H/r$ is used only as a scalar series at fixed phase. This proves (11) even at the endpoints. In particular no norm bound on the inverse of $G$ over the whole unit disk is used.

On the unknown edge evaluate $P(M)=Q(H)$, $P'(M)=Q'(H)/G'(H)$ and

$$
 P''(M)=\frac{Q''(H)}{G'(H)^2}
          -\frac{Q'(H)G''(H)}{G'(H)^3}.
$$

The reciprocal exists in the first norm by the geometric series. Together with (5) and (11), this bounds the actions and their first two partial derivatives along both edges by $C$ in the first norm. They differ from the corresponding quadratic-model values at $F^*$ by $O(\eta+\delta)$. For the divided cosine term these assertions follow by starting its Taylor series at the quadratic term. In particular the mixed derivatives are units close to their nonzero constant terms.

## 4. Cancel the mean through a finite block

Suppose $E=O_{m+1}$ for an integer $m\ge1$, and put $N=2m$. We will cancel through degree $N$. Angular brackets denote the angular mean, including the constant. For pairs write $[h]$ for the common radial pair whose value is $(\langle h_0\rangle+\langle h_1\rangle)/2$. This projection is invariant under shifts. A radial series in $r$ of even degrees is a series in $zw$.

Set $\mathcal A=\sum_i\langle S_i(F_i^-,F_i)\rangle$. The term containing $\partial_1 S_i$ pairs with $(F_i^-)_r$. Changing the integration phase by $-\beta$ and exchanging indices turns this into the second summand of (6) paired with $(F_i)_r$. Thus

$$
 \mathcal A'=\sum_i\langle E_i(F_i)_r\rangle,\qquad
 0=\sum_i\langle E_i(F_i)_s\rangle .
 \tag{12}
$$

In the second identity differentiate the periodic integrands in $s$. Since $\mathcal A(0)=0$, we have $\mathcal A=O_{m+2}$ and $|\mathcal A|\le C$.

Change the physical scaled support $P$ at fixed $F$ by $U\circ G^{-1}$, with $U$ even. The change to $\mathcal A$ is exactly

$$
 \mathcal L U=\langle U(H)\cos(\delta Y_0)\rangle,\qquad
 Y_0=(F_0^--F_0)/2 .
$$

Let $D$ multiply $r^j$ for even $j$ by $d_j=\langle\cos^j s\rangle=\binom{j}{j/2}2^{-j}\asymp(j+1)^{-1/2}$. The comparison follows from the central binomial estimate or from the Gaussian bounds for powers of cosine. In the scalar coefficient $\ell^1$ norm on even polynomials through $N+1$,

$$
 \left\|T_{N+1}\mathcal L D^{-1}-I\right\|_{\rm op}
       \le C(\eta+\delta^2).
 \tag{13}
$$

To check a column before dividing by $d_j$, take out $r^j$, telescope the powers of $H/r$ and $\cos s$, and use (11). Since $|\cos(\delta Y_0)-1|\le C\delta^2$, the absolute coefficient sum of the difference is at most the mean of

$$
 Cj\eta\sin^2s\, e^{-(j-1)\sin^2s/4}
       +C\delta^2 e^{-j\sin^2s/4}.
$$

The first term is omitted for $j=0$. On each quadrant compare $|\sin s|$ with the distance to the nearer multiple of $\pi$ and integrate. The bound is $C(\eta+\delta^2)/\sqrt{j+1}$. Division and the column-sum estimate give (13). All means have only even degrees because each homogeneous term of degree $j$ has the parity of $j$ in its frequencies, including for an asymmetric prescribed arc.

Choose the right side of (13) below $1/2$. The finite matrix is triangular with unit diagonal since $H=r\cos s+O_2$. Its inverse preserves order and has norm at most two. Thus the equation

$$
 T_{N+1}(\mathcal A+\mathcal L U)=0
$$

has a solution of order $m+2$ or higher, with $\deg U\le N+1$ and $|U|\le C\sqrt{N+2}$, by applying $D^{-1}$ last. Here and below a zero increment is allowed.

Let $f$ denote (6) with this change of $P$ and with $F$ unchanged. Then $f=O_{m+1}$ and $|f|\le C(N+2)^{3/2}$ since only one derivative of $U$ occurs and $|H|\le1$. Apply (12) to the changed supports. Using $r\partial_r=z\partial_z+w\partial_w$ and $\partial_s=i(z\partial_z-w\partial_w)$ yields

$$
 [z f F_z]=[w f F_w]=O_{N+2}.
 \tag{14}
$$

Thus in the **sum** of the two components the frequency $-1$ of $f F_z$ and frequency $1$ of $f F_w$ vanish through degree $N$. The difference of the components need not have these cancellations.

## 5. The alternating linear equation

All frame quantities use the old supports. Write $A_i=\partial_{12}S_i(F_i^-,F_i)$ and $B_i=\partial_{22} S_i(F_i^-,F_i)+\partial_{11}S_{1-i}(F_i,F_i^+)$. The linearization in $F$ at fixed physical supports is

$$
 \mathcal J u=A^+u^+ +B u+A u^- .
$$

Use row derivatives $\partial=(\partial_z,\partial_w)$ and the matrices and scalar pair

$$
 D_F=\begin{pmatrix}\partial F\\ \partial(F^-)\end{pmatrix},
 \quad
 C_F=\begin{pmatrix}-B/A^+&-A/A^+\\1&0\end{pmatrix},
 \quad W=A\det D_F .
$$

Differentiating (6) and taking determinants gives

$$
 D_F^+ R=C_F D_F+\binom{1}{0}\frac{\partial E}{A^+},
 \qquad
 W^+-W=\det\binom{\partial E}{\partial F}.
 \tag{15}
$$

Indeed the rows on the left are $\partial(F^+),\partial F$, and $\det R=1$. At component zero the constant of $W$ is $W_*=-ik(1+a)/4$, by $F_0^-=F_0(r,-s)$. The other constant is the same by (15). Under (10), $|W-W_*|\le C(\eta+\delta)$ by §3, so $\bar W=[W]$ has a bounded reciprocal for small enough $\eta,\delta_0$. The bar here denotes projection. Since $\partial E=O_m$ and only common radial pairs are shift invariant, (15) implies

$$
 W-\bar W=O_m .
 \tag{16}
$$

This is an order statement, requiring no estimate for a small divisor. In fact the shift acts at mode $\ell$ on the sum and difference sectors by $\lambda^\ell$ and $-\lambda^\ell$ respectively. Irrationality leaves only the constant angular mode of the sum sector invariant.

Find a pair of two-component columns $v$ of degrees $m+1$ through $N$ solving

$$
 v^+-R v=R\binom{-F_w}{F_z}\frac{f}{\bar W}
             \pmod {O_{N+1}} .
 \tag{17}
$$

For column entry $b'=1,-1$ respectively, use the two sectors $(h_0+\sigma h_1)/2$ with $\sigma=1,-1$. At angular frequency $\ell$ divide by $\sigma\lambda^\ell-\lambda^{b'}$. The only zero is $\sigma=1,\ell=b'$, where (14) kills the right side because $\bar W$ is common and radial. Set that solution coefficient to zero. When $\ell=b'$ and $\sigma=-1$ the modulus is two. Otherwise factoring the difference of squares gives

$$
 |\sigma\lambda^\ell-\lambda^{b'}|^{-1}
   \le 2 |1-\lambda^{2(\ell-b')}|^{-1}
   \le 2\Omega(N+1).
 \tag{18}
$$

This explains why the arithmetic is that of the physical return. In the first norm $|v|\le C(N+2)^4\Omega(N+1)$. Indeed each Fourier coefficient through degree $N$ of the right side is bounded by $C(N+2)^{3/2}$, and there are at most $(N+1)(N+2)/2$ monomials per component.

Let $u$ be the first entry of $D_Fv$. Multiply (17) by $D_F^+$ and use (15). The column $D_F^+R(-F_w,F_z)^{\mathsf T}$ has entries $-\det D_F^+$ and zero. Explicitly,

$$
 (D_Fv)^+-C_F D_Fv
 =\binom{1}{0}\left(\frac{(\partial E)v}{A^+}
             -\det(D_F^+)\frac{f}{\bar W}\right)
     \pmod {O_{N+1}} .
$$

It follows that the second entry of $D_Fv$ equals $u^-$ through degree $N$ and

$$
 \mathcal J u+f=(\partial E)v+
         \left(1-\frac{W^+}{\bar W}\right)f
               \pmod {O_{N+1}} .
 \tag{19}
$$

Both products vanish through $N=2m$ by (16) and the orders of $v,f$. For fixed supports, $\mathcal J$ commutes with $\mathcal I$ at (7), and $f$ is invariant. The same holds for complex conjugation of values on the real slice. Average $u$ with those symmetries and truncate through $N$. We obtain a real pair, still denoted $u$, satisfying (7) and

$$
 u=O_{m+1},\quad \mathcal J u+f=O_{2m+1},\qquad
 |u|\le C(N+2)^4\Omega(N+1).
 \tag{20}
$$

## 6. Transport the support and double the order

Put $\gamma(r)=u_0(r,0)$ and take the increments

$$
 F_{\rm new}=F+u,\qquad
 Q_{\rm new}=Q+V,\qquad
 V=T_{N+1}\left(U+\frac{Q'}{G'}\gamma\right).
 \tag{21}
$$

The term involving $\gamma$ keeps the physical correction equal to the one used in §4 to the required order. In detail, $G_{\rm new}=G+\gamma$. Let $\widehat P=P+U\circ G^{-1}$. Then

$$
 \widehat P(G+\gamma)=Q+U+\frac{Q'}{G'}\gamma+O_{2m+2}.
$$

The terms with $\gamma^2$ have order at least $2m+2$, and the derivative of $U\circ G^{-1}$ times $\gamma$ also has that order. Since $G_{\rm new}$ is tangent to the identity,

$$
 P_{\rm new}=Q_{\rm new}\circ G_{\rm new}^{-1}=\widehat P+O_{2m+2}.
 \tag{22}
$$

All these are formal identities through a finite degree, valid even if an increment is large on the old disk. One physical derivative can reduce order by one. In (6), replacing $\widehat P$ by $P_{\rm new}$ therefore costs $O_{2m+1}$. The linearization at $\widehat P$ differs from $\mathcal J$ by coefficients of order at least $m$, because at most two derivatives hit a support correction of order $m+2$. Multiplication by $u$ gives $O_{2m+1}$. Every term at least quadratic in $u$ is $O_{2m+2}$. Thus (20) gives

$$
 E_{\rm new}=O_{2m+1}.
 \tag{23}
$$

By (9), (20), (21) and the scalar bounds on $Q'/G'$, a single constant $C_0\ge1$ works in every step for

$$
 u=O_{m+1},\quad V=O_{m+2},\qquad
 \|u\|+\|V\|\le C_0(m+1)^{10}\Omega(2m+1).
 \tag{24}
$$

The exponent ten is a convenient overestimate. Importantly, there is only one factor of the largest inverse divisor. Higher products of corrections were discarded by order before estimating norms.

## 7. A positive common radius

Start with the linear $F^*$ and $Q=P^*$ at scale $\delta_0$. Fix $\eta,\delta_0$ as in §§3–5. In step $n$ take $m=2^n$ and set

$$
 K_n=\max\{1,2^{n+2} C_0(m+1)^{10}/\eta\},
 \qquad
 t_n=(K_n\Omega(2m+1))^{-1/m}.
$$

After (21), pass to scale $\delta_{n+1}=t_n\delta_n$ by replacing

$$
 F_{\rm new}(z,w)\ \longmapsto\ t_n^{-1}F_{\rm new}(t_n z,t_n w),
 \qquad
 Q_{\rm new}(r)\ \longmapsto\ t_n^{-2}Q_{\rm new}(t_n r).
 \tag{25}
$$

The same scaling as for $Q$ holds for $P_i$ and the same as for $F$ holds for $G$. Hence (8) persists, the prescribed physical germ stays fixed, and the residual in (6) rescales by $t_n^{-1}$ after substitution. Its order persists. The deviations from the linear and quadratic models cannot grow under (25). By (24) the new increments shrink by at least the factor $t_n^m$, so their combined strong norm at the next scale is at most $\eta 2^{-n-2}$. This proves (10) inductively. The possibly large intermediate polynomials in (21) are never assumed admissible before rescaling.

Now

$$
 \delta_\infty=\delta_0\prod_{n\ge0}t_n
 \ \ge\ \delta_0\exp\left(-\sum_{n\ge0}2^{-n}\log K_n-\mathcal B\right)>0 .
 \tag{26}
$$

Here $2m+1\le2^{n+2}$, and $\log K_n=O(n+1)$. At the common scale $\delta_\infty$ all increments are bounded by the same summable sequence. Equivalently, after expressing each polynomial in that final scale, the differences of successive iterates are precisely the rescaled increments. The series $F,Q$ converge in the strong norm there. Each coefficient eventually stabilizes, so (23) gives (6) identically as germs. The scalar analytic inverse theorem gives $P=Q\circ G^{-1}$. More explicitly $|G'-1|\le\eta<1/4$ on the unit disk in the final scale. For $|y|<1/2$, iteration of $x=y-(G(x)-x)$ contracts the closed disk of radius $3/4$ into itself. Thus $q(t)=1+\delta_\infty^2 P(t/\delta_\infty)$ has radius at least $\delta_\infty/2$.

The chart of physical direction pairs at the right collision is
$\delta_\infty(F_0^-,F_0)$. Its complex derivative determinant at zero is nonzero by $k\ne0$ and (15), and on the real slice its two real linear forms are independent. Equations (4)–(7) identify the return with $R^2$ on a sufficiently small real disk. The disk can be chosen invariant under the phase rotation and small enough for both physical charts. This is a conjugacy on an open neighborhood, including its center.

## 8. Closing the table and choosing the angle

Set $\rho=q_i+q_i''$ on short normal-angle neighborhoods of $0,\pi$, using the relative angle at each end. These two positive analytic functions can be joined by positive smooth functions on the two intervening half-circles. We need the moment conditions on each half in the coordinate $0\le t\le\pi$ measured from its initial endpoint,

$$
 \int_0^\pi \rho(t)\sin t\,dt=2,\qquad
 \int_0^\pi \rho(t)\cos t\,dt=0 .
$$

First use short smooth cutoffs to a small positive constant in the middle. Both resulting moments can be made arbitrarily small. Add two nonnegative smooth bumps of adjustable mass near $\pi/4,3\pi/4$, chosen as reflections of one another. Their moment vectors are $(A,B)$ and $(A,-B)$ with $A,B>0$, so the missing vector close to $(2,0)$ is a positive combination. Solve $h''+h=\rho$ on each half with initial data $(1,0)$. The solution is $\cos t+\int_0^t \rho(v)\sin(t-v)\,dv$, giving terminal data $(1,0)$ by the two moments. Uniqueness ensures agreement with both prescribed germs and smooth periodic gluing.

The resulting curve $h e+h'J e$ has derivative $\rho J e$. Its projection onto any $e(t_0)$ has derivative $\rho(t)\sin(t_0-t)$ and hence a unique global maximum at $t=t_0$ modulo $2\pi$. This proves embeddedness and strict convexity, with positive curvature $1/\rho$. Nearby flights therefore hit the indicated points without any intervening collision.

For a concrete example set $p\equiv1$ and

$$
 \omega=\sum_{j\ge1}10^{-j!},\qquad D_j=10^{j!}.
$$

The truncations have reduced denominators $D_j$ and errors between $D_{j+1}^{-1}$ and $2D_{j+1}^{-1}$. Hence $\omega$ is irrational (a fixed rational would have a lower bound of order $1/D_j$ for these nonzero errors) and Liouville. For $D_j\le N<D_{j+1}$, use the *next* truncation. For every $1\le h\le N$ the distance of $h\omega$ to the integers is at least $D_{j+1}^{-1}-2D_{j+1}/D_{j+2}\ge(2D_{j+1})^{-1}$ for large $j$. Since $|1-e^{2\pi i x}|\ge4\,\mathrm{dist}(x,\mathbb Z)$, this block contributes at most $C\log(D_{j+1})/D_j$ to (1), summable in $j$. This example lies outside the Diophantine class.

### A separate low-order check for the circular input

For $p=1$, the initial action is even in the directions. At $m=1$ the residual has no quadratic term and the chosen increments are zero. The first possible direction correction is cubic. Its contribution to the quartic mean vanishes by stationarity of the quadratic action at $F^*$. Use unscaled variables and denote the coefficient of $t^4$ in the right support by $q_4$. The two half-differences on the linear orbit are $-kr\sin s$ and $(d+kc)r\sin(s+\beta)$ on consecutive edges. Expanding the cosines, the degree-four mean divided by $r^4$ is

$$
 \frac38 q_4-\frac{a k^2}{32}
       +\frac{k^4+(d+kc)^4}{64}.
$$

It vanishes by (12). This predicts the quartic tested in the accompanying exact calculation without using the frame equation. The finite tests have no role in proving (26).

The argument proves no necessity of (1). The positive lower bound in (26) depends on the prescribed germ and the angle. The largest invariant disk remains undetermined.
