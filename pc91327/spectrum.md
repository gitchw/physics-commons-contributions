# Every fixed low mode of the real Hessian

This proves Theorem 3 of [the main note](proof.md), using (C1)–(C4) from [the contact analysis](contacts.md). The index $k$ is fixed while $R\to\infty$. We include all real directions of the complex field.

## 1. Macroscopic coefficients

Set $t=s=\sqrt{2/3}$ and allow arbitrary branch drives with $m\ge t$. They are bounded by Theorem 1 and the bulk estimate for $U$ as in the proof of (3). Write $D=W_1$, $U_R(y)=U(Ry)$, $w_R(y)=|u(Ry)|^2$ and $g_R(y)=(\nabla_x\phi)(Ry)$, a **physical** gradient. We need only

$$
 t^2 U_R^2\le w_R\le U_R^2\le1,\qquad
 w_R\to1\ \text{in }L^1(D),\qquad
 \int_D w_R |g_R|^2\to0 . \tag{S1}
$$

The last statement follows from (6) after division by $R^2$. For the middle statement one may use (C5). Here is a direct alternative. The equation
$-\operatorname{div}(U^2\nabla m)+U^2m|g|^2+2U^4(m^2-1)m=0$
tested with $m-1$ gives

$$
 \int \left[U^2|\nabla m|^2+2U^4(m+1)m(1-m)^2\right]
 =\int U^2 m(1-m)|g|^2\le C_t\int B|g|^2.
$$

Thus $\|U_R^2(1-m(R\,\cdot))\|_2^2=O_t(R^{-2/3})$ and $U_R\to1$ almost everywhere by the resting estimate. This proves (S1) without any pointwise far-field decay of $g_R$.

## 2. Compactness without a wall trace for the phase

We first extend (C4) to the endpoint $t=s$ for all sufficiently large radii on the indicated branch. In (C1) keep the sharper potential factor $2(1-s)Z(Z+1)$ inside the integral instead of using its maximum. The coefficient of $B^2h^2$ in (C3) then becomes

$$
 4-8(1-s)Z(Z+1).
$$

It is nonnegative everywhere and bounded below by a positive constant on $|x|\ge N$ for some fixed $N\ge1$, by (C7) and the uniform drive bound. This uses no spectral limit. The gradient of $h$ is already controlled since $4s-3>0$. To see that these two controls suffice for the whole amplitude mass, use the translation property (S3) proved below in physical coordinates with $e=(-1,1)$. Extend a compact interior test $h$ by zero across the outer arc. For every $x\in W$, $x+Ne$ lies in $W$ at clearance at least $N$, hence at radius at least $N$. Integrate the line-segment estimate for $h(x)-h(x+Ne)$ with weight $U(x)^2$ and use monotonicity as in (S4). Since $B$ is bounded below on the part of the translated set inside $W_R$,

$$
 \int_{W_R} B h^2\le C_s N^2\int_{W_R}B|\nabla h|^2+
 C_s\int_{W_R\cap\{|x|\ge N\}} B^2h^2 .
$$

Thus (C1) and the square in (C3) also control $\int B|\nabla f|^2$. This proves (C4) at $s$ with a uniform constant by the same density argument. The proof of (C7) uses the stationary equations, (C5) and local regularity, independently of spectral convergence.

Let $v_R\in H^1_0(W_R;\mathbb C)$ have bounded mass and bounded $R^2 Q_u(v_R)$. Write $v_R=u(h+i f)$, suppressing the radius on $h,f$. Set

$$
 F_R(y)=R f(Ry),\qquad P_R(y)=R^2 h(Ry).
$$

By (C4) and the mass identity,

$$
 \int_D w_R(P_R^2+|\nabla F_R|^2+F_R^2)\le C,\qquad
 \|v_R\|_2^2=\int_D w_R F_R^2+R^{-2}\int_D w_R P_R^2 . \tag{S2}
$$

In particular the real amplitude component carries vanishing mass. The target conclusion for the phase is strong convergence of $\sqrt{w_R}F_R$, **with the weight**. An artificial zero endpoint on a short wall-normal segment would give a false estimate. Even a linear ramp from one to zero over a long segment has order-one values on its first fixed subsegment and derivative energy tending to zero.

We use a geometric feature of this corner. In Cartesian coordinates $W=\{x_2>0\}\cup\{x_1<0\}$. For $e=(-1,1)$, $W+\tau e\subset W$ for $\tau\ge0$, and

$$
 U(x+\tau e)\ge U(x)\quad(x\in W),\qquad
 \inf_{x\in W}U(x+e)>0 . \tag{S3}
$$

For the first assertion compare each zero-data truncation on $W_L$ with $U(\cdot+\tau e)$ by the positive-solution comparison from ZC §2 and pass to exhaustion. For the second, $x+e$ lies at least one unit inside one of the two half-planes, whose resting profiles are $\tanh$ of the inward distance by ZC §2.

Extend $F_R$ by zero past the outer arc in $W$, retaining the same notation. This is locally $H^1$ in $W$, since on any compact subarc the quotient has zero trace and the weight is bounded below for that fixed $R$. Equivalently use the compact interior approximations in (C4). On $W_2$ put $G_R(y)=F_R(y+e/R)$. By (S2), (S3) and zero extension, $G_R$ is bounded in ordinary $H^1(W_2)$. Moreover

$$
 \int_D w_R|F_R-G_R|^2
 \le \frac{|e|^2}{R^2}\int_0^1\int_D
 U(Ry+\tau e)^2 |\nabla F_R(y+\tau e/R)|^2\,dy\,d\tau
 \le \frac{C_t}{R^2}. \tag{S4}
$$

Use the line integral of the difference, Cauchy–Schwarz, and monotonicity along the entire segment. One may first apply this to compact interior tests and pass in the weighted norms. This step covers both ray layers, the reentrant vertex and the two arc junctions at once.

Rellich compactness on the bounded Lipschitz sector gives $G_R\rightharpoonup G$ in $H^1(W_2)$ and strong $L^2$ convergence after extraction. Since $G_R=0$ on $|y|>1+|e|/R$, $G$ vanishes outside $D$ in $W_2$. Its restriction $F$ to $D$ belongs to

$$
 V=\{F\in H^1(D;\mathbb R):\operatorname{Tr} F=0\text{ on the outer arc}\}.
$$

The trace follows by equality of the two local traces across each open subarc. Endpoints do not affect the trace. From (S1), (S4) and boundedness of the weights,

$$
 \sqrt{w_R} F_R\longrightarrow F\ \text{strongly in }L^2(D),\qquad
 w_R\nabla F_R\rightharpoonup\nabla F\ \text{weakly in }L^2(D). \tag{S5}
$$

Indeed $(\sqrt{w_R}-1)F\to0$ in $L^2$ by truncation of $F$. On each compact interior set $F_R$ converges strongly in $L^2$ to $F$ and its gradients are bounded in $L^2$, by the bulk lower bound. There the weak flux limit follows by testing with a fixed smooth vector and (S1). The global flux bound in (S2) and density identify it on $D$. In particular there is no loss of normalized weighted mass at any part of the boundary.

## 3. A lower bound immune to coupling concentration

Let $\mathcal B_u$ be the symmetric real polarization of $Q_u$. For a smooth real $\psi$ on $\overline D$ vanishing near the outer arc take
$z_R(x)=i u(x)\psi(x/R)/R$.
It belongs to $H^1_0$ because $u$ vanishes on the rays. The phase identity and the cross term of (C2) give

$$
 \begin{aligned}
 R^2 Q_u(z_R)&=\int_D w_R|\nabla\psi|^2,\\
 R^2\mathcal B_u(v_R,z_R)
 &=\int_D w_R\nabla F_R\cdot\nabla\psi
       +2\int_D w_R P_R g_R\cdot\nabla\psi .
 \end{aligned} \tag{S6}
$$

For example the first equality follows directly by testing the field equation with $u\psi(x/R)^2$. The second follows first for compact interior $v_R$ by the product rule or polarization, then by the weighted approximation of (C4). The absolute value of its second integral including the factor two is bounded by

$$
 2\|\nabla\psi\|_\infty
 \left(\int_D w_R P_R^2\right)^{1/2}
 \left(\int_D w_R |g_R|^2\right)^{1/2}=o(1).
$$

This uses a **fixed** test gradient. The product of two varying weakly bounded gradients need not be small on sets of small measure. We leave that product inside the nonnegative form $Q_u(v_R-z_R)$. Thus (S5)–(S6) give

$$
 \liminf R^2Q_u(v_R)\ge
 2\int_D\nabla F\cdot\nabla\psi-\int_D|\nabla\psi|^2 .
$$

These tests are dense in $V$. Indeed extend a member by zero across the arc inside $W$ and compress its support by replacing $F(y)$ by $F((1+\epsilon)y)$. Dilation is strongly continuous in $L^2$ for the function and its weak gradient, by approximation in $L^2(W)$, so this converges in $H^1(D)$. Extend from the Lipschitz sector to the plane, mollify, and multiply by a smooth radial cutoff equal to one on the compressed support and zero near the arc. For each fixed compression this approximates the compressed function in $H^1$. These tests need not vanish on the rays. Taking the supremum gives

$$
 \liminf R^2 Q_u(v_R)\ge \int_D|\nabla F|^2 . \tag{S7}
$$

## 4. Min–max and modes

For each fixed finite-dimensional space of the smooth tests just used, the phase map $\psi\mapsto z_R$ has mass matrix tending to the ordinary scalar mass matrix and rescaled form matrix tending to the scalar Dirichlet integral matrix, by (S1), (S6). Approximate the first $k$ scalar eigenfunctions in $V$ by these tests. The real min–max principle gives $\limsup R^2\lambda_k\le\mu_k$.

On a subsequence realizing the lower limit take $k$ real-orthonormal Hessian eigenvectors for the first $k$ eigenvalues. Apply (S2)–(S5) simultaneously. The limiting scalar functions are orthonormal by (S2), (S5) and polarization of mass. For each fixed real linear combination (S7) bounds its limiting scalar energy by the lower limit of $R^2\lambda_k$ times its squared norm. The scalar min–max principle now gives the opposite inequality. All estimates hold along arbitrary sequences of the indicated drives, which proves uniform convergence. Testing the eigenvalue equation against $z_R$ in (S6) shows that each limiting function is a scalar eigenfunction for its limiting eigenvalue.

Finally the form on $V$ imposes the natural Neumann condition on the rays. Expanding in the complete cosine basis in angle gives orders $\alpha=n\pi/(2b)=2n/3$. The radial equation is Bessel's equation, with the singular solution (including the logarithm at order zero) excluded by finite energy. The outer zero gives $j_{\alpha,\ell}^2$. Equivalently the radial ground value is smallest because angular energy is nonnegative and the radial order-zero inequality holds on each ray. Its eigenfunction is proportional to $J_0(j_{0,1}r)$. Thus the first limiting scalar mode is unique up to sign after normalization. The decay of the lowest unscaled eigenvalue throughout this part of the branch does not locate loss of admissibility.
