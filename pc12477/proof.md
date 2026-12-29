# A sharp cubic obstruction on the zero-potential stratum of diagram 94

## Scope and attribution

For [Physics Commons PC-12477](https://openrsi.foundation/openrsi-physics/commons/p/PC-012477/) the answer with a physical real arc is **no**, by Tejasvi Singh Tomar, [arXiv:2612.44272v1](https://arxiv.org/pdf/2612.44272v1), Proposition 7.3. His Theorem 1.1 also suffices. See [the source audit](sources.md) for the precise implication and the limits of the verification here.

This note proves a local result for the complexified Newtonian equations. It uses no real configuration, no sign or reality of the total potential, no global curve and no pole hypothesis. It covers the first degenerate solution in Tomar's §7.3. It does **not** cover every complex end of diagram 94. Tomar introduced the two-cluster perturbation argument in §§5 and 7, and already gave the binary cubic used below. He used reality and positivity of the energy in the first solution to reduce to a real triangle. Our additions are a geometric test for this stratum, exclusion of the non-real triangle phases without the energy hypothesis, and the exact space of attainable errors. In the original force equations in balanced orientation, the best possible residual is of order four, with sharp constant (15). In the literal rotation gauge of the question, the optimal residual is of order $|p_{15}|^3$, as made precise in (18). All ingredients of this local result are proved below.

## 1. The chart and the result

Write $I=\{1,2,3\}$, $J=\{5,6\}$, $Q=I\cup\{4\}$ and $D=J\cup\{4\}$. All masses are fixed and positive. Use the signed functions $p_{ij}^2(z_i-z_j)(w_i-w_j)=1$ on any local choice of sheets. Put

$$
\Phi=\sum_{i<j}m_i m_jp_{ij}+\tfrac12\sum_i m_i z_i w_i .
$$

Twice the $w_i$ derivative is $m_i$ times the residual of the $z_i$ equation in the question, and the other derivative interchanges the colours. Use the following **exact** coordinates for $\tau\ne0$.

$$
\begin{array}{ll}
 z_i=\tau Y_i,\quad w_i=\tau^{-1}X_i+\tau H & (i\in I),\\
 z_4=\tau Y_4,\quad w_4=\tau H,\\
 z_l=\tau^{-1}X_l+\tau Y_4,\quad w_l=\tau Y_l &(l\in J).
\end{array}
\tag{1}
$$

Let $q=(X_I,Y_I,Y_4,X_J,Y_J,H)$, $F(\tau,q)=\Phi$ in this chart, and $G=d_q F$, the covector of scaled force residuals. Thus the scale of errors is specified by (1), with exact distance equations throughout. We use no complex conjugation in differentiation. A regular limiting point $q_0$ has all far coordinates $X$ nonzero and all within-cluster coordinate differences nonzero, taking the shared far coordinate to be zero in each cluster and its near coordinates to be $Y_4,H$. Write $P_{ij}$ for the limiting internal inverse distances.

**Why the chart applies.** A power of the local parameter acting by $(z,w)\mapsto(cz,c^{-1}w)$ balances the two minimum valuations. After a possible finite ramification take $\tau$ of positive order so both minima in $\tau$ units are $-1$. The original gauge need not persist under this temporary rotation. For a $w$-stroke, if $x,y$ are the orders of the $z,w$ differences, then $3x+y=2$ and $x,y\ge-1$. On $i4$ with $i\in I$ the circle pattern gives $y=-1$, hence $x=1$. On $ij$ within $I$, subtraction gives $x\ge1$, hence again $x=1,\ y=-1$. Exchange colours for $D$. The six cross pairs have $x=y=-1$. The $z$ equations at $I$ now give $z_i=O(\tau)$, since internal and cross terms are respectively $O(\tau)$ and $O(\tau^2)$. Subtraction gives the same bound for $z_4$, and the other colour gives it for $w_4,w_5,w_6$. This proves regularity. Every internal squared distance is a unit and each cross squared distance has order $-2$. In particular $P_{12}$ **in the seven-product notation of the question** has a pole of order four in these units, from pairs 35 and 36. Below $P_{ij}$ always means the internal signed inverse distance.

In cluster formulas we generally use $i,j\in I$ and $l\in J$. A sum subscripted by a set uses the index in its summand. Write $F_0=F(0,\cdot)$ and $V=F_\tau(0,\cdot)$, and define

$$
 E_Q=\sum_{\substack{i,j\in Q\\i<j}}m_i m_j P_{ij},\qquad
 M_2=\sum_{i\in I} m_i X_i^2 .
$$

**Local theorem.** At a regular limit suppose $dF_0(q_0)=0$, $V(q_0)=0$, $E_Q=0$, and at least one of the following holds.

1. $M_2=0$.
2. The three points $(X_i,Y_i)$ for $i\in I$ are on one complex affine line.
3. Two of the spoke cubes $P_{i4}^3$ agree.

Then the three wing masses agree. Measure masses in their common unit, scaling both position coordinates by its inverse cube root and inverse distances by its cube root. Normalize the two far vectors as in §2. Let $S_Q,S_D$ be the tangent vectors at $q_0$ to scaling the far coordinates by $c$ and the near coordinates by $c^{-1}$ in the indicated cluster alone. In these units the set of all finite limits
$$
 \lim_{\tau\to0}\tau^{-3}G(\tau,q),\qquad q\to q_0,
$$
is precisely the affine subspace
$$
 \boxed{\ \{\ell\in(\mathbb{C}^{12})^*\mid
 \ell(S_Q)=\ell(S_D)=-3B/2\}\ },\qquad B\ne0 ,
 \tag{2}
$$
with $B$ given by (10). Every member occurs on an analytic path. In particular the residual can be $O(\tau^3)$ but cannot be $o(\tau^3)$. No exact complex branch has such a limit. The error assertion is in the specified chart before imposing the rotation gauge, so the exclusion holds also with the gauge. The approximants always satisfy the distance equations on the chosen local sheets. Section 5 also realizes the optimal error under exact centering, with the explicit constant (13).

For the original acceleration equations see the quartic law in §6 and the exact gauge theorem in §7.

The hypotheses $dF_0=0$ and $V=0$ are automatic for an exact branch. Indeed the two cluster scalings by $c_Q,c_D$ obey, near the identity,
$$
 F(\tau,c\cdot q)=F\big(\tau/\sqrt{c_Q c_D},q\big).
 \tag{3}
$$
This follows from (1) or (6) below, with the square root near $1$. Differentiating in either scaling gives $G(S_j(q))=-\tau F_\tau/2$. Thus even $G=O(\tau^3)$ implies both hypotheses in the limit. Constant choices of scales are also allowed after choosing the corresponding cross sheets and rescaling $\tau$.

## 2. Identification of the limiting shape

At $\tau=0$, $F_0$ is the sum of the two internal potentials plus $\tfrac12\sum_{k\in I\cup J}m_kX_kY_k$. In $Q$ put $U_i=Y_i-Y_4$, $p_i=P_{i4}$, $b=m_4$ and
$$
 (L f)_i=b p_i^3 f_i+\sum_{j\in I\setminus\{i\}}m_j P_{ij}^3(f_i-f_j).
$$
The critical equations give
$$
 LX=X,\quad LU=U+Y_4\mathbf1,\quad
 \sum_I m_i p_i^3 X_i=0,\quad \sum_I m_i X_i=0,\quad
 E_Q=\sum_I m_i X_i U_i.
 \tag{4}
$$
The third identity comes from varying $Y_4$, the fourth by summing the far equations. The last follows by pairing $LX=X$ with $U$ in the mass bilinear form and using the distance equations. No fourth near force equation is assumed.

In case 2, $U=c\mathbf1+\kappa X$ with $\kappa\ne0$, whence $E_Q=0$ gives case 1. Conversely, in case 1 the orthogonal complement of $X$ for that bilinear form is spanned by $\mathbf1,X$, so $U=c\mathbf1+\kappa X$. If $c\ne0$, (4) forces all $p_i^3$ equal. In case 3 they are also all equal by the two sums in (4) and the nonzero remaining $m_i X_i$.

Suppose all $p_i^3$ are equal. The three numbers $X_iU_i=p_i^{-2}$ are common multiples of cube roots of unity. Their positive weighted sum is zero, forcing the three different roots and equal masses. In equal mass units write $Z=U-(\sum_I U_i/3)\mathbf1$. If $X,Z$ were independent, the wing Laplacian $L-bp_1^3\,\mathrm{Id}$ would act as the same scalar on the entire zero-sum plane by (4). It kills $\mathbf1$, so its off-diagonal entries agree. Thus all three $P_{ij}^3$ on the wings agree. Their squared distances $d_{ij}=(X_i-X_j)(U_i-U_j)$ sum to $3\sum X_i U_i=0$, and are common multiples of the three different cube roots. Hence $2\sum_{\rm cyc}d_{12}d_{23}-\sum_{\rm cyc}d_{12}^2=0$. This expression is the negative square of
$(X_1-X_3)(U_2-U_3)-(X_2-X_3)(U_1-U_3)$ by expansion. This contradicts independence. Thus case 2, and hence case 1, holds also in case 3.

It remains to treat the affine offset. If $c\ne0$ then we have equal masses, $\sum X_i=\sum X_i^2=0$, hence $X_i$ are a multiple of the three cube roots. In a normalization $X_i=u_i$ with $(u_1,u_2,u_3)=(1,\omega,\omega^2)$ and $\omega=e^{2\pi i/3}$, the vector $(X_iU_i)$ is a multiple of either $u$ or $u^2$ (componentwise powers). But $cu+\kappa u^2$ has both coefficients nonzero. Thus $c=0$ and (4) gives $Y_4=0$.

For completeness, when $c=0$ was obtained without assuming equal spokes, $p_i=\epsilon_i p/X_i$ with $\epsilon_i=\pm1$, $p^2\kappa=1$. Conjugating the third identity in (4) gives
$\sum m_i\epsilon_i X_i^2/|X_i|^4=0$. The three $X_i^2$ span the real plane. Otherwise the $X_i$ lie on two perpendicular real lines through zero. With three nonzero terms a positive barycentric sum of zero requires all on the same line, inconsistent with $M_2=0$. Comparing the two real relations on $X_i^2$ forces all signs and all moduli equal. The spoke cubes then agree once the following detail is observed. The weighted relations $\sum m_i X_i=\sum m_i X_i^2=0$ on a common circle make the three rows with entries $\sqrt{m_i}(X_i/|X_i|)^j$, $j=0,1,2$, orthogonal of equal norm. The columns are therefore orthogonal of equal norm too. Thus the masses agree and the $X_i$ form a rotated and scaled set of cube roots.

We now have, in normalized coordinates,
$$
 X_i=u_i,\quad Y_i=\kappa u_i,\quad Y_4=0,\quad
 m_i=1\ (i\in I),\quad X_5=1 .
 \tag{5}
$$
The cluster $D$ gives $m_5 X_5+m_6 X_6=0$ as in (4). We may exchange 5 and 6 before normalizing to arrange $r=m_6/m_5\le1$, hence $X_6=-1/r$. All normalizations preserve the condition of having an exact branch.

## 3. The two Hessians and the cubic

The cross terms of $F$ have the exact signed factors
$$
 p_{il}=\tau D_{il}
 \left(1-\tau^2\frac{Y_l-H}{X_i}\right)^{-1/2}
 \left(1-\tau^2\frac{Y_i-Y_4}{X_l}\right)^{-1/2},
 \qquad D_{il}^2=-1/(X_iX_l).
 \tag{6}
$$
All these functions are analytic near the chosen limit, with the parenthesized powers equal to 1 at $\tau=0$. The inertia gives a contribution $\tau^2 R$ besides its terms in $F_0$. Thus $F=F_0+\tau V+\tau^2R+\tau^3T+O(\tau^5)$, where
$$
\begin{aligned}
 V&=\sum_{i\in I,l\in J}m_lD_{il},\\
 2R&=H\sum_{i\in I}Y_i+Y_4\sum_{l\in J}m_lY_l+bY_4H,\\
 2T&=\sum_{i\in I,l\in J}m_lD_{il}
 \left((Y_l-H)/X_i+(Y_i-Y_4)/X_l\right).
\end{aligned}
\tag{7}
$$

Each column of $D_{il}$ at the limit consists of entries $\pm u_i d_l$, $d_l^2=-1/X_l$. A signed sum of the $u_i$ is zero or $\pm2 u_j$. Since $m_6d_6/(m_5d_5)=\pm i r^{3/2}$ cannot be a signed cube root of unity, $V=0$ forces each column sum to vanish. Absorb the column signs in $d_l$, so $D_{il}=u_i d_l$. Put
$$
 a=m_5,\qquad \Delta=a d_5+ar d_6\ne0,\qquad
 N=aY_5+arY_6+bH.
$$
Thus $dV=-(\Delta/2)\sum_{i\in I}dX_i$ at the limit. The vector $\xi$ shifting all four $Q$ near coordinates by $\Delta$ and changing nothing else satisfies $d^2F_0\,\xi=-dV$ by translation invariance of the internal potentials.

**Kernel on $Q$.** At (5) the three wing-edge cubes $P_{ij}^3$ are equal up to sign since $(u_i-u_j)^6=-27$. Their Laplacian divided by a common nonzero factor is real symmetric. It has $u$ as an eigenvector by (4) and the equal spoke cubes. Its eigenvalue is real, so $\bar u$ is another eigenvector with the same eigenvalue. Thus $L$ is the identity on the zero-sum plane. Write a variation of $X,Y,Y_4$ as $f,\kappa g,\kappa h_0$. In the linearized equations $\sum f_i=0$ by (4), and differentiating the spoke sum gives $\sum_i(f_i+3(g_i-h_0))=0$. Indeed for any internal pair the variation of $P_{ij}^3(X_i-X_j)$ is $-P_{ij}^3(f_i-f_j+3(g_i-g_j))/2$, using $f_4=0,g_4=h_0$. Interchange $f,g$ for the other row after dividing by $\kappa$. Both $f$ and $g-h_0\mathbf1$ are now zero-sum, so the rows give
$$
 f=-\tfrac12 f-\tfrac32(g-h_0\mathbf1),\qquad
 g=-\tfrac12(g-h_0\mathbf1)-\tfrac32 f .
$$
Consequently $h_0=0$, $g=-f$, with $f$ arbitrary of sum zero. Besides $S_Q$ we have exactly the vector $v$ with $f_i=u_i^2$, $g_i=-u_i^2$.

**Kernel on $D$.** In the slice $X_5=1$, use $Y_l-H$ in place of $Y_l$. Then $H$ is a multiplier for $(a+arX_6)/2$, which fixes $X_6=-1/r$. Denote
$$
 \zeta=P_{46}/P_{45},\quad \alpha=P_{45}/P_{56},\quad
 p=\alpha^3,\quad L_5=P_{45}^{-2},\quad d=1+r\zeta,\quad K=a(1+r)+bp .
$$
The two remaining stationary equations, after division by the nonzero mass and far factors, are
$1=bP_{4l}^3+a(1+r)P_{56}^3$ for $l=5,6$. Using the distances gives
$$
 \zeta^3=1,\quad Y_5-H=L_5,\quad Y_6-H=-r\zeta L_5,\quad
 \alpha^2=(1+r)d/r,\quad P_{56}^3 K=1 .
 \tag{8}
$$
Here $d,K\ne0$. At the linearized level the equality of the two spoke cubes forces both near differences to vary by a common fractional change. This changes all three inverse cubes by $-3/2$ times that fraction, which must vanish by the stationary equation with left side 1. The $X_6$ row then fixes the variation of $H$ to zero. This proves nonsingularity on the slice and leaves only $S_D$ in the full kernel. The near equations also give
$$
 \frac{K}{L_5}(Y_5,Y_6,H)=
 \big(bp+ar d,\ -bp r\zeta-a d,\ -a(1-r^2\zeta)\big),\qquad
 \frac{K N}{L_5}=ab(p-1)(1-r^2\zeta).
 \tag{9}
$$

**Elimination.** Use the affine slice $\sum_i u_i^2 X_i=3$ on $I$ and $X_5=1$. Both $v,\xi$ are tangent to it. Its Hessian kernel is precisely $\mathbb{C}v$ by the two calculations above and transversality to the scaling kernel. Choose a complement $W$ to $\mathbb{C}v$ in the slice tangent space containing $\xi$. Its restricted Hessian is nonsingular. Write $q=q_0+sv+y$, $y\in W$. By the analytic implicit function theorem the equations $G|_W=0$ have a unique small solution $y=y_*(\tau,s)=\tau\xi+O((|\tau|+|s|)^2)$. Write $g(\tau,s)$ for $F$ at this solution.

The Taylor terms through degree three may be computed at $y=\tau\xi$. Indeed the omitted displacement has degree at least two and the transverse derivative there is already of degree at least two. Along $sv+\tau\xi$ the internal potential on $Q$ is even in $s$, because each product of differences has opposing fractional changes in its factors. Its inertia has no mixed $s\tau$ term since $\sum u_i^2=0$, and its pure $s^2$ term cancels that of the potential by the kernel condition. The uniform shift adds nothing to $F_0$ since $\sum X_i=0$. In $V$ the expansion of $(1+s u_i)^{-1/2}$ gives the quadratic coefficient $9\Delta/8$. In (7), $2R=\tau\Delta(3H+N)$ on this path and $2T(q_0)=3\sum_l m_l d_l(Y_l-H)$. Thus
$$
 g(\tau,s)=g(0,0)+A\tau s^2+B\tau^3+O((|\tau|+|s|)^4),\qquad
 A=\tfrac98\Delta,\qquad B=\tfrac12\sum_{l\in J}m_l d_l(3Y_l+N).
 \tag{10}
$$
This recovers the first cubic of Tomar §7.3 in shifted coordinates.

## 4. Nonvanishing without a real-energy test

We prove $B\ne0$ even when the triangle is non-real. If $\zeta=1$, the three entries in (9) divided by $L_5$ are real, as $p$ is real. Since $d_6/d_5$ is purely imaginary, vanishing would force $3Y_5+N=3Y_6+N=0$, contradicting the nonzero distance.

By conjugation it suffices now to consider $\zeta=\omega$. Write $h=i\sigma\sqrt r$ with $\sigma=\pm1$ chosen so $t=rh=m_6d_6/(m_5d_5)$. If $B=0$, (9) gives
$$
 \frac{3p}{a}(1-tr\omega)+\frac3b(r-t)d
       +(p-1)(1-r^2\omega)(1+t)=0 .
 \tag{11}
$$
Let $w=\sqrt d$ with positive real part and $k=((1+r)/r)^{3/2}$, so $p/d=\epsilon k w$ for $\epsilon=\pm1$. Multiply (11) by $r/((r-t)d)$ and take imaginary parts. Using $(1+t)/(1-h)=1-r+h$ we obtain
$$
 \frac{3\epsilon k}{a(1+r)}\,U_*+\epsilon k V_*-W_*=0,
 \tag{12}
$$
where
$$
\begin{aligned}
 U_* &=\Im\{w(1+h)(1-r^2h\omega)\},\\
 V_* &=\Im\{w(1-r^2\omega)(1-r+h)\},\\
 W_* &=\Im\{(1-r^2\omega)(1-r+h)/d\}.
\end{aligned}
$$

Here $\sigma U_*>0$, $\sigma V_*>0$ and $k|V_*|>|W_*|$. To verify these inequalities put $D_0=|d|=\sqrt{1-r+r^2}$ and $\theta=\arg w$. Since $D_0\ge (1+r)/2$,
$$
 0<\tan\theta=\frac{\sqrt3 r/2}{D_0+1-r/2}
 \le r/\sqrt3<\sqrt r .
$$
Thus $0<\theta\le\pi/6$. The factor $1+h$ has argument $\sigma\arctan\sqrt r$. The last factor in $U_*$ has real part $1+\sigma\sqrt3 r^{5/2}/2$ and imaginary part $\sigma r^{5/2}/2$, so its argument has sign $\sigma$ and magnitude at most $\arctan(1/(2-\sqrt3))=5\pi/12$. The argument sum has sign $\sigma$ and absolute value at most $\pi/6+\pi/4+5\pi/12<\pi$. This proves the assertion about $U_*$.

Write $\phi=\arg(w(1-r^2\omega))$. Then $0\le\phi\le\theta$. In fact the second factor has argument in $[-\pi/6,0]$, and writing $w=u+iv_0$ gives
$$
 \Im\{w(1-r^2\omega)\}=v_0 D_0(D_0-r)\ge0
$$
by $1-r^2\omega=1+r-rw^2$. Therefore
$$
 \frac{\sigma V_*}{|w|\,|1-r^2\omega|\sqrt r}
 \ \ge\ \cos\phi-\frac{1-r}{\sqrt r}\sin\phi
 \ \ge\ \frac{\sqrt3}{2}-\frac{(1-r)\sqrt r}{\sqrt3}
 \ \ge\ \frac{\sqrt3}{2}-\frac29>\frac12 .
$$
The maximum of $(1-r)\sqrt r$ is $2/(3\sqrt3)$. Finally $|1-r+h|=D_0$, $|w|>1/\sqrt2$ and $k\sqrt r\ge2\sqrt2$ by $(1+r)^3\ge8r^{3/2}\ge8r^2$. Hence $k|V_*|>|1-r^2\omega|\ge|W_*|$. The first two terms in (12) have the same strict sign, and the third cannot cancel even the second. This contradiction works for both roots $\alpha$ and both cross signs, including $r=1$.

## 5. Sharpness and every limiting error

Suppose $G=O(\tau^3)$ along any sequence approaching the chosen limit. Move to the slice using (3). The necessary scalings tend to 1, and $\tau$ is multiplied by their product's square root. The covector transforms by the inverse transpose of the linear coordinate change, holding the scale factors fixed at each point. Hence every limit of $G/\tau^3$ is unchanged. On the slice, invertibility in $W$ gives $y=y_*+O(\tau^3)$ uniformly near zero. By (3), $F_\tau=O(\tau^2)$, and $G(v)=O(\tau^3)$. On replacing $y$ by $y_*$ these give $g_\tau=O(\tau^2)$ and $g_s=O(\tau^3)$, since the eliminated derivatives vanish there.

Equation (10) first gives $s=O(\tau)$ from $g_\tau$, by absorbing the cubic remainder in a bound for $|s|^2$. It next gives $s=O(\tau^2)$ from $g_s=2A\tau s+O((|\tau|+|s|)^3)$. Consequently $F_\tau=3B\tau^2+O(\tau^3)$. Applying (3) proves both constraints of (2), including for paths with fractional powers or no parametrization at all.

Conversely fix any covector $\ell$ satisfying (2). Put $s=\lambda\tau^2$ and solve $G|_W=\tau^3\ell|_W$ analytically for $y$ by the same implicit function theorem. The change from $y_*$ is $O(\tau^3)$. It affects $G(v)$ only by $O(\tau^4)$ since $d^2F_0(v,W)=0$. If $L_0$ is the coefficient of $\tau^3$ in $g_s(\tau,0)$, then
$$
 G(v)=(2A\lambda+L_0)\tau^3+O(\tau^4).
$$
Choose $\lambda=(\ell(v)-L_0)/(2A)$. We also have $F_\tau=3B\tau^2+O(\tau^3)$ by (10) and the displacement estimate. Thus (3) gives the prescribed limiting values in the two orbit directions. Together with $W$ and $v$ these moving orbit vectors form a basis near zero, proving $G/\tau^3\to\ell$. This proves (2).

### Exact centering and the optimal constant

Let $T_Q$ shift $Y_1,Y_2,Y_3,Y_4$ by 1 and $T_D$ shift $Y_5,Y_6,H$ by 1 (infinitesimally). Both are in the slice tangent space and their span is disjoint from $\mathbb{C}v$. We may choose $W$ to contain both. In (1) they translate all $z$ or all $w$ by $\tau$, so
$$
 2G(T_Q)=\tau\sum_j m_j w_j,\qquad
 2G(T_D)=\tau\sum_j m_j z_j .
$$
If both moments are required to vanish **exactly**, the set in (2) acquires precisely the two extra conditions $\ell(T_Q)=\ell(T_D)=0$. Necessity follows by passing to the limit and sufficiency follows because the construction imposes the two translation equations exactly.

Equip the displayed chart coordinates with the standard Euclidean norm and the covectors with the dual norm. For $j=Q,D$ let $s_j$ be the orthogonal projection of $S_j$ off the complex line of $T_j$. These vectors are nonzero (look at the far entries) and mutually orthogonal (disjoint clusters). The best centered asymptotic constant is therefore
$$
 \liminf_{\substack{\tau\to0,\ q\to q_0\\ \text{both moments zero}}}
 \frac{\|G(\tau,q)\|}{|\tau|^3}
 =\frac{3|B|}{2}\sqrt{\|s_Q\|^{-2}+\|s_D\|^{-2}}>0 .
 \tag{13}
$$
Indeed a sequence with bounded quotient has a subsequence with a limiting covector. Its prescribed values on the orthogonal directions give this lower bound. Equality follows by taking the covector with these values and zero on their orthogonal complement, then using the centered construction. For unrestricted moments the same formula holds with $S_j$ in place of $s_j$. The norm is used only to quantify the error, never in the complex equations.

## 6. Optimal residual in the original Newtonian equations

We can remove the coordinate weights in $G$. Write
$$
 R^z_j=z_j-\sum_{k\ne j}m_k p_{jk}^3(z_j-z_k)
$$
and define $R^w$ by exchanging colours. In this section $\mathcal R=(R^z,R^w)$ is evaluated in (1), in the orientation where the two minimum orders are balanced. This distinction matters because a complex rotation need not preserve a Euclidean norm.

**Quartic law.** Under the hypotheses of the local theorem, the finite limits $f=(f^z,f^w)$ of $\mathcal R/\tau^4$ are exactly the vectors satisfying
$$
 \sum_{i\in I}m_iX_i f_i^z=-3B,\qquad
 \sum_{l\in J}m_lX_l f_l^w=-3B ,
 \tag{14}
$$
where $X$ denotes the limit. For exactly centered approximants impose in addition $\sum_j m_j f_j^z=\sum_j m_j f_j^w=0$. Every such limit is realized along a path analytic in the chart. With $\|\mathcal R\|_m^2=\sum_j m_j(|R_j^z|^2+|R_j^w|^2)$ the sharp result, both centered and unrestricted, is
$$
 \boxed{
 \liminf_{\tau\to0,\ q\to q_0}\frac{\|\mathcal R\|_m}{|\tau|^4}
 =3|B|\sqrt{\frac{1}{\sum_I m_i |X_i|^2}
                   +\frac{1}{\sum_J m_l |X_l|^2}}
 =3|B|\sqrt{\frac13+\frac{r}{a(1+r)}}\ } .
 \tag{15}
$$

**Proof.** The chain rule in (1) gives
$$
\begin{array}{ll}
 2G_{X_i}=m_iR_i^z/\tau,& 2G_{Y_i}=\tau m_i R_i^w,\\
 2G_{X_l}=m_lR_l^w/\tau,& 2G_{Y_l}=\tau m_l R_l^z,\\
 2G_{Y_4}=\tau(bR_4^w+\sum_J m_l R_l^w),&
 2G_H=\tau(bR_4^z+\sum_I m_i R_i^z).
\end{array}
\tag{16}
$$
Call this linear map from residuals to covectors $D_\tau$. If $\mathcal R/\tau^4\to f$, then $G/\tau^3$ has a limit supported on far entries. Equation (2) implies (14). The center conditions follow by summing the original equations.

To prove sufficiency we need exact control of the smaller entries in (16). Fix $f$ satisfying (14), let $b_\tau=D_\tau(\tau^4 f)$ and prescribe $G=b_\tau$ **on the slice tangent space**. As before put $s=\lambda\tau^2$ and first solve on $W$. The solution is analytic in $(\tau,\lambda)$ locally at every finite $\lambda$, with $y-y_*=O(\tau^3)$. The remaining equation on $v$ is
$$
 \tau^{-3}(G-b_\tau)(v)=2A\lambda+L_0-\lim_{\tau\to0}\tau^{-3}b_\tau(v)+O(\tau).
$$
The quotient is analytic at $\tau=0$ by the expansion in §5. Its derivative in $\lambda$ there is $2A\ne0$, so it vanishes for an analytic $\lambda(\tau)$ by the implicit function theorem.

Every near-coordinate vector is tangent to the slice, hence all near entries agree exactly. Since $F_\tau=3B\tau^2+O(\tau^3)$ as in §5, (3) and (14) give $(G-b_\tau)(S_j(q))=O(\tau^4)$ for the two moving orbit vectors. Together with the slice these form a uniformly invertible basis. Thus all far entries agree to $O(\tau^4)$. Inverting (16) first in the far rows, then in the near rows, gives $\mathcal R=\tau^4 f+O(\tau^5)$. In the centered case both translation vectors belong to the slice and $b_\tau$ annihilates them, so the two moments vanish exactly.

Cauchy–Schwarz in the two disjoint sums in (14) gives (15) as a lower bound by the subsequence argument of §5. For equality take
$$
 f_i^z=\frac{-3B\overline{X_i}}{\sum_I m_k|X_k|^2},\qquad
 f_l^w=\frac{-3B\overline{X_l}}{\sum_J m_k|X_k|^2},
$$
with all other entries zero. Both moments vanish because the far vectors are centered. This proves the quartic law.

## 7. Sharp residual in the gauge of PC-12477

Take the labelling of the question, so that 1 and 2 are both in $I$. Put
$$
 C(q)^2=(X_1-X_2)/(Y_1-Y_2),\qquad C=C(q_0),\qquad C^2=1/\kappa.
$$
Here $z^g_{12}$ and $w^g_{12}$ denote coordinate differences. Use either local root. The transformation $z^g=C(q)z/\tau$, $w^g=\tau w/C(q)$ imposes $z^g_{12}=w^g_{12}$ exactly, preserves all distances and acts on $(R^z,R^w)$ by the same factors. Denote the resulting twelve acceleration residuals by $\mathcal R^g$.

**Gauge theorem.** The finite limits $f=\lim\mathcal R^g/\tau^3$ are exactly the vectors satisfying
$$
 \sum_{i\in I}m_i X_i(f_i^z-f_i^w)=-3BC,\qquad
 \sum_{l\in J}m_l X_l f_l^w=0 .
 \tag{17}
$$
As before, exact centering adds just the two zero-moment conditions on $f$. The sharp constant in this gauge is
$$
 \boxed{
 \liminf_{\tau\to0,\ q\to q_0}\frac{\|\mathcal R^g\|_m}{|p_{15}|^3}
 =\frac{3|BC|}{\sqrt6}>0\ } ,
 \tag{18}
$$
also with exact centering. In these units $|p_{15}|/|\tau|\to1$ by (5) and (6). Thus the denominator in (18) is given by one of the question's signed distance variables without a choice of local parameter.

**Proof of necessity.** A bounded quotient now gives only $R^z=O(\tau^4)$ and $R^w=O(\tau^2)$ in (1). Thus $G$ on the seven $Q$ coordinates is $O(\tau^3)$ by (16), but $G_{X_l}$ for $l\in J$ need only be $O(\tau)$. We supply the missing uniform estimate.

Regard the five coordinates of $D$ as passive parameters $\beta$ near their limiting values $\beta_0$. Slice **only** the $Q$ scaling by $\sum_I u_i^2 X_i=3$, using (3) as in §5. This near-identity adjustment preserves the orders of the $Q$ derivatives and multiplies $F_\tau$ by a factor tending to 1. For each nearby $\beta$ eliminate a fixed complement $W_Q$ to $v$ in the six-dimensional $Q$ slice, chosen to contain the common $Q$ shift. The $Q$ Hessian is independent of $\beta$ at $\tau=0$. Equation (10) holds uniformly with constant term $F_0(q_{Q,0},\beta)$ and $A(\beta),B(\beta)$ obtained by using the current triangle data. Indeed $D_{il}=u_i d_l(\beta)$ at the fixed $Q$ base, $\xi(\beta)$ is still the common shift, and the calculation of (10) uses no triangle stationarity. Both coefficients stay nonzero near $\beta_0$. The shift belongs to $W_Q$ for every $\beta$, and the higher transverse corrections start at degree two uniformly by analyticity.

The identity $G(S_Q(q))=-\tau F_\tau/2$ still gives $F_\tau=O(\tau^2)$. The $W_Q$ displacement from the conditional critical point is $O(\tau^3)$. Applying the estimates of §5 with $\beta$ held fixed at each point gives $s=O(\tau^2)$ and
$$
 F_\tau=3B(\beta)\tau^2+O(\tau^3)=3B\tau^2+o(\tau^2).
 \tag{19}
$$
Undoing the slice preserves the last asymptotic. Now divide the $Q$ identity by $\tau^3$ and the $D$ identity by $\tau$. Substituting (16) and using $Y_4=0$ and $C Y_i=X_i/C$ at the limit gives (17).

**Realization.** For a target $f$ satisfying (17) set $b_\tau=D_\tau(\tau^4 f^z/C,C\tau^2 f^w)$, using the constant $C$. The $Q$ entries are $O(\tau^3)$ and the $D$ entries are $O(\tau)$. On the full slice take the complement $W=W_Q\oplus W_D$ where $W_D$ is the triangle slice tangent space. Solve $G|_W=b_\tau|_W$ analytically for $y$ with $s=\lambda\tau^2$ as in §6. The triangle data are now $\beta=\beta_0+O(\tau)$. Conditional on those data, the $Q$ displacement differs from its $W_Q$ critical solution by $O(\tau^3)$. Its effect on $G(v)$ is $O(\tau^4)$, since the $Q$ Hessian at $\tau=s=0$ kills $v$ for every $\beta$. Hence
$$
 \tau^{-3}(G-b_\tau)(v)
 =2A\lambda+L_Q-\lim_{\tau\to0}\tau^{-3}b_\tau(v)+O(\tau)
$$
where $L_Q$ is the coefficient of $\tau^3$ in the conditional reduced $s$ derivative at $s=0,\ \beta=\beta_0$. This expansion is analytic locally for each finite $\lambda$. As $A\ne0$, choose analytic $\lambda(\tau)$ to make the expression zero. This gives exact equality on all slice directions. The conditional expansion also gives (19) directly at this $s$.

The covector $G-b_\tau$ vanishes on every near direction. On the far directions in each cluster it is a multiple of the differential of its slice condition. Its values on the two orbit vectors are $o(\tau^3)$ for $Q$ and $o(\tau)$ for $D$, by (19) and (17). The slice differentials on their respective orbit vectors are 3 and 1. Inverting (16) therefore gives errors $o(\tau^4)$ in $R^z$ and $o(\tau^2)$ in $R^w$ relative to the chosen targets, including body 4 by the last two rows. Applying the actual gauge factor with $C(q)\to C$ proves the desired limit. Both translation directions were imposed exactly, so zero target moments again suffice for exact centering.

Finally the first functional in (17) has dual norm $\sqrt6$ in the stated mass units. Its minimum-norm solution has $f_i^z=-3BC\,\overline{X_i}/6$, $f_i^w=-f_i^z$ on $I$, and all other entries zero. This also satisfies the second constraint and both center conditions. The compactness argument of §5 proves (18).

## 8. A non-real test point

Take all six masses equal to 1, $\zeta=\omega$, $\alpha^2=2(1+\omega)$ and either square root. Choose $P_{56}$ by (8) and set $P_{45}=\alpha P_{56}$, $P_{46}=\omega P_{45}$. Equation (9) supplies the near coordinates. Here $p^2=-8$ and the triangle potential has cube $(2+p)^2/8$, which is non-real.

For $Q$, take $u$ as in (5), $p_0^3=(1+3/(1-\omega)^3)^{-1}$ and $\kappa=p_0^{-2}$. Set $P_{i4}=p_0/u_i$ and $P_{ij}=p_0/(u_i-u_j)$ for the cyclic ordered pairs $12,23,31$, extending symmetrically. Each distance equation is immediate and $L$ in (4) acts as the identity on the zero-sum plane. Thus (4) and the full critical equations hold with $E_Q=M_2=0$. Choose $D_{il}=u_i d_l$ as above. This gives $V=0$ and satisfies the theorem's hypotheses. These data solve the leading equations and admit the analytic approximants constructed above. Even on this sheet, which a real-energy test would discard at once, the scaled gradient has optimal order three and the balanced Newtonian residual has optimal order four.
