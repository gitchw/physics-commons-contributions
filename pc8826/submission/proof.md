# Corrected physical-time stable-strip bound

## Statement

For the unit-speed cardioid
\[
 \gamma(\phi)=(1+\cos\phi)(\cos\phi,\sin\phi),\quad -\pi<\phi<\pi,
\]
use normalized boundary arclength \(s\in[-1,1]\), with \(s=0\) at
\(\phi=0\), and \(p=\sin\theta\). Let \(T\) be the collision map and let
\[
 H_{s_0}=\{|s-s_0|\le 0.1,\ |p|\le0.2\}
\]
with the boundary coordinate understood modulo the perimeter. Let
\(P_{s_0,\rho}(t)\) be the mass surviving to physical time \(t\) from a smooth
strictly positive collision density \(\rho\).

For every \(s_0\in(-0.4,0.4)\),
\[
 \limsup_{t\to\infty}-t^{-1}\log P_{s_0,\rho}(t)
 \le \frac{\log4}{3\sqrt3}
 =0.266792474189543\ldots .
 \tag{1}
\]
If the PC-8826 escape-rate limit exists, it obeys the same bound.

The previous public version stated \(2\log4/(3\sqrt3)\). That value was a
factor-of-two bookkeeping error, not a deliberate relaxation. The multiplier
4 is the unstable multiplier of the two-flight return \(F=T^2\), and the
corresponding return time is two one-flight lengths.

## Exact period-2 geometry and the normalized derivative

The boundary arclength satisfies
\[
 \frac{d\ell}{d\phi}
 =\sqrt{(1+\cos\phi)^2+\sin^2\phi}
 =2\cos(\phi/2),\qquad
 s=\frac{\ell}{4}=\sin(\phi/2).
\]
At \(\phi_\pm=\pm\pi/3\),
\[
 q_\pm=\left(\frac34,\ \pm\frac{3\sqrt3}{4}\right),\qquad
 s_\pm=\pm\frac12 .
\]
The segment \(q_+q_-\) is vertical and has one-flight length
\[
 L=\frac{3\sqrt3}{2}.
\]
The tangent is horizontal at both endpoints, so the segment is normal to the
boundary and specular reflection gives the period-2 orbit
\(z_\pm=(\pm1/2,0)\).

Let \(r=4s\) be physical boundary arclength and
\(\mathcal L(r,r')=|\gamma(r)-\gamma(r')|\). At this perpendicular chord, the
generating-function convention \(p=-\partial_r\mathcal L\),
\(p'=\partial_{r'}\mathcal L\) gives
\[
 \mathcal L_{12}=\frac1L,\qquad
 \mathcal L_{11}=\mathcal L_{22}=\frac1L-\kappa,
 \qquad \kappa=\frac{\sqrt3}{2}.
\]
The curvature value follows from
\[
 \kappa(\phi)=
 \frac{r^2+2(r')^2-r r''}{(r^2+(r')^2)^{3/2}}
\]
at \(\phi=\pm\pi/3\).

Solving the two differential generating equations gives the derivative in
physical arclength coordinates
\[
 \widetilde A=
 \begin{pmatrix}
 -\mathcal L_{11}/\mathcal L_{12} & -1/\mathcal L_{12}\\
 \mathcal L_{12}-\mathcal L_{22}\mathcal L_{11}/\mathcal L_{12}
 &-\mathcal L_{22}/\mathcal L_{12}
 \end{pmatrix}
 =
 \begin{pmatrix}
 5/4&-3\sqrt3/2\\
 -\sqrt3/8&5/4
 \end{pmatrix}.
\]
The coordinate conversion is essential. Since \(r=4s\),
\[
 A=\operatorname{diag}(1/4,1)\,\widetilde A\,\operatorname{diag}(4,1)
 =
 \begin{pmatrix}
 5/4&-3\sqrt3/8\\
 -\sqrt3/2&5/4
 \end{pmatrix}.
 \tag{2}
\]
Thus the non-diagonal factors in normalized arclength and in \(p\) are fixed
explicitly, rather than inferred from a numerical finite difference.

Squaring (2) gives the two-flight return derivative
\[
 DF(z_+)=A^2=
 \begin{pmatrix}
 17/8&-15\sqrt3/16\\
 -5\sqrt3/4&17/8
 \end{pmatrix},
 \qquad F=T^2.
\]
Its determinant is one and its characteristic polynomial is
\[
 \lambda^2-\frac{17}{4}\lambda+1
 =(\lambda-4)(\lambda-\tfrac14).
 \tag{3}
\]
The return multiplier 4 therefore belongs to two flights.

## A nonlinear stable strip with an explicit lower bound

The orbit is away from the cusp and grazing set, so \(F\) is \(C^2\) near
\(z_+\). By the local stable-manifold theorem, choose \(C^2\) coordinates
\((u,v)\) on a box \(B=[-a,a]\times[-b,b]\), with the local stable and
unstable manifolds as the coordinate axes. In these coordinates
\[
 u_1=u\bigl(\tfrac14+\alpha(u,v)\bigr),\qquad
 v_1=v\bigl(4+\beta(u,v)\bigr),
 \tag{4}
\]
where \(\alpha(0,0)=\beta(0,0)=0\). Shrink \(a,b\) so that
\[
 |\alpha(u,v)|+|\beta(u,v)|
 \le C(|u|+|v|)\quad\text{on }B,
 \qquad
 \tfrac14+|\alpha|\le q<1.
 \tag{5}
\]

There are constants \(a_0\in(0,a]\), \(b_0\in(0,b]\), and \(K\ge1\),
independent of \(m\), such that
\[
 |u_0|\le a_0,\qquad |v_0|\le b_0K^{-1}4^{-m}
 \tag{6}
\]
implies \(F^j(u_0,v_0)\in B\) for \(0\le j\le m\). Here is the
nonlinear estimate. Bootstrap (4)-(5) gives
\[
 |u_j|\le q^j a_0,\qquad
 |v_j|\le |v_0|\,4^j
 \prod_{i<j}\left(1+\frac{|\beta(u_i,v_i)|}{4}\right).
\]
Choose \(a_0,b_0\) small enough that the bootstrap sum
\(\sum_{i\ge0}(|u_i|+|v_i|)\) is bounded by a fixed \(S\). Then
the product is at most \(K=\exp(CS/4)\), uniformly in \(m\). Formula (6)
therefore keeps \(v_j\le b_0\), while \(u_j\le a_0\), closing the bootstrap.

Let \(J_->0\) be the minimum absolute Jacobian of the coordinate chart on
the smaller box. The set in (6) has Lebesgue mass at least
\[
 \operatorname{Leb}(E_m)
 \ge 4a_0b_0J_-K^{-1}\,4^{-m}
 =:C_{\rm strip}\,4^{-m}.
 \tag{7}
\]
This is a genuine nonlinear strip bound with a constant independent of
\(m\), rather than a linearized interval with an unquantified asymptotic.

## Hole avoidance and physical time

For \(|s_0|<0.4\), both \(s=\pm1/2\) have positive distance from the
s-projection of \(H_{s_0}\). Shrink the box so that \(U\) around \(z_+\) and
\(T(U)\) around \(z_-\) are disjoint from \(H_{s_0}\). The p-radius can also be
chosen below \(0.2\). Every point of \(E_m\) therefore survives the first
\(2m\) collisions.

Let \(\tau(x)\) be the one-flight roof and
\[
 \tau_2(x)=\tau(x)+\tau(Tx).
\]
It is continuous on \(U\), and
\[
 \tau_2(z_+)=2L=3\sqrt3.
\]
For any \(\delta>0\), shrink \(U\) so that
\[
 |\tau_2(x)-3\sqrt3|<\delta\qquad(x\in U).
 \tag{8}
\]
A smooth strictly positive density has a positive minimum \(\rho_*>0\) on
the compact closure of \(U\). Combining (7) and (8),
\[
 P_{s_0,\rho}\bigl(m(3\sqrt3-\delta)\bigr)
 \ge \rho_* C_{\rm strip}\,4^{-m}.
 \tag{9}
\]
For \(t>0\), take
\(m=\lceil t/(3\sqrt3-\delta)\rceil\). Then (9) implies
\[
 \limsup_{t\to\infty}-\frac1t\log P_{s_0,\rho}(t)
 \le \frac{\log4}{3\sqrt3-\delta}.
\]
Letting \(\delta\downarrow0\) proves (1).

## Scope and correction record

The result is only a limsup upper bound on the original interval
\((-0.4,0.4)\). It does not assert existence, sharpness, a lower bound, or
continuity of \(s_0\mapsto\kappa(s_0)\). The correction addresses the
factor-of-two time conversion identified in the review comment. No additional
reviewer extensions are used.
