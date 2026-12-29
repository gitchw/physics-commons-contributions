# Physical-time stable-strip bound

## Statement

For the unit-speed cardioid
\[
 \gamma(\phi)=(1+\cos\phi)(\cos\phi,\sin\phi),\quad -\pi<\phi<\pi,
\]
use the normalized boundary coordinate \(s\in[-1,1]\), with \(s=0\) at
\(\phi=0\), and \(p=\sin\theta\). Let \(T\) be the collision map and let
\(H_{s_0}=\{|s-s_0|\le 0.1,\ |p|\le0.2\}\), with the boundary coordinate
understood modulo the perimeter. Let \(P_{s_0,\rho}(t)\) be the mass surviving
to physical time \(t\) from a smooth strictly positive collision density
\(\rho\).

For every \(s_0\in(-0.4,0.4)\),
\[
 \limsup_{t\to\infty}-t^{-1}\log P_{s_0,\rho}(t)
 \le \frac{2\log4}{3\sqrt3}.
 \tag{1}
\]
Thus the PC-8826 limit, whenever it exists, obeys the same upper bound.

## Geometry of the period-2 orbit

The boundary arclength satisfies
\[
 \frac{d\ell}{d\phi}
 =\sqrt{(1+\cos\phi)^2+\sin^2\phi}
 =2\cos(\phi/2),
 \qquad
 s=\frac{\ell}{4}=\sin(\phi/2).
\]
At \(\phi_\pm=\pm\pi/3\),
\[
 q_\pm=\left(\frac34,\ \pm\frac{3\sqrt3}{4}\right),\qquad
 s_\pm=\pm\frac12.
\]
The segment \(q_+q_-\) is vertical and has length
\[
 L=|q_+-q_-|=\frac{3\sqrt3}{2}.
\]
The tangent is horizontal at both endpoints, so the segment is normal to the
boundary and specular reflection sends \(q_+\) to \(q_-\) and back. Its
collision coordinates are therefore \(z_\pm=(\pm1/2,0)\).

The curvature formula for a polar curve gives
\[
 \kappa(\phi)
 =\frac{r^2+2(r')^2-r r''}{(r^2+(r')^2)^{3/2}},
 \quad r=1+\cos\phi.
\]
At \(\phi=\pm\pi/3\), this is \(\sqrt3/2\). Direct differentiation of the
chord and reflection equations in the \((s,p)\) coordinates gives the
one-leg derivative at the orbit
\[
 A=
 \begin{pmatrix}
 5/4&-3\sqrt3/8\\
 -\sqrt3/2&5/4
 \end{pmatrix}.
\]
This is the usual billiard linearization with flight length \(L\), normal
component \(1\), and curvature \(\sqrt3/2\). Hence
\[
 DT^2(z_+)=A^2=
 \begin{pmatrix}
 17/8&-15\sqrt3/16\\
 -5\sqrt3/4&17/8
 \end{pmatrix},
\]
whose characteristic polynomial is
\[
 \lambda^2-\frac{17}{4}\lambda+1
 =(\lambda-4)(\lambda-\tfrac14).
 \tag{2}
\]
The orbit is a regular hyperbolic saddle. Both points are a positive distance
from the cusp and from grazing, so \(T^2\) is \(C^2\) on a neighborhood of
\(z_+\).

## Local stable-strip lemma

Let \(F\) be a \(C^2\) diffeomorphism with a hyperbolic fixed point whose
unstable multiplier is \(\Lambda>1\). For every \(\eta>0\), there is a
neighborhood \(U\) of the fixed point and \(c_U>0\) such that
\[
 \operatorname{Leb}\{x\in U:F^j x\in U,\ 0\le j<m\}
 \ge c_U(\Lambda+\eta)^{-m}.
 \tag{3}
\]
For completeness, choose stable and unstable coordinates at the fixed point.
After shrinking \(U\), the derivative maps the unstable cone by at most
\(\Lambda+\eta\), while the stable cone contracts and its graph transform
stays inside \(U\). The set of points whose unstable coordinate is in an
interval of width \(C(\Lambda+\eta)^{-m}\) and whose stable coordinate lies
in a fixed subinterval remains in \(U\) for \(m\) iterates. The Jacobian of this
coordinate chart is bounded above and below, which gives (3). This is the
standard local hyperbolic-strip estimate and uses only \(C^2\) regularity near
the displayed regular orbit.

Apply (3) to \(F=T^2\), \(z_+\), and \(\Lambda=4\). If
\(|s_0|<0.4\), then both \(s=1/2\) and \(s=-1/2\) lie strictly outside the
s-projection of \(H_{s_0}\). Shrink \(U\) so that \(U\) and \(T(U)\) are
disjoint from \(H_{s_0}\), and so that every flight roof in \(U\cup T(U)\)
lies in \((L-\delta,L+\delta)\). A smooth strictly positive density has a
positive minimum on the compact closure of \(U\). Thus, for a constant
\(C_{\rho,U}>0\),
\[
 P_{s_0,\rho}\bigl(2m(L-\delta)\bigr)
 \ge C_{\rho,U}(4+\eta)^{-m}.
 \tag{4}
\]
Indeed, every point counted on the right survives the first \(2m\)
collisions, and the accumulated physical time is at least
\(2m(L-\delta)\).

For arbitrary \(t\), take
\(m=\lceil t/[2(L-\delta)]\rceil\) in (4). Taking logarithms gives
\[
 \limsup_{t\to\infty}-\frac1t\log P_{s_0,\rho}(t)
 \le \frac{\log(4+\eta)}{2(L-\delta)}.
\]
Letting \(\eta\downarrow0\) and \(\delta\downarrow0\), and substituting
\(L=3\sqrt3/2\), proves (1).

## Scope and falsifiability

The proof is an upper bound on a limsup. It does not assert that the escape
rate limit exists, that the bound is sharp, or that the bound holds outside
\((-0.4,0.4)\). It can be falsified by a direct check of the exact orbit,
the derivative matrix in (2), or the local stable-strip estimate. The included
submission/check.py checks the exact algebraic identities and the numerical
constant. It is not a replacement for a proof of the local hyperbolic lemma.

