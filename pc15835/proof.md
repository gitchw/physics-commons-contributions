# Stable sliding orbits disprove the generalized squash conjecture

## Statement

Let $T$ be the collision map of [PC-15835](https://openrsi.foundation/openrsi-physics/commons/p/PC-015835/), with Liouville measure $\sin\phi\,ds\,d\phi$, where $s$ is boundary length and $\phi$ is the outgoing angle from the positive tangent. We use counterclockwise orientation. Write

$$
\mathcal P=(0,1)\times(1,\infty).
$$

**Theorem.** For each $0<\eta<\pi/2$ there is an open dense subset of $\mathcal P$ on which $T$ has a nonempty open invariant set contained in $0<\phi<\eta$. In particular, for a dense $G_\delta$ set of **fixed** $b\in(0,1)$, an open dense set of $c\in(1,\infty)$ gives nonergodic billiards.

This refutes [Bálint, Halász, Hernández-Tahuilán and Sanders, Conjecture 3.1](https://arxiv.org/abs/1006.3104). The conclusion is topological in parameter space. It gives no estimate of the fraction of a parameter interval occupied by these islands.

The construction matches four chords parallel to the tangents at the four junctions. The linear return is parabolic. Under a rescaling, its iterates approach the flow of a quartic oscillator. The variance of the radii supplies the restoring term. An invariant curve for an iterate then confines an open disk. All collisions stay on smooth arc interiors, even when the orbit passes very close to a junction.

## 1. Geometry of the actual table

Start at the bottom left junction and use the order bottom, right, top, left. The vertices are

$$
(-1/2,0),\quad (1/2,0),\quad (b/2,\cos a),\quad (-b/2,\cos a),
\qquad \sin a=(1-b)/2,\quad 0<a<\pi/6 .
$$

Let $t$ be the positive half-turn of a side arc. The right chord has direction $\pi/2+a$, so the common tangent directions at its lower and upper ends are $\pi/2+a-t$ and $\pi/2+a+t$. By reflection, the total tangent turns on the bottom, side and top are respectively

$$
B=\pi+2a-2t,\qquad S=2t,\qquad U=\pi-2a-2t .
$$

The chord lengths give the respective radii

$$
R=\frac{1}{2\cos(a-t)},\qquad L=\frac{1}{2\sin t},\qquad
r=\frac{b}{2\cos(a+t)}.
$$

Thus $c=L/R=\cos a\cot t+\sin a$, or

$$
t=\arctan\frac{\cos a}{c-\sin a},\qquad
\frac{r}{R}=\frac{bc}{c-1+b}.
$$

Indeed $\cos(a+t)=\cos(a-t)-2\sin a\sin t$. Since $c>1$, we have $0<t<\pi/4+a/2<\pi/2-a$. All turns are positive and sum to $2\pi$ counting both sides. The arcs have matching tangents and positive curvature, with $r<R<L$. In particular, the jumps are present at the specified vertices, and the bottom arc can be longer than a semicircle. We use the radius of the circle through the **bottom** vertices for $R$ throughout.

## 2. A local map between junctions

An oriented line of unit direction $v$ crossing from one arc to the next is described at their common vertex $P$ by

$$
q=\arg v-\arg T_P,\qquad h=(X-P)\cdot Jv .
$$

Here $T_P$ is the positive unit tangent, $J$ rotates by $+\pi/2$, and $X$ is any point of the line. The angle is lifted near zero. Thus a parallel line displaced inward by $h>0$ has $q=0$. This is a coordinate system on oriented lines. Locally it parametrizes the outgoing collision just before the junction, by taking the backward endpoint of the chord. The endpoints are transverse in the construction below. In this chart the area element is $|dq\,dh|=\sin\phi\,ds\,d\phi$ since at fixed direction $|\partial_s h|=\sin\phi$ and the direction angle varies with $\phi$ at unit rate.

Consider the next arc of radius $\rho$, turn $\Theta$, and center $O=P+\rho JT_P$. For a ray with small positive incidence angle $\phi$ on this arc,

$$
(O-X)\cdot Jv=\rho\cos q-h=\rho\cos\phi.
$$

The same signed distance from the center is preserved by reflection on the circle. Put

$$
p=h+\rho(1-\cos q),\qquad
\phi_\rho(p)=\arccos(1-p/\rho).
$$

The first hit has tangent direction $\arg v+\phi_\rho(p)$, and each reflection advances the ray direction by $2\phi_\rho(p)$. On a branch of $n$ hits on this arc, use the next vertex and its tangent for the outgoing line. The exact passage map is

$$
q'=q+2n\phi_\rho(p)-\Theta,\qquad
h'=p-\rho(1-\cos q'). \tag{1}
$$

In the common line coordinates $(q,h)$ no further transformation is needed at the next junction. In particular the change in the circular variable $p$ from one radius to the next is $(\rho_{\rm next}-\rho)(1-\cos q')$.

**Matching condition.** Index the four arcs by $i$, with radius list $(R,L,r,L)$ and turn list $(B,S,U,S)$, and denote their entries by $\rho_i$ and $\Theta_i$. Suppose there are positive integer counts $(n_1,n_2,n_3,n_4)=(N,M,K,M)$ and a common number $h_*>0$ with

$$
h_*=\rho_i\left(1-\cos\frac{\Theta_i}{2n_i}\right)
\quad\text{for every }i. \tag{2}
$$

Assume all $\phi_i=\Theta_i/(2n_i)$ are less than $\eta/2$. Each passage fixes $(0,h_*)$ in the successive charts. To check the branch, the $n_i$ contacts have tangent angles, relative to the starting tangent, of

$$
\phi_i,\ 3\phi_i,\ \ldots,\ (2n_i-1)\phi_i=\Theta_i-\phi_i .
$$

They are strictly interior. At any junction the last and first contacts on the neighboring circles are exactly

$$
P+h_*JT_P-\rho_{\rm old}\sin\phi_{\rm old}\,T_P,\qquad
P+h_*JT_P+\rho_{\rm new}\sin\phi_{\rm new}\,T_P .
$$

These are on the same line in the right order. By strict convexity all chords have open interiors in the table. Hence there is an actual orbit closing after $Q=N+2M+K$ collisions. Each hit is transverse and misses every vertex. For this finite itinerary the formulas are real analytic on a neighborhood of the orbit, also for nearby parameters. We may shrink the neighborhood to keep all $Q$ outgoing angles in $(0,\eta)$. No smoothness across a collision at a vertex is being assumed.

## 3. Exact matches occur densely

Let $N$ be the bottom count and set $u=1/N$. Equation (2) on the bottom fixes $h_*=2R\sin^2(Bu/4)$. The required ratios $M/N,K/N$ are the two components of

$$
\mathcal R_u(b,c)=
\left(
\frac{u S}{4\arcsin(\sqrt{R/L}\sin(Bu/4))},
\frac{u U}{4\arcsin(\sqrt{R/r}\sin(Bu/4))}
\right).
$$

These functions extend real analytically near $u=0$ at every interior parameter, by canceling the common factor $u$. Their limit is

$$
\mathcal R_0=\left(\frac{S\sqrt c}{B},
\frac{U}{B}\sqrt{\frac{bc}{c-1+b}}\right).
$$

The Jacobian of $\mathcal R_0$ has rank two on a dense open set. Indeed, use $z=c^{-1/2}$ near zero. Then $t=(\cos a)z^2+O(z^4)$ and the components extend analytically there as

$$
\frac{2\cos a}{\pi+2a}z+O(z^3),\qquad
\sqrt b\,\frac{\pi-2a}{\pi+2a}+O(z^2).
$$

The second leading term has strictly positive derivative in $b$ since $a$ decreases with $b$. This gives nonzero determinant near $z=0$ at each fixed interior $b$. The determinant in $(b,c)$ is real analytic on the connected set $\mathcal P$ and therefore cannot vanish on an open subset.

Take a regular parameter $\lambda_0=(b_0,c_0)$ in any prescribed open rectangle. Round each component of $N \mathcal R_0(\lambda_0)$ to the nearest integer to obtain $M,K$. Apply the inverse function theorem to

$$
(\lambda,u)\longmapsto (\mathcal R_u(\lambda),u)
$$

at $(\lambda_0,0)$. For every sufficiently large $N$ the target $(M/N,K/N,1/N)$ is in its local image. The resulting $\lambda_N$ tends to $\lambda_0$ and solves (2) exactly. All counts grow linearly with $N$ here, so the angle bound holds for large $N$. This argument lets the parameters vary inside the rectangle. Section 6 will fix $b$ once and for all.

## 4. The return near a match

Fix one of the matches just constructed, with **finite** counts and parameters. Let $F$ be the composition of the four maps (1), representing $T^Q$ in the first line chart. Each passage preserves $dq\wedge dh$ since $dq\wedge dh=dq\wedge dp$ and the change in $q$ is a shear in $(q,p)$. Its linearization at the match is an upper triangular shear with upper right entry

$$
A_i=2n_i\phi_{\rho_i}'(h_*)=
\frac{2n_i}{\rho_i\sin\phi_i}>0 .
$$

The return has trace two. A linear ellipticity test cannot settle stability.

Use Hamilton's equations $\dot q=\partial_h H$, $\dot h=-\partial_q H$. In the chart for arc $i$ define

$$
D_i(p)=2n_i\phi_{\rho_i}(p)-\Theta_i,\qquad
G_i(p)=\int_{h_*}^p D_i(s)\,ds.
$$

Formula (1) is exactly the time-one map of $G_i(h+\rho_i(1-\cos q))$ in the identified input and output charts. Indeed, in $(q,p)$ it fixes $p$ and adds $D_i(p)$ to $q$. We have $D_i(h_*)=0$ and $D_i'(h_*)=A_i$.

Use the dilation $q=\epsilon x$, $h=h_*+\epsilon^2 y$, with $\epsilon>0$. The area form is multiplied by $\epsilon^3$. Consequently the scaled passage is the **time-$\epsilon$** map in $(x,y)$ of

$$
H_{i,\epsilon}(x,y)=
\epsilon^{-4}G_i(h_*+\epsilon^2 y+\rho_i(1-\cos(\epsilon x))).
$$

The power follows from dividing the pulled-back Hamiltonian by $\epsilon^3$ for a time-one map, then changing its running time to $\epsilon$. Taylor expansion at $h_*$ gives

$$
H_{i,\epsilon}=\frac{A_i}{2}
\left(y+\frac{\rho_i x^2}{2}\right)^2+O(\epsilon^2).
$$

These estimates hold holomorphically on any fixed bounded complex box for sufficiently small $\epsilon$, including derivatives on smaller boxes. The branches of the angle functions are analytic near $h_*>0$ with $h_*<2\rho_i$. The choice of $\epsilon$ may depend on the entire matched orbit.

Write $F_\epsilon$ for $F$ in the scaled coordinates. Composing the four short flows gives

$$
F_\epsilon=\mathrm{id}+\epsilon X_H+O(\epsilon^2),\qquad
H=\frac12\sum_i A_i\left(y+\frac{\rho_i x^2}{2}\right)^2, \tag{3}
$$

where $X_H=(H_y,-H_x)$. Define

$$
A=\sum_i A_i,\qquad
\bar\rho=A^{-1}\sum_i A_i\rho_i,\qquad
V=\sum_i A_i(\rho_i-\bar\rho)^2.
$$

The area-preserving change $Y=y+\bar\rho x^2/2$ gives

$$
H=\frac A2 Y^2+\frac V8 x^4. \tag{4}
$$

One can check both the sign and the degeneracy directly. If $u_i=y+\rho_i x^2/2$, then (1) gives $q'-q=\epsilon^2 A_i u_i+O(\epsilon^4)$ and

$$
h'-h=\rho_i(\cos q'-\cos q)
=-\epsilon^3\rho_i x A_i u_i+O(\epsilon^4).
$$

Thus both components of the leading scaled displacement agree with (3). Also

$$
A V=\sum_{i<j} A_i A_j(\rho_i-\rho_j)^2>0 .
$$

The inequality uses $r<R<L$, so the quartic term has the confining sign. If the radii were all equal this term would disappear.

## 5. From the quartic oscillator to an open set of parameters

Let $\Phi^s$ denote the flow of (3). Every positive energy level of (4) is a regular simple oval. The flow has period $\mathcal T(E)=\mathcal T(1)E^{-1/4}$ on $H=E$. In fact, from a solution at energy one, scaling $x,Y$ by $E^{1/4},E^{1/2}$ and time in that solution by $E^{1/4}$ gives a solution at energy $E$. On any compact annulus of positive energies, take angular phase $\theta$ equal to $2\pi$ times the fraction of the period elapsed from $x=0,Y>0$. These coordinates are real analytic by the analytic flow, the transverse section and the period formula. In them the time-one map is

$$
(\theta,E)\longmapsto(\theta+\omega(E),E),
\qquad \omega(E)=2\pi E^{1/4}/\mathcal T(1),\qquad \omega'(E)>0 .
$$

**Fixed-time convergence.** Take an integer $m\to\infty$ and $\epsilon=1/m$. Then $F_\epsilon^m$ converges to $\Phi^1$ uniformly on a fixed complex neighborhood of the real disk $H\le 3$. All intermediate real iterates of that disk stay in $H<4$ for large $m$.

Here are details controlling the domain. Real trajectories from the disk stay in it for $0\le s\le1$. By continuous dependence for the holomorphic polynomial vector field, compactness gives a complex neighborhood on which the flow up to time one stays in a bounded box with a positive margin. Equivalently one can use a Lipschitz bound on a larger box to keep initially close complex trajectories close for this finite time. On that box the one-step difference from $\Phi^\epsilon$ is bounded by $C\epsilon^2$ by (3), and the short flow is Lipschitz with constant at most $1+C'\epsilon$ on a slightly smaller box. Starting at zero error, the recurrence

$$
e_{j+1}\le(1+C'\epsilon)e_j+C\epsilon^2
$$

gives $\max_{0\le j\le m}e_j=O(\epsilon)$. For large $m$ this is inside the margin, proving the estimates by induction. Each scaled box lies in the original analytic branch after the dilation for sufficiently small $\epsilon$. Thus these iterates also represent genuine successive $Q$-collision returns on the real disk.

**Invariant curve.** We use the local analytic invariant curve theorem of Moser, in the fixed-frequency form of [Barbieri and Clarke, Appendix A, Theorem 13](https://arxiv.org/abs/2411.13214v2). A real analytic annulus map into a wider annulus, sufficiently close in holomorphic sup norm on a fixed neighborhood to the above twist and having the intersection property, has an invariant essential Jordan curve near an interior level of prescribed Diophantine rotation. We fix just one $E_0\in(1,2)$ for which $\omega(E_0)/(2\pi)$ is a quadratic irrational. Such numbers are dense and satisfy a Diophantine inequality by evaluating their integer quadratic polynomial at rationals. The smallness requirement may depend on this number.

Use $1\le H\le 2$ and a slightly wider positive energy annulus. The convergence just proved transfers to a fixed smaller complex neighborhood in $(\theta,E)$, using local analytic charts and the lift close to the time-one twist. The scaled return iterate is area preserving in $(x,y)$, injective on the disk, fixes its center, and takes the real annulus inside the wider one. Any essential simple closed curve in the annulus surrounds the center. Its image surrounds the center too, and the two enclosed areas agree. Disjoint such curves would be strictly nested with different enclosed areas. This proves the intersection property, which also holds in the phase and energy coordinates.

Choose $m$ large enough for strict smallness in the theorem and the stated domain margins. **Keep this $m$, this dilation, the reference $h_*$ and the oscillator coordinates fixed** when changing $(b,c)$ slightly, using the moving first vertex and tangent as the line chart. The word of $mQ$ collisions is finite. On the real disk all these hits remain transverse, away from junctions and within the angle bound after a sufficiently small parameter change. On the compact closure of a smaller complex neighborhood the iterate depends continuously on the parameters by the analytic formulas (1), so the strict norm bound persists. In choosing the norm bound and $m$ above, use this smaller neighborhood from the outset.

For these nearby tables the disk map into the plane remains injective and area preserving. Its value at the center is in $H<1/2$, and the image of the annulus lies in $H>1/2$, by closeness and compactness. Each original essential curve encloses the image of the center, as does its image, so the equal-area argument still works. Thus Moser's theorem supplies an invariant curve for the $mQ$-collision map for **every** parameter in an open neighborhood of the match. Persistence of the original parabolic periodic point is unnecessary.

The bounded interior $D$ of this curve is mapped onto itself by that iterate, since the map is an embedding on a neighborhood of the closed interior and preserves its Jordan boundary. In the collision chart $D$ is open and has positive Liouville measure. The set

$$
\mathcal I=\bigcup_{j=0}^{mQ-1} T^j D
$$

is open, invariant under $T$, and contained in $0<\phi<\eta$ by the finite-itinerary bounds on the whole disk. Its complement has positive measure. This proves nonergodicity of the original collision map.

## 6. The fixed parameter quantifier

For fixed $\eta$, take the union $\mathcal O_\eta$ of the neighborhoods from Section 5. It is open and meets every open parameter rectangle by Section 3. For each bounded open interval $J\subset(1,\infty)$ with rational endpoints let

$$
B_J=\{b\in(0,1):\ \exists c\in J,\ (b,c)\in\mathcal O_\eta\}.
$$

Projection of an open set is open, and every open $b$-interval times $J$ meets $\mathcal O_\eta$. Thus each $B_J$ is open dense. By the Baire category theorem their countable intersection is dense in $(0,1)$. For **each single** $b$ in this intersection the section of $\mathcal O_\eta$ is open dense in $(1,\infty)$. In particular one may choose $c_j\in(j,j+1)$ for every integer $j\ge2$, with this same $b$, and all these billiards are nonergodic. This contradicts the proposed eventual ergodicity and proves the theorem.

No conclusion about the limiting stadium or any designated numerical value of $b$ is needed. The construction uses ever smaller parts of the sliding region and gives no uniform lower bound on island size as $c$ increases.
