# A wall obstruction to closed Euler geodesics

## 1. Statement and scope

Consider a compact connected oriented smooth Riemannian surface $(M,g)$ with smooth nonempty boundary and $\chi(M)<0$. Include the walls in a bounded planar domain. We use the unforced incompressible Euler equation with globally single-valued pressure and slip condition
$$
\partial_t u+\nabla_u u=-\operatorname{grad}p,\qquad
\operatorname{div}u=0,\qquad u\cdot n=0.
$$
Write $\dot\eta_t=u_t\circ\eta_t$ with $\eta_0=\mathrm{id}$. A **return** means $\eta_T=\mathrm{id}$ at one common $T>0$. We use classical $H^s$ solutions for any $s>2$ as in PC-12226.

**Theorem.** Each of the following conclusions excludes every nonzero return under its stated hypotheses, with no stationarity, vorticity, circulation or support assumption.

1. In the Euclidean unit disk remove the interiors of $m\ge 2$ round disks with centers $c_i=(a_i,b_i)$ and radii $r_i>0$. It suffices that some $h>0$ satisfy
   $$
   1-|c_i|\ge 3h,\qquad |c_i-c_j|\ge 3h\ (i\ne j),\qquad
   |b_i|\le h/10000,\qquad r_i\le h/(128\sqrt m).
   $$
   Thus, allowing a rotation of coordinates, for **any** fixed distinct interior centers on a diameter, all sufficiently small positive radii work independently. Each example also admits small $C^1$ deformations of the walls through smooth embeddings.
2. On **each** compact orientable surface of negative Euler characteristic with at least one boundary component, there is a nonempty $C^1$-open set of smooth metrics excluding returns. It contains a flat metric. In particular this holds for every genus at least two and every positive number of walls.
3. On a closed oriented surface of genus at least two, fix any smooth essential simple closed curve $C$. There is a nonempty $C^1$-open set of smooth metrics for which no nonzero return can preserve $C$ setwise at all intermediate times. The metric set may depend on $C$. Tangential motion on $C$ is allowed.

Only part 3 requires an invariant interior curve. The theorem leaves unrestricted closed surfaces and general wall geometries open. It answers negatively any assertion of existence for **every** admissible domain and metric. It does not decide whether **some** admissible example exists.

A period of $u$ alone allows the time-$T$ map to move labels. For instance, a nonzero steady circular swirl supported in an interior disk is possible on these planar domains. Take $u=\Omega(r)r e_\theta$ with smooth nonconstant $\Omega$ supported away from both the center and the rim, and $p'(r)=r\Omega(r)^2$, extended by constant pressure off the disk. Every particle returns at a time depending on the particle, but no positive $T$ makes the continuous range of $T\Omega$ lie in $2\pi\mathbb Z$. In contrast, common return of all labels is exactly $\eta_T=\mathrm{id}$ and already forces $u_T=u_0$ by the known argument below. Right translation places a geodesic's initial configuration at the identity.

## 2. The pressure at the walls

Write $\alpha=u^\flat$, $k=|u|^2/2$ and $d\mu$ for area. The standard pullback identity follows by differentiating and using Euler,
$$
\frac{d}{dt}\eta_t^*\alpha_t=d((k_t-p_t)\circ\eta_t).
$$
At a return, $\alpha_T-\alpha_0=dA$, where $A(x)=\int_0^T(k_t-p_t)(\eta_t(x))\,dt$. The vector field $\operatorname{grad} A$ is divergence free and tangent to the walls. Integration against $A$ gives $\int_M |dA|^2\,d\mu=0$. Thus $u_T=u_0$ and $A$ is constant. Add $A/T$ to the pressure, so that
$$
\int_0^T(k_t-p_t)(\eta_t(x))\,dt=0
\quad\text{for every }x,\qquad
\int_M P\,d\mu=\int_M B/2\,d\mu,\quad
P=\int_0^T p_t\,dt,\quad B=\int_0^T |u_t|^2\,dt. \tag{1}
$$
The spatial identity uses preservation of area. The endpoint argument is classical [1,3]. The action normalization and the interior multiplier build on [4]. References are in the [README](README.md).

**Wall identity.** In this single gauge, on every boundary component,
$$
P=-B/2. \tag{2}
$$

First, each wall particle has zero winding on its own boundary circle. Indeed, for a point $x$ on that circle, the evaluation loop $t\mapsto\eta_t(x)$ commutes in $\pi_1(M,x)$ with every based loop $\gamma$, by the square $(t,s)\mapsto\eta_t(\gamma(s))$. For genus $G$ and $b>0$ boundary components the surface group is free of rank $2G+b-1\ge 2$, hence centerless. Each boundary circle injects on $\pi_1$. In the usual cut polygon presentation, $b-1$ boundary loops are free generators alongside the $2G$ handle generators. The last boundary word is the inverse of the product of the handle commutators and those $b-1$ generators. This is a nonempty reduced word of infinite order. Thus a lifted arclength trajectory $q(t)$ satisfies $q(T)=q(0)$ in $\mathbb R$.

On that arclength cover with coordinate $s$ let $v(t,s)$ be the signed tangential speed, so $\dot q=v(t,q)$. The tangent projection of Euler gives
$$
\partial_t v+\partial_s(v^2/2+p)=0.
$$
Put $F(t,s)=\int_0^s v(t,z)\,dz$. There is a scalar $d(t)$ for this wall with
$$
F_t+v^2/2+p=d(t),\qquad
\frac{d}{dt}F(t,q(t))=d(t)+(v^2/2-p)(t,q(t)).
$$
Although $F$ need not descend to the circle, $F(T,\cdot)=F(0,\cdot)$ by endpoint velocity recovery. Integrating the second equality and using zero winding and (1) gives $\int_0^T d(t)\,dt=0$. Integrating the first equality at **fixed** $s$ now gives (2). No separate pressure constants are chosen on different walls.

For a sign check, if the winding argument is omitted and the lifted endpoint advances by $j$ circumferences, the same calculation gives $P+B/2=j\Gamma$ with $\Gamma=\oint v(0,s)\,ds$ in the chosen orientation. Rigid rotation of a solid unit disk at angular speed two over $T=\pi$ gives $j=1$, $\Gamma=4\pi$ and $p=2r^2$ in (1). It satisfies this corrected identity and violates (2). The topology is essential to our use of (2).

The calculations use spatial $C^1$ velocity and a continuous time derivative with values in $C^0$, by the surface Sobolev embeddings for $H^s$ and $H^{s-1}$. Euler gives continuous spatial pressure gradient. All identities hold up to the wall. Neither a second spatial derivative of $u$ nor a smoothness assumption on its zero set is needed.

## 3. A sufficient geometric condition

Let $D_gX=\mathcal L_Xg/2$ denote the symmetric covariant derivative. It suffices to find a $C^1$ vector field $X$ such that
$$
\operatorname{div}_g X=1,\qquad D_gX+\tfrac12g>0,\qquad
X\cdot n\ge 0\text{ on }\partial M. \tag{3}
$$
Here positivity is positive definiteness and $n$ points **out of the fluid**, including into the holes. Integrate Euler against $X$ over time and space. The time term vanishes, the convective boundary flux vanishes, and the pressure flux remains. Substitution of (1) and (2) gives
$$
\int_0^T\!\int_M (D_gX+\tfrac12g)(u_t,u_t)\,d\mu\,dt
=\int_{\partial M} P\,X\cdot n\,d\ell
=-\tfrac12\int_{\partial M} B\,X\cdot n\,d\ell. \tag{4}
$$
This forces $u=0$. A homothety about the center of a disk need not give the required sign on the holes. The construction below treats those signs individually.

## 4. A field for perforated disks

Use Euclidean norms, with the operator norm on matrices. Write $J\nabla\psi=(\partial_y\psi,-\partial_x\psi)$, and use the $C^2$ cutoff
$$
Q(t)=1-10t^3+15t^4-6t^5\quad(0\le t\le 1),
$$
extended by $1$ to the left and $0$ to the right. Then $0\le Q\le1$, $|Q'|\le2$ and $|Q''|\le15$, since $Q'=-30t^2(1-t)^2$ and $Q''=-60t(1-t)(1-2t)$ in the transition.

Set $\delta=h/10000$, $A(x,y)=(\delta x,(1-\delta)y)$ and write $z=(x,y)$. Start with
$$
X_0(z)=Az+\sum_i S_i(z),\qquad
S_i(z)=-\tfrac34 r_i^2\frac{z-c_i}{|z-c_i|^2}.
$$
Here $Az$ denotes the linear map just specified. We write $D$ for the Euclidean symmetric derivative and $\nabla$ for the full derivative. Each sink has zero divergence away from its center and derivative norm $3r_i^2/(4|z-c_i|^2)$. We have $h\le1/3$ and $\sum_i r_i^2\le h^2/16384$. On the unit circle $Az\cdot n\ge\delta$ and $\sum_i|S_i|\le h/65536<\delta$.

Work in the disjoint disks $|z-c_i|<h$, which miss the outer wall. In one such disk put $w=z-c_i=(\xi,\zeta)$, $r=|w|$, and define
$$
C_i=Ac_i+\sum_{j\ne i}S_j(c_i),\qquad
L_i(w)=(C_i)_1\zeta-(C_i)_2\xi,\qquad
\beta(r)=Q(2r/h-1),\qquad
\chi_i(r)=Q\left(\tfrac14\log\frac{r}{2r_i}\right).
$$
The final field is
$$
X=X_0+\sum_i J\nabla\left(-L_i(w)\beta(r)+\tfrac12\xi\zeta\,\chi_i(r)\right), \tag{5}
$$
where each summand uses its own center. Both corrections vanish outside the disk of radius $h$, since $2e^4r_i<h$ (use $e<11/4$). They are $C^1$ and divergence free. In particular $\operatorname{div} X=1$ and the outer sign is unchanged.

**Error bounds.** Throughout this disk the other sinks have total derivative norm at most $3/(16\cdot16384)$ since their centers are at least $2h$ away. Also
$$
|C_i|\le \delta+|b_i|+h/65536<3h/10000.
$$
On the transition of $\beta$, $|\nabla\beta|\le 4/h$ and $\|\nabla^2\beta\|\le 60/h^2$ by the radial and tangential Hessian eigenvalues. Thus the derivative norm of $J\nabla(L_i\beta)$ is bounded by $68|C_i|/h$. Replacing $A$ by $A_0=\operatorname{diag}(0,1)$ costs $\delta$ in derivative norm. Consequently the derivative of $X$ differs from that of the centered model
$$
Y_i(w)=A_0 w+S_i(c_i+w)+J\nabla(\xi\zeta\,\chi_i/2)
$$
by less than $1/32$, since
$$
\delta+\frac{3}{16\cdot16384}+68\frac{3}{10000}<\frac1{32}. \tag{6}
$$
For $r\le h/2$ the correction $-J\nabla(L_i\beta)$ is precisely $-C_i$. The difference $X(c_i+w)-Y_i(w)$ therefore extends to zero at $w=0$ after cancellation of the common sink. Integrating the derivative bound along the radius gives norm at most $r/32$ throughout that smaller disk. On $r=r_i$, $Y_i=w/2-3w/4=-w/4$. This proves strict outward flux at every inner boundary.

**Strain of the centered model.** For $r_i\le r\le 2r_i$, $Y_i=w/2+S_i$ in centered coordinates. Its least strain eigenvalue is at least $1/2-3/4=-1/4$. For $r\ge 2r_i$ the sink contributes at most $3/16$ in norm. We bound the traceless part of the remaining strain. Write $\chi=\chi_i$ and use dots for derivatives with respect to $\log r$. Then $|\dot\chi|\le 1/2$ and $|\ddot\chi|\le 15/16$. In the orthonormal polar frame the correction $J\nabla(\xi\zeta\chi/2)$ has components
$$
V_r=\tfrac r2\chi\cos(2\theta),\qquad
V_\theta=-\tfrac r4(2\chi+\dot\chi)\sin(2\theta).
$$
Using $\partial_r V_r$ and $(r^{-1}\partial_\theta V_r+\partial_r V_\theta-V_\theta/r)/2$ for its radial and mixed strain entries gives
$$
D(A_0w+V)-I/2=\frac12
\begin{pmatrix}
a\cos(2\theta)&-b\sin(2\theta)\\
-b\sin(2\theta)&-a\cos(2\theta)
\end{pmatrix},
\quad a=\chi-1+\dot\chi,\quad b=\chi-1+\dot\chi/2+\ddot\chi/4.
$$
Both coefficients have magnitude at most $3/2$. The matrix norm is at most $3/4$. Including the sink and (6), the least eigenvalue of $DX+I/2$ is at least $1-3/4-3/16-1/32=1/32$ in this region. Outside all disks of radius $h$ the sinks together contribute at most $3/(4\cdot16384)$ in derivative norm, and $A$ is positive definite. This proves (3).

The field is defined on a neighborhood of the fluid closure, with divergence one and strict inequalities there for the strain and on the original walls for the normal sign. Compactness and continuity therefore give the same conclusion under sufficiently small $C^1$ changes of the walls. For a concrete instance take $m=2$, centers $(\pm1/2,0)$, $h=1/6$, and both radii $1/1200$.

## 5. Flat examples with handles

Take genus $G$ and $b\ge1$ boundary circles with $2G+b>2$. Put $k=2G+b-1\ge2$. Start with a regular Euclidean $2k$-gon of inradius one, centered at zero, and put $X=z/2$ on it. Attach $k$ untwisted flat bands $[0,12]\times[-w,w]$ by their short ends to small intervals centered at the side midpoints, each side used once. Use orientation-compatible isometric gluings, so at a seam the two half-neighborhoods unfold into the Euclidean plane. The bands are abstract rectangles and need not fit into the original plane.

To choose the pairing, list the short ends cyclically around the polygon. For each of $G$ successive blocks use $A_j,B_j,A_j,B_j$, with equal letters paired, then use $b-1$ successive pairs $D_j,D_j$. A first band in an alternating block splits the boundary carrying the remaining sites, and the interlaced band joins those two boundary components. This adds one handle. Each adjacent pair splits off one extra boundary component. The result has the stated topology, also consistent with $\chi=1-k$.

Choose smooth $0\le H\le 1$ on $[0,12]$, zero near the ends and one on $[2,10]$. Put
$$
f(x)=\tfrac12+\int_0^x\left(\tfrac12-\frac{7H(t)}{\int_0^{12}H}\right)dt,\qquad
X=f(x)\partial_x+(1-f'(x))y\partial_y
$$
on every band. Then $f(12)=-1/2$ and $-3/8\le f'\le1/2$. Near the left end $f=(1+x)/2$ and near the right end $f=(x-13)/2$. These are precisely the two continuations of $z/2$ in the unfolded seam charts, since each side is distance one from the center. The transverse component in both charts is $y/2$.

The divergence is one. The strain matrix has diagonal entries $f',1-f'$ and off-diagonal entry $-yf''/2$. Choose $w$ small enough that the attaching sites fit and $w\|f''\|_\infty/2\le1/16$. Then $DX+g/2$ has least eigenvalue at least $1/16$. On a long side the outward component is $(1-f')w\ge w/2$, and on each exposed polygon edge it is $1/2$.

Round all corners in small disjoint flat charts. At each corner both incident outward normals pair strictly positively with the continued radial field, also on a small neighborhood. One can round using normals in their positive cone. In detail, rotate coordinates so the two rays form the graph of a continuous piecewise linear function over a line, with the domain below the graph. Convolve that function locally with an even smooth nonnegative mollifier of sufficiently small support. The graph agrees with the old lines away from the corner and its slope lies between the original slopes. This works for reentrant corners too, extending the same radial field into any added wedge. Thus strict outward flux and the strain condition persist, with a smooth flat metric on the resulting compact surface.

## 6. Stability under changes of the metric

Suppose a field satisfies (3) with strict normal sign. We detail the divergence correction because strict inequalities alone do not preserve the divergence equality. For a nearby smooth metric $\tilde g$, put $\tilde\mu=\rho\mu$ for the two area forms. We seek $Y$ with $\operatorname{div}_g Y=\rho-1$ and $C^1$ norm tending to zero as $\rho\to1$ in $C^1$. Then
$$
\widetilde X=(X+Y)/\rho,\qquad
\operatorname{div}_{\tilde g}\widetilde X
=\rho^{-1}\operatorname{div}_g(X+Y)=1.
$$
The other two inequalities persist by compactness and $C^1$ continuity.

Here is an elementary construction of $Y$. Use finitely many coordinate rectangles and boundary half-rectangles with a subordinate partition of unity. Split $(\rho-1)\mu$ by this partition. Choose a spanning tree of the connected intersection graph rooted at a boundary chart. Starting at the leaves, subtract from each nonroot piece its integral times a fixed smooth two-form of integral one supported in the overlap with its parent, adding the same form with that coefficient to the parent. The pieces still sum to the given form, are $C^1$-small, and have zero integral except possibly at the root.

In an interior rectangle let the adjusted density be $a(x,y)$ relative to $dx\,dy$. With a fixed compactly supported bump $\phi$ of integral one in the $x$ interval, set
$$
b(y)=\int a(x,y)\,dx,\quad
U(x,y)=\int_{-\infty}^x(a(t,y)-\phi(t)b(y))\,dt,\quad
V(x,y)=\phi(x)\int_{-\infty}^y b(t)\,dt.
$$
Both components have compact support in the chart by the cancellations, and $\partial_xU+\partial_yV=a$. In a half-rectangle with physical boundary $y=0$, $y\ge0$, use $U=0$ and $V=-\int_y^\infty a(x,t)\,dt$. This vanishes near the artificial edges and allows flux through the physical edge. Divide each pair by the coordinate density of $\mu$, extend by zero across artificial edges and sum. All operations have bounded $C^1$ norm for the fixed charts and cutoffs. This proves the assertion and completes part 2.

## 7. An invariant curve on a closed surface

We first show that the examples in section 5 can have product collars of any sufficiently large prescribed circumferences while retaining a strict field. This step changes the metric and need not preserve flatness.

Attach an outward collar to each boundary circle. Use time $t$ of $X$ from the old boundary and a periodic coordinate $s$ transported along the flow. These coordinates exist for a short interval on the inside by strict transversality, and slightly outside by smooth continuation of the flat construction. In particular $X=\partial_t$ and $\operatorname{div} X=1$. In these coordinates
$$
g=e^t K(t,s),\qquad \det K(t,s)=d(s)>0,\qquad -2K<\partial_t K<2K. \tag{7}
$$
In fact $\partial_t\log\sqrt{\det g}=1$ gives the determinant condition. The lower bound follows from $D_gX+g/2>0$ and the upper one from $\operatorname{tr}(K^{-1}\partial_t K)=0$ in dimension two.

Continue $K$ first by composing its time argument with a smooth function equal to $t$ near zero, of derivative in $[0,1]$, and eventually constant within the short coordinate interval. This freezes $K$ while preserving (7). Next deform this frozen matrix $K_0(s)$ to $\operatorname{diag}(1,d(s))$ along the positive definite convex segment $L$ between them, normalized by $L\mapsto (d/\det L)^{1/2}L$. The path is smooth on a compact parameter cylinder. Traversing it slowly enough with smooth constant ends makes its derivative satisfy (7), since the path has uniformly positive least eigenvalue. Continue to use $g=e^t K$ and $X=\partial_t$ throughout.

After an arbitrary waiting interval at that diagonal matrix, use
$$
K=\operatorname{diag}(e^{q(t)},d(s)e^{-q(t)}),
$$
where $q$ starts identically zero and $q'$ increases smoothly from zero to one, remaining one thereafter. Condition (7) still holds. Finally $q=t-c$ for a constant $c$, so
$$
g=e^{2t-c}dt^2+e^c d(s)\,ds^2.
$$
In normal distance this is a product. Its circumference $e^{c/2}\int\sqrt{d(s)}\,ds$ can be made any sufficiently large value by the waiting interval, which increases $c$ by its duration. Truncate in the product region. The field remains strictly outward on the new boundary.

Cut the given closed surface along $C$. If it is nonseparating the cut surface has genus $G-1$ and two boundary circles. If separating, each piece has positive genus and one boundary circle by essentiality. All pieces have negative Euler characteristic. Use the constructed metrics on them with equal circumferences at the two copies of $C$. Glue by an orientation-reversing boundary isometry, using the product collars for smoothness. The resulting marked surface has the prescribed topological type, by the classification of orientable surfaces or the cut-and-glue description. Transport the metric to the given pair. Only the metric must glue. The test fields on the cut pieces are independent.

For any sufficiently $C^1$-close smooth metric, the restrictions on the fixed cut pieces still admit strict fields by section 6. If $\eta_t(C)=C$ for all $t$, the velocity is tangent there. Trajectories off $C$ cannot cross it, and boundary sides are preserved by the isotopy from the identity. The flow on each cut piece therefore returns at the same time with slip walls and single-valued pressure. Apply (4) to each piece. This proves part 3. Preservation only at the endpoint would not justify cutting.

On an uncut closed surface, a divergence-one field cannot exist by the divergence theorem. Thus this proof supplies no unconditional closed-surface obstruction.
