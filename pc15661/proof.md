# An elliptic estimate from marked surface energies and a two-metric rigidity theorem

## 1. Statements

Let $X$ be as in [Physics Commons PC-15661](https://openrsi.foundation/openrsi-physics/commons/p/PC-015661/). Fix **one** $p>0$ and **one** $k>0$. For a smooth metric $h$ with $\sec_h<-k$ use the given representative of each oriented quasi-Fuchsian marking $\gamma$ and put

$$
 E_\gamma(h)=\int_{S_{k,h}(\gamma)}H^p\,dA_h,\qquad
 H=\tfrac12\operatorname{tr} B,\qquad B=\nabla n>0 .
$$

Areas include multiplicity on the parameter surface. Replacing $H$ by the full trace multiplies every datum by $2^p$. In every comparison below $E_\gamma(h)=E_\gamma(h')$ for **each** $\gamma$. There is no change of marking.

Fix a comparison center $g$ of curvature $-b^2<-k$. All norms and linear splittings below use $g$. Write $P$ for orthogonal projection off the Lie derivatives of $g$, i.e. onto divergence-free symmetric two-tensors. TT means trace-free and divergence-free. Negative Sobolev norms are dual norms. Write

$$
 q=h'-h,\quad R_j=\|h-g\|_{H^j}+\|h'-g\|_{H^j},
 \qquad d=\|q\|_{L^2},\quad r=R_0.
$$

**Theorem 1.** There is a finite-dimensional space $K$ of smooth TT tensors depending on $g,k,p$, with orthogonal projection $\Pi_K$, such that the following hold, with $m=12$.

1. The kernel of all $dE_\gamma(g)$ modulo Lie derivatives embeds by $P$ into $K$.
2. For $R_m$ sufficiently small, equality of the marked data implies

$$
 \|(P-\Pi_K) q\|_{H^{-2}}\ \le\ C R_m\|q\|_{H^m}. \tag{1}
$$

Neither metric in (1) has to be a space form or conformal to one. The two metrics need not lie in a slice. For each marking based at $g$ the linearization exists by the positive Jacobi operator in §4 and the implicit function theorem on its compact parameter surface. The proof gives an elliptic estimate modulo gauge at $g$ by testing the data with rotations, offsets and two changes of gluing. The finite-dimensional space may overestimate the true kernel.

**Theorem 2 (rigidity for pairs near a hyperbolic metric).** Fix $A\ge1$ and $\eta>0$. For any integer $M>(A+1)m+2A$, there is $\rho>0$ such that if $R_M<\rho$ and the data agree, then the following two bounds together force $h=h'$.

$$
 \|(P-\Pi_K)q\|_{L^2}\ge\eta d,\qquad d\ge\eta r^A . \tag{2}
$$

Call a tensor solenoidal when its divergence vanishes. The first bound is automatic with a fixed positive constant if $q$ is pure trace relative to $g$. It also holds for every solenoidal $q$ orthogonal to $K$. Here are three consequences. In applying (2) one may always reduce the common constant to the smaller of the constants available in its two bounds.

* Take $h=(1+u)g,\ h'=(1+v)g$. The functions can both be nonconstant. If the data agree and the metrics are sufficiently close to $g$ in $H^M$, then either $u=v$ or $\|u-v\|_2<\eta(\|u\|_2+\|v\|_2)^A$, for any prescribed $A,\eta$ as above, adjusting $\rho$. In particular $\int_X uv\,dV_g\le0$ suffices for equality in a fixed neighborhood. There is no one-sided sectional curvature comparison with $g$.
* In the affine slice $\operatorname{div}_g(h-g)=\operatorname{div}_g(h'-g)=0$, the same alternative holds for differences orthogonal to just finitely many smooth TT tensors. For example, two perturbations in this slice supported on disjoint sets of sufficiently small combined volume give rigidity without testing any moments. Indeed $\|\Pi_K q\|_2\le C_K|\operatorname{supp}q|^{1/2}d$ by a smooth orthonormal basis, and $d\ge r/\sqrt2$ for disjoint supports. Compactly supported solenoidal perturbations exist, for example $\nabla^2 f-(\Delta f)g+2b^2fg$ for local smooth bumps $f$.
* A different consequence of (1) applies even for arbitrarily small differences relative to $r$. If the first bound of (2) holds and $\|q\|_{H^m}\le Ld$, $L\ge1$, it suffices that $R_m<c_\eta L^{-1-2/m}$. Thus one may compare perturbations of a common variable metric, with a quantitative range for the frequencies of the difference.

These statements also apply after separate pullbacks isotopic to the identity, which preserve every oriented marking. In that formulation the conclusion in the original coordinates is isometry.

**Limits.** This is a partial answer. The estimate does not exclude the finite-dimensional ambiguity or rule out very small, relatively high-frequency differences between two nearby metrics. It is centered at $g$, with a loss of derivatives. It gives no global uniqueness statement.

**Scale convention.** Under $h\mapsto a^2h$ the same immersion has shape operator $B/a$, extrinsic curvature $k/a^2$ and energy multiplied by $a^{2-p}$. Thus $E^{p,k/a^2}_\gamma(a^2h)=a^{2-p}E^{p,k}_\gamma(h)$. Apply this simultaneously to both metrics and $g$ with $a=b$. This reduces the proof to curvature $-1$ and $0<k<1$, renaming $k/b^2$ as $k$. The projections are unchanged under constant scaling and norms change by fixed equivalences. No separate rescaling, volume fixing, or comparison across exponents occurs.

## 2. Inputs and the signed measurements

Write $s=\sqrt{k}$, $c=1-k$, $d_0=\operatorname{arctanh}s$, and use $\Delta=\operatorname{div}\nabla$. We use two prior inputs from [H.-M. Yu, PC-15662, pinned proof](https://github.com/hmyuuu/OP/blob/f3145921b4ff1cea0661f2ed44cc25b0803bbd90/problems/pc-015662-infinitesimal-rigidity-marked-k-surface-p-energy-spectrum/proof.md), abbreviated Y. They concern a hyperbolic ambient metric. We specify the input carefully since arbitrary noncompact disk integrals are not among the data.

**Geometric input (Y §§3.1–3.4).** On a totally geodesic plane $D$ in hyperbolic three-space use the two disjoint lines of Y, at their fixed positive distance with four distinct ideal endpoints. Mark the midpoint $o$ of the common perpendicular. Independently rotate the two disjoint exterior half-planes through small angles $t_1,t_2$ and interpolate on fixed disjoint strips as in Y. For $I=\varnothing,1,2,12$, turn on just the indicated rotations. Over each smoothed reference take the small normal graph at height $d_0+u_I$ with $\det B=k$. Denote these parametrized disks by $Y_I$. In particular $Y_\varnothing$ is the parallel plane. We use all orientation-preserving placements $G$ and signs $\epsilon_I=(-1)^{|I|}$.

The geometric part of Y supplies, at each fixed pair of angles and placement, four **closed** configurations, possibly disconnected, indexed by $I$, along a sequence of cuff lengths $R\to\infty$. Each component gives an allowed oriented marking. We need the following features of that construction.

1. The parameter metrics are hyperbolic. The reference maps, on lifted unit charts, are uniformly close in fixed jets to geodesic inclusions. Their errors can be made small by choosing small angles and taking large $R$. They coincide on unchanged cut pieces off fixed collars of switched curves. The total length involved per switch is $O(R)$.
2. With $D_R=10\log^2 R$, outside the three aligned disks of radius $30D_R$ one can pair terms of opposite signs at a switch whose curves are at distance at least $D_R$ in both configurations. On these disks the cut pieces regroup into three sheets, with identifications extending to radius $95D_R$. On the central sheet the references converge on compact sets to the indicated model. Each other sheet is unchanged locally by the other switch. On the central sheet, at radius $r_D=d_D(o,\cdot)$ outside a fixed ball one can pair by a switch on whose unchanged side the point lies at distance at least $r_D-C$ from the line. This follows from the disjoint closed exterior arcs at infinity and holds uniformly for the approximating lines.
3. With a suitable angle sign, the single-bend normal speed on the parallel plane at angle zero is

$$
 J_i(z)=\frac{1+z(\arctan z+\pi/2)}{\pi},\qquad z=\sinh(\text{signed distance to line }i).
 \tag{3}
$$

Here the exterior has positive sign. This is Y (9), the solution of $(-\Delta_D+2)J_i=0$ differing boundedly from $z_+$. In particular $J_i>0$, since for $z<0$ one has $|z|\arctan(1/|z|)<1$.

For the first two facts Y uses the long-cuff and prescribed-foot construction, finite covers of the parameter surfaces isolating one encounter, and cross-gluing. The tolerance refinement can be checked in [Liu–Sun §§2.2–2.4](https://arxiv.org/pdf/1610.03937) and [Sun §2](https://msp.org/gt/2015/19-4/gt-v19-n4-p10-s.pdf), with [Kahn–Marković, Definition and Theorem 2.2](https://arxiv.org/pdf/0910.5501). We use the construction in Y as a cited result. Only lifts in the fixed hyperbolic metric are used to choose these markings. Their quasi-Fuchsian property in the problem is independent of the perturbed metric. In particular there is no assertion that a chosen plane descends to a closed surface. Smooth local control of the references to any fixed order follows from the barycenter construction there.

**Scalar separation input (Y §§2, 4–6).** Suppose a smooth tensor has zero integrated trace and gives zero for the plane identity Y (5) at all placements and all small angles, using the first variation densities Y (2) on the TT part and Y (3) on the conformal part after removing Lie derivatives. Then its solenoidal projection is TT. To see the exact scope, decompose it as $\mathcal L_Vg+2fg+h_{\rm TT}$ by Y (4). The trace integral gives $\int f=0$. Y §4 averages rotations to kill the TT term and isolates each positive scalar Laplace mode. The two bend derivatives and translated tests of Y §§5–6 preclude each such mode by the nonzero Wronskian in Y (19). Hence $f=0$. We will identify the needed signed functionals by limits of the same closed sums, so that integration by parts on a single infinite sheet is never required. This scalar input is used only to identify the finite-dimensional space as TT and to obtain the pure-trace consequence.

The new steps are a uniform **two-metric** remainder for these sums, an adjoint reduction for all tensor directions, and an elliptic operator extracted from the bent sheets. We give the details next.

## 3. Controlling the nonlinear remainder without an area factor

Let $F_R(h)$ be the signed sum of the four total energies of the closed configurations. We claim that on a fixed small $H^{12}$ neighborhood,

$$
 |d^2 F_R(h)[a_1,a_2]|\le C\|a_1\|_{H^{12}}\|a_2\|_{H^{12}} . \tag{4}
$$

All constants can be taken uniform in the placement and small angles, for sufficiently far terms of each sequence. A bound on a single integral proportional to its area would be insufficient.

Here are analytic details of the claim. Use the reference normals and exponential map of **$g$** for graph coordinates even when solving for the metric $h$. The differential of the determinant in height at a geodesic reference for $g$ is $sc(-\Delta_D+2)$, since the parallel plane has metric $c^{-1}g_D$ and shape $sI$. This model inverse is uniformly bounded from local $C^{j,\alpha}$ to $C^{j+2,\alpha}$ on the closed parameter surfaces, using suprema on unit charts of their universal covers. The maximum principle controls the sup norm and interior Schauder estimates on lifts give the rest. On the plane the same assertion follows by exhaustion and comparison with the proper barrier $(\cosh r_D)^{1/2}$. The latter is a strict supersolution with a positive relative margin, also under small perturbation.

For clarity take $j=3,\ \alpha=1/4$. The graph determinant is a local smooth expression in the reference jets, height through order two, and metric through order one evaluated at the graph. Differentiating twice in height or metric takes at most two additional metric derivatives. Sobolev embedding $H^{12}\subset C^{10,1/4}$ leaves room for the indicated Hölder norms and one more differentiation for local Lipschitz bounds. In normalized charts the differential in height divided by $sc$ is uniformly close to $-\Delta_D+2$ on a small ball. Contraction with the model inverse gives the small height with positive shape operator and twice differentiable dependence on metric, uniformly in the indicated norms. Equivalently, differentiate the equation and use the perturbed inverse for each derivative. These graphs give the prescribed representatives by the homotopy of the graph and the uniqueness in the problem. The hyperbolic reference holonomies and the selected sides have not changed.

For unit $a_i$ compare heights across a single switch on the common cut pieces. Away from a fixed collar the difference solves the homogeneous linear equation obtained by integrating the height differential between the two solutions. Fix $\beta=3/2$. In distance $l$ to a lifted line the model satisfies

$$
 (-\Delta_D+2)e^{-\beta l}=(2-\beta^2+\beta\tanh l)e^{-\beta l}.
$$

Outside a fixed collar the margin is positive also for the perturbed operators. Comparison bounds the difference by a constant times the sum of these exponentials over lifts of the changed curves. Use the periodization on the first surface, restricted to the common piece, enlarging the constant to cover the collars. Convergence follows by orbit counting on each fixed surface. The weight is comparable on unit balls and interior Schauder estimates give the same bounds in local jets. For a metric derivative of the difference subtract the two differentiated equations. The source consists of differences of coefficients or metric forcing terms evaluated on the two graphs, times bounded fields. It is bounded in local Hölder norms by the same weight, using the height estimate. The positive relative margin absorbs this source. Repeating once for the mixed derivative works because the extra products contain at least one already estimated difference. Thus the estimate applies to the first and second metric derivatives of local energy densities, relative to parameter area. There is no need to differentiate the choice of pairing.

Unfolding the weight where the changed curves are at distance at least $D_R$ costs at most

$$
 CR\int_{D_R}^{\infty}e^{-\beta l}\cosh l\,dl=o(1).
$$

For a finite set of possible pairings one simply sums these bounds. In the aligned disks use the single-line comparison for the central sheet on the common side of the far line. On each auxiliary sheet pair by the switch that leaves the reference unchanged there. To control the outer boundary on the larger disks add a multiple of $(\cosh r_D/\cosh(95D_R))^{1/2}$. The same margins apply to the derivative equations. Interior estimates may use a fixed buffer of a few units at each step, changing only constants. The paired density bound on the inner disks is therefore

$$
 C\left(e^{-\beta r_D}+e^{-65D_R/2}\right).
 \tag{5}
$$

The first term is integrable on the plane and the second has integral $o(1)$ since $65/2>30$. This proves (4). The identical argument for first derivatives gives convergence at $g$ by pointed local convergence of the equations, uniqueness of the bounded solutions and (5). Denote the limit of $dF_R(g)q$ by $\ell_{t,G}(q)$, $t=(t_1,t_2)$. It is continuous in placement and angles on smooth fields by the same compact convergence and uniform tail bound. It kills Lie derivatives by the closed identities. Applying Y's closed first variation formulas to the same sums identifies it with the functional in the scalar separation input.

Since $F_R(h')=F_R(h)$, integrate the first derivative on the segment and compare with $dF_R(g)$ by (4). Passing to the limit gives

$$
 |\ell_{t,G}(q)|\le C R_m\|q\|_{H^m}. \tag{6}
$$

We also have

$$
 \left|\int_X\operatorname{tr}_g q\,dV_g\right|\le C R_m\|q\|_{H^m}. \tag{7}
$$

Indeed take the almost Fuchsian equidistributing sequence of [Alvarez–Lowe–Smith (ALS), Theorems 2.12, 2.17 and §5.2.1](https://arxiv.org/pdf/2412.14389) as in Y §2. At $g$ the normalized lifted area tends to Liouville probability and the shapes converge uniformly to $sI$ with bounded lifted jets. Use the same graph argument, now over the actual $g$-representatives at height zero, whose intrinsic curvature is $-c$. This gives the uniform second derivative bound **after division by their $g$-areas**. On this sequence the normalized first variation tends to $s^p$ times the mean of the ambient sectional curvature variation divided by $c$, by Gauss–Bonnet and $\dot H\to0$ under the determinant constraint. Explicitly, $2H\dot H=\operatorname{tr}((B-HI)\dot B)$ and $\dot B$ is uniformly bounded. Averaging over planes gives $D\mathrm{Scal}_g(q)/6$. Its integral is $2\int\operatorname{tr}_g q$ since $\mathrm{Ric}=-2g$ and the other terms are divergences. The resulting coefficient $s^p/(3c\,\mathrm{Vol}_g X)$ is nonzero, proving (7). For a tensor in the common first variation kernel the left sides of (6) and (7) vanish exactly.

## 4. An adjoint formula and a sheet with shear

Work first on a closed $g$-surface. Let $M_q$ be the metric derivative of the shape endomorphism with immersion fixed, $v$ the normal speed, and $L$ the Jacobi operator for the determinant. With intrinsic derivatives on the surface,

$$
 \dot B=M_q-\nabla^2 v+v(I-B^2),\quad
 L v=-(\operatorname{adj}B):M_q,\quad
 L=-(\operatorname{adj}B):\nabla^2+2cH .
$$

These follow from normal variation and differentiation of the determinant. The area derivative divided by area is $\operatorname{tr}_S q/2+2Hv$, and $\dot H=\operatorname{tr} M_q/2-\Delta v/2+(1+k-2H^2)v$. Codazzi gives $\operatorname{div}(\operatorname{adj} B)=0$, so $L$ is self-adjoint. Solve

$$
 Lw=2H^{p+1}+pH^{p-1}(1+k-2H^2)-\tfrac p2\Delta(H^{p-1}).
 \tag{8}
$$

Integration by parts gives the density of the first variation in the form

$$
 H^p\operatorname{tr}_S q/2+
 \left(\tfrac p2 H^{p-1} I-w\operatorname{adj}B\right):M_q .
$$

In an orthonormal tangent frame the terms of $M_q$ involving derivatives of $q$ are
$\tfrac12(\nabla_n q_{ij}-\nabla_i q_{nj}-\nabla_j q_{ni})$.
Indeed one may vary $-\langle n,\nabla_i e_j\rangle$ with the immersion fixed and then raise an index. Integrate the tangential derivatives by parts on the closed surface. Thus for some smooth zeroth-order tensor coefficient $C_I$ the limiting signed functional is

$$
 \ell_{t,G}(q)=\sum_I\epsilon_I\int_{Y_I}
 \big(C_I : G^*\widetilde q+D_I : \nabla_{n_I}G^*\widetilde q\big)\,dA_I,\qquad
 D_I=\tfrac p4 H^{p-1}I-\tfrac12 w\operatorname{adj}B .
 \tag{9}
$$

The tilde denotes lifting to the universal cover. The tangent tensor $D_I$ is extended by zero on the normal. Formula (9) means a **common parameter cutoff followed by a limit**. The isolated integrals need not exist. To justify the limit, $C_I$ is obtained from shape, frames, $w$ and their first derivatives by the preceding integrations. The coefficient $w$ has uniform local bounds by (8), and comparison of (8) across a switch gives (5) for differences just as for the metric derivative equations, using the bounds for shape jets in the source. The same reasoning at $g$ works for every fixed number of spatial derivatives by elliptic regularity. For convergence on the expanding disks only finitely many bounded jets on the closed surfaces are needed. All-order estimates in §5 refer to the smooth limiting models. On the model disks $w$ is the bounded solution. In particular, on the common side far from a line the paired positions, tangent frames in local gauges, area factors and coefficients in (9) agree up to $O_j(e^{-\beta r_D})$ through any fixed order $j$ in unit charts, when that line is at distance at least $r_D-C$. For positions use ambient bounded-geometry charts. This proves (9) by the closed sum limit. The model coefficients are smooth on compact sets in the angles, since at $g$ rotating an exterior is an isometry and the equation in reference coordinates has smooth uniform parameter dependence.

On the parallel plane the values from (8) and (9) are

$$
 w_0=\frac{s^{p-2}(2s^2+pc)}{2c}>0,\quad
 D_0=-\frac{s^{p+1}}{2c}I,\quad
 D_I^\circ=\frac w2(B-HI).
 \tag{10}
$$

Here the circle denotes the tangential trace-free part. Choose $Y_1$ as the distinguished disk. At its parameter point $o$, for sufficiently small $t_1>0$, $D_1$ has both nonzero trace and nonzero trace-free part. In fact the shear derivative is $-\nabla^2J_1+cJ_1 I$ at the parallel plane. Using (3), $\nabla^2z=czI$, $|\nabla z|^2=c(1+z^2)$ and $J_1''=2/(\pi(1+z^2)^2)$, the two diagonal entries of the Hessian differ by $2c/(\pi(1+z^2))$. Continuity now gives the assertion. The trace and shear will detect three independent tangential components as we rotate around a normal.

## 5. Extracting an elliptic operator

### 5.1. Choice of centers and weights

Let $m_t=Y_1(o)$, $N_t=n_1(o)$ and $D_t^*=D_1(o)$, with the star here simply labeling the selected value. Choose $(t_1,t_2)$ in a small box about $(\tau,3\tau)$, $\tau>0$ small. The midpoint gives $J_1(o)=J_2(o)>0$. The center $m_t$ stays a positive distance from the other three disks. Indeed relative to the parallel plane the normal separations to first order are
$t_1J_1(o)$, $t_1J_1(o)-t_2J_2(o)$, $-t_2J_2(o)$ for $\varnothing,2,12$. This proves separation locally by the normal graph representation. Points escaping to infinity cannot approach the center, since the references on the exteriors are bounded rotations of the original plane about fixed axes, the interpolations move points by bounded distance on the strips and the graph heights are bounded. More precisely distances from a bounded center are $r_D+O(1)$ uniformly, by comparing with one of finitely many isometric images at each point.

Use centers $y_{t,a}=\exp_{m_t}(aN_t)$ for small $|a|$, with a smooth oriented frame at $m_t$ transported along this geodesic. For $x\in X$, fix a lift $\tilde x$ and average the orientation-preserving isometries $G$ taking $y_{t,a}$ to $\tilde x$ with differential specified by a uniform oriented frame there. Denote the induced isometry from $T_{m_t}$ to $T_{\tilde x}$ by $U$, including the short parallel transport. Use Haar probability $dU$ and identify output tensors with tensors at $x$. Take a smooth nonnegative angle density $\omega$ of integral one supported inside the box, and $\chi$ smooth supported in the offset interval and equal to one near zero. Define

$$
 Tq(x)=\int\omega(t)\chi(a)(-\operatorname{sgn}a)
       (U_*D_t^*)\,\ell_{t,G}(q)\,dU\,da\,dt .
 \tag{11}
$$

This is independent of lifts and local frame choices. The offset sign compensates for $\epsilon_1=-1$. By (6) its $L^2$ norm is bounded by $C R_m\|q\|_{H^m}$. We show $T$ is a pseudodifferential operator of order $-2$ whose symbol is positive definite on $\{Q:Q(\xi^\sharp,\cdot)=0\}$ for every $\xi\ne0$.

### 5.2. Why remote parts give smooth kernels

We give details, including the noncompact tails. Put $l_I=d(y_{t,a},Y_I(v))$ for a parameter point $v$. There is a fixed small central patch around $o$ outside which the surface gradients of $l_I$ are bounded below uniformly for all four disks. At zero angles and offset this follows on compact annuli from the parallel-plane distance formula
$\cosh l=\cosh^2 d_0\cosh r_D-\sinh^2 d_0$.
For a uniform assertion at large distance, each disk has $|B|_{\rm op}\le b_*<1$ for small angles. Along a unit surface geodesic the ambient distance satisfies, away from zero,

$$
 l''\ge \coth l\,(1-(l')^2)-b_*\sqrt{1-(l')^2}.
$$

From a closest point one has initial derivative zero, or right derivative one when the center is on the sheet. For $0\le l'\le\delta$ with $\delta>0$ small the right side is uniformly positive. Thus the derivative reaches $\delta$ in bounded time and cannot cross down. A closest point exists by properness and is in a bounded parameter set, and minimizing surface geodesics exist by completeness. This proves the large-distance assertion. On the compact central patch for the other three disks we allow the angle variables as well. At a critical point in $v$ the derivative in a parameter moving the center relative to the disk is the signed difference of the two normal velocities along the joining segment. It is bounded away from zero by the first-order separations just computed. Use $t_1$ for $\varnothing,2$ and $t_2$ for $12$. To justify uniformity as the box shrinks toward zero, such critical points converge to $o$ by compactness and the parallel-plane formula. Their unit joining vectors are normal there in the limit, up to sign. Hence on these disks $l_I$ is a submersion in $(v,t)$ near the patch for all sufficiently small chosen parameters. The offset interval can be shrunk after fixing the angle box.

For any compact portion with $l_I>0$ and this submersion property, the integral kernel after rotation averaging is smooth. Indeed rotations make the radial direction uniform on the sphere, with a remaining average over a circle of rotations. Use $l_I$ as one variable by the submersion theorem and divide by $\sinh^2 l_I$ to obtain the ambient volume density, up to a constant. The weights in the rotation integral, including tensor transports, are smooth. The derivative on $q$ in (9) transfers to this kernel by integration by parts. All these operations are smooth uniformly in $a$ on the compact portions, so the bounded jump weight in $a$ presents no problem.

For the tail, use a smooth bounded-overlap partition in unit charts of $D$ with uniformly bounded derivatives. There are $O(e^j)$ charts in $j\le r_D<j+1$. On each sufficiently remote chart group by a far unchanged line as in §2, valid on the whole chart after enlarging the distance constant. For either pair the difference in **each** fixed kernel derivative on the universal cover is bounded by

$$
 C_\nu e^{-\beta j}e^{-2j},\qquad d(\tilde x,z)=j+O(1),
 \tag{12}
$$

where $z$ denotes the input point. The following details explain why no exponential derivative loss occurs here.

* The change of variable from a chart coordinate to $l_I$ has bounded inverse derivatives after a uniformly finite subdivision, by the lower bound on its gradient and uniform higher derivative bounds. The chart amplitudes and these changes of variable differ by $O_\nu(e^{-\beta j})$ within a pair, by §4. For example choose charts small enough that one derivative stays away from zero on a larger chart and take cutoffs supported inside. The inverse function formula on the larger chart, with zero extension of the cutoffs, gives the difference estimate by differentiation or interpolation of the two close phase and amplitude functions.
* Under the rotation integral one can specify the image direction at $\tilde x$ first, then integrate over rotations of a transverse frame. Use a finite smooth partition of the direction spheres. In frames parallel along each radial segment the isometry acts by exactly the rotation chosen at the center. Radial distance (through positive derivative orders), endpoint unit directions and parallel transport have bounded covariant derivatives of all fixed orders for distances $\ge1$, jointly in the two endpoints. For instance in the hyperboloid model $-\langle x,z\rangle=\cosh l$ has derivatives $O(e^l)$ in unit endpoint charts, giving the distance and direction bounds by differentiation of $\operatorname{arcosh}$ and taking gradients. For transverse unit vectors the mixed Hessian of $l$ equals $-1/\sinh l$ times the transverse transport pairing. A direct uniform bound for transport and its derivatives follows also by differentiating along a moving geodesic. The first covariant derivative of transport is the curvature integral against the perpendicular Jacobi field. This field in parallel frames is

$$
 \frac{\sinh(l-u)}{\sinh l}V_\perp+
 \frac{\sinh u}{\sinh l}W_\perp,\qquad 0\le u\le l ,
$$

with the final vector transported back. Since hyperbolic curvature is parallel, each coefficient integrates to $\tanh(l/2)$. The first derivative is therefore algebraic in transport, radial directions, endpoint velocities and this bounded scalar. Iteration proves the claimed bounds. Thus a small change of the model sheet costs its actual size in the averaged coefficients. No derivatives of a remote point with respect to a large rotation are taken.
* The factor $e^{-2j}$ and the same bound for its differentiated versions come from $1/\sinh^2 l_I$. In these remote charts the change of variables uses only the surface variables. Neither angle nor offset differentiation is needed. Moving the input derivative by parts uses just one further bounded kernel derivative.

There are $O(e^{2j})$ relevant translates on periodizing at any two points in compact lift charts of $X$, by disjoint ball packing in hyperbolic three-space. Summing over charts and translates now costs $O(e^{(1-\beta)j})$ per annulus through every fixed derivative order. This proves smoothness of the remote kernel. It also justifies working chart by chart with the signed sum. Applying a common partition before regrouping gives the same limit as (9) by absolute convergence of paired differences on smooth inputs.

We record one other consequence. For fixed small angles, integrating $\ell_{t,G}$ against an arbitrary smooth compactly supported density in the **whole placement group** gives a smooth functional on $X$ (pairing with a smooth tensor). For compact pieces this follows because evaluation $G\mapsto GY_I(v)$ is a submersion. For the tail disintegrate the density by the image of a fixed bounded model center and a rotation at it. The same proof of (12) works with arbitrary smooth rotation weights. In particular such functionals are continuous in $H^{-2}$.

### 5.3. The diagonal kernel

Only the distinguished sheet near $m_t$ remains. In local tangent coordinates $v\in\mathbb R^2$ centered there with orthonormal differential, use normal coordinates at $x$. For fixed $t,U$ the map from $(v,a)$ to the image point has differential at $(0,0)$ given by

$$
 (v,a)\longmapsto U(v-aN_t).
$$

Indeed changing the center translates the selected point with opposite velocity. Use a small smooth cutoff equal to one near the point. This map is a local diffeomorphism uniformly on the support, after shrinking the patch and offset. The rest is covered by §5.2. In the new variables a derivative in the image normal direction has coefficient $-1$ in $\partial_a$ at the origin. Its other coefficients and the density Jacobian are smooth, with Jacobian one there. Integrating by parts against $\operatorname{sgn}a$ (including the sheet sign) produces a surface term of coefficient **$+2$** at the origin, since $d(\operatorname{sgn}a)/da=2\delta_0$. The rest is an ordinary bounded piecewise smooth volume density with a smooth jump interface. Connection terms are of this latter type.

More explicitly, in polar input coordinates $z=\exp_x(r'\theta)$ the interface is $a=0$ with
$a/r'=-\langle UN_t,\theta\rangle+O(r')$, smoothly up to $r'=0$. Its zero set at $r'=0$ is regular in the rotation variable. Integrating the delta in $a$ over rotations yields $1/r'$ times a smooth function of $(x,\theta,r')$ up to zero. The bounded jump terms give smooth functions of the same polar variables by splitting the rotation integral at that regular level. Successive Taylor terms in $r'$ are homogeneous volume kernels of degrees $-1,0,1,\ldots$ in the input displacement. Their Fourier transforms away from zero have degrees $-2,-3,-4,\ldots$ in dimension three. To see the symbol bounds for the remainder starting at degree $j$, cut into dyadic annuli of radius $u$ near zero and rescale. A frequency derivative of order $l$ costs at most $C_N u^{3+j+l}(1+u|\xi|)^{-N}$ by integration by parts, with the same estimate after smooth base derivatives in local displacement coordinates. Summing proves the corresponding symbol estimates. Thus the order is $-2$.

The leading kernel is obtained by freezing the smooth factors at the selected point and replacing each interface by its tangent plane. In orthonormal coordinates, with transform $\int e^{-iz\cdot\xi}f(z)\,dz$, plane area transforms to $(2\pi)^2\delta^{(2)}(\operatorname{proj}_{(UN_t)^\perp}\xi)$. The normal is uniform with density $1/(4\pi)$ on the sphere. The zero condition for the projected covector is $UN_t=\pm\hat\xi$, with two-dimensional Jacobian $|\xi|^2$. Therefore

$$
 \langle \sigma_{-2}(T)(x,\xi)Q,Q\rangle
 =\frac{2\pi}{|\xi|^2}\int\omega(t)
 \sum_{\pm}\int_{UN_t=\pm\hat\xi}
       |(U_*D_t^*):Q|^2\,dU_\pm\,dt ,
 \tag{13}
$$

where the fiber measures are probabilities. In particular the input and output factors in (11) and (9) coincide in the symbol. For a tangential matrix $D=d_0'I+\mathrm{diag}(d_1',-d_1')$ in principal axes, both coefficients are nonzero by (10) and the shear computation. Write the tangential block of $Q$ with half-trace $u$, half-difference $v$ and off-diagonal $w'$. The fiber average in (13) is

$$
 4(d_0')^2|u|^2+2(d_1')^2(|v|^2+|w'|^2).
$$

This proves positivity on every nonzero solenoidal symbol. Using an umbilic disk as the distinguished sheet would lose the last two components.

## 6. Finite-dimensional reduction and nonlinear conclusions

Let $\mathcal D V=\mathcal L_Vg$. The symbol of $\mathcal D$ is injective. Solving the elliptic normal equation for $\mathcal D^*\mathcal D$ gives $P=I-\mathcal D(\mathcal D^*\mathcal D)^\dagger\mathcal D^*$, with inverse on the complement of the kernel. It is of order zero, bounded on each Sobolev space, with principal projection onto the tangential block in (13). Every $\ell$ and $T$ kill $\mathcal D V$. The integrated trace does as well. For the elliptic argument add a complementary block as follows.

$$
 \mathcal A=PTP+(I-P)(1+\nabla^*\nabla)^{-1}(I-P).
$$

This is elliptic of order $-2$ on all symmetric tensors by (13). The standard elliptic parametrix and compact Sobolev inclusion give a finite-dimensional smooth kernel and, on solenoidal $u$,

$$
 \|u\|_{H^{-2}}\le C\big(\|Tu\|_2+\|u\|_{H^{-3}}\big).
 \tag{14}
$$

Indeed an order two parametrix maps $L^2$ to $H^{-2}$ with smoothing remainder, and $\mathcal Au=PTu$ on this subspace. The use of projection and a parametrix is related to the geodesic approach of [Guillarmou–Lefeuvre, §3](https://arxiv.org/pdf/1806.04218). The operator and order here come from the surface calculation.

Let $K$ consist of smooth solenoidal tensors killed by every $\ell_{t,G}$ for all sufficiently small angles in our fixed construction and by integrated trace. They are killed by $T$, so $K$ is finite-dimensional. By the scalar separation input in §2 they are TT. In particular, the finite-dimensional conclusion itself only needs the geometry of Y, even if one omits the scalar separation step. The same limit argument includes in $K$ the solenoidal projection of every tensor in the common first variation kernel, proving part 1.

On the finite-dimensional smooth nullspace of $T$ in the solenoidal subspace, a finite list of smooth functionals $L_i$ suffices to cut out $K$. Indeed take integrated trace and all smooth compact placement averages from §5.2 at fixed angle pairs. Their joint vanishing implies pointwise vanishing in placement by continuity. Select a finite spanning list of restrictions in the dual of this nullspace. Each $L_i$ is bounded on $H^{-2}$ and satisfies the bound from (6) or (7). This smoothing step avoids treating individual surface periods as continuous on negative Sobolev spaces.

For solenoidal $u$ orthogonal to $K$ the last term of (14) can now be replaced by $\sum_i|L_i u|$. Otherwise a sequence of unit $H^{-2}$ norm with all the tests and $Tu$ tending to zero has a subsequence converging in $H^{-3}$, then in $H^{-2}$ by (14). Its limit is smooth by ellipticity, belongs to $K$ and annihilates $K$ under distributional pairing, a contradiction. Apply this estimate to $u=(P-\Pi_K)q$. The tests and $T$ have the same values on $u$ as on $q$. Equations (6) and (7) prove (1).

For pure trace $q=2fg$ one has $\Pi_K q=0$ and $D\mathrm{Scal}_g(Pq)=D\mathrm{Scal}_g(q)=4(3-\Delta)f$. The first equality follows from constant scalar curvature. Inverting $3-\Delta$ from $H^{-2}$ to $L^2$ gives $\|f\|_2\le C\|Pq\|_2$, as required in (2).

Finally put $B_*=P-\Pi_K$. For $d>0$ under the first bound of (2), Sobolev interpolation and (1) give

$$
 \eta d\le \|B_*q\|_2
 \le C\left(R_m\|q\|_{H^m}\right)^{M/(M+2)}
 R_M^{2/(M+2)} .
$$

Use $R_m\le C r^{1-m/M} R_M^{m/M}$ and $\|q\|_{H^m}\le C d^{1-m/M} R_M^{m/M}$ to get

$$
 d^{m+2}\le C_{\eta,M}r^{M-m} R_M^{2m+2}. \tag{15}
$$

If $d\ge\eta r^A$ and $r>0$, then $M-m>A(m+2)$ makes (15) impossible for sufficiently small $R_M$. This proves Theorem 2. For the last consequence there, instead interpolate between $H^{-2}$ and $H^m$ with $\|q\|_{H^m}\le Ld$, obtaining $\eta d\le C(R_m Ld)^{m/(m+2)}(Ld)^{2/(m+2)}$. The stated threshold follows.

All uses of smallness concern the common comparison neighborhood, the angle box in the auxiliary construction, or the explicit hypotheses in the statements. In particular the proof has never divided the energy of one metric by a metric-dependent scale before comparing the two.
