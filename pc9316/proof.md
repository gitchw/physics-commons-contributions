# One spiraling Euler configuration suffices in the planetary limit

## 1. Statement and strategy

**Theorem (PC-9316).** There is an ε > 0 such that, if the three labeled positive masses satisfy m₂/m₁, m₃/m₁ < ε, then for each fixed energy h < 0 there is a J₀ > 0 such that for **each** 0 < |J| < J₀, **every** free homotopy class on the oriented shape sphere with the three binary points deleted is realized by a collision-free solution periodic modulo rotations at energy h and angular momentum J. J₀ can depend on the masses and h.

The result is existential. No lower bound on J₀, uniformity of J₀ in the masses, bound on period, inertial closure or zero-momentum conclusion is asserted.

Moeckel and Montgomery [MM, Theorems 1–2] proved the near-equal-mass result by producing long syzygy blocks for **each** middle body and joining a finite selection via near-triple-collision passages. Equal masses give isosceles subsystems for the construction of the blocks. Their persistence uses the intersection properties of the invariant manifolds. More generally the spiral construction of Moeckel [M, §3] uses a complex normal pair at the selected Euler point and suitable Lagrange–Euler connections. The complex pair can disappear at the heavy-middle point [F, Fig. 2 and Prop. 5]. Wu [W, Theorem A] even excludes three consecutive heavy-middle syzygies for sufficiently dominant masses at zero momentum and nonpositive energy. Those are raw syzygies. Deleting a pair of repeated letters preserves the reduced class.

Here the two generators come from the **two ends of a single collinear ordering**. At zero momentum use a collinear ejection from triple collision to either adjacent binary, followed by its time reverse. The collinear orbits are auxiliary. Near each binary we match two spirals off the collision set, on either side of it. A third, neutral passage uses the homothetic orbit. The same approach path from an equilateral shape is used throughout, so any winding on that path contributes only a common change of base point. This replaces the need for the other two Euler spirals. We give the intersection and small-momentum arguments below, including the issues of tangencies and exceptional masses. No almost-every-mass assertion is used as an all-mass assertion.

### Conventions

Work in the center-of-mass frame with gravitational constant one. Normalize the heavy mass to 1 by units and write the others as δa, δc with a+c=1, a,c>0. Divide both kinetic and positive potential energy by δ, and use the corresponding mass metric and momentum. These changes rescale energy and angular momentum by positive factors depending only on the masses and units. Write h,J for the rescaled values. It suffices to prove the claim for all sufficiently small δ, uniformly in a,c, then use half that upper bound for ε.

We use the usual analytic stable manifold theorem at a hyperbolic equilibrium, uniqueness and continuous dependence for smooth ODEs, and elementary properties of Brouwer degree (homotopy off the boundary, product, nonzero degree implies existence). Intersections counted with local nonzero degree need not have invertible derivative.

## 2. Two limiting flows

All estimates below are analytical. The auxiliary scripts and their discrete slopes play no role in the proof.

Here are details of the blow-up used in [M, §2] and [MM, §2]. Let r be the mass norm of the configuration, s its unit direction modulo common rotation, v = √r dr/dt, j = J/√r, and use the time derivative prime = r^(3/2) d/dt. Let w = s′ in the quotient metric, U the positive potential at unit norm. Then

    r′ = rv,     j′ = −vj/2,
    (v² + j² + |w|²)/2 = U(s) + hr,
    v′ = (|w|² + j²)/2 + hr.

At j=0 the shape equation is

    D w/dτ = grad U − vw/2,      s′ = w,

where D is covariant differentiation and τ is the rescaled time. These follow by differentiating the radial and unit-direction decomposition of Newton's equations. In detail, before quotienting, write Q = rS, |S|=1. The unit-sphere velocity S′ has vertical component j iS and horizontal component lifting w. Its covariant derivative is the sphere gradient of U minus vS′/2. Horizontal projection gives the displayed equation at j=0 and an extra smooth term linear in j and w in general. In particular each central shape with w=0 stays fixed for arbitrary r,j. The shape space is the complex projective line of the two complex Jacobi coordinates. Reflection is complex conjugation in real Jacobi coordinates.

At J=0 the two faces used below are

* j=0, r≥0 (ordinary motion when r>0),
* r=0 with j variable (rescaled zero-energy motion).

They meet in C, given by r=j=0. All statements on these faces are after rotation reduction. On C, v increases strictly along every nonconstant orbit. At a critical shape s the two rest points have v = ±√(2U(s)). Use L₊, L₋ for the two equilateral **ejection** points, E for an Euler ejection point, and a star for collision (negative v). On C a shape Hessian eigenvalue H gives characteristic equation

    λ² + (v/2)λ − H = 0.

On the ordinary face the extra eigenvalue is v, on the second face it is −v/2. At the equilateral points both shape eigenvalues of the Hessian are positive. At an Euler point one is positive along the collinear arc and one negative across it. Below we verify the signs needed here.

For clarity about compactness on C, binary shapes can be included temporarily by local Levi-Civita regularization. In a complex coordinate x centered at a binary, the metric is conformal and U = k(x)/|x| + smooth with k smooth positive, by using the ratio of the binary and outer Jacobi vectors. With metric momentum p the shape equations are Hamilton's equations for

    K = |p|²_g⁻¹/2 − U + v²/2 = 0

with v treated as a parameter and with extra damping −vp/2. Put x=z² with the cotangent lift P=2 conjugate(z) p and multiply the vector field by |z|². On K=0 the Hamiltonian part becomes that of |z|²K. Its kinetic term is a smooth positive multiple of |P|², the damping becomes −|z|²vP/2, and dv/d(new time) = |z|² |p|²_g⁻¹/2 is smooth and positive at z=0. There P≠0 and z crosses zero regularly. The sign identification (z,P) ~ (−z,−P) is free there. Thus any bounded closed v-slab is compact after inclusion of these points. One may interpolate the positive time change away from the binaries. In particular shape still projects continuously to the sphere with the binary points filled in.

The only noncollinear critical shapes are the equilateral pair. Indeed the three squared mutual distances are local coordinates up to the single linear unit-inertia constraint there. The function t ↦ 1/√t is strictly convex and the same pair weights occur in that constraint and in U. This gives the unique minimum in squared distances and positive shape Hessian. On each collinear ordering arc the potential is a sum of positive multiples of secants of shifted angle in real orthonormal Jacobi coordinates, with positive denominators. It is strictly convex with infinite endpoints. The transverse Hessian is negative since moving the squared distances toward the equilateral point decreases U to first order in that displacement. More explicitly, the Gram matrix of two real planar Jacobi vectors has trace one and is rank one on this boundary. The segment toward the equilateral Gram matrix enters the interior with determinant of positive first derivative. Its parameter is therefore a positive multiple of squared transverse displacement to leading order, with tangential displacement of that same order. At a collinear critical point the tangential derivative vanishes. This also verifies hyperbolicity on C.


## 3. Getting to one light-middle Euler point

### 3.1. A crossing on C

We give the topological argument needed here to specify precisely the strength of the Lagrange–Euler intersection. Compare [M, discussion of Proposition 2]. Start with a small analytic circle in the two-dimensional unstable manifold of L₊ on C cutting all its outgoing trajectories locally, for example a sufficiently small positive level of v−v(L₊). The shape projection of the unstable tangent plane is invertible by the characteristic equation. The level is regular there since v′=|w|²/2 and the linear map from unstable shape displacement to w is positive definite. The projected circle winds once in the sphere minus the **two equilateral points**, with binaries filled. All subsequent projections remain in this cylinder since v > v(L₊) implies U ≥ v²/2 > U(L₊).

Stop trajectories when they reach a large level v=V above all rest values. There the shapes lie in arbitrarily small disjoint disks about the binaries. The stopped flow is continuous, since v is strictly increasing even if its derivative vanishes momentarily. Every orbit failing to reach V converges to an Euler ejection point. Indeed compactness and monotonicity put its connected limit set among the finitely many rest points. The unstable branches on C from any such E are collinear by invariance and dimension, and both reach V. They stay in the closure of that ordering arc, also through a regularized bounce, and cannot converge to another rest point there.

We detail two useful consequences.

1. Near a trajectory tending to E, the only trajectories failing to reach V belong locally to the same stable sheet. To see this, flow into a small hyperbolic box at E. Any sequence tending to that initial condition and exiting the box has exit times tending to infinity and exit points accumulating on the local unstable branches. This follows by taking backward limits of the portions in the box, using that only the local unstable manifold stays there for all negative time. Both exits reach V in bounded additional time, also for nearby points. This proves the assertion. The same reasoning shows that along such a sequence, at times tending to infinity, stopped limit shapes lie on that closed arc, including E and the stopped endpoints. Indeed before exit the backward limit argument applies, and after exit use the bounded flight to V.
2. On the initial circle the exceptional set of trajectories failing to reach V is closed and locally the zero set of one analytic function, by the stable manifold theorem, a finite-time flow and the preceding observation. It is finite. Otherwise a whole interval, then the connected circle by analytic continuation and local closedness, would tend to one E. A finite cover by local stable patches then gives uniform convergence to E, contradicting winding. Analytic charts at regularized binaries can be used for the finite transitions, since section maps do not depend on positive time changes.

At least one exceptional intersection for a **light-middle** E changes sign across the stable sheet. Otherwise perturb the circle in small disjoint neighborhoods of all its light-middle contacts to miss them. In local stable defining coordinates, add a small bump toward the side on which both neighboring arcs lie. By point 1 this creates no new exceptional trajectories. The perturbed loop still winds once. At all sufficiently late times its connected stopped projection must lie in the union of a small disk-like neighborhood of the closed heavy-middle arc and a disjoint small disk about the remaining binary. This follows by compactness of the initial loop, point 1 at remaining exceptional points, and continuity up to V elsewhere. Choose V and these neighborhoods so the disks at its level fit inside this union, which avoids both equilateral shapes. Either component kills the winding, a contradiction.

Fix such a sign-changing connection from L₊ to E. Its shape path, with its limits included, will be denoted by P. For its use as a common base path we must still rule out actual binary points on P.

### 3.2. Uniform estimates, including very unequal light masses

Let R be the vector from the primary to the center of the lights, D the vector between the lights, d=|D|, b=ac and B=(1+δ)^(−1/2). At unit norm

    B² |R|² + b d² = 1,
    U = a/|R−cD| + c/|R+aD| + δb/d.

In particular U ≥ B + δb/d by convexity in squared distances, since the weighted mean of the squared primary distances is |R|²+bd² ≤ 1+δ. Let S=b δ^(2/3), K=9/4. For both light-middle points and all sufficiently small δ we have

    B ≤ U(L₊) ≤ U(E) ≤ B + K S.

Indeed order the lights so R,D point the same way on that arc. Put R₀=|R|. The first two terms sum exactly to

    1/R₀ + b d² / [R₀ (R₀−cd)(R₀+ad)].

Use the trial d=(δ/3)^(1/3) and R₀=B⁻¹√(1−bd²). After subtracting B and dividing by S the trial value tends to 3^(4/3)/2 < K. Uniformity follows because the displayed correction already factors out b, and (1−bd²)^(−1/2)−1 = bd²(1/2+O(bd²)). E minimizes on the arc. Conversely 1/R₀ ≥ B(1+bd²/2), so d(E)=O(δ^(1/3)) uniformly, and d(E) ≥ δ^(1/3)/K.

Both light-middle E are spirals. For the relative angle φ between R,D the quotient metric coefficient is b d²(1−bd²), by minimizing over common angular velocity. At φ=0 the angular second derivative of U is

    b R₀ d [(R₀+ad)^(−3) − (R₀−cd)^(−3)].

Dividing by that metric coefficient gives H → −3 uniformly since a+c=1 and d(E)→0. There is no mixed derivative by reflection. Thus v(E)²/4+4H<0. Write the normal eigenvalues as −σ ± iω with σ,ω>0.

We now exclude binaries on P. Along any smooth piece of this connection, with shape arclength ℓ,

    dv = √((U−v²/2)/2) dℓ.

Use one-sided integrals at a possible binary. The available increase of v is at most KS/(7/5) for small δ since v(L₊) ≥ √(2B) > 7/5. For x=|R−cD|, the primary distance of the light of weight a, we have dℓ ≥ B√a |dx| by the center-of-mass metric (subtracting translation decreases the weighted heliocentric squared norm by at most a fraction δ/(1+δ), then minimize over rotation). Also

    U − v²/2 ≥ a/x + B c^(3/2) − B − KS ≥ a(1/x − 2)

for small δ, since 1−c^(3/2) ≤ 3a/2. The initial equilateral distance tends uniformly to 1, as its square is (1+δ)/(1+δb). Reaching zero would cost at least B a π/4 in v, by integrating from x=1/2 to 0. This exceeds KS/(7/5) uniformly. Exchange a,c for the other primary binary.

For the light-light binary put u=d/δ^(1/3). We have dℓ ≥ √b |dd|. On any segment with v²/2 ≤ B+kS the cost of traversing 0 ≤ u ≤ 1/k is at least

    S I(k),    I(k) = ∫₀^(1/k) √((1/u − k)/2) du = π/(2√(2k)).

Indeed use U ≥ B + δb/d. This estimate requires only traversal, with no monotonicity of u. If the orbit hits the binary, its subsequent trip to E costs at least S I(K) by the lower bound on d(E). Hence up to that hit we have

    v²/2 ≤ B + [K − (7/5) I(K)] S < B + (5/4) S.

The incoming leg starts at u>4/5 and costs at least S I(5/4). But I(K)+I(5/4) > K/(7/5), impossible (both strict comparisons already follow from π>3.14). This proves that P avoids all punctures. The argument retains the factor ac even as a or c tends to zero.


## 4. Three collinear passages with transverse cores

Stay on the ordinary j=0 face in the ordering of E. We need three reversible collinear orbits from E to E∗, and transversality **within the collinear subsystem** on a section through the midpoint. One is Euler's homothetic orbit. For the other two, choose either adjacent pair. We give the construction and derivative test, including the moving binary time.

Use orthonormal real Jacobi coordinates X,Y, with X the positive scaled separation of that pair and Y the scaled distance out to the third body, oriented so Y>0. In the ordering cone the potential is

    U_phys(X,Y) = A/X + D₁/(Y−d₁X) + D₂/(Y+d₂X),

with positive constants and D₁d₁=D₂d₂ by the center of mass of the pair. Thus the diagonal second derivatives are positive and the mixed one is strictly negative for X>0. Also Ÿ<0. Put (X,Y)=r(cos θ,sin θ), with θ increasing toward the chosen binary and V(θ)=r U_phys.

### 4.1. A half orbit

Minimize the integral of kinetic plus positive potential over unit time in the closed cone, starting at the origin and ending on X=0 with Y free. A finite test path is obtained with both gaps between neighbors of order t^(2/3) initially and the chosen gap vanishing as (1−t)^(2/3) at the end, the other ending positive. A bounded minimizing sequence is bounded in the Sobolev space H¹ by the initial condition. Weak compactness, uniform convergence along a subsequence and lower semicontinuity give a minimizer.

No gap can vanish in the interior, nor the free gap at the end. Indeed add a nonnegative smooth bump of amplitude η to that gap alone, equal to η near the zero and supported away from the prescribed zero endpoints of that gap. In the two gap coordinates all three distances are nondecreasing under this variation. The kinetic change is O(η). The potential decrease divided by η tends to infinity by Fatou's lemma, since a vanishing H¹ gap is bounded above by a constant times the square root of the time distance to its zero. The same argument works one-sidedly. Hence the minimizer solves Newton's equations inside, and Y has bounded acceleration near the endpoint. Varying Y there with X fixed gives Ẏ(1)=0. Energy is negative, since at the final binary X Ẋ→0 by the energy equation and

    (r²/2)″ = 2h + U_phys.

The derivative of r²/2 tends to zero at the initial end, since the displayed identity gives it a finite limit and finite kinetic energy implies r²=o(t) by Cauchy–Schwarz. Integration proves the sign. Newtonian scaling gives any prescribed negative h without changing the shape or the endpoint conditions.

Here are details identifying the ejection limit without assuming regularity at triple collision. The angular equation is

    (r² θ̇)˙ = V′(θ)/r.

At times tending to zero the angular momentum r²θ̇ tends to zero along a subsequence, since its square divided by r² is integrable whereas 1/r² is not. On each component where θ exceeds the Euler angle θ₀, this momentum increases strictly, starting nonnegative by the subsequence or by the left crossing. Below θ₀ the reverse holds. A departure to either side cannot return, and equality with zero angular velocity gives the homothetic solution. Thus θ>θ₀ and increases to the chosen endpoint. Its initial limit is in the interior of the cone. There V is bounded, so v,w are bounded by energy and the initial end is at infinite negative rescaled time (r′=rv). The compact limit set at the initial end has constant θ, hence w=0 and V′=0. The limit set is connected, so the energy identity selects one sign of v. That sign is positive since r tends to zero backward. Thus the orbit issues from E.

Near the final binary use the complex version of these Jacobi variables. Rotate the outer vector to the positive real axis, write the inner one as z², and use the cotangent lift with momentum P_z. At fixed J the Hamiltonian before regularization has the radial outer kinetic term p_Y²/2 and outer rotational term

    (J − Im(conjugate(z) P_z)/2)² / (2Y²).

The regularized Hamiltonian at level zero is |z|² times the energy difference. Its first terms are |P_z|²/8 − A and the rest is |z|² times a smooth function. Thus at the collinear binary z=0, P_z real nonzero. The midpoint section Re z=0, Re P_z>0 has coordinates

    (Y,p_Y,b₀,d₀) = (Y,p_Y,Im z,Im P_z),

using the energy equation. The section is smooth also for nearby J. Time reversal on the collinear orbit, with the sign choice of the square root restored, fixes this midpoint when p_Y=0. Consequently the regularized continuation is the time reverse and tends to E∗. The collinear plane in the section is b₀=d₀=0. Reflection in the physical plane composed with time reversal acts on the section as

    (Y,p_Y,b₀,d₀) ↦ (Y,−p_Y,b₀,−d₀).

This involution takes L₊ to L₋∗.

### 4.2. Testing transversality at the binary

On the fixed-energy collinear unstable manifold of E vary the ejection parameter, keeping physical ejection time zero. For one choice of sign the variation ξ at equal physical time has initially

    ξ_X > 0,   ξ̇_X > 0,   ξ_Y < 0,   ξ̇_Y < 0.

To verify this, use r as coordinate near ejection and w=θ′. The local unstable manifold is an analytic graph w=W(r,θ), with W(r,θ₀)=0 and W_θ(0,θ₀)=λ>0, the positive collinear shape exponent. The graph follows from the radial and positive shape eigenvectors. On it

    d(θ−θ₀)/d log r = W/v = [κ+O(r+|θ−θ₀|)] (θ−θ₀),   κ=λ/v(E)>0.

First bound the displacement by O(r^(κ/2)), then integrate the logarithmic equation to get O(r^κ). Its scalar variational equation gives a derivative C r^κ(1+o(1)), C≠0, using θ on a fixed small r-section as parameter. Since v²=2V+2hr−W² and V′(θ₀)=0, its parameter derivative at fixed r is O(r^(2κ)). Integrating dt/dr=√r/v from zero shows that the radius correction at fixed t is O(r^(1+2κ)). Hence the leading variation is C r^(1+κ) times the unit angular vector (−sin θ₀,cos θ₀). The velocity variation has leading coefficient C(v(E)+λ) r^(κ−1/2) in that same direction, by the radial and angular velocity formulas. Taking C<0 proves the signs.

The signs persist by ξ̈ = Hess U_phys ξ and the strict sign pattern of that Hessian. In particular ξ_X is increasing, ξ_Y decreasing. At the section the binary time T of the collinear family depends smoothly on its parameter by regularization and integration of dt=|z|² dτ_reg. Its derivative T′ is positive. Indeed in physical time

    X = (9A/2)^(1/3) (T−t)^(2/3) + higher powers of (T−t)^(1/3).

This is a convergent local expansion with smooth coefficients because z has a simple zero in regularized time and the remaining physical time has a cubic zero with nonzero leading factor. A negative T′ would give a negative divergent variation, and zero T′ would give a variation tending to zero, both impossible. The outer coordinate and velocity have finite fixed-time variations there. For instance Ÿ is smooth in X,Y up to the binary and ξ_X = O((T−t)^(−1/3)) is integrable, so the outer variational equation gives finite limits. In the moving section the tangent components are

    δY = ξ_Y(T) < 0,      δp_Y = ξ̇_Y(T) + Ÿ(T) T′ < 0.

These chain rules follow also by integrating the bounded outer acceleration with the moving upper limit. Both coordinates change. The reflected tangent (δY,−δp_Y) is therefore transverse to it in the collinear plane. This proves the required core intersection for either choice of pair.

### 4.3. The neutral passage

Use the section v=0 at the turning point of Euler's homothetic orbit. Its coordinates are the collinear angle and its rescaled velocity, and a transverse signed shape coordinate and its velocity. Choose reflection-adapted coordinates along the equator, so reflection followed by time reversal fixes the angle and transverse velocity, negates the collinear velocity and transverse position. The section is regular since v′=hr<0 there. The collinear angular variation η issuing from E along its growing shape mode has η, η̇ initially positive. The equation

    (r² η̇)˙ = V″(θ₀) η/r

keeps both positive up to the turning point. Section-time variation contributes nothing to these angular coordinates on the reference orbit. The two tangents are again transverse. In all three cases the reverser on the normal plane is a reflection with a one-dimensional fixed line.


## 5. Moving the intersections off the binaries

We prove a finite-dimensional matching statement for each of the three passages. At J=0 it produces a block from L₊ to L₋∗, with nonzero degree, in particular a collision-free open orbit except for its limiting triple endpoints. All blocks will later be cut at positive radii. We include details since an existence statement for spirals near the homothetic orbit alone would not control the binary winding.

### 5.1. Local passage at E

On the ordinary face use coordinates near E consisting of three stable variables s₀ (one collinear and a normal pair z₀) and two unstable variables e=(r,q). Here s₀ is a vector of local variables, distinct from the shape s. Straighten the local stable and unstable manifolds to e=0 and s₀=0. We preserve r and the collinear plane z₀=0. The stable manifold lies in r=0 and is a graph in the other unstable coordinate. The unstable manifold lies in the collinear plane. Subtract the stable graph, then the unstable graph in the collinear stable coordinate. Use linear normal coordinates in which

    z₀′ = (D + F(s₀,e)) z₀,     D = −σ Id + ω J₂,

where J₂ generates planar rotations, F=O(|s₀|+|e|). This form follows by invariance of the collinear set. It holds also after using the velocity sign to solve the energy equation.

Prescribe s₀(0)=s_in, e(T)=(r₁,u) with fixed small r₁>0, u near the reference exit of the chosen core at r=r₁, and T large. There is a unique local passage in a small box, continuous in these data, with

    |s₀(t)| ≤ C exp(−γt),    |e(t)| ≤ C exp(−γ(T−t))

for some γ>0. For detail, write the stable and unstable linear parts as A_s,A_u. Use variation of constants, integrating the stable nonlinearity forward from 0 and the unstable one backward from T. The two kernels are bounded by C₁ exp(−γ₁ |t−t′|). In a sufficiently small box the nonlinear Lipschitz constant times the sum of their integral bounds is less than 1/2, giving contraction on a uniform supremum ball for smaller boundary data. The stable nonlinearity is bounded by a small constant times |s₀| and the unstable one by a small constant times |e|, by straightening. The same integral inequalities with exponential weights give the estimates for γ<γ₁ sufficiently small. On bounded initial and final subintervals the solutions converge uniformly to the corresponding stable and unstable half-orbits by continuous dependence. All these limits are uniform for the data in smaller compact boxes.

Transport the exit to the midpoint section of §4. The section chart of §4.1 is regularized for this calculation. In its two collinear and two normal coordinates the large-T asymptotics are

    collinear part = C₀(u) + o(1),
    normal part    = exp(−σT) [ A₀(u) Rot(ωT) c₀(s_in) + o(1) ].

Here C₀ is the collinear unstable trace on that section, A₀ invertible and c₀ nonzero if the incoming normal vector is nonzero. The same formulas hold for the section of §4.3.

For justification, along the local passage remove the scalar decay from the normal equation. Split the remaining propagator at times M and T−M. On the middle interval its difference from rotation in operator norm is O(exp(−γM)), by the integrated bound on F and conjugation by rotations. On the first M units and the last M units take the two half-orbit limits, first letting T grow with M fixed. After factoring the rotations on the left of the first propagator and on the right of the last, the two matrices converge as M→∞ to invertible matrices. Indeed each tail is controlled by the integral of |F|, also for the inverse propagators. This gives the formula before section transport. A finite flow between transverse sections preserving the collinear plane has an invertible induced normal derivative. Its higher order normal error is o(|z₀|), uniformly as its base tends to the core. This proves the formula, including at a regularized binary. The section output need not depend differentiably on an asymptotic phase for this argument. We also have

    r(0) = exp(−v(E)T) [ H₀(s_in,u) + o(1) ],     H₀>0,

by integrating r′=vr, since the integral of v−v(E) converges to the sum of the two half-orbit integrals by the same tail bounds.

### 5.2. Matching with the incoming path

Cut P by a small transverse entrance section near E, using a level of a stable coordinate with nonzero time derivative on P, so the section is specified by s₀ alone. The trace of the ordinary unstable manifold of L₊ there has parameters (t,r_i) near (0,0), where t parametrizes the original circle near the selected contact and r_i is entrance radius. Indeed the radial direction at L₊ is unstable and transverse to C. Its component remains nonzero under finite transport on C by r′=rv. On this trace write

    s₀ = S₀(t,r_i),     q = Q₀(t,r_i).

Thus Q₀(t,0) has an isolated sign-changing zero at 0. The normal part of S₀(0,0) is nonzero by uniqueness and noncollinearity of the incoming trajectory. In fact a simultaneous zero of the normal position and velocity would trap the entire orbit in the collinear invariant set, incompatible with its L₊ limit. All of this initial transport avoids the binaries by §3, including small perturbations.

For each half of the block take four variables (t,ρ,u,τ) and set

    T = T_n + τ,     T_n = 2πn/ω,     r_i = ρ exp(−v(E)T).

Use S₀(t,r_i) as the prescribed stable entrance and (r₁,u) as the unstable exit. At entrance match q and r, multiplying the radius residual by exp(v(E)T). These two residuals tend uniformly to

    Q₀(t,0),     ρ − H₀(S₀(t,0),u).

The second half is another copy run backwards under reflection composed with time reversal. Match the two midpoint outputs, applying the section involution to the second. This gives four more equations for a square system of eight. Multiply the two normal residuals by exp(σT_n). In the limit the collinear equations match C₀(u₁) to its reflection C₀(u₂) in the section, and the normal equations match

    Z(τ,t,u) = exp(−στ) A₀(u) Rot(ωτ) c₀(S₀(t,0))

to the reflected copy. Use bounded τ intervals, and ρ in compact positive intervals. All convergence is uniform there.

In the limiting system first solve t₁=t₂=0 by the two crossings. Then u₁=u₂=u∗ at the transverse core intersection of §4. The radius variables are now prescribed positive numbers. What remains is the planar matching of Z(τ₁,0,u∗) with the reflection of Z(τ₂,0,u∗).

### 5.3. Why tangency does not destroy the degree

Choose τ₁=τ₂=τ∗ at a crossing of either ray of the fixed line of that reflection. Both rays occur, since A₀ is invertible. In coordinates in which the reflection is orthogonal, the polar angle of this elliptically transformed logarithmic spiral has nonzero derivative of constant sign. Measure that angle from the selected ray. The radius R(θ) as a function of lifted angle is positive and analytic on the real line, and R(θ+2π)=k R(θ) for a fixed k>0 different from 1. On matching the angles the remaining equation is

    R(θ) − R(−θ) = 0.

This analytic odd function cannot vanish identically. Evenness would give k=1 by evaluating at ±2π. Its zero at 0 is therefore isolated and changes sign. The planar match has local degree ±1 even if the tangents coincide.

The limiting eight equations consequently have an isolated zero of nonzero degree. Explicitly, in a small product box one may freeze earlier variables at their central values in each later equation by homotopy because any zero must already solve the earlier equations. The resulting product consists of sign changes, the transverse two-dimensional core match, two scalar identities and the planar match. The boundary stays free of zeros. By uniform convergence the finite systems have the same nonzero degree for all sufficiently large n, in a box with ρ bounded away from zero. Fix one such finite n for each desired block.

At a binary choose the fixed line d₀=0 with b₀ of either sign. Shrink the box first so that, after scaling, the normal outputs keep the selected strict sign of b₀, including on its closure. Thus no matching orbit uses a binary. In the local chart Re z increases through 0. On a short crossing interval the curve goes from near the negative real axis to near the positive one through the chosen side at Re z=0. In the punctured disk it can be deformed to that semicircle, using the two open half-planes on either side of the section. Squaring gives exactly one turn of the physical binary vector, with opposite orientations for the two choices. The outer vector is positive real in this chart. This counts winding in the shape sphere.

Away from that chart the two halves approach P, a collinear path along the open arc, and their reflected reverses. This assertion about homotopy follows by choosing small simply connected neighborhoods of the rest shapes, using the exponential passage estimates there and uniform convergence on compact remaining pieces. In particular arbitrarily many rotations in the normal plane at E stay in a disk of **shapes** missing all punctures. The regularized chart can be restricted to the single midpoint visit because the reference halves have no earlier binary. The neutral passage has no binary visit and the same matching argument applies with either fixed ray. These conclusions persist in sufficiently small neighborhoods of the matching set. In the equations for each half the section transports themselves can be taken collision-free on the closed boxes. For the incoming and reflected outgoing halves this follows from the strict sign at the section and monotonicity of Re z, and elsewhere from compactness and the stated local neighborhoods.


## 6. The equilateral spin is transverse throughout a small planetary range

On r=0 there is a passage L∗ to L for each equilateral orientation and each sign of j. It is the parabolic homographic orbit viewed in the blow-up. Indeed v²+j²=2U_L and v′=j²/2, where U_L is the unit equilateral potential. It stays at a single shape. We verify transversality within the r=0 face. The generic statement of [M, Proposition 1] alone would leave a quantifier gap here.

### 6.1. Shape spectrum and linear equation

At the unit equilateral shape let the normalized shape Hessian have eigenvalues d₁,d₂ (divide by U_L). They are positive and sum to 3. For the trace, before quotienting use the translation-free four-dimensional mass space. A mutual distance is the norm of a linear map to the plane, with squared row norm δ(1/m_i+1/m_j) in our scaled metric. Since the planar Laplacian of 1/|x| is 1/|x|³ away from zero, the trace of the ambient potential Hessian at common side l is 2(1+δ)/l³ = 2U_L. The radial and rotation directions have eigenvalues 2U_L and −U_L. Add U_L on each horizontal direction for the sphere constraint. This gives the trace claimed.

The smaller eigenvalue tends to zero uniformly in a,c. To see this, vary the relative angle of the two heliocentric light vectors at fixed lengths l. The second variation of the potential on renormalizing to unit inertia is O(δac) because only the light-light term varies before renormalization and the squared mass norm changes by δac/(1+δ) times the change of the squared light-light distance. At the critical point acceleration of the trial curve does not affect the Hessian. The squared speed after removing scaling and rotation is at least B²ac l² for unit angular change, as seen by minimizing the weighted squared variation over common complex scalar multiples of the two vectors using the heliocentric metric lower bound B² times the diagonal weights a,c. This proves the uniform assertion.

For positive spin let f range from −π to π in true anomaly. In an oriented orthonormal horizontal eigenbasis the shape linearization is

    X″ + 2J₂ X′ = diag(d,3−d) X / (1+cos f),     d=min(d₁,d₂),

where derivatives here are in f. For verification use an ordinary zero-energy parabolic homography of size R, rotation f, with R² df/dt constant and R³(df/dt)²=U_L(1+cos f). The unit direction and its quarter-turn span the radial-rotation plane. The orthogonal complex line is invariant under the symmetric Hessian. Insert the variation R exp(if)X in the inertial variational equation. The terms in d²f/dt² cancel those involving 2(dR/dt)(df/dt). The radial acceleration contributes −U_L X/R³ after division by R exp(if), moving the sphere correction to the right. This yields the equation since the ambient Hessian restricted to the horizontal line plus U_L Id is the sphere Hessian there. The same reduced equations hold on r=0 since at energy zero the size drops out of v,j,s,w. Equivalently df/dτ=j and j²=U_L(1+cos f). Energy variation in the horizontal directions vanishes to first order. The v,j subsystem supplies just the flow direction on that face. Reflection handles negative spin and interchange of equilateral orientations.

### 6.2. Removing a possible exceptional sequence

A failure of transversality would give a nonzero solution decaying at both ends in the shape position and rescaled velocity. Conversely the tangent spaces on a transverse section are given by the two endpoint-decaying planes. We show they have zero intersection for every sufficiently small positive d.

At either end use t equal to distance in f to that end, and y=−log t. The equation for (X,X_y) has limiting exponents

    −(1 ± √(1+8d_i))/2,     d_i ∈ {d,3−d},

with an exponentially small matrix error O(exp(−y)). This follows by multiplying the equation by t². Rescaled velocity is equivalent to X_y there since |j|/t has a positive limit. For d>0 the decaying solutions select the two exponents ≤−1. These two-dimensional planes, evaluated at f=0, extend real analytically through d=0 as the subspaces of decay faster than exp(−y/2). To justify the extension, weight the first-order state by exp(y/2). The constant matrix then has a uniform spectral gap on a neighborhood of [0,3/2] with two stable directions. For large y₀ prescribe the stable projection at y₀, integrate the stable kernel forward from y₀ and the unstable kernel backward from infinity. The error times these integrable kernels has supremum operator norm <1/2 for y₀ large, locally also for complex d near any real parameter in the interval (the square roots and spectral projections are analytic there). The converging Neumann series gives analytic bases, followed by ordinary finite transport. For positive d the resulting planes are precisely the decaying planes by the same unweighted split or the stable manifold theorem. At zero this construction discards the neutral exponent.

The determinant of the two bases cannot vanish identically. At d=3/2 put X=exp(−fJ₂)Y. Integration by parts gives

    ∫ [ |Y′|² + ((3/2)/(1+cos f) − 1) |Y|² ] df = 0

for a solution decaying at both ends. Boundary terms vanish because the same weighted construction here allows any exponent strictly between 1 and (1+√13)/2. The potential coefficient is ≥−1/4 with strict inequality off f=0. Dirichlet Poincaré on the interval of length 2π gives ∫|Y′|² ≥ ∫|Y|²/4. Thus Y vanishes. Analytic continuation on the connected parameter interval now excludes zeros accumulating at 0 (local determinants differ only by nonvanishing basis factors). This proves the required transverse spin for all sufficiently small δ, independently of the light-mass split.


## 7. A common angular momentum interval for every word

We give the joining argument explicitly. The essential point is that the finite equations for a long word are a **uniform componentwise perturbation** of a product, regardless of its length. This implements the near-equilateral switching idea of [M, §3] and [MM, §2] without requiring simple zeros for the outer blocks.

### 7.1. Local switches at the equilateral ends

Choose small fixed positive cuts r=r₀ on the ordinary side and |j|=j₀ on the spin side, near each of the four Lagrange rest points. On the ordinary cut retain the energy equation and j=J/√r₀, on the spin cut r=J²/j₀². The four local shape position and velocity coordinates can be split into two stable coordinates x and two unstable coordinates y for the equilibrium shape linearization. Use v of the appropriate sign from energy. At L∗ the passage is from r₀ to j₀ in absolute value, at L from j₀ to r₀. Parametrize by the increasing logarithm of |j| at L∗ and its negative at L. Since (log |j|)′=−v/2 the new time is regular in these boxes. Its passage length is

    log(j₀ √r₀ / |J|).

Along this interval r and |j| are prescribed exponentials with rj²=J². The shape system has constant hyperbolic linear part at the corner plus a remainder vanishing at the zero shape displacement for all r,j, with arbitrarily small Lipschitz constant on small cuts and boxes. The same forward-backward contraction as in §5.1 gives a local switch for prescribed x_in and y_out. It returns y_in and x_out. Uniformly on smaller closed data boxes these outputs tend as J→0 of fixed sign to

    y_in  = graph of the incoming stable manifold at x_in,
    x_out = graph of the outgoing unstable manifold at y_out,

on the respective limiting faces. Indeed on any bounded initial interval the coefficients converge to those on the incoming face, and on any bounded final interval to those on the outgoing face. Every subsequential limit on a half-line stays in the small box and is unique by the contraction with the other endpoint at infinity. Such a bounded solution tends to the rest point, by the exponential kernel bounds with small Lipschitz constant (or by taking the limsup in the two integral inequalities). Compactness of the prescribed data gives uniform convergence. In particular no equality of incoming and outgoing shape phases is imposed at the missing corner.

### 7.2. Outer block equations with cut endpoints

We explain how the switches enter the square systems of §5. Fix the finite boxes there, using the two binary choices with either winding and the neutral passage, and also their physical reflections to start at the other orientation. At zero momentum the half-blocks use the unstable trace of L at the E entrance, parametrized by (t,r_i). Pull this trace back along the flow to the local r=r₀ cut near L. This can be done with one sufficiently small r₀ for the finite list. In detail, near P on C, use a small outgoing section at L transverse to the outgoing connection. The ordinary unstable manifold on this section has the two coordinates of §5.2 by finite transport, with r positive for r_i positive. Its compact patches at our fixed finite n have strictly positive minimum radius. Going backward within the local unstable manifold, v is bounded below by a positive constant, so all reach every sufficiently small r₀. They lie on the outgoing unstable graph there, with y_out a smooth function of (t,r_i). The half run from the far end is treated by the reverser. This local backward construction is used only up to the chosen outgoing section. It requires no monotonicity of size along the entire outer block.

Now prescribe those same y_out coordinates at an outgoing switch end for the given (t,r_i), using its returned x_out instead of the limiting graph. At an incoming end use the reversed construction, prescribing x_in and receiving y_in. Coordinates may be chosen in paired charts transported by the reverser, which interchanges stable and unstable spaces. At J≠0 reflection composed with time reversal preserves J. Transport the resulting initial states to the E entrance and use **their actual** stable coordinates as the prescribed entrance data of §5.1. Match both actual unstable coordinates there to the computed ones, retaining the fixed rescaling of each residual. This uses exactly the same number of variables as before. At J=0 the output on the unstable graph recovers the trace (S₀,Q₀,r_i) exactly.

All these transported maps and the E boundary-value passages are continuous perturbations on the fixed boxes. To make explicit the distinction from the singular switch, the E passages now have fixed bounded T and strictly positive minimum r, by r′=rv and r(T)=r₁. Use j=J/√r on a neighborhood of these compact pieces. The mixed integral equations at J=0 have invertible derivative in the unknown functions by the contraction estimate in §5.1. Thus their solutions continue uniformly for small J by the implicit function theorem, rescaling bounded time intervals to a common interval if needed. Finite section maps continue by transversality to the sections. Any rescaling by exp(σT_n) or exp(v(E)T) is bounded on these **fixed** boxes. Regularized sections, where used, coincide with physical transport off the binary. The strict sign and separation conditions of §5.3 persist. The construction for the reflected list may equivalently be made at −J and reflected.

### 7.3. Spin equations and product degree

Between successive ordinary blocks insert the spin for the common equilateral orientation. On the spin cut leaving the L∗ switch prescribe its unstable pair and use the returned stable pair. On the cut entering the L switch prescribe its stable pair and use the returned unstable pair. Flow the first state forward and the second backward to the middle section v=0 and equate their four section coordinates. These finite transports are smooth at J=0 in the spin chart r=J²/j², since |j| stays bounded away from zero there and v′>0 on the reference middle section. By §6 this limiting four-variable equation has an invertible derivative at the reference match. Take a small closed box about it of nonzero degree. Choose local rest neighborhoods and small j₀ first, then the fixed outer patches and sufficiently small r₀, and finally small spin data boxes. The local contraction allows a common small range of prescribed shape data independently of smaller cut sizes. The outer data approach the rest shape as r₀ decreases, uniformly on the finite compact patches.

For a cyclic list, all prescribed switch coordinates are functions of the variables of the incident blocks or spins. Evaluate each switch once with these two inputs. No additional unknowns remain. In the limit the switch outputs separate, so the square system is exactly the product of the outer and spin systems. Every factor has nonzero degree. Let m>0 be the smallest boundary lower bound for the supremum norm of a factor residual over this finite collection, taking both signs of spin. For sufficiently small nonzero |J| **every factor** changes by less than m/2 on its closed box for every choice of data in the neighboring boxes. This is uniform convergence in §7.1 followed by the finitely many continuous maps just described. On the boundary of a product at least one factor is on its own boundary. The straight homotopy to the product system cannot vanish there, for any number of factors or repetitions. Product degree therefore gives a zero for every cyclic list with compatible ends. The same argument, or compactness of individual boxes, keeps each factor as near its own limiting zero set as needed for the stated homotopy and collision exclusions.

At a zero all sections match in full reduced phase space. The concatenated orbit has positive radius throughout, avoids the binary points and returns in finite positive physical time. The switch and spin pieces stay in small disks of shapes about their equilateral points. The angular momentum threshold used here depends on h and the chosen masses and finite list alone.

## 8. Reading the loops

Write P̄ for the reflection of P, running from the other equilateral shape to the same E. Close cut ends to the corresponding equilateral shapes inside their disks. With paths read left to right the neutral block from plus to minus has class P P̄⁻¹. The binary blocks from plus to minus have classes

    P g₁^(±1) P̄⁻¹,     P g₂^(±1) P̄⁻¹,

where g₁,g₂ go from E along the collinear arc to small circles about its two ends, go once around and return. This follows from the winding computation of §5.3. A path in the open ordering arc contributes no additional winding even if it backtracks. The reflected neutral block has class P̄ P⁻¹. To see that the two meridians g₁,g₂ freely generate, send the third puncture to infinity, use disjoint small circles with disjoint stems from E except for the base point, and retract the twice-punctured plane to this graph.

Follow each generator block by the reflected neutral block. A word W then has based class P W P⁻¹, giving every free class. The empty class is obtained by the two neutral blocks. Section matching, not merely shape closure, ensures that both positions and velocities return up to the same rotation in the center-of-mass frame. This proves the theorem.

## Sources and scope

* [PC] Physics Commons, [PC-9316](https://openrsi.foundation/openrsi-physics/commons/p/PC-009316/). Richard Montgomery, [Four Open Questions for the N-Body Problem](https://www.crm.cat/wp-content/uploads/2022/06/bookQ-copy.pdf), draft, p. 126, paragraph following Open Question 3.3.
* [M] Richard Moeckel, [Symbolic Dynamics in the Planar Three-Body Problem](https://www-users.cse.umn.edu/~rmoeckel/research/SymDyn5.pdf), §§2–3. Blow-up, Lagrange–Euler connections, spiraling and finite switching. We supplied the crossing, normal matching and spin checks used here.
* [MM] Richard Moeckel and Richard Montgomery, [Realizing All Free Homotopy Classes for the Newtonian Three-Body Problem](https://arxiv.org/abs/1412.2263), Theorems 1–2 and §2. Near-equal-mass theorem and the role of a finite alphabet.
* [F] Richard Moeckel, Richard Montgomery and Héctor Sánchez Morgado, [Free Time Minimizers for the Planar Three-Body Problem](https://arxiv.org/abs/1705.00723), Fig. 2 and Propositions 4–5. Comparison for the spectrum. The estimates in §§3 and 6 are derived directly above.
* [W] Chih-Yao Wu, [A three-letter obstruction to syzygy realization in the three-body problem](https://hexagonmath.org/pdf/2612.02240), v1, Theorem A. For light masses summing to at most 1/100 of the primary, zero angular momentum and nonpositive energy, the raw triple with the primary in the middle is excluded. We do not assume this preprint in the proof.
* [BN] Sergey Bolotin and Piero Negrini, [Variational approach to second species periodic solutions of Poincaré of the 3 body problem](https://arxiv.org/abs/1104.2288), §2, especially Theorem 2.2. Background on fixed-energy and fixed-angular-momentum shadowing for a nondegenerate rotating collision chain. We make no inference about uniformity in a family of such chains.
