# A strict lower bound for two-sided oscillation in the full planar three-body problem

## 1. Result

Use gravitational constant one, three positive masses, center of mass and total momentum zero, energy e < 0 and angular momentum c. Divide by simultaneous planar rotations. Let O denote the set of points whose trajectories are collision-free for all real time and whose largest pair distance has infinite limsup and finite liminf separately in the past and the future.

**Theorem.** If the masses are not all equal, there is a finite constant K depending on the masses such that at every regular value with |c| √|e| > K we have

    21/5 < dim_H O ≤ 5.

On a four-dimensional transverse section there is a compact subset of O of dimension strictly greater than 16/5. The excess in both inequalities can depend on the fixed parameters. There is no uniform numerical estimate of that excess here.

The ambient dimension starts at 12, drops to 8 after the translation and momentum constraints, to 6 on a regular joint level, and to 5 after the free rotation action. These are dimensions of the smooth ambient spaces off the collision diagonals. Completeness is a further condition on the orbits we construct. We use smooth Riemannian metrics, equivalent locally for Hausdorff dimension.

**Overview.** The two real center coordinates will be freely prescribable at a finite section, independently of two strings of long flight times. The difficult point is retaining these freedoms simultaneously for infinitely many passages. Two scattering maps, magnified at the separation of their fixed points, allow a small correction in any direction over a block of steps. A finite boundary problem with a length-independent estimate lets us choose these blocks successively. For the dimension estimate we decode the two strings by a Lipschitz map. The growth bound per flight of length comparable to n is C n^(5/3) in either direction. At exponent 3/5 the associated sum diverges. A finite choice of lengths therefore allows a *strict* improvement over 3/5 on each side, even with sparse compulsory excursions.

## 2. Inputs from the full problem

Write GMPS for [Guardia, Martín, Paradela and Seara, arXiv:2207.14351v1](https://arxiv.org/pdf/2207.14351v1). We use their transverse channels, scattering estimates and smooth normal form as external theorems. We give the metric and infinite-orbit arguments below. All subsections and equation numbers attributed to GMPS refer to this version.

Relabel to put unequal masses in the inner pair, m₀ ≠ m₁. Reflect for negative c. In the mass units of GMPS §3 the Kepler energy at infinity is −ν/(2L²), with a fixed conversion factor for the physical energy. Thus at the prescribed negative energy the limiting action is a positive mass-dependent constant times |e|^(−1/2). The Newtonian change of lengths by a factor s, momenta by s^(−1/2) and times by s^(3/2) multiplies energy by 1/s and both actions and angular momentum by √s. Normalize the limiting action to 1. The new total angular momentum Θ is proportional to |c| √|e|. These operations are smooth equivalences of the indicated joint levels and commute with rotation reduction up to reflection. All estimates henceforth are at **one fixed** sufficiently large Θ on this fixed energy. Fixed-point control in §3 first uses the asymptotics as Θ grows.

This large-parameter range contains regular values. For instance, dependence of the energy and angular momentum differentials forces rigid rotation, since angular momentum generates simultaneous rotations and has nonzero differential here. With positive potential magnitude U and moment of inertia I, a rigid rotation of speed ω satisfies ω² I = U by homogeneity, e = −U/2 and c² = IU. At I = 1 central configurations cannot approach collision. Otherwise only a pair can coalesce, the acceleration of the separated third body stays bounded, its distance to the origin stays bounded below, and the rotation rate stays bounded. The acceleration of a member of the pair diverges, a contradiction. Thus U is bounded on these normalized shapes and |e|c² is bounded at all critical points by scaling. The construction below itself gives nonemptiness.

### 2.1 Scattering data

At infinity the angle is the relative mean longitude λ, of period 2π, and the center label is the complex coordinate z = η, ξ = conjugate(z) of GMPS (15). It is regular near circular inner ellipses. A channel takes a past periodic-orbit label z to a future label S(z). We only use the center component. Put T = Θ − 1. Here are the specific consequences used from GMPS Theorem 4.5, (35), (44)–(48), and §6.1.

* There are two branches, called 0 and 1 here. Their fixed points a₀, a₁ have positive separation d = |a₁ − a₀| smaller than every inverse power of T for large T, by (48). Only these two facts about d are needed.
* A disk of radius 50d about a₀ lies in the common transverse domain, with margin. Indeed the leading coefficients of T² a₀ and T² z_bad in (47) and §4.3 before (42) are respectively 5N₃/(8√2 N₂) and N₃/(24√2 N₂). In (35), N₂ > 0 and N₃ ≠ 0. Choose the small fixed domain constant in (44) below the separation of these coefficients, with room for the real-slice norm. The outer radius has order Θ^(−3/2). This accounts for the excluded disk in (44).
* On this disk both real derivatives are Id + h J + o(h), uniformly, where h = κ T^(−3), κ > 0 is the absolute leading rotation coefficient in (45)–(46), and J is a common signed quarter turn. Indeed the linear term is multiplication by −i times a positive coefficient of order T^(−3), the derivative of the nonlinear part contributes o(T^(−3)) there, and the first derivative remainder bound in Theorem 4.5 is O(Θ^(−5)). We invoke that stated **first derivative** result as a theorem, without independently verifying the splitting calculation in its proof. No estimate of branch separation by subtraction of separate algebraic remainders would suffice. We use (48) directly, and make no assertion about bounds on derivatives of the selected critical phases in (157).

Use the affine complex coordinate w = (z − a₀)/(a₁ − a₀) throughout the construction, including on the finite sections in normal coordinates. Denote the resulting center maps by F_b, b in {0,1}. The chain rule and integration from the respective exact fixed points give, on |w| ≤ 30,

    F_b(w) = w + h J(w − b) + o(h)                       (1)

in C¹, identifying b with (b,0). In particular the two outputs differ everywhere on that disk for large Θ. The inverse maps have (1) with −h in place of h on |w| ≤ 25. For example, solve for the inverse by contraction using the C¹ closeness to the identity on the larger disk. The affine change may have very large norm. Subsequent constants are allowed to depend on Θ.

### 2.2 Sections and coordinates

Use GMPS §5.1, Theorem 5.2 and (55), with high fixed smoothness, say N ≥ 20. In a small neighborhood of infinity we have, with dot denoting differentiation in lifted angle time t = λ and r = q + p,

    q̇ = q(r³ + A),     ṗ = −p(r³ + B),     ẇ = H,     ṫ = 1,
    A,B = O(r⁴),       H = (qp)^N O(r⁴).                 (2)

Here q,p are normal coordinates. This r is not physical separation. Use the extension in the two real center variables before the KAM chart of GMPS, as allowed by Theorem 5.2 for compact center sets in (54). The preliminary center change (52) restricts to identity at infinity. In this normal form the label w is constant on either local sheet. The McGehee variable x is comparable to r for q,p ≥ 0 small, by the linear change in GMPS §10.2 and its higher order corrections. The scaled outer Jacobi distance is 2/x². The inner orbit stays in a compact near-circular region and the physical angular clock rate is bounded above and away from zero by §5.1. We will use (2) only on compact center disks with extra room.

Fix a sufficiently small positive a. Write Σ⁺ for q = a (leaving the neighborhood of infinity) and Σ⁻ for p = a (entering it). A **global** passage goes from Σ⁺ to Σ⁻ along a channel. A **local** flight then goes from Σ⁻ to Σ⁺ in q,p > 0. Each section has dimension four.

For a global passage of type b use coordinates Y = (u,v,w) on Σ⁺, with u the initial p, v the terminal q on Σ⁻ and w the initial center. The initial and final section data are

    Σ⁺   (p,t,w) = (u, β_b(Y), w),
    Σ⁻   (q,t,w) = (v, α_b(Y), G_b(Y)),
    G_b(0,0,w) = F_b(w).                                (3)

These are smooth charts on and around 0 ≤ u,v ≤ δ, |w| ≤ 16, for δ small. Indeed the transverse channel is a phase graph over the past label on p = 0, and the terminal q has nonzero derivative in initial phase there by GMPS §6.1, (60)–(62). This proves the coordinate assertion by the implicit function theorem, uniformly by compactness. The final chart also has a smooth inverse by the regular finite flight and the section transversality. The angle graphs have bounded real lifts over these contractible boxes. We do not require their values or derivatives to be uniform as a decreases.

For clarity, the channel pieces can be cut at the same a on both ends. Continue the compact families in GMPS §§4, 6.1, 7 and 9.1 to their two local tails, then decrease a. On the tails the normal coordinates are strictly monotone on the corresponding sheets and the labels are constant. The intervening compact pieces stay at finite separation. Thus the selected global segments have no other intervening visits to these small end sections, after decreasing a, and this persists on thin neighborhoods. The two outgoing graphs are disjoint, since coincidence would give the same future label, contrary to (1). The incoming graphs are disjoint by the same uniqueness in reverse, or by (1) for the inverses. Take compact subcharts with margins so that the two branches stay separated on both sections. The primary segments are regular physical motions in the hierarchical region of GMPS, with near-circular inner elements and large outer distance (the parabolic scale is of order T²). Their finite portions and sufficiently thin compact neighborhoods avoid collision. These statements concern ordinary finite section points, including u = 0 or v = 0 at the ends of a global passage. The parabolic boundary itself is not a section of initial conditions in this proof.

## 3. Steering both ways over one block

For all sufficiently large Θ there is a common integer L such that, starting anywhere in |w| ≤ 1, one can choose L successive maps F_b to finish in |w| < 1/4, with intermediate radii below 9. The same is true for L successive inverse maps, with choices made in backward order.

To see this, put R = exp(hJ), L = floor(2π/h). First replace a step by the exact rotation about b,

    w ↦ Rw + (Id − R)b.

After L steps the result is R^L w plus the sum of the selected vectors R^j(Id − R)1, 0 ≤ j < L. The vector indexed by j is the integral of −exp(tJ)J1 from jh to (j+1)h. The integral on a circular arc of length ℓ ≤ π/3 has magnitude 2 sin(ℓ/2) and arbitrary direction as the arc moves. Thus an arc cancels R^L w exactly. Selecting all whole grid intervals in that arc, allowing wraparound and dropping the last gap shorter than h, costs at most 3h in norm. Every intermediate radius is at most 1 + Lh. By (1) each real step differs from the corresponding isometry by o(h) uniformly. Over L steps the total error is o(1), by induction until first exit from the larger disk, which these bounds preclude. This proves the assertion, including for R inverse and the inverse maps.

## 4. Metric estimates for a parabolic flight

We prove the needed power bound directly from (2). The choice of a in §2 can be decreased first. All comparison constants below can depend on this final a. Consider the local flight

    (q,p,t,w) = (x₀,a,t₀,w₀)  →  (a,y₁,t₁,w₁),

where x₀ > 0 is small and t₁ is the continuously lifted final phase. The symbols x₀ and y₁ denote section coordinates here, unrelated to the McGehee variable. Uniformly on the center region with a margin,

    y₁ ≍ x₀,        t₁ − t₀ ≍ x₀^(−3/2),
    ‖D(y₁,t₁,w₁)‖ ≤ C x₀^(−5/2),
    −∂t₁/∂x₀ ≥ c₁ x₀^(−5/2),                            (4)

with c₁ > 0. The analogous estimates hold for the reversed passage with p and q interchanged and reversed phase. The symbol ≍ bounds the ratio above and below by positive constants.

### 4.1 Time and geometry

Along the reference solution introduce ds = r³ dt, with initial s = 0 and final s = S. Then

    (log q)' = 1 + O(r),     (log p)' = −1 + O(r),

where prime denotes s differentiation. By monotonicity with rates bounded below in magnitude by 1/2, the integral of r over the whole s interval is at most 4a. Consequently

    qp ≍ a x₀,     q ≍ x₀ exp(s),     p ≍ a exp(−s).

The factors here can be bounded independently of small a. The center change is bounded by C(a x₀)^N times the integral of r. These estimates also justify remaining in the chart by a first-exit argument. At the crossing s = s⋆ of q = p put r⋆ = r(s⋆). Then r⋆ ≍ √(a x₀) and r(s) ≍ r⋆ exp(|s−s⋆|). Integrating r^(−3) in s proves the time estimate, since for x₀ sufficiently small both sides of s⋆ have length at least one. In particular the physical outer distance at the crossing tends to infinity with the flight time.

### 4.2 Derivative with the correct power

Vary the orbit at fixed **elapsed t**, allowing an initial phase variation τ. Only after differentiating divide the resulting variational equation by the reference r³. Write

    X = δ log q,     Y = δ log p,     U = X + Y,
    Z = δw,          V = (X,U,Z,τ).

Before the correction for hitting q = a the system is

    X' = k X + b U + (E V)₁,       k = 3(q−p)/r,    b = 3p/r,
    (U,Z,τ)' = (E V)rest,          ‖E‖ ≤ C r.            (5)

Indeed, varying r³ contributes 3(qX+pY)/r in the first row and its negative for Y. The log derivatives and tangential derivatives of A,B are O(r⁴) by smoothness and vanishing order. For H one may use the bound C(qp)^(N/2) for its ordinary first derivatives. Difference quotients of step (qp)^(N/2) and a bounded second derivative suffice, using a slightly larger chart. The step is smaller than half of either normal coordinate for a small. This gives the stated bound after division by r³.

Define a weight W(s) equal to 1 up to s⋆ and to exp(∫ k) with integral from s⋆ to s afterwards. On the second part W(s) ≍ (r(s)/r⋆)³ since (log r)' = k/3 + O(r). The propagator of (5) with E deleted, from σ to s ≥ σ, has norm at most C W(s)/W(σ), with C independent of small a and x₀. Here are details.

* Up to s⋆ the homogeneous X factor is at most one. Where q ≤ p/2 one has k ≤ −1, so the integrated forcing bU with constant U is bounded by 3|U| there. The remaining interval up to equality has bounded length since (log(q/p))' ≥ 1.
* From equality onwards, b has bounded integral since p/q decays at least exponentially. Variation of constants with the nondecreasing W gives the claimed ratio bound.
* An interval straddling equality is handled by composition at s⋆.

Dividing the variation-of-constants inequality by W and using the integral bound on r gives

    |V(s)| ≤ C W(s)|V(0)|,
    |V(s) − V_free(s)| ≤ C a W(s)|V(0)|,                 (6)

where the free solution deletes E with the same initial data. The second estimate follows by substituting the first into the integral. The constants are uniform as a decreases for the fixed system.

For a unit variation in log x₀ alone, initially X = U = 1 and Z = τ = 0. The free X stays at least 1 up to s⋆, because at X = 1 its derivative is 3q/r. It is then at least W by the nonnegative forcing. Choose a so small that (6) gives X(S) ≥ W(S)/2. Here W(S) ≍ (a/x₀)^(3/2). The correction in elapsed t at the hit is

    δ(t₁ − t₀) = −X(S)/(r(S)³ + A(S)).

The denominator is comparable to a³. This proves the sign and lower bound in (4), after conversion from log x₀ to x₀. Applying (6) to all inputs and adding the bounded endpoint velocities times the hit correction gives the upper derivative estimate in (4). For variations only in t₀,w₀ the upper bound improves to C x₀^(−3/2), since no log conversion is needed. Time reversal with t replaced by −t and the two normal coordinates exchanged preserves the estimates in (2) and hence this proof.

### 4.3 Fixed endpoint angles

Take arbitrary bounded lifts α, β in intervals containing those from (3). Fix an integer B₀ so large that the intervals

    2π B₀ n + [−D,D],     D > sup |β−α|,

for different integers n have mutual gaps greater than 1. Specify t₀ = α and t₁ = β + 2π B₀ n. For all sufficiently large integers n there are smooth functions of (α,β,w₀),

    x₀ = Q_n,      y₁ = P_n,       w₁ = w₀ + E_n,

satisfying

    Q_n, P_n ≍ n^(−2/3),      ‖Q_n‖C¹ + ‖P_n‖C¹ + ‖E_n‖C¹ → 0.      (7)

In fact the time tends uniformly to infinity as x₀ decreases to zero and is strictly decreasing in x₀ by (4), so there is a unique small solution. The input-only bounds at the end of §4.2 and implicit differentiation give DQ_n = O(x₀). For the center error, even in ordinary initial coordinates all derivatives of the integrated H tend to zero. Along the flight the variation at fixed elapsed t has norm at most C x₀^(−5/2) for unit section input by (6). The integral of DH applied to it is O(x₀^(N/2−4)) by §4.1 and the derivative estimate for H. The moving endpoint contributes O(x₀^(N−5/2)). Composition with Q_n preserves convergence to zero. Finally apply the Q estimate in reverse with initial center w₁ = w₀ + E_n, whose derivatives are bounded, to obtain DP_n = O(y₁). This proves (7). All these functions may be used on fixed slightly enlarged compact angle and center domains. The same normal form can first be taken over, for example, |w| ≤ 40. The section charts in (3) only use |w| ≤ 16. Thus their centers, the inputs from G_b and all interpolations in §6 have ample room, after choosing a and δ small.

## 5. Prescribing the center and all the flight labels

We claim that for some fixed n₀, every bi-infinite string n_i ≥ n₀ and every |w₀| ≤ 1 occur simultaneously on a real orbit in the above boxes. Here w₀ now denotes the outgoing center at node 0. The branch string b_i is free to depend on both prescriptions. A label n_i refers to the local flight between global passages i and i+1.

### 5.1 Finite equations

Write Y_i = (u_i,v_i,w_i). For an edge from i to i+1 evaluate Q, P and E in (7) at n_i and at

    (α_{b_i}(Y_i), β_{b_{i+1}}(Y_{i+1}), G_{b_i}(Y_i)).

Call the resulting functions Q[i], P[i], E[i]. The exact matching conditions from (3) are

    v_i = Q[i],     u_{i+1} = P[i],
    w_{i+1} = F_{b_i}(w_i) + f[i],
    f[i] = G_{b_i}(Y_i) − F_{b_i}(w_i) + E[i].             (8)

Use a finite chain −k through k with fixed branches at all nodes for now. Set u_{−k} = v_k = 0 and pin w₀ to the prescribed value. On edges i ≥ 0 use the center equation in (8) as written. On edges i < 0 use the equivalent update

    w_i = F_{b_i}^(-1)(w_{i+1} − f[i]).                    (9)

Here and below the right sides in an update use the previous array. Two technical facts give a uniform way to solve these equations.

First, to allow provisional centers outside the charts, extend F_b to a global diffeomorphism agreeing on |w| ≤ 20 by multiplying F_b − Id by a smooth cutoff inside |w| < 25. The derivative of the perturbation is O(h) by (1), so global invertibility follows by contraction. Use these extended maps in the main terms of (8) and (9). In Q[i], P[i] and the **entire correction** f[i], project all input centers onto the closed disk of radius 14 first. This projection is 1-Lipschitz. The equations are unchanged wherever all centers have radius below 14. Normal variables stay in [0,δ]. Take δ small enough that all evaluations, including the local input G_b, have the required margins in §4.

Second, by shrinking δ and increasing n₀ one can arrange both bounds below for arbitrarily small ε > 0, uniformly in both letters and all edges.

* Q[i], P[i] are positive, at most δ and have Lipschitz constant at most ε.
* |f[i]| ≤ ε. Its Lipschitz constant in the two centers is at most ε and that in the normal variables is bounded by a fixed C₀ independent of the shrinkage.

Indeed (7) applies with bounded derivatives of (3). The difference G_b − F_b vanishes identically on the zero normal slice, as does its center derivative there. Its normal derivatives need only be bounded. Choose chart bounds on a fixed first neighborhood. All subsequent restrictions preserve those bounds.

### 5.2 Uniform dependence on the ends

For differences of two arrays use the maximum over indices of

    λ^(k−|i|) max( |Δw_i|, M |Δu_i|, M |Δv_i| ),          (10)

where λ > 1 and M ≥ 1 are constants. Let A₀ ≥ 1 bound the Lipschitz constants of the extended F_b and their inverses. The update in (8)–(9), with the pinned entries set to their prescribed values, is a contraction with factor at most 1/2, independent of k. To check this, use maximum norms on pairs of input nodes, increasing C₀ as necessary. The main center input is one step nearer 0 and costs at most A₀/λ in (10). The correction costs at most A₀(ε + C₀/M), since both nodes have weight at least that of the updated center. A normal update costs at most Mλε. Here λ is a weight parameter independent of the angle variable of §2. Choose λ > 8A₀, then M > 8A₀(C₀+1), then ε sufficiently small. The closed product of normal intervals and all center planes is complete in this finite norm, so the extended equations have a unique solution.

In particular, if a larger solution is restricted to [−k,k] with the same edge labels and branches as before, its only residuals are the two end normals, of size at most δ. We also allow the old rightmost letter b_k to change. It appeared only in the last edge through its target angle β, so the additional residuals are bounded by 2δ in the normals and 2A₀ε in the center update. They occur only at indices k−1,k, whose weights are at most λ. By the contraction inequality the difference from the old solution in (10) is bounded by

    8 λ (Mδ + A₀ε) =: η.                                 (11)

The same bound works for k = 0, with the center pinned. The important feature is that this gives an **unweighted** error at most η everywhere on the old chain, including both end centers, regardless of the added length. It tends to zero with the two small quantities. The estimate compares solutions of the extended equations, so it presupposes no control of the added nodes.

### 5.3 Choosing the letters

Start at k = 0 with a provisional terminal letter. Induct in steps of L from §3. Require the solved chain to have both end centers of radius at most 1 and all centers of radius at most 11. For the forward extension choose b_k through b_{k+L−1} using the forward block in §3 from the old right end. For the backward extension choose b_{−k−1} through b_{−k−L} in that order using the inverse block from the old left end. Give the new terminal b_{k+L} a provisional value. Solve the enlarged extended equations with the prescribed labels.

The old centers move by at most η by (11). On each new block compare the solution with the chosen exact center trajectory. The initial discrepancy is at most η and a step increases the error to at most A₀ times the previous error plus A₀ε by (8) or (9). As L is already fixed, take δ,ε sufficiently small once and for all, then n₀ sufficiently large, so the comparison error throughout either new block is less than 1/4. Thus the new blocks have radii below 10 and the ends have radii below 1/2.

For precision about repeated extensions, use (11) also between **any two stages**, since the old internal letters and all labels are retained. A node when first added has radius below 10, and at any later stage it differs from its value at that first stage by at most η < 1/4. This avoids any accumulation of errors in the interior. It proves the induction and removes the projections from the actual solutions.

All branches at a given index eventually stabilize. Take a diagonal subsequence of the finite arrays, using the compact bounds at each index. Each fixed edge has finite n_i and satisfies the continuous equations (8) in the limit. Its two matched normals are strictly positive by (7). Both end conditions of each finite array have disappeared. This proves the simultaneous realization claim.

The resulting chain is an ordinary orbit, by uniqueness of the smooth local and global flows at every matching point. The positive lower bound on the duration of each long local flight, in physical time, precludes finite accumulation of the passage times on either side. All pieces are collision-free by §2. If the labels are unbounded on both tails, §4.1 gives arbitrarily large outer distance on both, while every outgoing section visit lies in a fixed compact set at finite separation. The outer Jacobi distance is at most the largest pair distance, since the binary center of mass is a convex combination. Thus this orbit satisfies exactly the two limsup and liminf conditions of §1.

## 6. Counting in the physical section metric

Use the outgoing section metric given by p, circular phase and w, with a maximum product distance. On the compact working region it is equivalent up to fixed factors to the physical section metric. Write D_i for the distance between the outgoing points of two constructed orbits at node i.

### 6.1 One edge in either direction

There is a constant C ≥ 2, fixed before any finite alphabet is selected, such that for a common label n on edge i,

    D_{i+1} ≤ C n^(5/3) D_i,        D_i ≤ C n^(5/3) D_{i+1}.       (12)

This includes different branch choices. The global map and its inverse are Lipschitz on the finite union of compact charts of (3). Within each, use smoothness with a margin and compactness. Between distinct charts use their positive separation and bounded diameter. For the local map compare the two incoming points by a straight segment in the normal and center variables and a shortest angle lift. Both incoming q coordinates are comparable to n^(−2/3) by (7), and the segment remains in that range. The whole local passage exists there, even when an intermediate point does not land in a global chart. Indeed (2) and §4.1 apply on the enlarged disk for every initial phase. Apply (4) on the segment and project the output phase to the circle. This costs at most a constant times n^(5/3). The same argument from the outgoing side uses both outgoing p coordinates and the reversed estimates. This proves (12) without convexity of return strips.

In addition, if the labels differ and are both in a fixed finite interval [n₀,m], then

    D_i ≥ g_m,      D_{i+1} ≥ g_m                               (13)

for some g_m > 0. The elapsed phase of the local flight is single-valued on the incoming data, independent of the choice of lift. It also has this property when computed backwards from the outgoing data. The two possible elapsed phases differ by more than 1 by the choice in §4.3. The same segment comparison, now with a lower bound on the small coordinate depending on m, bounds the elapsed phase difference by a finite constant times the initial distance in either direction. Include the global chart map on the incoming side. This gives (13). There is no requirement of uniform separation for infinitely many labels.

### 6.2 A compact family and a Lipschitz image

Put Λ(n) = C n^(5/3). Choose m finite so that

    sum_{n=n₀}^m Λ(n)^(−3/5) > 1.

This is possible since the sum is a constant multiple of a harmonic sum. By continuity fix 3/5 < s < 1 such that Z = sum_{n=n₀}^m Λ(n)^(−s) > 1. Use the following one-sided space X of strings starting at position 1.

* At square positions j² prescribe the single label m+j.
* At every other position allow all integers from n₀ to m.

Use one copy for edges 0,1,2,… and another for edges −1,−2,−3,… in that order. For distinct strings with common prefix of length k define their distance to be

    R_k = product_{l=1}^k Λ(n_l)^(−1),       R_0 = 1,              (14)

and give identical strings distance zero. This is an ultrametric, since prefixes form nested cylinders and all the factors are strictly below one.

Let K⁺ be the projection to outgoing node 0 of **all** matched arrays for these strings with |w₀| ≤ 1, all |w_i| ≤ 11 and normals in [0,δ]. Compactness follows by taking a diagonal subsequence in the compact node boxes and the finite label and letter sets at each fixed position. Each equation is closed there. By §5 each point is doubly oscillatory. There is a surjective Lipschitz map

    K⁺  →  {w : |w| ≤ 1} × X × X                                (15)

with maximum product metric, given by reading w₀ and the two label strings. Indeed, agreement of the first k labels on one side gives at most R_k^(−1) growth in that direction by (12), regardless of the letters. A first difference can occur only at a nonsquare position, so (13) implies D₀ ≥ g_m R_k. This argument also proves that no two realizations at the same initial point can yield different label strings. The center projection is Lipschitz and surjectivity is §5. Neither uniqueness of a branch choice for each prescription nor a regular parameterization of the realizing orbits is needed.

### 6.3 Mass bound and flow dimension

Put independent probabilities Λ(n)^(−s)/Z at each free position and mass one on each prescribed symbol. For any prefix of length k its cylinder mass divided by R_k^s is

    Z^(−(k−floor(√k)))  product_{j²≤k} Λ(m+j)^s.

Its logarithm is −k log Z + O(√k log(k+2)), uniformly in the prefix, so this ratio is bounded by a finite constant. For a closed ball of radius 0 < ρ < 1 centered on a string, use the first k for which R_k ≤ ρ. Every member of the ball has that prefix, because a shorter agreement has distance greater than ρ. Thus every such ball has mass at most a constant times ρ^s, even across the compulsory flights. Multiply the two measures and normalized disk area. Product balls have mass O(ρ^(2+2s)). Covering by balls shows the target of (15) has dimension at least 2+2s. Since Lipschitz maps cannot increase Hausdorff dimension, the section has a compact subset of dimension at least 2+2s > 16/5.

The flow adds one dimension on the reduced joint level. For example, take a common small time interval about zero for the compact section set. Its product with K⁺ maps by (15) times the identity onto a space with the same ball estimate and an additional factor ρ from interval length. The physical flow map on that product is locally bi-Lipschitz in flow boxes, by transversality, and a finite cover by sufficiently small boxes suffices. Its image lies in O by time translation. Hence

    dim_H O ≥ 3 + 2s > 21/5.

The upper bound is the ambient dimension. No rotation parameter, energy interval, angular momentum interval or time at the compactified boundary is counted in this estimate.

## 7. Scope and comparison

[PC-15840](https://openrsi.foundation/openrsi-physics/commons/p/PC-015840/) asks in particular about dimension five. The bound leaves a gap to five. It gives neither a measure statement nor an exact dimension, and makes no claim for three equal masses or smaller normalized angular momentum.

GMPS Theorems 1.3–1.4 supply existence and symbolic dynamics. [Guardia and Paradela, arXiv:2512.02133v2](https://arxiv.org/pdf/2512.02133v2), Theorems C and D and §§5–6, give a blender and two-sided accumulation over an open part of infinity. Related Commons [#16061 for PC-10766](https://github.com/OpenRSI-Foundation/physics-commons/issues/16061), [fixed proof §§1–2 and 6](https://github.com/gitchw/physics-commons-contributions/blob/a2013adc1269c22d64fdb411968b026e405eba54/pc10766/proof.md), identifies an explicit accumulation disk for one orbit. We use the same GMPS setting and account for its domain exclusion. Here the disk at node zero labels distinct finite initial conditions, and two strings are independently recoverable there. The dimension of the closure of one orbit gives no such estimate.

The [Guardia–Lamas–Seara paper](https://web.mat.upc.edu/tere.m-seara/articles/GuardiaLSCMP2025legal.pdf) studies the circular restricted problem. [Garrido–Martín–Paradela](https://arxiv.org/abs/2411.02761) discuss higher-dimensional extensions in §1. [Gorodetski–Kaloshin](https://arxiv.org/abs/2610.25750), especially Theorem 3, prove a full three-dimensional conclusion in a restricted energy surface. Sparse excursions are also present in that work. Here the strict bound comes from a divergent flight sum and uniform control of two additional center variables on a four-dimensional section of the full system.
