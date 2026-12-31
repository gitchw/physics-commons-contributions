# Weak diffusion from one short resonance, with either sign of twist

## 1. Claim and scope

**Proposed theorem for [Physics Commons PC-4680](https://openrsi.foundation/openrsi-physics/commons/p/PC-004680/).** Use the usual uniform $C^r$ norm, $r$ an integer, say $20\le r<\infty$, and the period-one convention. Fix $n\ge2$. Suppose $h$ is $C^r$ and $D^2h$ is invertible at one interior point. In particular this includes every indefinite nonsingular Hessian in the question. On the unit sphere of real $C^r$ profiles $P(\theta,I,t)$ there are continuous nonnegative functions $\ell,e$, simultaneously positive on an open dense set $U$. In

$$
 \mathcal V=\{h+\varepsilon P:P\in U,\ 0<\varepsilon<e(P)\}
$$

there is a relatively open dense set of Hamiltonians having an orbit, in the action ball for its whole indicated duration, with

$$
 |I(T)-I(0)|>\ell(P),\qquad T\in\mathbb N.
$$

The same conclusion, with positive real travel time, holds on a **fixed** energy of the autonomous problem of the question, provided the indicated regular point with nondegenerate tangential Hessian exists on that energy. The energy is fixed before taking the generic set. Only short local passages are asserted. There is no bound on $T$, no assertion for every small amplitude on each good ray, and no uniformity in $P$ across the sphere. Decreasing $r$ to its optimal value is outside the claim. All approximations are on compact interior patches with cutoffs. For the usual convention of functions on the closed ball the same proof works.

We follow the quantifiers of Bernard, Kaloshin and Zhang [1, Theorem 1]. The argument uses the geometric approach to cylinders and homoclinic intersections in [2], the reachable-set idea in [3, §3], and the barrier and local displacement ideas in [4, §§2.5.4, 44–47]. We give the arguments needed here. In particular we do not assume a generic splitting theorem, a nonzero scattering phase, or a convex variational principle.

**Organization.** It suffices to find, arbitrarily near each direction, an open patch of directions and two constants $e_*,d_*>0$ such that for each direction in the patch and each $0<\varepsilon<e_*$ the total Hamiltonian can be approximated arbitrarily closely in $C^r$ by ones with a passage of size $>d_*$. The approximation may depend on the Hamiltonian and on $\varepsilon$. We first construct a cylinder and two passages away from it, with estimates uniform in $\varepsilon$. We then fix the amplitude. If drift fails, a twist-map frontier forbids a local crossing. A perturbation on the two passages makes that prohibition incompatible with extrema of two periodic functions. Section 10 assembles the quantifiers.

## 2. Preparing a resonance with no low modes

Start with any direction and any neighborhood on the sphere. On an interior patch where the Hessian is invertible, approximate the direction by a finite angular and temporal Fourier sum, locally, with arbitrarily small $C^r$ error. For instance convolve with product Fejér kernels on the angles and time, commuting each derivative through the convolution, and splice with an action cutoff. Work on a smaller patch of equality. Write $\omega=h_I$ and $H=D^2h$. Choose $I_0$ avoiding the finitely many hyperplanes $k\cdot\omega+l=0$ for nonzero modes $(k,l)$ of the sum. This is possible by local invertibility. Pick $m\in\mathbb Z^n$ such that

$$
 (\omega(I_0)-m)^t H(I_0)^{-1}(\omega(I_0)-m)\ne0 .
$$

A nonzero quadratic polynomial cannot vanish at every lattice point. Approximate the direction of $\omega(I_0)-m$ by a primitive integer direction $u$, and choose a point $\omega_c=m+\alpha u$ sufficiently close to $\omega(I_0)$ in the same frequency chart. With $I_c$ its inverse image, we have $u^t H(I_c)^{-1}u\ne0$, and all the finite divisors stay nonzero near $I_c$. In particular no nonconstant mode in the finite sum is identically resonant along this line.

Use a unimodular matrix $M$ with $Mu=e_n$ (integer row reduction). Set $(q,x)=M(\theta-mt)$ with $q\in\mathbb T^{n-1}$, $x\in\mathbb T$, and $I=M^t(p,J)$. The new integrable part $k$ is $h(I)-m\cdot I$. This is a periodic moving frame. At the chosen point $k_p=0$. The slow block $A=k_{pp}$ there is invertible since

$$
 \det A=\det(M H M^t)\ u^t H^{-1}u .
$$

This cofactor identity also shows why a null choice of direction must be avoided. Write, near $J_c$,

$$
 k_p(p_*(J),J)=0,\quad g(J)=k(p_*(J),J),\quad
 \Omega=g',\quad b=g''(J_c)=k_{JJ}-k_{Jp}A^{-1}k_{pJ}\ne0,\quad a=p_*'(J_c).
 \tag{1}
$$

Indeed $b=\det(M H M^t)/\det A$ there. The actions along this short graph lie strictly inside the chosen patch. Neither $a$ nor its components modulo integers need be nonzero.

### Choosing the slow potential

Put $d=n-2$. Choose a primitive $v\in\mathbb Z^{n-1}$ non-null for $A^{-1}$, again possible by polynomial nonvanishing. In a tube of the embedded circle $q=vs$ use $q=L\binom{s}{z}$, meaning $q=v s+L_\perp z$ with $s\in\mathbb T$, $z\in\mathbb R^d$ small. Take the columns of $L_\perp$ to span the $A^{-1}$-orthogonal complement of $v$. This chart is injective on a thin tube by primitivity and compactness. Transform momenta by $L^t$. Henceforth in the tube use $p,p_*,a$ in these coordinates and $q=(s,z)$. The slow block becomes $L^{-1}A L^{-t}=\operatorname{diag}(c,C)=A_0$ with $c\ne0$ and $C$ real symmetric invertible. Empty blocks in dimension two are omitted.

Choose a smooth periodic potential agreeing throughout a thinner tube with

$$
 V(s,z)=\frac{\cos(2\pi s)}{4\pi^2 c}-\frac12 z^t C^{-1} z .
 \tag{2}
$$

Extend with a transverse cutoff. Add $\lambda V(q)$ to the approximated profile in the moving frame with a spatial cutoff equal to one on the working patch. All integer changes are now fixed, so this costs arbitrarily little in $C^r$ by taking $\lambda>0$ small. Normalize on the unit sphere, absorbing this constant factor into the Fourier sum and $\lambda$. This construction permits a very small patch of nearby directions.

### One finite averaging step

Call the nonconstant modes of the fixed finite sum $D$ and the constant part $D_0(p,J)$. Use the time-$\varepsilon$ canonical change generated in the extended space by the periodic solution of

$$
 (\partial_t+k_{(p,J)}\cdot\partial_{(q,x)})S=D .
$$

The equation is in the original torus chart after $M$, before the local linear tube chart. Divide each coefficient by its nonzero $2\pi i$ times divisor and cut off away from the patch. With the old coordinates equal to the flow applied to the new ones, the change in the unperturbed extended Hamiltonian $E+k$ to first order is $-\varepsilon D$. Here $E$ is conjugate to $t$. No division involving the tail of a nearby profile is performed. On a smaller patch the transformed Hamiltonian, omitting $E$, is

$$
 K=k+\delta^2(V+R_0+R),\qquad
 \delta=\sqrt{\lambda\varepsilon},\quad R_0=D_0/\lambda .
 \tag{3}
$$

$R_0$ is angle independent and bounded with its derivatives by a fixed, possibly large constant. The $C^8$ norm of $R$ can be made arbitrarily small by shrinking the direction patch and $e_*$. Indeed the flow Taylor remainder is $O(\varepsilon^2)$ in $C^8$ by two differentiations along the generator, and the changed discrepancy of the profiles costs $O(\varepsilon\|P-P_{\rm center}\|_{C^{10}})$. Constants can depend on the finite data. We also allow the coefficient of $V$ before (3) to be a smooth function of actions equal to one at the center. In that case its difference from one is small in value on the patch, with bounded derivatives, and is treated separately in the scaled estimates below.

**Smooth representatives at fixed size.** For density, once $\varepsilon$ and a target are fixed we may smooth the *total* Hamiltonian on a slightly larger compact patch to arbitrary $C^r$ accuracy by local mollification. We may also use arbitrarily close smooth representatives of the reference integrable part and Fourier coefficients in the construction, with errors $o(\varepsilon)$ as small as needed at that fixed size. Use (1)–(3) for those representatives, putting any difference of totals divided by $\varepsilon$ in the profile error. The strict bounds, the tube and all smallness choices below have slack and are uniform under these approximations (one may keep $L,V$ fixed and count a small block error). The final difference of totals goes into the allowed perturbation of the **original fixed** $h$. This device permits smooth local Hamiltonian changes at fixed size without loss of derivatives in the density assertion. Sections 3–9 use such representatives. Only low derivatives are needed uniformly.

## 3. A uniform cylinder and its two excursions

In slow time $\tau=\delta t$ use $y=(p-p_*(J))/\delta$ and $j=(J-J_c)/\delta$. Treat $t\bmod1$ as a phase with $t'=1/\delta$. A prime in the flow equations denotes a slow-time derivative. All estimates below are on fixed bounded $y$ sets large enough to contain the indicated branches and margins. On an interval $|J-J_c|<6w$ the equations are arbitrarily close, in the sense of a small additive $C^5$ error in $(q,y,x,j,t)$, to

$$
 q'=A_0 y,\qquad y'=-V_q,\qquad
 x'=\Omega(J)/\delta-a^t A_0 y,\qquad j'=0 .
 \tag{4}
$$

In fact $q'=K_p/\delta$, $x'=K_J/\delta$, $j'=-R_x$, and $y'=-V_q-R_q+p_*'R_x$. Taylor expansion uses $k_{Jp}=-p_*'{}^t k_{pp}$ along the graph. Differentiation of functions of $J$ in $j$ costs a factor $\delta$. Thus the errors are bounded by a fixed constant times $w+\delta(1+\|R_0\|_{C^7})+\|R\|_{C^8}$, with an additional arbitrarily small representative error if needed. For a variable coefficient of (2) the force error is $O(w+\delta)$ in these norms by the same scaling. In particular a large angular speed has been retained exactly. Its first $j$ derivative is $\Omega'(J)$, close to $b$, and its higher derivatives are bounded.

We use auxiliary collars to make a compact invariant annulus. On $|J-J_c|\le5w$ keep the system unchanged. Turn off $R$ smoothly before $|J-J_c|=6w$ (also turn off the variable coefficient error and $R_0$ there). For fixed $w$, choose $\delta\ll w$ so the scaled estimates continue to hold, including derivatives of the cutoff. Outside, one can extend in $J$ as follows. Use the expansion of $k$ in $p-p_*$, retain $g$, interpolate the quadratic block to $A_0$ and cut off the cubic remainder. Extend $p_*'$ and $\Omega'$ to $a,b$ by cutoffs, integrating back and matching on the patch. Use a slightly larger original patch for these operations. The quadratic term in the tube is understood in the original linear momentum coordinates if extended outside it. The same estimates hold on the extended strip since $j$ derivatives of cutoffs cost $O(\delta/w)$ and the block discrepancy is $O(w)$. Only the local saddle and excursion tubes are needed. We may complete the vector field elsewhere smoothly. All segments in the reachable-set argument are required to stay inside the open tube. In the outer collars $j$ is constant. We work on the center between, for example, $J_c\pm7w$.

Here and below, errors in the scaled estimates can be prescribed as small as necessary by first taking $w$ small, then the profile neighborhood small, then $\delta$ small. This is done after the resonance and potential have been fixed.

### Local estimates and persistence

For (4) the saddle $q=0,\ y=0$ has exponents $+1,-1$ in every slow pair, since $-A_0V_{qq}(0)=\mathrm{Id}$ as a matrix identity. In the local angle $\xi=x+a^t q$ the center motion is a shear. We detail why the perturbed cylinder, its local strong fibers, and their projections are uniformly close in $C^2$ on fixed local boxes, with at least $C^3$ regularity. This also records the domination needed for shadowing. The geometry is the usual normally hyperbolic one [5, Appendices A–C].

Use linear normal coordinates $u_-,u_+$ for the two rates, and weight $j$ by a large fixed constant in the center norm. Lift angles for local trajectory estimates. After subtracting constant velocities the system near the saddle has the form

$$
 B'=f(B,u),\qquad u_-'=-u_-+f_-(B,u),\qquad
 u_+'=u_++f_+(B,u),\qquad B=(\xi,j,t),
$$

where constant velocities are understood in the first equation. All first derivatives of the three nonlinear terms have norm at most $\kappa$, as small as desired. Indeed the derivative of the shear is small in this weighted norm, the normal nonlinearities have vanishing first jet at zero in (4), and the other errors are small. Cut off the normal nonlinearities outside a small fixed normal neighborhood, leaving the shear alone. The normal forcing is bounded, with bounded derivatives through order five uniformly. Only differences of the center velocities enter contraction estimates. Here are details of the integral argument.

* Prescribe $B(0)$ on a whole-line orbit. Integrate its equation from zero and use the stable convolution from $-\infty$ with kernel $e^{-(\tau-s)}$ and the negative unstable integral to $+\infty$ with kernel $e^{\tau-s}$. In the supremum norm weighted by $e^{-\alpha|\tau|}$ the integral operator has Lipschitz constant bounded by $\kappa(1/\alpha+2/(1-\alpha))$ in a sum norm up to a fixed norm factor. Take $\alpha=1/100$ and $\kappa$ small enough also for all weights from $\alpha$ to $10\alpha$. The inhomogeneous center motion grows at most linearly at $u=0$ with fixed $j$ and phase, and the equations map the weighted space to itself. The fixed point has bounded normal components, small by comparison of the normal equations with $u=0$. Time translation and uniqueness give the invariant graph.
* Relative to any graph orbit $Z$, solve on $\tau\ge0$ for a difference $D$ by using $f_i(Z+D)-f_i(Z)$, prescribing the initial stable difference, using the stable integral from zero with its free decaying term, and using terminal integrals to infinity for both center and unstable differences. In norm $\sup e^{\beta\tau}|D|$, for $0.4\le\beta\le0.8$, the bound is a fixed factor times $\kappa(1/\beta+1/(1-\beta)+1/(1+\beta))$. This gives the stable fibers, with the reversed construction for unstable fibers. Phase differences are zero. Locally these parametrizations are embeddings by closeness to the product in linear saddle coordinates on a small box. The base is unique since center inverse growth has rate $O(\kappa)$.
* For clarity on differentiability, the first variation satisfies the same contraction with the differentiated free term. At order $i$ the other right hand terms are products of lower variations of total order $i$, multiplied by bounded derivatives of the field. For the whole-line construction use weight $2i\alpha$ at order $i\le4$ (bounds with $i\alpha$ follow by the product estimate). For the difference construction start at decay $0.8$ and allow loss $2i\alpha$ at order $i$. Each differentiated difference contains a decaying difference variation or a coefficient difference bounded by a constant times $|D|$ multiplying graph variations. These bounds follow successively by the same inverse contraction estimates. Difference quotients converge with a spare weight, by Taylor expansion on compact time intervals and the exponential weight margin on the tails. This proves the stated $C^3$ conclusion and continuous $C^2$ dependence under uniformly small $C^5$ changes of the right hand sides. For uniformity in the base, finite-time comparisons use the bounded derivatives and the sup norm of the **difference** of fields. Neither the absolute translation speed nor the length of the $j$ interval enters. This argument applies also to (4) with the very same shear as the perturbed system.

It follows that at each phase the cylinder is a small graph over $(x,j)$, in the original $x$ coordinate too. The change back from $\xi$ has angular derivative close to one along this graph. In fixed-phase canonical coordinates the restricted symplectic area divided by $\delta$ has density $1+o(1)$ up to orientation, since $dp/\delta=dy+p_*'dj$ and $dq$ on the graph is small. The time-one map $F$ on the phase-zero cylinder preserves this area with positive $C^2$ density, since the cylinder graph is $C^3$. Its angular derivative in $j$ is $\delta(b+o(1))$ by the variational equation in slow time over length $\delta$. Thus it is a twist diffeomorphism, isotopic to the identity, of a compact annulus with invariant ends. The ends are invariant by $j'=0$ there and uniqueness of the local graph. Time reversals of the inner map can be used for the twist sign.

### Sections away from the saddle

In (4) the two branches run respectively from $s=0$ to $1$ and from $s=1$ to $0$ at $z=0$. For either branch on $0<s<1$ the past and future sheets are

$$
 y_s=\pm\frac{\sin(\pi s)}{\pi c},\qquad
 y_z=C^{-1}z\ \text{(past)},\qquad y_z=-C^{-1}z\ \text{(future)} .
 \tag{5}
$$

Here the sign on $y_s$ selects the branch, identically for both sheets. These follow from $s''=\sin(2\pi s)/(2\pi)$, $z''=z$. The section $s=1/2$ is transverse. The two signs give disjoint neighborhoods there. At the same phase the label on the saddle cylinder has coordinates

$$
 (x+a^t(q-q_{\rm end}),j),
 \tag{6}
$$

where the endpoint lift is the past or future saddle as appropriate. This follows by differentiating $x+a^t q$ and using constant $j$. The past sheet means the unstable manifold, and the future sheet the stable one.

For the perturbed system these formulas on a fixed small section disk in $z$ hold with arbitrarily small $C^2$ errors in $(z,x,j,t)$ for $y$ and the labels. To see this, choose a fixed long finite slow time carrying the reference section back or forward inside the corresponding local sheet, with room to spare, and restrict the disk if necessary. Transport those local sheets by the opposite **fixed** duration. The derivatives of (4) are uniformly bounded, and finite-time flow comparisons through order two are uniform. At the section the reference sheets are graphs, with bounded inverse projections by (5) and the fixed-time parametrization (the shear and its inverse have bounded derivatives over that duration). Thus the perturbed graphs cover a slightly smaller disk. Transport the labels for the same duration by the center flow. This avoids differentiating a large translation at a variable hitting time. The two half-excursions on a branch use a small downstream flow box just beyond the section only on the future half and exactly once there, by (5), finite-time closeness and the local tails at the saddle. Boxes for opposite signs can be chosen disjoint.

All uniform small errors used below concern finitely many such choices. No asymptotic estimate on the splitting of the sheets will be required.

## 4. The possible invariant graphs

We use Birkhoff's graph theorem in the form of [6, Theorem 1.1] for an invariant upper or lower half-open annulus. The positive $C^2$ density can be straightened by integrating in $j$ on each fiber and normalizing by the fiber mass, then reparametrizing $x$ by the marginal mass. This $C^2$ coordinate change preserves verticals and the twist sign. It makes the invariant area a constant multiple of standard area. The definition preceding [6, Theorem 1.1, p. 2, condition (2)] requires a $C^1$ diffeomorphism and strictly positive vertical derivative of the lifted angular component. If needed, interchange the ends by vertical reflection to put the included end at the bottom, then invert the map for a negative sign. Inversion reverses the sign since the derivative has positive determinant. The changes preserve invariance and the graph property. In particular the invariant essential circles are graphs.

There is a useful stronger bound in scaled coordinates. **Every invariant essential graph has arbitrarily small Lipschitz constant in $j$**, by making the errors above sufficiently small. For any large fixed $L_0$ take $N$ with $N\delta$ within $\delta$ of $L_0$. On the center the angular components of $F^{\pm N}$ have derivatives in $x$ bounded by 2 and opposite derivatives in $j$ of magnitude at least $|b|L_0/2$, by comparison on this fixed slow-time interval with (4). The two lifted angular maps on a graph are increasing. Comparing two points by first varying $x$ and then $j$, using whichever iterate has the adverse sign, bounds the slope by $4/(|b|L_0)$. Choose $L_0$ before imposing field smallness. Transport through any fraction of a physical period preserves a small Lipschitz bound, since the map is a translation plus a map with derivative close to the identity in the sense that its full derivative is $\mathrm{Id}+O(\delta)$. Thus the suspended graph is $j=\gamma_t(x)$ with small oscillation also across phases ($j'=O(1)$ over slow time $\le\delta$). It is Lipschitz in $t$ at fixed size by the smooth flow and inversion of uniformly bi-Lipschitz angular projections.

Consider graphs in a closed interior slab, say $|J-J_c|\le4w$ at phase zero. We will arrange that this family is a countable union of families each having covering number $O(\rho^{-2})$ at scale $\rho$ in the supremum norm on the phase-zero graph. Only the irrational family needs a uniform estimate.

1. Distinct invariant graphs with irrational rotation numbers are disjoint. If two meet but differ, any open lens between them over a complementary interval of the coincidence set is a component of the complement of their union, bounded by arcs from the two circles. Such lenses are permuted, and each has positive area. Finite area forces a periodic lens and therefore periodic endpoints, precluding an irrational rotation number. This also treats a single common point by taking the interval on the cut circle. Disjoint graphs are ordered. For two ordered uniformly Lipschitz graphs whose distance is $\rho$, their means differ by at least a constant times $\rho^2$ for small $\rho$, by integrating their gap on an interval of length comparable to $\rho$. Partition the bounded mean interval into bins of that length in **mean**, i.e. proportional to $\rho^2$. This proves the estimate, also for the closure. Constants hereafter may depend on the fixed amplitude.
2. By an arbitrarily small smooth perturbation near the center we may require that all simple periodic points of the full phase-zero map whose orbits are in the working center neighborhood are nondegenerate at their least periods. Here is the local genericity argument. Use smooth perturbations supported in an interior tube containing all center runs over the slab with a margin, within $|J-J_c|<5w$. For a fixed period $k$ at a simple return choose a short phase interval during one of its $k$ laps disjoint in space-time from its other laps. Vary the Hamiltonian there by cutoff linear functions in space with time bumps. The derivative of the return value spans the full tangent space, since the symplectic matrix and transport to the endpoint are invertible and the normalized bumps can be taken sufficiently short. On compact sets of candidate returns away from repeated shorter laps, finitely many such parameters give a submersion at the zeros of return minus identity. Sard's theorem applied to the projection of this zero manifold gives density of transverse zeros. Compactness gives openness for exclusion of degenerate zeros on each compact test set. Exhaust by lower bounds on mutual distances of the $k$ phase-zero points and compact interior conditions on their laps, then intersect over $k$ and the exhaustion in the Baire space of smooth changes supported in a fixed closed neighborhood with the indicated interior. This works arbitrarily close in the smooth topology. Use smaller tests than the open boxes of permitted variations. All relevant graph orbits stay in their interiors by the margins and the phase bound. Later perturbations off this neighborhood leave the inner map unchanged.
3. A rational invariant circle of reduced rotation number $p/k$ has a nonempty compact set of periodic points of least period $k$ on it, hence finitely many by nondegeneracy. These are nondegenerate for the center return as well, by invariance of the tangent space. They are hyperbolic saddles on the center. Indeed the area derivative has determinant one at a return. A limiting unit secant to the right on the graph has all positive iterates by the derivative of $F^k$ in the closed right Lipschitz cone, by monotonicity and invariance. Complex conjugate eigenvalues are impossible since a rotation through a nonzero angle cannot have its whole orbit in such a pointed cone, even after linear conjugacy. Negative eigenvalues are impossible by alternating signs of the leading eigendirection, also for a Jordan block. The value $+1$ is excluded. Each intervening open graph arc tends under $F^k$ to a periodic endpoint by circle monotonicity without fixed points on that interval. It lies on a stable branch. More explicitly, a short closed end segment at its attracting endpoint stays in the local stable chart forever and hence coincides with an initial interval of one stable branch. The union of inverse iterates of this interval, omitting the endpoint, is both the open arc and the corresponding global half-branch. There are countably many isolated simple periodic points over all periods and finitely many branches per point. Thus there are only countably many rational graphs.

This use of periodic-point genericity does not require a no-rational-circles theorem.

## 5. What failure of passage would imply

Take the auxiliary system in an open tube containing the annulus, local fiber boxes and the two families of excursions with margins. The tube stays in the scaled bounded sets, with $|\dot J|\le C_1\delta^2$ in physical time. We seek a trajectory in it going from $J<J_c-3w$ to $J>J_c+3w$ at integer times. Suppose none exists.

At phase zero let $R_{\rm reach}$ be the union of the open sets reached from the lower open part $J<J_c-3w$ by nonnegative integers of flow with segments inside the tube. On the compact annulus let $W$ consist of bases whose open local stable fiber disks meet $R_{\rm reach}$. The disks are small enough that their one-step segments stay in the tube and their forward images lie inside the next disks. Such disks follow from the local difference equations in §3, in adapted normal coordinates where the stable linear part is $-1$ and the nonlinear derivative is small. Thus $W$ is relatively open, $FW\subset W$, and it contains a lower collar and misses an upper collar, with its transition confined to $|J-J_c|<4w$ since local fibers change $J$ by $O(\delta)$. By recurrence for the finite area of full support, recurrent points are dense in $W$. Their predecessors lie in $\overline W$ by taking limits of positive iterates, so $F\overline W=\overline W$.

A regular meeting of the past and future sheets will mean that at an excursion the incoming strong unstable fiber is transverse to the center-stable sheet, and the outgoing strong stable fiber transverse to the center-unstable sheet, on a fixed-time slice. The local map $S$ sends the incoming base to the outgoing base at that phase, transported to phase zero. It is a local diffeomorphism by transversality and dimension. For meetings given on a transverse flow section the same definition applies after transporting that section locally to phase zero. This transport is a diffeomorphism since both sections are transverse, and it intertwines the projected labels by flow equivariance. We restrict (7) to local excursions whose entire connecting segments and local tails stay inside the controlled tube with a margin, with both center labels in the interior away from the auxiliary end collars. This includes the neighborhoods of contacts of slab graphs used below, by (5)–(6) and confinement of the center orbits by the constant-$j$ collars. For these maps we have

$$
 S(\overline W\cap\operatorname{dom} S)\subset\overline W .
 \tag{7}
$$

We include the shadowing detail, adapting [3, §3] to the small normal rates in physical time. In a small fixed-phase box straighten the two sheets with their fiber coordinates $(s_-,B,s_+)$, now $B$ a phase-zero base. A joint chart is obtained by adding the two fiber parametrizations and subtracting the common base in tubular coordinates. The bundles are trivial by closeness to the reference. On either axis the next base is exactly $F B$. Writing subscripts 1 for output, for some $\lambda_1<1$,

$$
 |s_{-,1}|\le\lambda_1|s_-|,\quad
 s_+=D(s_-,B,s_{+,1}),\quad |D|\le\lambda_1|s_{+,1}|,\quad
 {\rm dist}(B_1,F B)\le C_2|s_-||s_+|,\quad
 \lambda_1\operatorname{Lip}(F)<1 .
 \tag{8}
$$

Indeed on the local fibers the stable derivative and inverse unstable derivative contract at rate at least $1-O(\kappa)$ in slow time, using the initial normal differences of §3. The center Lipschitz bound in the weighted coordinates is $e^{O(\kappa)\delta}$. Take for instance $\lambda_1=e^{-\delta/2}$ by shrinking the box at this fixed $\delta$. Use the inverse function theorem in the unstable coordinate, and the mixed derivative bound for the base, which vanishes as a discrepancy on both axes. The chart is extended beyond the annulus ends with invariant $j$ collars. All radii may be decreased, choosing the stable disks in the definition of $W$ accordingly.

For an incoming base $B_*\in\overline W$ take the meeting back a fixed large integer $N_1$ to a local unstable point above $B_0=F^{-N_1}B_*$. The returning stable sheet is a graph $s_+=\psi(s_-,B)$ there by transversality. A further fixed $N_1+M_1$ steps forward from this graph land inside the local stable disks with labels near $F^{M_1}S(B_*)$, by choosing $M_1$ large and restricting the graph. All these finite flights stay in the tube.

Choose recurrent $B\in W$ close to $B_0$ and an initial $(s_{-,0},B,0)\in R_{\rm reach}$. For arbitrarily long returns $F^k B\to B$, solve for a nearby initial unstable coordinate hitting the returning graph at step $k$. Extend $\psi$ by a cutoff inside a small closed unstable ball. Given $k+1$ trial unstable coordinates in that ball, compute the stable and base coordinates forward from the prescribed ones, using the trial inputs. Replace each trial before the last by $D(s_{-,i},B_i,s_{+,i+1})$ and the last by $\psi(s_{-,k},B_k)$. This continuous self-map of a product of balls has a Brouwer fixed point. The forward computation can be made on the extended cylinder with global fiber coordinates and slightly larger output boxes. At the fixed point (8) gives

$$
 |s_{-,i}|\le C_3\lambda_1^i,\quad |s_{+,i}|\le C_3\lambda_1^{k-i},\quad
 {\rm dist}(B_i,F^iB)\le C_4\lambda_1^k\sum_{l=0}^{i-1}\operatorname{Lip}(F)^l=o(1)
 \quad(0\le i\le k).
$$

The collars keep these true orbit segments inside the working boxes with margins at the auxiliary ends (the starting bases are interior, away from the constant-$j$ end collars). For each fixed approximating $B$ the initial point is in the open reachable set for large returns. The terminal point uses the original graph for $B$ sufficiently close to $B_0$. Taking the limits and then following the fixed forward flight proves $F^{M_1}S(B_*)\in\overline W$, giving (7).

Let $K_0$ be the connected component of $\overline W$ containing the bottom. It is an invariant continuum. Its complementary domain containing the top is an invariant half-open annulus. Indeed collapse the boundary circles to poles. A complementary domain of a continuum on the sphere is simply connected (its complement is connected), and here is a disk. Restoring the upper circle gives the asserted annulus. The graph theorem in §4 gives its frontier $\Gamma$, an invariant graph contained in $K_0$ in the interior slab. No point of $K_0$ is strictly above $\Gamma$. For **each such regular meeting taking a point of $\Gamma$ to $\Gamma$**, the image under $S$ of a sufficiently small connected arc of $\Gamma$ around that point is in $K_0$ by (7) and connectedness. In particular

$$
 \text{near such a meeting, incoming on }\Gamma
 \quad\Longrightarrow\quad \text{outgoing on or below }\Gamma .
 \tag{9}
$$

No assertion about the two sides at a singular meeting is used.

## 6. Two periodic splitting functions per invariant graph

Return to the section $s=1/2$ on either branch, now in $E+K=0$ with time included. Solve for $p_s$ locally since $K_{p_s}$ has fixed nonzero sign by (5). The section has canonical variables and Liouville form

$$
 Q=(z,x,t),\quad P_{\rm sec}=(p_z,J,E),\qquad
 \eta=p_z^t dz+J dx+E dt .
$$

Denote the two sheet traces by $\mathcal C^-,\mathcal C^+$ (past and future). They are smooth to at least order two with graphs

$$
 p_z=W^\pm(z,x,t,J),\qquad E=D^\pm(z,x,t,J).
 \tag{10}
$$

This follows from (5), taking $E=-K$. Here $K_{p_s}$ is of order $\delta$ at the middle, since $s'=\pm1/\pi$ in (4)–(5). The two charts with opposite signs of $p_s-p_{*,s}$ are kept separate. Locally label a point of each sheet by its same-time wave label followed along the center to phase zero, choosing a continuous lift of the time. A change of lift composes this label with an iterate of $F$.

Here are the symplectic details we need.

* A fixed-time sheet projects onto the cylinder with kernel the strong fiber directions. These directions pair to zero with its tangent space for the symplectic form. Transport the vectors to the corresponding infinite end. A fiber vector decays exponentially faster than the growth of any sheet tangent by §3 (differentiate the fiber parametrizations and center flow). Symplectic invariance proves the assertion. The restricted form is the pullback of the center form. Indeed it annihilates verticals and is closed, hence in local fiber coordinates is independent of the fiber variables, and agrees on the zero section. The same conclusion holds on the global pieces by transport. On the extended energy surface the Hamiltonian vector field is in the kernel of the restricted two-form. Transport between transverse sections along the flow thus preserves the two-form, including at variable transport times, by direct differentiation. Consequently each $\mathcal C^\pm$ is coisotropic, of dimension $n+1$ in dimension $2n$, and its characteristic kernel is exactly the kernel of the local phase-zero label map, of dimension $n-1$. In particular (9) applies to regular meetings in these coordinates. Varying the meeting time causes no ambiguity since phase-zero labels of a whole orbit are fixed locally.
* For an invariant graph let $\mathcal L^\pm$ be the points on (10) whose label is on the graph. At each $(z,x,t)$ determine $j$ from
$$
 j_{\rm label}=\gamma_t(x_{\rm label}) .
$$
By (6) the left side is $j+o(1)$ in $C^1$ discrepancy, and the right has small Lipschitz constant in $j$. Inverting by contraction gives a unique solution $j^\pm$ near the graph height. It is Lipschitz in $(z,x,t)$ and in the graph in sup norm, with small Lipschitz constant in $(z,x)$ and small mutual difference between the two heights. To compare different graphs, first transport them from phase zero by a fraction of one period and use the uniform inverse angular Lipschitz bound in §4. The estimates hold for the whole section disk and the closed interior slab.
* The two momentum graphs $\mathcal L^\pm$ define closed Lipschitz one-forms on the disk times $\mathbb T^2$, with equal periods. For a direct check, the transported graph on the center sweeps a two-torus. Its tangent directions are the flow and a curve direction, so the extended two-form vanishes there almost everywhere. Saturating by strong fibers still gives zero, by the first bullet. Equivalently every section loop on either graph can be slid along its strong fibers to the center torus without changing its integral of the extended Liouville form. For this slide first transport by a fixed duration toward the end, contract inside local fibers, and transport back, comparing with the same-time wave labels. The flow on the energy surface contributes zero two-form in the flow direction. These integral statements apply to Lipschitz paths by Stokes on Lipschitz rectangles, or by subdividing the slide into fiber charts and using the local pullback identity there. On the suspended torus one may use charts of phase-zero graph parameter and flow time, where any Lipschitz parameter rectangle has zero integral of the two-form. The winding of a section loop in $(x,t)$ agrees with its label winding on the suspended torus by (6), since the correction to $x$ is a single-valued translation plus a small periodic error and time is unchanged. Thus the periods agree for the two sheets. This argument gives zero circulation on contractible loops as well. It does not require differentiability of the invariant circle at the contacts.

Write $dG$ for the past one-form minus the future one-form, with a periodic $C^{1,1}$ primitive by equality of periods. There is one $G$ on each branch for each graph. Its transverse equation has the form

$$
 \delta^{-1} G_z=2C^{-1}z+\mathcal E(z,x,t),
 \qquad \|\mathcal E\|_\infty+\operatorname{Lip}_z\mathcal E
 \ \text{arbitrarily small}.
 \tag{11}
$$

Indeed $W^\pm=p_{*,z}(J)+\delta(\mp C^{-1}z+o(1))$, with the upper sign for the future and $o(1)$ in scaled $C^1$. The difference of $p_{*,z}$ divided by $\delta$ is bounded by a constant times $|j^{-}-j^{+}|$, and its $z$ Lipschitz bound uses the small slopes of both $j^\pm$. Here $p_{*,z}$ denotes the momentum component. Choose the disk before requiring this smallness. By contraction there is a unique zero $z=Z(x,t)$ well inside it, Lipschitz also with respect to the input graph in sup norm. For $d=0$ no elimination is necessary. The reduced function

$$
 B_\Gamma(x,t)=G(Z(x,t),x,t),\qquad
 \nabla B_\Gamma=(G_x,G_t)(Z(x,t),x,t)
 \tag{12}
$$

is periodic and $C^{1,1}$. The derivative follows by a first-order expansion with $G_z=0$ and Lipschitz $Z$. The displayed gradient depends Lipschitz continuously on the graph at fixed amplitude. Its zeros are exactly the meetings with both labels on $\Gamma$ in the chosen pieces, called contacts below. Maxima and minima therefore give contacts. No sign of $C$ was used.

## 7. The singularity test and realizable perturbations

Use the canonical Poisson bracket $\{f,g\}=f_Qg_P-f_Pg_Q$ with the contractions understood. For each coisotropic (10) take the $n-1$ constraints

$$
 f^\pm=(p_z-W^\pm,\ E-D^\pm).
$$

At a contact put
$$
 \mathcal D=\det\big(\{f^-_i,f^+_j\}\big)_{i,j=1}^{n-1}.
 \tag{13}
$$

The characteristic space on each side is spanned by the Hamiltonian vectors of its constraints. Thus $\mathcal D\ne0$ says exactly that each characteristic space is transverse to the other sheet, equivalently the regularity used in §5. In particular the intersection is then a surface mapped locally diffeomorphically to each phase-zero base, since the kernels have zero intersection with that surface's tangent plane.

We can change the future trace by an exact section shear

$$
 (p_z,J,E)\longmapsto(p_z,J+\phi_x,E+\phi_t)
 \tag{14}
$$

for any sufficiently small smooth periodic $\phi(x,t)$, separately on the two branches, leaving the past trace and center unchanged. Labels are carried with the shear. Thus $Z$ is unchanged and $B_\Gamma$ changes by $-\phi$ up to a constant for **all** graphs at once.

To justify realization, restrict to a slightly enlarged compact piece containing all relevant traces and their small translates. Use a cutoff equal to one there in the section Hamiltonian generating the shear. Use $s$ as clock just downstream, reversing its sign on the decreasing flight. If the clock is $\sigma$, solve the energy equation for its conjugate as $p_\sigma=-H_\sigma(Q,P_{\rm sec})$. Then the section evolution is generated by $H_\sigma$ and $\partial_E H_\sigma=1/K_{p_\sigma}>0$. If $U_\sigma$ is the original evolution from the section, adding $\chi(\sigma)A\circ U_\sigma^{-1}$ to $H_\sigma$, with a compactly supported time bump of integral one, inserts the time-one map of $A$ **before** the original evolution by the chain rule. Denote (14) by $S_\phi$ and insert its inverse. If $U$ is the original end map of the box, then $(U\circ S_\phi^{-1})(S_\phi p)=U(p)$. The two inputs have equal time coordinate and the terminal points agree. The difference of the lifted elapsed times is an integer and stays zero by continuity along the small shear isotopy. Consequently the returning stable trace is transported by (14) with its same-time future labels unchanged. The center flow itself never enters the box. The inverse energy equation recovers a smooth time-periodic $K_{\rm new}$ since the derivative in $E$ stays positive. It agrees outside the flow box and can be made arbitrarily close in $C^r$ at this fixed amplitude, using smooth representatives. The boxes lie within the region of equality with the physical system, by the slab margins, (5) and (6). On both half-flights outside the local ends, bounded slow flight times give $O(\delta)$ changes of physical $J$. The infinite tails lie by definition on fibers of center orbits. For the graphs these remain in the slab with margins. A small downstream box meets just the chosen future half as in §3. Thus this construction affects precisely the desired local data, including after cutoff. Only local neighborhoods of the compact graph family are needed.

The dependence of (13) on $\phi_{tt}$ with its gradient and other second derivatives fixed is affine with nonzero coefficient. Indeed in (10) for the moved side substitute $J-\phi_x$ for $J$, and add $\phi_t$ to $D^+$. Only the last row and last column intersection of the bracket matrix involves $\phi_{tt}$, with coefficient $+1$ in our convention. Its cofactor at zero shear is the determinant of

$$
 \left(\partial_{z_i}W^+_j-\partial_{z_j}W^-_i
    +W^-_{i,x}W^+_{j,J}-W^-_{i,J}W^+_{j,x}\right)_{ij}
       =\delta(-2C^{-1}+o(1)).
 \tag{15}
$$

Here derivatives are at common $J$ holding the other section variables fixed, $W_x=O(\delta)o(1)$ and $W_J$ is bounded. The empty determinant is one. Invertibility persists for small shears at fixed size. This calculation concerns the smooth sheets, requiring no second derivative of $\gamma_t$ or of the reduced function at a contact.

## 8. Simultaneous genericity, including singular contacts

We show that arbitrarily small pairs of smooth shears can be chosen so that for **every** invariant graph in the slab

* On each branch the contact set is totally disconnected.
* Across both branches together at most two distinct contacts are singular.

All constants in this section may depend on $\delta>0$. One may take the closure of the irrational family of §4 and the individual rational graphs as separate compact parameter sets. A uniform limit of the graphs is invariant and remains in the slab. These families do not change at all under (14).

Here are the parameter counts with a covering proof. Work on the disjoint union of two copies of $\mathbb T^2$ with coordinates $(x,t)$. Cover triples of distinct points by countably many products of three mutually disjoint compact coordinate rectangles in this union, each with a slightly larger disjoint neighborhood. For one product use independent smooth perturbations on the three rectangles. Start about any sufficiently small smooth pair in the open shear neighborhood where the cofactor bound holds.

For three singular contacts use on each rectangle three parameters, the coefficients of $x,t,t^2/2$ in lifted local coordinates with cutoffs identically one nearby. At any fixed graph and triple, the two equations
$\nabla B_\Gamma-\nabla\phi=0$ prescribe the two first derivatives. At those gradients the third equation $\mathcal D=0$ prescribes the $tt$ derivative by (15). These three prescribed jet components determine the added three coefficients by a uniformly invertible triangular system. For evaluating (13) take the past point given by (11)–(12) and the moved constraints (10), with the prescribed gradient substituted. All quantities are Lipschitz in the three points and in the graph with its sup metric, on the subset where the jets are admissible. This follows from (10)–(12), smooth dependence on the section coordinates and the nonzero cofactor, bounded away from zero on the compact working set at fixed size. In particular there is no invocation of Sard on a space of Lipschitz circles.

The forbidden nine coefficients are contained in a Lipschitz image of a subset with covering number $O(\rho^{-6-2})$ by §4. Its nine-dimensional volume is zero by covering the image with balls of radius $O(\rho)$ and letting $\rho$ decrease to zero. Thus avoiding such a triple is dense and is open for the compact test by continuity.

For total disconnectedness, any connected subset with two different points on a branch projects on at least one of the $x,t$ circles onto a set containing an interval. Choose three distinct rational coordinates in that interval and three contacts with those projected coordinates. Test all such rational triples, for either projection. On disjoint rectangles as above only two linear coefficients per rectangle are needed, fixed by the gradient equations. The remaining point parameters have dimension three altogether. Thus the cover count is $O(\rho^{-3-2})$ against six coefficients, again giving avoidance on open dense sets. Baire's theorem in the open smooth shear neighborhood gives the two conclusions simultaneously. Distinct contacts on different branches count separately even at equal angular coordinates. Within a branch equality of angular coordinates forces the same contact by uniqueness in (11).

## 9. An extremum that cannot be removed

Apply §8. If there is no passage, let $\Gamma$ be the frontier of §5 for the resulting system. Both reduced functions (including their shears) are nonconstant by total disconnectedness. Their two maximum sets and two minimum sets are four nonempty pairwise disjoint compact sets on the disjoint union. At most two singular points exist in this union. Hence there is a whole extremal set $A$ consisting of regular contacts. We use one such set on one branch. Changing the sign of the difference function if necessary, take it to be the full maximum set of that signed function. We will use a local symplectic deformation **only as an intersection argument**. No additional change of the actual dynamics or the frontier is made.

For each contact in $A$, work near the meeting on the section. The local future label $\pi^+$ has two $C^2$ coordinates $(X,Y)$ on the center at phase zero, with $X$ the angular coordinate and $Y$ increasing vertically, chosen so the center form is $dY\wedge dX$ by integrating the positive area density. By §6 the pullback to $\mathcal C^+$ is its restricted two-form. There is a local Hamiltonian flow of the section preserving $\mathcal C^+$ and moving its labels by $(X,Y)\mapsto(X,Y+\sigma)$ for small positive time $\sigma$. Indeed extend $-X\circ\pi^+$ from this sheet using a real lift and local coordinates. Its differential annihilates the characteristic kernel there, so its Hamiltonian vector field is tangent to the sheet and projects to the indicated vertical vector, with the convention $\dot Q=H_P,\ \dot P=-H_Q$. A cutoff can be one on a smaller neighborhood. Only the angular coordinate $X$ occurs in the generator, so the $C^3$ label and sheet data suffice. The shifted future graph has outgoing label strictly above the original graph wherever the move is this translation. At a meeting with the unchanged past graph the incoming label would be on $\Gamma$. This is impossible near the original contact by (9), since the coisotropics there are unchanged as sets and the **original** label of the moved point would be above $\Gamma$. Shrink neighborhoods to the domains of the regular local maps.

Since a compact totally disconnected metric space has a basis of relatively clopen sets, partition $A$ into finitely many disjoint compact pieces in these neighborhoods. For example use that the intersection of all clopen neighborhoods of a point in a compact Hausdorff space is its component, and compactness followed by finite refinement. Take pairwise disjoint open neighborhoods of the pieces with closures in the chosen charts. Use the local Hamiltonians with cutoffs on these neighborhoods, equal to the displayed generators on smaller neighborhoods covering the pieces. For every sufficiently small positive time, the displaced future graph cannot meet the past graph in a fixed open neighborhood of $A$ in the section. The cutoff transition zones do not enter this statement.

Here is why the maximum must nevertheless persist nearby. The small Hamiltonian move of the future momentum graph is still a momentum graph on the disk times the torus, with unchanged periods. Its base reparametrization is identity plus a Lipschitz displacement of size $O(\sigma)$ in Lipschitz norm at fixed amplitude, by composing a $C^1$-small change with the original Lipschitz graph. It is the identity near the disk boundary and has a Lipschitz inverse by contraction. The Liouville form changes by an exact differential under Hamiltonian flow by Cartan's formula. The new difference primitive thus converges in $C^1$ after fixing its additive constant. Moreover (11) still permits contraction in $z$. To see the slope assertion, write the old future $p_z$ as a constant linear term $-\delta C^{-1}z$ plus a remainder with small $z$ Lipschitz constant relative to $\delta$, using the individual bound in the proof of (11). Its full Lipschitz constant at fixed amplitude is finite. Under the inverse base change the variation in $(x,t)$ for a pure $z$ increment is $O(\sigma)$ times that increment. The factor on $z$ increments is at most $1+O(\sigma)$, and the direct momentum change contributes $O(\sigma)$ in Lipschitz norm. Thus the required small $z$ remainder persists for $\sigma$ sufficiently small compared with the fixed $\delta$ and the finite constants. This argument does not assume norm continuity of translation in the Lipschitz seminorm.

The new transverse zeros converge uniformly to the old ones by contraction. The new signed reduced functions converge uniformly and satisfy (12) for the moved graphs. Maxima give genuine intersections. Along any sequence of move sizes tending to zero, any limit of those maxima belongs to $A$, and the intersection points converge along subsequences to the corresponding original contacts. This contradicts disjointness near $A$. The desired passage therefore exists.

The two branches avoid a subtlety in this argument. A generic assertion about one smooth graph, or a claim that every extremum is a regular contact, would not control a frontier selected after perturbation. The count in §8 leaves room for singularities while guaranteeing an entire regular extremal set.

## 10. Return to the original system and the open dense sets

For the auxiliary passage take the first integer visit with $J>J_c+2w$ and the last preceding integer visit with $J<J_c-2w$. Since $|\dot J|\le C_1\delta^2$, the segment including both endpoints stays in $|J-J_c|<3w$ for sufficiently small size. It is a physical segment. The action cutoff and the tube can be chosen with the working region compactly inside $B$ since $p=p_*(J)+\delta y$ with bounded $y$. Near the saddle and along the excursions the slow angle tube is the one used in §2. In defining the reachable set one uses an open tube there with a slightly larger tube for the local constructions, so no assertion about a modified outside flow is needed. Integer translation resets the starting phase. The moving-frame action projection $J=u^t I$ follows from $M u=e_n$, and averaging changes actions by $O(\varepsilon)$ uniformly. Consequently, for example, $d_*=w/(1+|u|)$ is a strict lower bound in original action norm after decreasing $e_*$. This constant depends on the direction patch but is independent of the amplitude. The subsequent changes in §§4 and 7 are perturbations of the Hamiltonian in these fixed coordinates. They do not change the coordinate map and may be arbitrarily small at fixed amplitude. All strict passage margins persist for sufficiently close Hamiltonians on the finite segment by continuous dependence, even if the time is very large.

**Checks on borderline cases.** If the center displacement (6) differs by an integer between endpoints, the two induced maps on the base circle coincide in the reference system. Equations (11) and (15) still have the same leading transverse matrices, and (14) still changes the full two-variable splitting function. In dimension two the transverse rank is zero. Then (13) is a scalar and the coefficient of $\phi_{tt}$ is one. If all kicks are suppressed, a coincident pair of sheets can have an entire torus of contacts. That case fails §8 and the extremum argument alone would give no drift.

**Autonomous formulation.** Fix a regular point on the specified energy $E_0$ and choose a signed permutation of angle-action pairs giving a clock $t$ with $\partial_{I_0}h=\nu>0$ there, where now $I_0$ denotes its conjugate action. Write the other actions as $I$. Solve
$$
 h(I,-k_\varepsilon)+\varepsilon P(\theta,t,I,-k_\varepsilon)=E_0
$$
where $k_\varepsilon=k_\varepsilon(\theta,I,t)$ and the two angle arguments of $P$ precede the actions. The implicit function theorem applies on a compact subpatch with $\nu$ bounded below, uniformly for nearby directions. Division by $\dot t$ in Hamilton's equations gives the time-periodic Hamiltonian $k_\varepsilon$. With $k=k_0$ and $T v=(v,-Dk\,v)$,
$$
 D^2 k=\nu^{-1}T^t D^2h\,T,\qquad
 k_\varepsilon=k+\varepsilon P(\theta,t,I,-k)/\nu+o(\varepsilon).
 \tag{16}
$$
Here the expansion is needed only in $C^{10}$, obtained by differentiating the energy equation in size and integrating, with bounds uniform in the direction patch since $r\ge20$. Thus the tangential hypothesis gives exactly the required nonsingularity, also for indefinite signature. There is no condition on invertibility of the full autonomous Hessian.

To implement §2, truncate the Fourier series by the same local approximation **before** reducing, in the original autonomous angles. Evaluation at $I_0=-k$ and division by $\nu$ preserve the finite set of frequencies. Add the potential in the full space with coefficient $\lambda\nu_c$ where $\nu_c$ is the center speed. After reduction the coefficient relative to $\lambda$ is $\nu_c/\nu$ as permitted in §3. This avoids assuming surjectivity of a derivative-losing map on direction spheres. Smooth the full total locally at the fixed size, as above. For any subsequent sufficiently small smooth compactly supported reduced change $\Delta k$ in original reduced coordinates, replace the smoothed full Hamiltonian $H$ locally by
$$
 H_{\rm new}(\theta,t,I,I_0)=H(\theta,t,I,I_0+\Delta k(\theta,I,t)).
 \tag{17}
$$
Use a cutoff on the shift equal to one around the compact portion of the energy graph. This realizes $k_\varepsilon+\Delta k$ exactly there and is arbitrarily small in $C^r$ for the smooth representative. The frame and averaging changes are fixed periodic canonical maps, so reduced perturbations in their coordinates are first pulled back by these maps. All changes fit in the full ball. The retained actions alone give the displacement bound, and positive clock speed gives a finite positive physical time. Openness on the fixed energy follows by varying the initial clock action implicitly and using the strict interior margins.

**Genericity.** The local statement of §1 has now been proved. To see explicitly how to obtain continuous functions, take a maximal disjoint family of open sphere balls, each with closure in some good patch (or use the entire sphere if appropriate). Its union $U$ is dense since every open set contains a good subpatch. On each ball $O$ set
$$
 \ell(P)=\tfrac12\min\{d_*,1,\operatorname{dist}(P,O^c)\},\qquad
 e(P)=\tfrac12\min\{e_*,1,\operatorname{dist}(P,O^c)\},
$$
using the constants for its patch, with distance to the empty set taken infinite. Set both to zero outside $U$. These functions are continuous, including at accumulation points of balls by the distance bound. Polar coordinates of the difference from $h$ are a homeomorphism off zero. In $\mathcal V$ the strict interior passage condition with threshold $\ell(P)$ is open. It is dense by the arbitrary fixed-size total approximations, which stay in the same ball and below the continuous cutoff if sufficiently close. Their normalized directions and amplitudes may both change. This is exactly the two-stage assertion in §1. $\square$

## 11. Prior work, dependence and limits

1. P. Bernard, V. Kaloshin and K. Zhang, [Arnold diffusion in arbitrary degrees of freedom and normally hyperbolic invariant cylinders](https://arxiv.org/pdf/1701.05445), Theorem 1 and §1.3. This gives the convex benchmark and the two open dense sets. Our argument uses a direction patch with a deliberately chosen resonant potential and never applies their convex theorem to the indefinite block.
2. J.-P. Marco, [A symplectic approach to Arnold diffusion problems](https://library.slmath.org/books/Book72/files/072-08-Marco.pdf), especially §§4–5, Proposition 23, Lemma 28 and the discussion of Theorem 31. These are precedents for the equal-period intersection argument, the singular locus, and local perturbations of a homoclinic correspondence. We do not appeal to the generic good-cylinder statement in that model.
3. H.-M. Yu, [Physics Commons #14162](https://github.com/OpenRSI-Foundation/physics-commons/issues/14162), [fixed proof, especially §3](https://github.com/hmyuuu/OP/blob/aa42f034f37e7d6505c36c01d096adfde50e9dd9/problems/pc-011938-generic-global-arnold-diffusion-coupled-analytic-systems/proof.md). Our §5 adapts the reachable stable fibers, recurrence and finite-box shadowing argument there. That work deals with a prescribed a priori unstable analytic model and a nonintegral phase shift. Our sector is built from an integrable system, has weak normal rates in physical time and allows any shift. See also A. Delshams and K. Zhang, [Generic Global Diffusion for Analytic a Priori Unstable Systems](https://web.mat.upc.edu/amadeu.delshams/articles/DelshamsZ2025CMP.pdf), introduction, for the distinction between settings.
4. A. Gulkanov, [The Arnold Diffusion Conjecture for Generic Analytic Hamiltonian Systems with Three or More Degrees of Freedom](https://arxiv.org/pdf/2612.36634), December 2026 preprint. Compare §1.3(5), §2.2, §2.5.4 and Definition 7.5. The two-sheet displacement strategy in its overview of §§44–47 is particularly relevant. Its stated generic analytic autonomous results do not cover the linear clock extension, as the author notes. We do not certify or invoke those results. We use a single short twist interval, explicit small-slope graphs and transverse elimination instead of an intersection theorem for arbitrary exact tori. The two directions around one saddle and three-point jet exclusions allow an extremal set free of singularities. Our conclusion is weaker in itinerary and amplitude quantifiers.
5. M. Gidea and R. de la Llave, [Global Melnikov Theory in Hamiltonian Systems with General Time-Dependent Perturbations](https://arxiv.org/pdf/1710.01849), Appendices A–C, for terminology and background on extensions, strong fibers and wave maps. No Melnikov nondegeneracy is assumed.
6. P. Le Calvez, [Twist maps of the annulus: an abstract point of view](https://arxiv.org/pdf/2210.11110), Theorems 1.1 and 3.1. This is the graph theorem used in §§4–5. The map preserves finite area with positive $C^2$ density, is isotopic to identity and has a twist of fixed strict sign, and the domain used is the invariant half-open annulus with one end included.
7. A. Bounemoura and V. Kaloshin, [Generic fast diffusion for a class of non-convex Hamiltonians with two degrees of freedom](https://arxiv.org/pdf/1304.3050), and H.-M. Yu, [Physics Commons #14094](https://github.com/OpenRSI-Foundation/physics-commons/issues/14094), [fixed proof](https://github.com/hmyuuu/OP/blob/193ea769b88375307c8a0b8702798622c8069056/problems/pc-010762-arnold-diffusion-real-analytic-hamiltonians/proof.md). Those fast mechanisms concern special geometries. The rational-hyperplane sufficient condition in the latter would require the extended frequency $(\nabla h,1)$ to remain parallel to a fixed vector along a critical arc. Its last entry fixes the scalar, so the retained actions are locally constant by Hessian invertibility. Pure motion in the extra action cannot produce the requested drift or stay on one energy with retained actions fixed. We make no claim of fast transport. See also the [Kozlov paper listed on the problem page](https://www.mathnet.ru/eng/rm10261) for context on examples. No result from it is required here.

**Degeneracies.** In particular $h=(I_1^2-I_2^2)/2$ has null directions, but (1) requires only one non-null choice near the selected frequency, with the freedom of an integer frame translation. Even vanishing of $\omega^t H^{-1}\omega$ everywhere in a patch causes no problem for that choice. Formula (2) handles indefinite transverse inertia. The projected shift can vanish. Singular contacts are allowed as in §8. A Hessian singular throughout the ball, or a regular autonomous level whose tangential restriction is everywhere singular, is outside the stated hypotheses. No conclusion for those cases follows here.
