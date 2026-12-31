# Spectral returns, stable periodic points and negative Chern proportionality

## 1. Results

Let $(M^{2n},\omega)$ be closed and connected. Use $\iota_{X_H}\omega=-dH$, a smooth time-periodic Hamiltonian $H$, and $\varphi=\varphi_H^1\ne\mathrm{id}$. All spectral invariants below use **rational coefficients**. Write $c(K)=c_{[M]}(K)$ and

$$
\gamma(\psi)=\inf_{\varphi_K^1=\psi}\big(c(K)+c(\bar K)\big),
\qquad \bar K_t=-K_t\circ\varphi_K^t .
$$

A return sequence means $k_j\to\infty$ in the positive integers with $\gamma(\varphi^{k_j})\to0$. We prove partial results on [PC-9713](https://openrsi.foundation/openrsi-physics/commons/p/PC-009713/), part (i) of the conjecture of [Çineli, Ginzburg and Gürel](https://arxiv.org/pdf/2310.00470). Here and below a sphere class is an element of $\pi_2(M)$, with paths to a base point understood. Only its evaluations under $\omega$ and $c_1=c_1(TM)$ matter.

**Theorem A (stable orbits).** Suppose there is a return sequence. Let $p,q$ be forward Lyapunov stable fixed points of $\varphi$ whose Hamiltonian trajectories are contractible. Choose a cap for each. Let $a_p,a_q$ be their actions, with $a(x,u)=\int H_t(x(t))\,dt-\int_u\omega$, and $\Delta_p,\Delta_q$ their mean indices in the convention positive at a small Morse maximum. Then there are sphere classes $A_j$ such that

$$
\boxed{\quad
\frac{1}{k_j}\big(\omega(A_j),c_1(A_j)\big)
\longrightarrow
\left(a_p-a_q,\frac{\Delta_p-\Delta_q}{2}\right).
\quad} \tag{1}
$$

Thus strict ordering in the same direction gives the required **single** class, for every sufficiently large $j$. The result applies to stable periodic points by taking a common period as the time unit, provided the corresponding trajectories are contractible. On $\omega=-\lambda c_1$ on spheres, $\lambda\ge0$, the values $a+\lambda\Delta/2$ agree at all such fixed points. If $c_1$ vanishes on spheres, even **one** such stable fixed point must have $\Delta=0$.

Forward stability means that each neighborhood of the point contains a neighborhood all of whose nonnegative iterates stay in the former. No stability of the derivative is assumed.

**Theorem B (all autonomous flows in a cohomological class).** Let $\rho$ be a closed real form representing $c_1$. Suppose for some $\lambda\ge0$ the lift of $\omega+\lambda\rho$ to the universal cover has a bounded primitive, measured in a lifted Riemannian metric. Then for every smooth nonconstant autonomous $H$,

$$
\inf_{T\ge1}\gamma(\varphi_H^T)>0. \tag{2}
$$

This includes every $[\omega]=-\lambda c_1$ in real cohomology with $\lambda>0$, even with nonzero sphere periods. It also includes the bounded primitive case $\lambda=0$ of [Alizadeh and Shelukhin, Theorem B](https://arxiv.org/pdf/2610.12279). Changing the representative $\rho$ adds the differential of a bounded one-form upstairs.

To see the new range concretely, take the smooth Fermat hypersurface of degree $d>n+2$ in $\mathbb{CP}^{n+1}$, $n\ge2$, with hyperplane class $h$ and $[\omega]=h$. The Euler and normal bundle sequences give $c_1=(n+2-d)h$ (the normal bundle is $\mathcal O(d)$). It contains the projective line $[\zeta s : s : \zeta t : t : 0 : \cdots : 0]$ with $\zeta^d=-1$. Thus $\omega$ itself cannot even be exact upstairs. Equation (2) holds for every nonconstant autonomous Hamiltonian there, including ones with completely degenerate extrema.

**Consequences for arbitrary ambient manifolds.** For any autonomous $H$ with a strict local maximum $p$ above a strict local minimum $q$, PC-9713 holds if at least one of the two Hessian kernels contains no Lagrangian plane. This includes all Morse Hamiltonians, with no hypothesis on the other periodic orbits. Even without the Hessian condition, return is impossible if $\omega$ vanishes on spheres or equals a negative multiple of $c_1$ there. Section 5 gives a time-dependent version of Theorem B and a one-extremum result when $c_1$ vanishes on spheres.

## 2. Locating orbits at a small spectral norm

The next lemma is a variant of the spectral perturbation method in [Çineli and Seyfaddini, Theorem 9](https://arxiv.org/pdf/2210.00771). We perturb once over the entire long interval. The point of selecting two orbits together is to compare their **capped** data while retaining the infimum over paths.

Use the unshifted Conley–Zehnder index $\mu$ with a small counterclockwise rotation in one plane having index $+1$. The homological Floer degree is $n-\mu$, so a fundamental-class generator has $\mu=-n$. We use the following standard inputs.

* The unit spectral invariant is monotone and Lipschitz in the time-integrated uniform norm, $c(0)=0$, and $c(B\#F)\le c(B)+c(F)$. Here $B\#F$ runs $F$ first and then $B$. Smooth time changes are understood. Homotopy with fixed endpoints preserves $c$ for equal space-time means. The spectral norm is a nondegenerate group norm. See [Çineli and Seyfaddini, Sections 2–4](https://arxiv.org/pdf/2210.00771), [Kawamoto, Section 2](https://arxiv.org/pdf/1905.07809) and the [posing paper, Section 2](https://arxiv.org/pdf/2310.00470) for the rational Floer convention.
* For a nondegenerate path the fundamental class has a representing cycle with top action exactly $c$. This follows from [Usher, Theorem 1.4 and Section 1.2](https://arxiv.org/pdf/0709.1127), using the capped complex modulo the common kernel of area and Chern number. The deck group is finitely generated since its evaluations factor through integral homology of the closed manifold. Project the minimizing cycle to the fundamental degree (the differential lowers degree by one and the PSS class is homogeneous). This keeps its class and cannot raise its level. A top term therefore has $\mu=-n$, even if sphere areas are dense. Compare [Chance, Ginzburg and Gürel, Section 2.4](https://arxiv.org/pdf/1110.6728).
* The loop and graph formulas for $\mu$ use [Gutt, Proposition 8, Definition 13 and Proposition 21](https://arxiv.org/pdf/1307.7239). In this sign convention recapping by $A$ changes $\mu$ by $2c_1(A)$.

**Lemma 1.** Fix finitely many nonempty open sets $U_i$. Choose smooth autonomous $F_i\ge0$ compactly supported in $U_i$ with nonidentity time-one maps. Set $b=\min_i c(F_i)>0$ and $D=\max_i\|F_i\|_\infty$. If a Hamiltonian path $K$ has $\gamma(\varphi_K^1)<b/2$, there exist an arbitrarily $C^2$-small Hamiltonian $P$ of duration one, numbers $s_i\in[0,1]$ and nondegenerate capped contractible orbits $(x_i,u_i)$ of

$$
P\#K\#(s_i F_i)
$$

starting in $U_i$, with

$$
|a_i-a_l|\le 2D,\qquad \mu_i=\mu_l \quad\text{for all }i,l. \tag{3}
$$

If $c_1|_{\pi_2}=0$, then $\mu_i=-n$. The constants $b,D$ do not depend on $K$.

**Proof.** The inverse of $F_i$ is nonpositive, so $c(F_i)\ge\gamma(\varphi_{F_i}^1)>0$. Choose a Hamiltonian loop $L$ so that $B_0=L\#K$ has $c(B_0)+c(\bar B_0)<b/2$. Indeed, run the inverse of $K$ and then a near-minimizing path from the identity to $\varphi_K^1$ to make $L$. Cancellation is a homotopy with the correct mean. By continuity $B=L\#P\#K$ still has path norm less than $b$ for all sufficiently small $P$. For $f_i(s)=c(B\#(sF_i))$,

$$
f_i(1)-f_i(0)\ \ge\ c(F_i)-c(\bar B)-c(B)>0
$$

by canceling $B$ in $\bar B\# B\# F_i$. Also $|f_i(s)-c(B)|\le D$.

We can choose a common $P$ so that the endpoint at $s=0$ is nondegenerate and for each $i$ almost every $s$ gives a nondegenerate endpoint. In fact, use small linear combinations of finitely many Hamiltonians whose vector fields span every tangent space (take cut-off coordinates on a finite cover). The time-one map of this combination evaluated at any point is a submersion in the parameters near zero, uniformly by compactness. The loop $L$ ends at the identity. Apply Sard's theorem to the projection of the transverse fixed-point incidence manifold to the parameters, first for $s=0$ and then to the parameters together with $s\in(0,1)$. Fubini gives the claim simultaneously for the finite list.

A Lipschitz function sends the exceptional null set to a null set. Outside $U_i$ the initial perturbation has no effect. All action values there belong to a single countable set, since the unperturbed endpoint has finitely many fixed points and the period group is countable. The nonconstant continuous $f_i$ has an interval in its image. Choose a value outside those two null sets and take a top term at a corresponding parameter. The orbit starts in $U_i$, has index $-n$ and action within $D$ of $c(B)$. This argument uses no spectrality assertion for degenerate paths.

It remains to remove $L$. Its evaluation loops are contractible. Indeed, precede $L$ by a sufficiently small Morse Hamiltonian whose only one-periodic orbits are constant and nondegenerate. Floer homology supplies a contractible orbit of the composition, hence a contractible evaluation loop at one point. Move the point along paths to get all the others. Cap one evaluation and transport the cap along such paths to the points in question. The loop actions are equal by the first variation of action along a family of critical points. The linearized loop Maslov numbers are equal by continuous transport of the frames. Only finitely many chosen transports are needed.

Remove these caps from the selected caps by gluing the reverse capped loops at the common base points of concatenation. The remaining capped orbits have the same action shift and the same index shift, by additivity of the action and the loop formula. Explicitly the second segment of the matrix path runs a based loop times the first endpoint, which is homotopic rel endpoints to pointwise multiplication by the loop. This proves (3).

If $c_1|_{\pi_2}=0$, the loop shift is cap-independent and must be zero. Precede the $m$-fold loop by the same small Morse Hamiltonian. All possible indices are in $[-n,n]$ translated by $m$ times the shift. The fundamental degree occurs for every $m$, forcing the shift to vanish. $\square$

## 3. A phase estimate with signs

We record details because the direction of the Chern inequality matters. Fix a compatible almost complex structure $J$ with metric $\omega(\cdot,J\cdot)$ and use unitary frames. For a symplectic matrix $A$ write $Az=P_Az+Q_A\bar z$. For a path starting at the identity put

$$
\theta(A)=\frac{1}{\pi}\operatorname{Arg}\det_{\mathbb C} P_A
$$

with argument lifted from zero along the path. This is the phase change, divided by $\pi$, of its graph in $\overline{\mathbb C^n}\oplus\mathbb C^n$. Indeed, the complex determinant of the real graph frame for the domain basis $e_j,ie_j$ is

$$
\det\begin{pmatrix} I&-iI\\ P_A+Q_A&i(P_A-Q_A)\end{pmatrix}
=(2i)^n\det P_A .
$$

Orthonormalization by a positive-determinant real matrix leaves the argument unchanged.

We need three estimates.

**Index comparison.** If the endpoint has no eigenvalue $1$, then $|\theta(A)-\mu(A)|\le n$. Identify the diagonal with $\mathbb R^{2n}$. A transverse Lagrangian is a graph over $i\mathbb R^{2n}$ with symmetric real part. Orthogonally diagonalizing gives a comparison path rotating the $2n$ real lines through angles in $(0,\pi)$. It has index $n$ by its initial crossing, and phase in $(0,2n)$. The graph path and this comparison path differ by a Lagrangian loop, on which phase and Maslov index agree. To see the normalization, the squared determinant on $U(2n)/O(2n)$ induces an isomorphism on fundamental groups since its fiber $SU(2n)/SO(2n)$ is simply connected. A positive half-turn in one line has both numbers one by the crossing formula in that line and direct-sum additivity (keep other lines fixed). Additivity now gives the estimate.

**Concatenation.** For concatenated linearized evolutions, with $B$ followed by $A$ in matching frames,

$$
|\theta(AB)-\theta(A)-\theta(B)|\le n/2. \tag{4}
$$

Indeed, writing $P=P_A,Q=Q_A$, the symplectic identities $P P^*-Q Q^*=I$ and $P^*P-Q^T\bar Q=I$ give $\|P^{-1}Q\|,\|\bar QP^{-1}\|<1$. In

$$
P_{AB}=P_A(I+P_A^{-1}Q_A\bar Q_B P_B^{-1})P_B
$$

the middle factor has spectrum in the open right half-plane. Its continuous log determinant given by the trace of the principal logarithm has imaginary part bounded by $n\pi/2$, starting at zero. This also proves (4) for the lifted arguments.

**Differentiation.** Write $\dot A=JS A$ with $S$ real symmetric, and $(v_l,w_l)$ for an orthonormal real frame of its graph. Then

$$
\dot\theta=\frac1\pi\sum_l\langle S w_l,w_l\rangle,\qquad
W=\sum_l w_l w_l^T,\quad W+JWJ^T=I . \tag{5}
$$

For the first equality differentiate the argument of the complex frame determinant. The imaginary part of the logarithmic derivative is the sum of the ambient symplectic pairings of the frame vectors with their derivatives. Changing the basis within the moving graph contributes zero since the graph is Lagrangian, leaving the second-component velocities $JS w_l$. The second equality is the second diagonal block of the identity that the projections onto a Lagrangian and its complex rotation sum to the identity. In particular $0\le W\le I$ and $\operatorname{tr}W=n$.

If $S\le0$, the derivative in (5) is nonpositive. It is uniformly negative for fixed $S$ if its kernel contains no Lagrangian plane. Indeed, equality requires $\operatorname{im}W\subset\ker S$. The positive semidefinite solutions of $W+JWJ^T=I$ form a compact set. The eigenspaces at $t$ and $1-t$ pair under $J$, so choosing the eigenspaces above $1/2$ and a Lagrangian half of the $1/2$-space produces a Lagrangian plane in $\operatorname{im}W$. The reversed signs hold for $S\ge0$.

For a capped closed orbit use a frame extending over its disk to compute $\theta_u$. Define the mean index here by

$$
\Delta(x,u)=-\lim_{m\to\infty}\frac{\theta_u(A^m)}{m},
$$

where powers repeat the evolution in the repeated boundary frame, with the iterated cap. The limit exists by (4) and subadditivity after adding the defect. The opposite estimate gives a linear lower bound. This is the mean index with the maximum-positive sign, equivalently the negative asymptotic graph index by the index comparison. For a degenerate endpoint the phase still defines it. For the same bound on the graph index there, split off the intersection with the diagonal. Its complex span has orthogonal complement in which the remaining Lagrangians are transverse. Rotate in that complement as above and keep the intersection fixed.

We also need a formula for long orbits without a reference cap nearby. Fix a unitary connection on $TM$ and take $\rho=(i/2\pi)\operatorname{tr}R^\nabla$ for its curvature. Write $\theta_\parallel$ for the phase in a frame parallel along the orbit. Then

$$
\theta_u=\theta_\parallel+2\int_u\rho . \tag{6}
$$

In fact in a unitary disk frame the connection matrix has trace $i\alpha$ with $\alpha$ real. Thus $u^*\rho=-d\alpha/(2\pi)$. The parallel frame relative to this frame has determinant $\exp(-i\int_0^t\alpha)$ along the boundary. Left unitary multiplication adds precisely this lifted argument divided by $\pi$. This proves (6), including the recapping sign.

## 4. Proof of Theorem A

Fix the reference capped orbits at $p,q$. Apply Lemma 1 to the path running $H$ for $k=k_j$ periods, with open sets around $p$ and $q$. We may make the sets shrink sufficiently slowly as $j$ increases that the orbits during the $H$ segment converge uniformly to the corresponding repeated reference trajectories. Here uniformity refers to distance at equal times, even though the intervals grow.

To justify this, first prescribe distance $1/r$. Use continuity during one period, then forward stability at integer times, to choose the two initial balls. Each initial perturbation stays in its ball. The final $P$ may be arbitrarily small, so both end segments stay within $O(1/r)$ of the reference point. Insert matching constant segments into the reference loop. Choose the bumps with bounded $C^2$ norms by scaling their amplitudes, retaining nonidentity time-one maps. For each fixed $r$ the threshold in Lemma 1 is positive, so it works for every sufficiently large $j$. Take successive increasing thresholds in $j$ for $r=1,2,\ldots$. This gives the asserted selection along the whole tail.

For either point $z=p,q$, let $v_z$ denote the cap made from the repeated reference cap and the short-geodesic annulus to the selected loop. Then

$$
a(x_z,v_z)=k a_z+o(k),\qquad
\theta_{v_z}(x_z)=-k\Delta_z+o(k). \tag{7}
$$

For the first estimate, velocities in the original time variables are bounded. The annulus has one derivative bounded by a constant times the uniform separation and the time derivative bounded uniformly, by smoothness of short-geodesic interpolation near the diagonal. Its area is $o(k)$ and the Hamiltonian integrals have the same error.

For the second estimate, extend the repeated reference frame across the annulus by parallel transport along the short geodesics. This frame extends over $v_z$. In these frames each fixed block of $m$ full periods has phase converging uniformly over block positions to the reference $m$-period phase. Indeed the flows start uniformly close at each block, and on a fixed interval their derivatives and the frame identifications vary continuously. The lifted argument is continuous on such paths. The two short segments have bounded phase by their bounded linearized evolutions in frames transported near a constant point. For fixed $m$ the leftover block has bounded phase as well. By (4) the limsup error in phase per period relative to $\theta(A_z^m)/m$ is at most $n/(2m)$. Sending $m$ to infinity proves (7).

Write $u_z=v_z\# C_z$ up to the evaluations on spheres, with $C_z$ obtained by gluing the chosen cap to the reversed reference cap. By (3) and the index comparison the two $\theta_{u_z}$ differ by at most $2n$. Subtract the formulas

$$
a(x_z,u_z)=a(x_z,v_z)-\omega(C_z),\qquad
\theta_{u_z}=\theta_{v_z}+2c_1(C_z)
$$

for $p$ and $q$. Equations (3) and (7) give (1) for **the same** $A_j=C_p-C_q$. Join base points by a path and use the sphere pinch map to realize the difference by a sphere. The numbers are independent of the chosen connecting path. For $c_1|_{\pi_2}=0$ apply the single-set version of Lemma 1. Now $|\theta_{v_p}|\le2n$, proving $\Delta_p=0$. For common period $d$, $\gamma((\varphi^d)^{k_j})\le d\gamma(\varphi^{k_j})$, as required.

At a strict autonomous local maximum, energy conservation gives forward stability by taking a superlevel neighborhood above the maximum on the boundary of a small ball. The corresponding sublevel argument applies at a minimum. In constant frames (5) gives $\Delta_p\ge0\ge\Delta_q$, with strict inequality on the side with no Lagrangian in its Hessian kernel. Trivial caps give $a_p-a_q=H(p)-H(q)>0$. This proves the local consequences in Section 1, including the negative proportionality case when both mean indices could vanish. $\square$

## 5. Proof of Theorem B and extensions

Here is the more general time-dependent statement. Let $X_+,X_-$ be compact nonempty sets of stationary points for every $H_t$, with $H_t=h_\pm(t)$ on $X_\pm$, respectively. Require

$$
g=\int_0^1(h_+(t)-h_-(t))\,dt>0,\qquad
\operatorname{Hess}H_t|_{x}\le0\ (x\in X_+),\quad
\operatorname{Hess}H_t|_{x}\ge0\ (x\in X_-)
$$

as quadratic forms on the full tangent spaces. Assume each neighborhood of each set contains a nonempty open set of initial points whose entire forward trajectories stay in that neighborhood. Under the bounded primitive hypothesis of Theorem B there is no return sequence.

In fact only the following estimate near the two sets is needed for $\Omega=\omega+\lambda\rho$,

$$
\left|\int_u\Omega\right|\le C\,\mathrm{length}(\partial u)
\quad\text{for every disk with boundary in either chosen neighborhood}. \tag{8}
$$

The disk can leave that neighborhood. A bounded primitive on the universal cover gives (8) by lifting the disk and using Stokes. We use the Chern representative from (6). Exact changes of representative only change $C$ by a bounded amount.

Suppose there is a return sequence. Apply Lemma 1 inside the indicated open sets with shrinking neighborhoods as in Section 4. Take the terminal $P$ sufficiently small to stay in slightly larger shrinking neighborhoods. Write $k=k_j$. The selected loops have length $o(k)$ since the speeds along the long segments converge uniformly to zero and both extra segments have bounded length. Their Hamiltonian integrals are $k\int_0^1h_\pm(t)\,dt+o(k)$. Thus (3) gives

$$
\int_{u_+}\omega-\int_{u_-}\omega=kg+o(k). \tag{9}
$$

In the parallel frames of (6) the infinitesimal linearization along an $H$ segment has the form $J S(t,x)$ with $S$ symmetric, continuous and equal to the metric Hessian at stationary points. Indeed the covariant variational equation has operator $v\mapsto\nabla_v X_{H_t}+\operatorname{Tor}^\nabla(X_{H_t},v)$. It is infinitesimally symplectic since the flow and parallel transport preserve $\omega$. At a zero of $X_{H_t}$ it reduces to $J\operatorname{Hess}H_t$. Hence $S\le o(1)I$ on the upper long segment and $S\ge-o(1)I$ on the lower one, uniformly by compactness. Formula (5), also bounding the two short segments by $O(1)$, gives

$$
\theta_{\parallel,+}\le o(k),\qquad \theta_{\parallel,-}\ge-o(k).
$$

Since $|\theta_{u_+}-\theta_{u_-}|\le2n$, formula (6) yields

$$
\int_{u_+}\rho-\int_{u_-}\rho\ge-o(k). \tag{10}
$$

Adding $\lambda$ times (10) to (9) gives a difference at least $kg-o(k)$, whereas (8) makes it $o(k)$. This proves the time-dependent assertion. For the discrete iterates, exclusion of a return sequence gives a strictly positive infimum. A zero at any finite positive power would repeat at its multiples.

For a nonconstant autonomous $H$, use the full maximum and minimum sets. Sufficiently high superlevel and low sublevel sets supply the required invariant open sets by compactness. The proof works unchanged for real lengths $T_j\to\infty$, replacing $k_j$ by $T_j$ since the extremal values are constant in time. Thus there is a uniform gap at large times. A zero at finite positive time would give zeros at unbounded times. Continuity in $T$ (also immediate from the Hofer upper bound) gives the gap on the remaining compact interval. This proves (2). $\square$

**A uniform lower bound.** One can also fix the neighborhoods and get a bound valid starting at time one. On the upper side write $\sigma_+(S)=\max(0,\lambda_{\max}(S))$, and on the lower side write $\sigma_-(S)=\max(0,-\lambda_{\min}(S))$. With $C$ from (8), choose the confinement neighborhoods small enough that

$$
|H_t-h_\pm(t)|+C|X_{H_t}|+\frac{\lambda n}{2\pi}\sigma_\pm(S_{H_t})\le g/4
$$

on their respective sides. Choose the two bumps from Lemma 1 inside the corresponding open sets and set

$$
E_\pm=\|F_\pm\|_\infty+C\|X_{F_\pm}\|_\infty+
\frac{\lambda n}{2\pi}\|S_{F_\pm}\|_\infty .
$$

For any positive integer $N$ satisfying

$$
Ng/2>2D+\lambda n+E_++E_- ,
$$

one has $\gamma(\varphi^k)\ge b/(2N)$ for every integer $k\ge1$, and $\gamma(\varphi_H^T)\ge b/(2N)$ for every real $T\ge1$ in the autonomous case.

Indeed, otherwise apply Lemma 1 at length $\tau=Nk$ or $NT$ using subadditivity of the norm. The two quantities

$$
a_i-\frac{\lambda}{2}\theta_{u_i}
=\int G_i(t,x_i(t))\,dt-\frac{\lambda}{2}\theta_{\parallel,i}-\int_{u_i}\Omega
$$

for the full perturbed generators $G_i$ differ by at most $2D+\lambda n$. But subtracting lower from upper on the right gives at least $\tau g/2-E_+-E_--o(1)$ by (5), (8) and the neighborhood bounds. Here $o(1)$ tends to zero with the auxiliary $P$ at fixed length. Its orbit stays in the neighborhoods for sufficiently small $P$ because the initial bump supports are compact inside the open sets and the length is fixed. This contradicts the choice of $N$. The bound uses only two fixed local spectral values, independent of the long iterate.

**One extremal set with vanishing spherical Chern numbers.** Suppose $c_1|_{\pi_2}=0$ and use only $X_+$ with the confinement and Hessian assumptions above. Assume (8) with $\rho$ alone near $X_+$, and that at some time the Hessian kernel contains no Lagrangian plane at any point of $X_+$. Then no return sequence exists. Indeed, by (5) and compactness, the upper phase derivative is uniformly strictly negative on a time interval of positive length each period near the set. Elsewhere its positive part is $o(1)$ along the long segment. Thus $\theta_{\parallel,+}\le-\epsilon k+o(k)$ for some $\epsilon>0$. Equations (6) and (8) contradict $|\theta_{u_+}|\le2n$ from the single-set lemma. The minimum case reverses signs. In particular if $c_1=0$ in real cohomology, the primitive requirement on $\rho$ is automatic. A proper symplectic Morse–Bott maximum component satisfies the kernel condition because its tangent space is symplectic of dimension at most $2n-2$.

## 6. Scope and checks on the conclusion

* On a connected manifold, absence of a simultaneous positive class means either $\omega|_{\pi_2}=0$ or $c_1=-r\omega$ on spheres for some $r\ge0$. Indeed two independent evaluation vectors would span a plane and rational linear combinations would enter the open positive quadrant. Clear denominators. In rank one the sign gives the assertion. This observation alone supplies no dynamical restriction.
* Theorem A makes no genericity or global period-group assumption. It concerns stable points, whereas [the posing paper, Theorems 3.1 and 3.3](https://arxiv.org/pdf/2310.00470) uses hyperbolic periodic points and genericity. The action–index combination is classical, see [Chance, Ginzburg and Gürel, Section 1](https://arxiv.org/pdf/1110.6728). Here the input is spectral recurrence and forward stability, with no finiteness assumption on the periodic set.
* [Alizadeh and Shelukhin](https://arxiv.org/pdf/2610.12279) prove the surface result, the bounded primitive theorem for $\omega$, and further results including Proposition 7.3 and Remark 7.11. In (2) no open plateau, extremal Lagrangian, integrability or nondegeneracy is needed. The correction in (10) is essential when spheres have nonzero area.
* Proportionality only on spheres does not establish (8) for general extremal sets. General time-dependent maps need not have the stability or confinement used here. In particular these arguments leave the unrestricted question open.
