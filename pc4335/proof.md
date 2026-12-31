# A triple-distance obstruction to generic Newtonian scattering

## 1. Statement

Fix $N\ge4$, $G>0$ and any positive masses in three dimensions. Use the full open phase space $P$ of distinct initial positions and arbitrary velocities. All category and Lebesgue statements below are **ambient in $P$**, with no restriction on the integrals. Time is in fixed units. Let $T$ be the maximal forward classical lifetime. Put

$$
D(t)=\min_{|A|=3}\ \max_{i,j\in A}|q_i(t)-q_j(t)|.
$$

Let $S$ be the forward scattering set in PC-4335. We take a bound Kepler ellipse to have negative energy and nonzero angular momentum, allowing circles. We obtain convergence to a Kepler solution in physical time, including velocity and phase. Distinct final units have distinct limiting center velocities. Define

$$
B=\left\{z\in P \mid \exists a>2/7,\quad
\liminf_{t\uparrow T}\frac{D(t)}{(1+t)^a}>0\right\}.
$$

**Theorem.** $S$ is open, $S\subset B$, and $B\setminus S$ is contained in a countable union of **closed Lebesgue-null** sets in $P$. In particular this exception is meagre and null. At an infinite endpoint the hypothesis on $D$ needs no prior velocity limit, energy sign, identification of binaries or avoidance of near binary collisions. At a finite endpoint the test simply requires eventual separation of triples by a positive constant.

Write $\iota(q,v)=(q,-v)$. The same conclusions hold for $S\cap\iota S$ and $B\cap\iota B$. Hence the following are equivalent.

1. The answer to PC-4335 is yes for these masses.
2. $S$ is dense.
3. $B$ is residual.
4. Every nonempty open set contains a positive-volume subset of $B$.

Indeed the two open dense sets $S,\iota S$ then intersect in an open dense set. Conversely a residual set is dense here, and a nonempty open set has positive volume. The one-sided comparison proves the remaining implications. The partitions can differ. We do **not** assert that $B$ is residual, or that density of an arbitrary set implies positive local volume.

For $N=4$ there is also a bounded-return conclusion in Section 8. It uses the actual sign of energy after removing center-of-mass motion.

### Inputs and strategy

We work forward. We use the orbit and measure results listed in Section 9 and the analytic gradient inequality. References are in Section 9. For a complete forward half-orbit of at most linear growth, Marchal–Saari [MS] gives

$$
q_i(t)=a_i t+O(t^{2/3}).
\tag{1}
$$

Subtracting uniform center-of-mass motion does not affect its applicability. For finite $T$, bounded configuration implies a configuration limit by [K, Theorem 2.6], since the limit of the mass norm squared of $q/t$ is finite and hence $q/t$ has a vector limit. Such endpoints are collisions and form a null set by [FK]. Only Section 8 uses the four-body almost-everywhere theorem. Throughout, mass-weighted Euclidean coordinates on centered subspaces are used, so the kinetic energy is half the squared speed. All linear Jacobi changes used for volume have constant nonzero determinant. Newtonian flow preserves volume on each finite-time domain, by zero divergence and uniqueness. Constants may depend on the orbit until uniform bounds are explicitly imposed.

The proof first isolates every persistently negative pair. It then rules out smaller unresolved scales among centers by a weighted energy estimate. A possible parabolic group of centers may have arbitrary size and degenerate central configurations. We estimate its volume using families of finite-time solutions with bounded forcing errors, without differentiating binary phases. Finally we pass from volume to category by taking controlled closures.

## 2. Isolation without a lower bound on individual distances

Use the usual signed pair energy

$$
e_{ij}=\frac{\mu_{ij}}2|\dot q_i-\dot q_j|^2-\frac{Gm_i m_j}{r_{ij}},
\qquad r_{ij}=|q_i-q_j|,\quad \mu_{ij}=\frac{m_i m_j}{m_i+m_j}.
$$

First suppose $T=\infty$ and $z\in B$. Decrease the exponent if needed so $2/7<a<1/3$ and $D(t)\ge c t^a$ eventually. Put $b=1-3a>0$. For every fixed radius $L$, any pair of distance $r\le L$ has all outsiders at distance at least $D-L$ from either member. The tidal acceleration difference is $O(r t^{-3a})$ by the derivative of the inverse-square field. On $e_{ij}\le-1$, $r$ is bounded and $r|\dot q_i-\dot q_j|\le C\sqrt r$. Thus $|\dot e_{ij}|\le C t^{-3a}$ there. Integrating from the last crossing of $-1$ or a fixed starting time gives

$$
e_{ij}\ge-Ct^b .
\tag{2}
$$

Here and below fixed numerical cutoffs can be chosen in any fixed units.

We detail a speed estimate on $[L_0,2L_0]$ for large $L_0$. At any instant, disjointly group all pairs at distance at most 3. In the energy decomposition the potential between groups is bounded. By (2) their center kinetic energies (including those of singles) and the positive parts of the grouped pair energies are $O(L_0^b)$. This also bounds the squared relative speeds on $1\le r\le2$ by $C L_0^b$. For a smooth cutoff $f(r)$ equal to $r^2$ on $r\le1$ and zero on $r\ge2$, along each pair

$$
|\dot f|\le C L_0^{b/2},\qquad
\ddot f\ge c_1\,\mathbf{1}_{r\le1}/r-C L_0^b .
$$

In fact on $r\le1$ the second derivative is $4e_{ij}/\mu_{ij}+2G(m_i+m_j)/r+O(r^2t^{-3a})$. On the cutoff annulus accelerations are bounded. Integration, summation and total energy conservation give

$$
\int_{L_0}^{2L_0}\sum_i|\dot q_i|^2\,dt\le C L_0^{1+b}.
\tag{3}
$$

For a given pair staying within any fixed radius, let $W$ be its signed interaction potential with the outsiders minus that of its monopole at the pair center. With the relative vector held fixed, $W=O(t^{-3a})$ and its derivatives in the center and outsider positions are $O(t^{-4a})$. Taylor expansion cancels the first moments. The relative-coordinate derivative cancels the work in $\dot e_{ij}$ exactly, so

$$
\left|\frac{d}{dt}(e_{ij}+W)\right|\le C t^{-4a}\sum_k|\dot q_k|.
$$

By (3) the integral on any such subinterval of a dyadic block is bounded by $C L_0^{1+b/2-4a}$. The exponent $(3-11a)/2$ is negative. Summing the bound over successive blocks shows that the variation of the corrected energy is uniformly small on **any** sufficiently late interval within the fixed radius.

If $e_{ij}\le-\delta$ arbitrarily late for some $\delta>0$, use the radius $2Gm_im_j/\delta$ up to a first subsequent crossing of $-\delta/2$. The preceding estimate and the endpoint bounds on $W$ preclude that crossing for late enough starts. Thus this pair stays bounded and its energy has a finite strictly negative limit. Call these pairs binaries for now, allowing zero limiting angular momentum. They are disjoint. Every other pair has negative part tending to zero. All pair energies are now bounded below, so (3) holds with $b=0$ by the same proof. Cauchy–Schwarz and dyadic summation give $q=O(t)$, proving applicability of (1).

For finite $T$ with $D$ bounded below on a final interval, the same local argument suffices with constant cutoffs. Choose a distance unit so that $D>10$ there, and a negative energy threshold forcing $r<1$. The derivative of the energy below that threshold is bounded, giving a constant lower bound for all pair energies over this finite interval. The cutoff estimate then bounds the integral of total kinetic energy up to $T$ by a constant. All positions converge. This proves the finite-endpoint assertion up to the null and category argument in Section 7.


## 3. Equal-velocity groups of centers

Collapse each binary from Section 2 to its center, retaining its mass. The remaining particles are single centers. Group these centers by equality of $a_i$ in (1). Every binary belongs to just one group. Centers in different groups are separated by order $t$. The center of each whole group has acceleration $O(t^{-2})$, hence velocity $a_i+O(t^{-1})$ and position $a_i t+O(\log t)$.

Use $x$ for the vector of center positions relative to their respective group centers, in the orthogonal direct sum of the mass-weighted centered spaces. Let $d$ be its dimension, three times the number of centers minus three times the number of groups. Only $d>0$ requires the next three sections. Let $U(x)$ be the **positive** sum of $GM_iM_j/r_{ij}$ over pairs of centers in the same group, using center masses and distances here. Then

$$
\ddot x=\nabla U(x)+f,\qquad |x|=O(t^{2/3}).
$$

The differential external field between groups is $O(t^{-3}|x|)$ at the point-center level. For each interaction involving a collapsed binary the force error is $O(r^{-4})$ for center distance $r$, by Taylor expansion about both centers with zero first moments and bounded offsets. Such distances are $\ge c' t^a$ by the triple hypothesis. Projection to the centered spaces is bounded. Thus $|f|\le C(t^{-7/3}+t^{-4a})$.

The energy $E=|\dot x|^2/2-U(x)$ has a finite limit. Indeed $\dot E=\dot x\cdot f$, and (3) with $b=0$ gives a summable dyadic work bound $C(L_0^{-4/3}+L_0^{1-4a})$. Its limit is nonnegative. For a fixed large distance cutoff the only within-group interactions below that cutoff eventually are disjoint pairs of single centers. The corresponding relative kinetic energies are disjoint orthogonal contributions, and the negative parts of their pair energies tend to zero. Other potential terms are bounded by a constant divided by the cutoff. Let the cutoff tend to infinity. A strictly positive limit is impossible, since

$$
(|x|^2)^{\cdot\cdot}=4E+2U+2x\cdot f,\qquad x\cdot f=o(1).
$$

This would force at least quadratic growth of $|x|^2$. Therefore $E\to0$.

### The scaled estimate

Set $s=\log t$, $y=t^{-2/3}x$, $u=y'$, $v=u+2y/3$ (prime denotes $d/ds$), $R=t^{4/3}f$ and $Z=t^{2/3}E$. The exact identities are

$$
y'=u,\qquad u'=-u/3+\nabla V(y)+R,\quad V=U+|y|^2/9,
\qquad Z=|v|^2/2-U(y),\quad Z'=2Z/3+v\cdot R.
\tag{4}
$$

The key inequality, with $\kappa=7a-2>0$, is

$$
|R|^2\le C e^{-\kappa s}(1+U(y)).
\tag{5}
$$

Indeed a same-group binary force error squared after rescaling is bounded by $Ct^{8/3}r^{-8}=C(t^2/r^7)(t^{2/3}/r)$, and $t^{2/3}/r$ is controlled by $U(y)$. Other-group errors are smaller, including the scaled tidal term $O(t^{-1})$. The finite sum costs only a constant. This is why a pointwise decay assumption on $R$ is unnecessary at this stage.

For integers $n$ sufficiently large put $A_n=\int_n^{n+1}(1+|u|^2+U(y))\,ds$. We claim

$$
A_n\le C\left(1+\int_{n-1}^{n+2}|Z|\,ds\right).
\tag{6}
$$

In fact $y$ is bounded and $U(y)\le C(1+|u|^2+|Z|)$. Differentiating $y\cdot u$ in (4) and using homogeneity gives

$$
(y\cdot u)'=|u|^2/2+Z-y\cdot u+y\cdot R .
$$

Multiply by $\psi^2$ with a smooth cutoff supported in $(n-1,n+2)$ equal to 1 on $[n,n+1]$ and uniformly bounded derivative. After integration by parts the cutoff derivative term is at most $\epsilon\int\psi^2|u|^2+C_\epsilon$. The terms containing $y\cdot u,y\cdot R$ obey the same bound with $C_\epsilon\int\psi^2 |Z|$ added, by (5) and the bound for $U$. Absorbing proves (6).

Initially $A_n=O(e^{2n/3})$ by (6) and bounded $E$. Since $e^{-2s/3}Z\to0$, integration of (4) toward infinity and Cauchy–Schwarz using (5) give for $n\le s\le n+1$

$$
|Z(s)|\le C\sum_{m\ge n}e^{-2(m-n)/3}e^{-\kappa m/2} A_m .
\tag{7}
$$

The initial estimate already gives convergence. If $A_m=O(e^{\beta m})$ with $0\le\beta\le2/3$, equations (7) and (6) replace $\beta$ by $\max(0,\beta-\kappa/2)$. Finitely many iterations give $A_n=O(1)$, $Z=O(e^{-\kappa s/2})$ and $\int |R|^2\,ds<\infty$ on the tail.

Now $F=|u|^2/2-V(y)$ has bounded absolute integral on each unit interval and

$$
F'=-|u|^2/3+u\cdot R\le-|u|^2/6+3|R|^2/2.
$$

Subtracting the accumulated last term makes $F$ nonincreasing with a finite lower bound by the unit-interval estimate. Thus $\int |u|^2\,ds<\infty$. If a scaled mutual distance inside a group approached zero along a sequence, the displacement on each following unit interval would be uniformly $o(1)$ by Cauchy–Schwarz. The integral of $U$ there would diverge along the sequence, contradicting the uniform estimate. Hence all scaled distances stay bounded away from zero. It follows in particular that

$$
|R|=O(e^{-s})
\tag{8}
$$

because the scaled internal multipole terms are now $O(t^{-4/3})$ and the external tide is $O(t^{-1})$.

## 4. Convergence even for a nonisolated critical set

We give the details to avoid a finiteness assumption on central configurations. The bounded, collision-free tail of $y$ is in a compact subset of the analytic domain of $V$. Equation (4) gives bounded $u$ by the damped linear equation with bounded source. Put $g=\nabla V(y)$ and choose small fixed $\epsilon>0$. For $J=F-\epsilon g\cdot u$,

$$
J'=-|u|^2/3+u\cdot R-\epsilon u^T D^2 V\,u+
\epsilon g\cdot u/3-\epsilon |g|^2-\epsilon g\cdot R
\le -c(|u|^2+|g|^2)+C e^{-2s}
$$

by the bounded Hessian and Young's inequality. Consequently $J$ converges to some $\ell$ and both $u,g$ tend to zero, since their derivatives are bounded and their squares integrable. At every limit point $-V=\ell$. By [L, Theorem 2] and a finite cover of the compact limit set, $|V+\ell|^\theta\le C|g|$ on the tail for a common $1/2\le\theta<1$ (take the largest exponent).

Choose $K$ sufficiently large. Then $J_* = J-\ell + K e^{-2s}$ decreases to zero and $-J_*'\ge c'(|u|^2+|g|^2+e^{-2s})$. We have $J_*^\theta\le C(|u|+|g|+e^{-s})$ since $2\theta\ge1$. Differentiating $J_*^{1-\theta}$ and integrating gives $\int |u|\,ds<\infty$. Thus $(y,u)\to(y_*,0)$ for one critical point $y_*$ of $V$.


## 5. Volume of the parabolic alternative

We show that the case $d>0$ is exceptional even in the presence of arbitrarily many binary phases. Merely knowing convergence to a scaled equilibrium would not suffice, since undoing the scaling expands volume.

### A finite-time estimate

Write $w=(y,u)$ and linearize the unforced vector field of (4) at one equilibrium $(y_*,0)$. In translated coordinates the equation is

$$
w'=Aw+h(w)+p(s),\quad
A=\begin{pmatrix}0&I\\D^2V(y_*)&-I/3\end{pmatrix},\qquad |p(s)|\le M e^{-s}.
$$

Here the translated variable is again called $w$, and $p=(0,R)$. In a sufficiently small convex ball the Lipschitz constant of $h$ is as small as desired. We allow **different** errors $p$ for different solutions. No Lipschitz bound on these errors is used.

For a number $0<\beta<1$ avoiding all $-\mathrm{Re}\,\lambda$ of $A$, split into real generalized spectral spaces $P_f,P_s$ (also denoting their projections) for real parts less than $-\beta$ and greater than $-\beta$ respectively. For trajectories remaining in the ball on $[s_0,L]$ and having the same terminal $P_s w(L)$, we have

$$
|w_1(L)-w_2(L)|\le C e^{-\beta(L-s_0)} .
\tag{9}
$$

To see this, subtract the equations. Integrate the fast component from $s_0$ forward and the slow component backward from its zero terminal difference. The corresponding kernels for time difference $\tau\ge0$ satisfy

$$
\|e^{A\tau}P_f\|\le C e^{-(\beta+\eta)\tau},
\qquad
\|e^{-A\tau}P_s\|\le C e^{(\beta-\eta)\tau}
$$

for some $\eta>0$ by the strict spectral gap, including Jordan blocks. After weighting by $e^{\beta(s-s_0)}$, each convolution has kernel bounded by $C e^{-\eta\tau}$. The weighted forcing difference is bounded by $2M e^{-s_0}$. Hence the weighted supremum of the difference is bounded by a fixed constant plus $(2C/\eta)\operatorname{Lip}(h)$ times itself. Shrink the ball and absorb. This proves (9) uniformly in $L$.

Count eigenvalues with real multiplicity, including both members of a complex pair. Define

$$
\Gamma=\sum_{\lambda\in\sigma(A)}
\min(1,\max(0,-\operatorname{Re}\lambda)).
$$

For each positive distinct capped rate $\rho$ choose $\beta_\rho$ just below $\rho$, strictly above every smaller capped rate. Use one ball good for all these finitely many cuts. Order real coordinate blocks by decreasing capped rate, using a fixed basis adapted to the spectral splitting. With **all slower terminal coordinates fixed**, (9) bounds the diameter of the projection onto the block of rate $\rho$ by $C e^{-\beta_\rho(L-s_0)}$. This bound still holds after forgetting faster coordinates, since any two projected points have lifts with the same slower coordinates. Fubini, integrating the fastest block first and then the next in each projection, bounds the terminal $2d$-volume by

$$
C_\delta e^{-(\Gamma-\delta)(L-s_0)}
\tag{10}
$$

for any preassigned $\delta>0$, choosing the cuts sufficiently close. Coordinates of rate zero range in a bounded set. One may apply this argument to compact terminal sets, so all projections are measurable.

For each real eigenvalue $\nu$ of the symmetric Hessian the corresponding two roots solve $\lambda^2+\lambda/3-\nu=0$. If $\nu\le0$ their capped contributions sum to $1/3$. If $\nu>0$ the decaying root alone contributes more than $1/3$, even after capping. Homogeneity gives $D^2U(y_*)y_*=-2\nabla U(y_*)=4y_*/9$. Hence $\nu=2/3$ occurs, with roots $-1,2/3$. In particular

$$
\Gamma\ge d/3+2/3 .
\tag{11}
$$

A nonempty parabolic part ensures $y_*\ne0$. No assumption on rotational or additional zero modes has entered.

### Return to phase volume

Use $L=\log t$, with $s_0$ fixed, and impose uniform bounds for the estimates below. The inverse scaling $(y,u)\mapsto(x,\dot x)=(t^{2/3}y,t^{-1/3}(u+2y/3))$ has determinant $t^{d/3}$. Thus (10)–(11) with $\delta=1/6$ leave volume $O(t^{-1/2})$ in these relative variables. For each whole group use its center position $Q$ and velocity $V_c$ in the determinant-one shear $(Q-tV_c,V_c)$. These have sizes $O(1+\log t)$ and $O(1)$ by Section 3. For each binary the relative vector and velocity $(r,w_b)$ satisfy

$$
0<|r|\le C,\qquad |w_b|\le C |r|^{-1/2}.
\tag{12}
$$

This region has finite six-volume since $\int_0^C r_0^{2-3/2}\,dr_0<\infty$. Multiplying projection bounds in these independent linear coordinate factors gives a total upper bound

$$
C t^{-1/2}(1+\log t)^{3k}
\tag{13}
$$

for $k$ whole groups. Correlations can only reduce this product bound. The projection in (10) allows all binary motions and all group-center data together because the forcing estimate alone was used. By volume preservation, the initial volume satisfying the uniform tail constraints is zero. Section 7 makes this argument precise for closures.

## 6. Distinct velocities of all centers

If $d=0$ each group has one center. Its velocity tends to its $a_i$, with position $a_i t+O(\log t)$. A binary has relative equation, in ordinary unweighted coordinates,

$$
\ddot r=-\gamma r/|r|^3+f_b(t),\quad \gamma=G(m_i+m_j),
\qquad |f_b(t)|\le C|r|t^{-3}.
$$

Its specific energy $e=e_{ij}/\mu_{ij}$ tends to a strictly negative limit, and its specific angular momentum $h=r\times\dot r$ converges with error $O(t^{-2})$ by the torque estimate.

If a limiting $h$ is zero, the corresponding binary factor in (12) has the added restriction $|r\times w_b|\le Ct^{-2}$. At radius $r_0$ the radial velocity ranges over length $O(r_0^{-1/2})$ and the transverse velocities over a disk of radius $Ct^{-2}/r_0$. Its volume is at most $Ct^{-4}\int_0^C r_0^{-1/2}\,dr_0$. The same shear and volume argument now gives a null set even if several binaries degenerate.

Otherwise every late binary state lies in a compact part of $\{e<0,\ |h|>0,\ r\ne0\}$, since $|h|^2\le 2\gamma |r|$. For clarity we prove phase convergence without choosing eccentricity angles. Write $X$ for the Kepler vector field and $\Phi^\tau$ for its flow. On this domain $\omega(e)=(-2e)^{3/2}/\gamma$ is the mean motion and the flow $\Psi^\theta$ of $X/\omega(e)$ is $2\pi$-periodic by Kepler's period law. This holds also at circles, and the maps and state derivatives are uniformly bounded over one period on any such compact family. For $z_b=(r,\dot r)$ put $\theta(t)=\int_{t_0}^t\omega(e(s))\,ds$. Differentiating $\Psi^{-\theta(t)}z_b(t)$ cancels the Kepler field and leaves $O(t^{-3})$. The transformed states stay in a compact subset of the same domain by conservation along unforced ellipses and hence converge with error $O(t^{-2})$. Also $\dot e=O(t^{-3})$, so $\theta(t)=\omega(e_\infty)t+\theta_0+O(t^{-1})$. Applying $\Psi$ back proves convergence in position and velocity to a fixed time-parametrized bound Kepler solution with error $O(t^{-1})$.


## 7. Topology and endpoints

**Controlled closures.** For positive integers $j$ define

$$
C_j=\{T\le j,\quad |q(t)|\le j\text{ for }0\le t<T\}.
$$

Each $C_j$ is closed in $P$ by lower semicontinuity of $T$ and continuous dependence at every time strictly before the limiting trajectory's endpoint. By [K] and [FK] as in Section 1 it is null. These sets cover all finite endpoints with bounded configuration, including the finite part of $B$.

For $d>0$ take fixed binary labels, group labels, a ball for Section 5, integer $s_0\ge1$ and a common integer bound $M$. Use a countable subcover of the open balls about the equilibria for the fixed cuts with $\delta=1/6$ (Euclidean space is second countable). Balls can be chosen with closed balls inside the analytic domain, satisfying the required Lipschitz bound there. Every convergent tail is eventually in one such closed ball. On forward-complete data impose

- $|q(t)|\le M(1+t)$ for every $t\ge0$,
- for $t\ge\exp(s_0)$, membership in the closed ball, $|R|\le M/t$, the bounds (12) with constant $M$, and $|V_c|\le M$, $|Q-tV_c|\le M(1+\log t)$.

All these tests are closed under limits that remain forward complete. In particular the formulas for the scaled error are continuous at fixed times when the scaled distances are separated from zero. For $d=0$ omit the ball and forcing tests and add the indicated angular momentum bound for a named degenerate binary. These countably many families cover all the infinite-endpoint exceptions obtained above.

Take the closure of **each** family in $P$. A finite-endpoint limit is in some $C_j$ by the first bound, even if its lifetime precedes the tail tests. For any fixed late observation time, the closure intersected with the open set surviving through that time obeys every required estimate up to that time. It is a countable union of compact sets, with an increasing compact exhaustion. Its volume is bounded by (13), or by the angular momentum estimate with the logarithmic factors, by applying the finite-time proof to each compact set and using continuity from below. The bounds are independent of the exhaustion index. Let the observation time tend to infinity. The complete part is null as well. Each closure is therefore a closed null set with empty interior. This step avoids equating a general null set with a meagre set, even if the complete set itself were not known to be dense.

**Openness.** For every orbit in $S$, each triple crosses at least two units, so $D(t)\ge c t$ eventually. Also its limiting binary energies and angular momenta obey strict negative-energy and nonzero-angular-momentum margins. If convergence to a parametrized ellipse was specified only in position, the velocity difference tends to zero too, by bounded second derivatives on the tail and a fixed short difference quotient followed by sending the step to zero.

At a sufficiently large time $t_0$ take the same partition for nearby states, keeping $e\le-2\eta$, $|h|\ge2\eta$ in all pairs for one small $\eta>0$. For each pair of distinct centers let $n$ be the unit direction of its reference limiting velocity difference. Require the projections of the corresponding position and velocity differences onto $n$ to exceed $2c t_0$ and $2c$ respectively, using a common $c>0$. The reference meets these strict inequalities for large $t_0$. Bootstrap $e<-\eta$, $|h|>\eta$ and projected center separations $>ct$. The binary separations then have uniform upper and positive lower bounds and speeds are bounded. Center accelerations are $O(t^{-2})$, and rates of change of $e,h$ are $O(t^{-3})$, uniformly for large $t_0$. Their integrals from $t_0$ are smaller than the respective velocity and binary margins. Integrating the projected velocities preserves strict separation. No finite endpoint is possible under these bounds, by continuation away from collisions with bounded velocities on finite intervals. The center limits are distinct, and Section 6 applies. Pulling this open neighborhood back by the finite-time flow proves openness. The argument also works with no binaries.

This completes the theorem. In particular if $S$ is not dense, there is a nonempty open set in which, both residually and almost everywhere, some triple has

$$
\liminf_{t\uparrow T}\frac{\operatorname{diam} A(t)}{(1+t)^{2/7+\epsilon}}=0
\quad\text{for every }\epsilon>0.
\tag{14}
$$

For each orbit outside $B$, choose times approaching its endpoint with the minimum ratio below $1/n$ at exponent $2/7+1/n$, then pass to a fixed triple along a subsequence. This does not say that any one triple works throughout the open set. For general $N$ the endpoint in (14) may be finite.

## 8. A sharper four-body consequence

Let $N=4$, let $H_0$ denote the total energy after subtracting the uniform center-of-mass kinetic energy, and use [K, Section 1] and [FK]. Almost every initial condition has infinite forward lifetime and finite $q(t)/t$ limit. Indeed [K] excludes no-asymptotic-velocity data up to a null set, finite endpoints with a finite limit are collisions, and the energy-surface results integrate to ambient volume (the Newtonian potential has nonzero dilation derivative). In particular finite endpoints are also meagre here, by the closed null sets $\{T\le j\}$. We use the almost-everywhere velocity assertion only for the following **measure** conclusion.

Outside a null set every datum failing forward scattering has either

1. all four limiting velocities in (1) equal and $H_0<0$, or
2. a fixed triple with common limiting velocity, linearly separating from the fourth body, strictly negative limiting triple internal energy, and $\liminf_{t\to\infty}\operatorname{diam} A(t)<\infty$.

To prove it, discard $H_0=0$, a null hypersurface, and use the theorem to discard $B\setminus S$. Any partition with no triple already has $D(t)\ge c t$. If all four limits agree, (1) in the rest frame and the Lagrange–Jacobi identity exclude $H_0>0$.

In the remaining $3+1$ case put $x_A$ for the triple's internal mass coordinates and $E_A$ for its internal kinetic minus positive potential energy. Then $|x_A|=O(t^{2/3})$ by (1). The relative velocity of the two group centers converges with error $O(t^{-1})$ by their acceleration bound. Subtract its relative kinetic energy and the signed external potential from $H_0$ to obtain $E_A=E_\infty+O(t^{-1})$. The exterior tide on $x_A$ is $O(|x_A|t^{-3})$. If $E_\infty\ge0$,

$$
(|x_A|^2)^{\cdot\cdot}
=4E_A+2U_A+O(|x_A|^2t^{-3})
\ge c t^{-2/3}
$$

eventually, since the positive internal potential $U_A\ge c_0 t^{-2/3}$. Two integrations force the triple diameter to be at least $c' t^{2/3}$. The other triples each include the distant fourth body. This would give $B$.

Suppose $E_\infty<0$ and the diameter tends to infinity. A fixed negative upper bound on $E_A$ forces at least one pair to lie within a constant radius. Once the diameter exceeds twice this radius such a pair is unique and its labels cannot change by continuity. Let $r$ be the distance of the third member to that pair's center. Then $r\to\infty$, $r=O(t^{2/3})$. The triple internal angular momentum is bounded, since its external torque is $O(|x_A|^2t^{-3})=O(t^{-5/3})$. The pair angular momentum is bounded too, since its energy is bounded above by $E_A+O(1/r)$ and its separation is bounded. Subtraction in Jacobi coordinates gives bounded angular momentum for the remaining relative motion. Its radial equation, with $M_A$ the triple mass, therefore gives

$$
\ddot r=-GM_A/r^2+O(r^{-3})+O(r t^{-3})\le-c/r^2.
$$

Here the centrifugal term is $O(r^{-3})$, the bounded pair's monopole error is $O(r^{-4})$, and $r^3/t^3=o(1)$. The radial speed must decrease to zero from above, by divergence and sublinear growth. Integrating after multiplication by $\dot r$ gives $\dot r^2\ge 2c/r$, so $r\ge c' t^{2/3}$ eventually. This again gives $B$ and proves the alternative.

Thus in the open region $H_0>0$, failure of one-sided density would force a nonempty open set with bounded-scale triple returns almost everywhere. This is a necessary condition. Neither bounded returns nor positive measure of invariant tori establishes an open set of permanently bounded triples. We have not excluded such an open set. Time reversal gives the same statements for the other end.


## 9. Sources

- [PC-4335, official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-004335/). J. Xue, [Conjecture 1.8](https://www.math.harvard.edu/media/CDM_Xue.pdf), and G. Huang and J. Xue, [Section 1.3, Conjecture 3](https://arxiv.org/pdf/2302.12410), give the context and the two-ended formulation.
- [MS] C. Marchal and D. G. Saari, 1976 dichotomy. We use the statement as reproduced in D. Polimeni and S. Terracini, [On the existence of minimal expansive solutions to the N-body problem, Theorem 1.3](https://link.springer.com/article/10.1007/s00222-024-01289-7). Their Theorem 1.4 concerns expansive motions. Here original pair distances need not diverge, and the centers after collapse have a force error.
- [K] A. Knauf, [Asymptotic velocity for four celestial bodies](https://arxiv.org/pdf/1811.08266), equation (1.3), Example 1.3, the unnumbered main theorem in Section 1, and Theorem 2.6. The latter is an individual-orbit statement for arbitrary particle number.
- [FK] S. Fleischer and A. Knauf, [Improbability of Collisions in n-Body Systems](https://arxiv.org/pdf/1802.08564), Example 2.2(1), equation (2.15), Theorem 2.5 and its immediate consequence for ambient volume.
- [L] [Łojasiewicz gradient inequality, Theorem 2](https://encyclopediaofmath.org/wiki/Lojasiewicz_inequality). Only the finite-dimensional real analytic version is needed.

For comparison, N. Duignan, R. Moeckel, R. Montgomery and G. Yu, [Chazy-Type Asymptotics and Hyperbolic Scattering for the n-Body Problem](https://arxiv.org/pdf/1910.05871), Theorem 4.1 and Remark 5.2, treat hyperbolic escape and discuss bound pairs. [Commons #6086](https://github.com/OpenRSI-Foundation/physics-commons/issues/6086), [fixed proof, Section 4.1](https://raw.githubusercontent.com/wwwbxy123/physics-commons-solutions/685c24c47936a2eebb84dd9ab2fba6fd31e6c04c/pc-10252/proof.md), excludes velocity blowup near a separated partition with blocks of size at most two and uses volume shear elsewhere. We do not use its four-body category claim as a lemma. The new argument starts from a lower bound on triple diameters, handles parabolic groups of arbitrary size with binary perturbations, and removes degenerate binary limits. No assumption of generic complete existence for $N\ge5$ is made.


## 10. Why an exception is needed, even at both ends

Take four equal unit masses at a reference square with vertices $(1,0),(0,1),(-1,0),(0,-1)$ in a plane in space. The acceleration at each vertex points toward the origin with magnitude $G(1/\sqrt{2}+1/4)$, by adding the two adjacent and one opposite contributions. Choose $G$ so this is 2, or rescale time accordingly. Identify the plane with the complex numbers and multiply all four vertices by

$$
X(u)=1-u^2+2iu,\qquad t=u+u^3/3 .
$$

Here $dt/du=|X|=1+u^2$ and $d^2X/dt^2=-2X/|X|^3$. Rotation and homogeneity give exactly the Newton equations. Time runs over the real line with no collision, and $D=2(1+u^2)$ is of order $|t|^{2/3}$ at both ends. Thus both growth tests hold but all limiting velocities coincide, with every distance unbounded. This refutes a pointwise implication. The generic conjecture allows this exception. The same square rotating uniformly with angular speed $\sqrt2$ is bounded and fails both growth tests. Neither exact solution supplies an open obstruction.

For comparison, the strict margins in Section 7 are realizable for both ends with any prescribed common partition into singles and binaries. Index the units by $j$ and assign center positions $jL e_1$ and velocities $j e_2$ at time zero for orthogonal unit vectors $e_1,e_2$. Put each binary on instantaneous circular Kepler data of fixed radius. For each pair ordered by increasing index, project onto $(e_1\pm e_2)/\sqrt2$ in the corresponding time direction. Starting separations have projection at least $L/\sqrt2$ and elapsed-time speeds at least $1/\sqrt2$. The same bootstrap with $L+|t|$ in place of $t$ closes for large $L$, since the integrated velocity change is $O(1/L)$ and the energy and angular momentum changes are $O(1/L^2)$. The strict margins persist on an open neighborhood. A bound pair can thus occur robustly within scattering. An open set with a permanently bounded third member would have a different implication.
