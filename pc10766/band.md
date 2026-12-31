# A separate implication of the large-drift estimates in PC-4459

This supplement is **conditional on specified estimates** in [Xinyi Bai's fixed proof for #6295](https://github.com/wwwbxy123/physics-commons-solutions/blob/f0c04fcc343857b7d7cd33ca201eb076811ef570/pc-4459/proof.md), denoted by B below. The [community result](https://github.com/OpenRSI-Foundation/physics-commons/issues/6295) addresses a different question. It constructs a large finite change of eccentricity with parabolic ends. Its complex matching estimates have not been independently proved here. The [filled-disk theorem](proof.md) is independent of this supplement.

## Claim

Fix $0<\delta<1/2$ and the masses and energy of PC-10766. Use the prograde component after reflection if necessary. There is $c>0$ such that for all sufficiently large absolute angular momenta there is one complete collision-free orbit from finite separation with the following property. **Each** of its two limit sets, intersected with parabolic infinity, comes within

$$
 \exp(-c|\Theta|^3)
$$

of every parabolic state with $\delta\le e\le 1-\delta$. Use the product distance in eccentricity, relative periapse angle and inner mean anomaly, with circle distance on angles. On this compact band the element coordinates are smooth and equivalent to the boundary coordinates in the main proof.

Both time directions refer to the same orbit here. This orbit need not be the one in the filled-disk theorem. The two approximating limit points for a target need not coincide. For a fixed angular momentum the error is positive. The threshold depends on the band. Thus even this estimate would not give exact density on a fixed band or permit taking $\delta$ to zero with $\Theta$ fixed.

**Consequence for the full open solid torus.** In the product distance of the normalized Poincaré disk and mean longitude, prescribe any tolerance $\tau>0$ first. For every sufficiently large $|\Theta|$ one orbit then has each parabolic limit set $\tau$-dense in that entire chart. Indeed the normalized radius $\sqrt{1-\sqrt{1-e^2}}$ is uniformly continuous for $0\le e\le 1$. Clamping $e$ to the band while keeping the relative periapse and mean longitude fixed costs less than $\tau/2$ for a suitable fixed $\delta$ (choose any periapse at the circle). Then apply the band result with error sufficiently small. This metric induces the chart topology. No uniform metric comparison at rectilinear collisions or conclusion about the opposite orientation is needed. The order “tolerance first, angular momentum second” is essential.

## Inputs and notation

Use B §1.1, which scales angular momentum by a fixed positive constant, fixes the Kepler semimajor axis at infinity to one and labels the heavier inner body first. Write $J=\Theta/m_2$ for B's $J_0$ in this supplement, $M=1+m_2$ and $\mu_1=m_0m_1$ in those units. On the parabolic boundary use the label

$$
 (x,G)=(\theta_2-g_1+\pi,G_2)\pmod {2\pi}\quad\text{in the angle},\qquad
 b=(\Theta-G)/\mu_1,\qquad e=\sqrt{1-b^2}.
$$

Use B's estimates on the larger band with the same parameter $\delta$. The working action interval below corresponds to eccentricities between $\delta/2$ and $1-\delta/2$, so there is room at both ends. All constants may depend on the band.

We use B Proposition 3.2(4), Proposition 3.3, Lemmas 3.4–3.5, the estimates of Theorem 6.2 and Corollary 6.3 as used in §7, and Lemma 7.1 including its derivative estimate in the proof. We use the separation and exclusion estimates in Steps 1–3 of B Proposition 7.2. The argument below explains the sign change in that construction. It does not assume that every passage is transverse or that the secular map is a physical scattering map.

More precisely, at the reduced periapse section with $p_\rho=0$ and inner mean anomaly $s$, B supplies real-analytic incoming and outgoing parabolic graphs over the same $(\vartheta_c,G_c,s)$, with wave maps $L_s^\pm$ locally invertible in the first two variables. The two radial positions coincide when the difference of the two values of $K_\ell$ is zero. The radial derivative in this equivalence is nonzero by (3.8) and strict periapse acceleration. At fixed past label, the graph difference in $K_\ell$ is exactly the scalar $\psi_z(s)$ of B §7.2 by (3.9) and B §8.2. A passage used here is a zero where the sign changes strictly. Its two halves constitute an actual collision-free segment with parabolic tails, with label transition given in B §7.2.

## Turns with either sign

Let $h=J^{-3}$, $x_c=9\pi/8$ and $W_c=[x_c-2\omega_{\max}h,x_c]$ with B's rotation bounds. Write $F$ for B's secular map in this supplement only, and $I$ for the corrected action of B (7.1). Fix a closed interval strictly inside the working interval with room for the desired target band. Let $m_*$ denote the positive quantity $\mathcal M_{\max}$ of B (7.8) at the current starting action. It depends continuously on that action. For some $a>0$ set $E=\exp(-a J^3)$, choosing $a$ small enough to absorb the fixed polynomial factors below. This is possible because B's size function has cubic negative exponent and at most a linear positive exponential correction at the local $G/m_2=J+O(1)$.

For each point in $W_c$ in this interval and either $\eta=+1$ or $\eta=-1$, a finite chain of sign-changing passages makes a turn ending in the **interior** of $W_c$ modulo $2\pi$, with

$$
 c_1 J^3 m_*\le \eta(I_{\rm end}-I_{\rm start})\le E,\qquad
 |I_j-I_{\rm start}|\le E .
$$

Every single step differs from $F$ by at most $E$ by (7.5) and the bounds on $\widetilde K$. The upper bounds here and below may use a smaller fixed $a$.

To verify the negative sign as well as the positive one, take B's reference secular turn and exceptional indices $j_1,j_2$ close to $\pi$. Use the same three special sign pairs as B there. At every other good step use the **common** sign $-\eta\,\mathrm{sign}(w'(\bar x_j))$, choosing either common sign at zero. Here $w$ is B's critical half-difference evaluated on the secular image of the starting action graph.

- The reference turn and the estimates of $w$ are unchanged. The comparison with the secular orbit in Step 2 uses absolute errors for either branch. Before the exceptional indices all candidates agree. At those two indices the switches are unchanged, so their angular separations are comparable to $J^2m_*$ and the action separations are $O(Jm_*)$.
- On subsequent good steps both candidates in a comparison use the same branch. The derivative bound in B Lemma 7.1 applies to both choices. In the norm with the action component multiplied by $J$, the relative change per step is $O(J^{-4})$ times the separation. The transition arcs add at most $O(J^2m_* e^{-c_2J})$ per step. Over $O(J^3)$ steps these changes are $o(J^2m_*)$. Thus (7.10) persists. The exclusion in Step 3 uses only this separation, the comparison with the reference, the harmonic estimates and the same retention test (7.9). It excludes at most one candidate per transition arc, leaving at least one. All retained passages use strict sign changes, including those of potentially higher multiplicity.
- Multiplying (7.7) by $\eta$ gives the lower bound $\tfrac12|w'(\bar x_j)|-C J^{-2}m_*$ at ordinary good indices. The two exceptional costs are $O(Jm_*)$ and transition costs total $O(J^4m_* e^{-c_2J})$. Between just after $j_2$ and the entry into the first transition arc, $w$ drops by at least a constant times $m_*$. Taylor summation using $|w''|\le C J^2m_*$ and angular steps at most $\omega_{\max}h$ costs $O(J^{-1}m_*)$ in this drop. Hence the sum of absolute derivatives is at least $c_3J^3m_*$. This proves the signed estimate. The end angle has a fixed multiple of $h$ of slack by the stopping rule of B Step 1 and the exponentially small tracking error.

The positive gain bound has a positive minimum for fixed $J$ on the chosen compact interval. We may therefore sweep between two strictly interior action thresholds any finite number of times, reversing the selected sign at the ends. The overshoot is at most $E$. The number of turns need not be bounded uniformly in $J$.

## Exponential angular resolution

Individual passage angles have spacing of order $h$. To improve this, use the twist during the very slow crossing of an action band.

On compact subbands write $G=Y_I(x)$ as in B Lemma 7.1. Change the angle to

$$
 \phi=2\pi\frac{\int_0^x \partial_IY_I(u)\,du}
                   {\int_0^{2\pi}\partial_IY_I(u)\,du} .
$$

The change and inverse have uniformly bounded derivatives of every fixed order by B's holomorphic estimates, and $\phi-x=O_{C^2}(J^{-2})$. Area is now a smooth positive density depending on $I$ alone, bounded away from zero with bounded derivatives. The secular map is area preserving by its mixed generating function. The action increment and its first derivatives are $O(\exp(-c_I J^3\log J))$ by B (7.1) and its proof. The area identity for the Jacobian then gives $\partial_\phi\phi'=1+O(\exp(-c'_I J^3\log J))$, since all entries of the derivative are bounded. Take $\Omega(I)$ to be the lift of the secular angular increment at $\phi=0$. The secular angular increment everywhere differs from this by the same superexponential bound. Moreover, by (3.10) on a fixed strip, Cauchy estimates and the near-identity angle change,

$$
 \Omega(I)=-\frac{3\pi m_2}{2M^2}J^{-3}\frac{\Theta-I}{\mu_1}
               + O_{C^1}(J^{-4}).
$$

Indeed the change of the angular correction $\phi-x$ along one secular step is $O_{C^1}(J^{-5})$. In particular $\Omega'\asymp J^{-3}$ with positive sign. Thus every selected step has action error at most $E$ and angular error at most $E$ relative to $(\phi+\Omega(I),I)$, decreasing $a$ if necessary.

Choose a power of two $q$ in $[E^{-1/5},2E^{-1/5}]$. For every desired label in the target band with corrected action $I_*$, there is $I'$ within $C J^3/q$ of it with $\Omega(I')=2\pi p/q$ for odd $p$. Indeed these frequencies have spacing $4\pi/q$ and the twist has the stated lower bound. In a sweep from below the band to above it, a turn boundary passes within $E$ of $I'$. For the next $q$ passages the action stays within $(q+1)E$ of $I'$ and the angles differ from the corresponding rational rotation, started at the actual angle there, by at most $C q^2 E$ by summation. There are this many passages available, since the outer sweep threshold has a fixed margin and $qE=o(1)$. Coprimality gives a full angular grid. The distance to the requested label in original coordinates at some step is at most

$$
 C(J^3/q+q^2 E)\le \exp(-aJ^3/6)
$$

for large $J$. This works simultaneously for all labels during the sweep. The same estimates hold with a finite extra turn before and after. No Diophantine condition on the actual initial frequency is needed.

## Joining passages with odd crossings

We extend the joining argument of §6 of [the main proof](proof.md). The extra point is that an admissible zero in B can have odd order greater than one. It would be unjustified to differentiate an arbitrarily chosen root as if it were simple.

Work with finite periapse sections at the two ends of a finite chain, using the incoming parabolic graph at the first and outgoing parabolic graph at the last. A chain here may consist of just one passage, in which case the section map is the identity. For the initial graph use coordinates $(z,s)$ of past label and periapse phase, available by Proposition 3.2(4) of B. Push that graph through the finite itinerary and evaluate a defining function of the terminal outgoing graph. Call the result $f(z,s)$. It is real analytic by B's graphs and analytic dependence for regular finite flight to transverse sections. One can take the difference from the outgoing value of $K_\ell$ in the terminal section, since the radial derivative there is nonzero. The sign criterion for a single passage is precisely the one described above.

We need three facts.

1. **Joining preserves existence of a strict crossing in the initial phase.** Suppose two such finite segments have strict sign changes at their respective fixed past labels and matching intervening label. As in the main proof take local sections near infinity. Their parabolic sheets over a compact band are the same sheets as those reached by following B's half-orbits. Indeed the half-orbits escape with zero speed and the stated limiting labels, so lie on the local sheets once sufficiently far out. Their graphs are open pieces there by equality of dimension and the regular flow. The local normal form of GMPS §5 applies on compact subsets of the nondegenerate elliptic chart: the potential and its derivatives there are smooth with the same orders at infinity as in (54), and the theorem is local in the center variables. Coordinates of fixed label on a sheet differ between the two sections by a regular reparametrization of phase since section flight is locally invertible and preserves the label.

   Approach the first crossing from the side giving positive local entry $q$. This side exists since the two local defining functions for the same smooth parabolic hypersurface differ by a nonvanishing factor. The passage estimates of GMPS Theorem 5.4(1) give exit radial coordinate tending to zero, center tending to the matched label and continuous lifted exit phase tending to infinity. No phase derivative bound is needed. Choose two nearby phases bracketing the second crossing with strictly opposite signs. For arbitrarily large turn numbers one obtains a subinterval of the initial phase on which the lifted exit phase runs between the translated endpoints and stays in that interval, by taking the last visit to the lower value before a first visit to the upper value. The terminal defining function therefore has opposite signs at the ends of this subinterval for sufficiently many turns. It is analytic along the initial phase at every interior point of this regular finite itinerary. There is an isolated strict sign change. The two finite pieces can be approximated arbitrarily closely, and the gap made arbitrarily long, by shrinking the bracket and taking more turns. This argument also works when the second segment has to accommodate a small error in the matching label: the two bracketing signs persist. Inductively any finite list of admissible passages can be approximated with strict sign change and arbitrarily small endpoint and finite-piece errors. One chooses the desired tolerances for consecutive joins backwards through a finite list. In particular a long passage can visit a prescribed phase near the matched label, by first following the preceding stable tail for a sufficiently long but fixed time.

2. **A nearby crossing works for an open set of labels.** In an arbitrarily small product neighborhood of an isolated sign-changing zero choose, among such zeros, one of minimal odd order $m$ in the phase. The implicit function theorem on $\partial_s^{m-1}f=0$ gives a unique analytic graph nearby. Choose a short bracket about the minimizing zero on which $\partial_s^m f$ does not vanish. For each sufficiently close label the opposite endpoint signs persist. Any sign-changing root in the bracket has order at least $m$ by minimality, and at most $m$ by nonvanishing of that derivative. It must be the root on the graph. In fact locally $f$ is a nonvanishing analytic factor times the $m$-th power of the difference from this graph, by Taylor expansion. We may make this perturbation inside any strict finite requirements.

3. **This graph works also in reverse.** The restricted section forms are the two label area forms, either by B Lemma 3.4(1) at the two periapses or the argument in the main proof. Their equality on the graph makes the terminal label a local coordinate on it. Thus the common surface is a graph over both labels. In the terminal four-dimensional section the two three-dimensional sheets cross with a change of side in either description. To see this, choose a projection to three coordinates along a vector transverse to both sheets. They are locally two scalar graphs. Their height difference changes sign across the projected common surface by part 2, and the reversed difference has the opposite sign on each side. The phase line at fixed terminal label in the terminal sheet is transverse to that common surface inside the sheet, because the terminal label is a local coordinate on the surface. Thus it sees a strict sign change as well. This proof allows tangency of the two sheets to each other.

These facts allow extensions from either end. They use only fixed finite flight intervals and the regular local passage, with no uniform bound in the length of the chain.

## One orbit for the two nets

Time reversal followed by reflection sends $(x,G)$ to $(-x,G)$ modulo $2\pi$ and preserves total angular momentum, as in B Proposition 3.3. The corrected action changes by at most $O(J^{-2})$ under this operation since $I=G+O(J^{-2})$.

Choose two action thresholds in the working interval with fixed positive margins on both sides of the target band, and a slightly larger interior interval to allow overshoots and errors. To initialize, start a positive turn at a middle action in $W_c$. Retain the part from a label in the interior of $-W_c$ to its final label in the interior of $W_c$. Such a label occurs when the lifted angle passes $7\pi/8$: the reflected window is $[7\pi/8,7\pi/8+2\omega_{\max}h]$, and successive steps decrease by at most $\omega_{\max}h+O(E)$ and at least $\omega_{\min}h-O(E)$. For instance use the first step below the lower endpoint plus $1.6\omega_{\max}h$. Join that finite list and perturb as above. Both endpoint window conditions are strict. Mark time zero at a regular point on this segment.

From the forward end, sweep first to the lower threshold, then to the upper threshold and return to the middle, always using complete turns. A threshold already passed in the selected direction requires no extra turn. Allow a final turn to leave space for the last join. All these words are finite, the final label is interior to $W_c$, and the endpoint action can be kept in a fixed small neighborhood of the middle. From the other end apply the same construction after reversal and reflection, then undo that operation. Joining at either end may be done with the endpoint labels within arbitrary tolerances of the prescribed ones. Maintain strict window and middle-interval conditions, not a running budget of accumulated errors.

For this fixed $J$ choose a finite $\varepsilon$-net of the requested boundary band, where $\varepsilon=\exp(-aJ^3/6)$. For the reversed construction reflect the targets as well. Each upward sweep supplies labels within $\varepsilon$ of the required labels by the rotation argument, and the local passages can realize every phase. If more than one phase is needed at a label, follow the same limiting periodic motion for enough turns. At stage $n$ require the visits to lie within $3\varepsilon$ in element coordinates of the chosen net points, with the normal distance to the parabolic boundary below $1/n$ and absolute physical times greater than $n$ in the designated directions. Long first joins put the sweep visits beyond all previous time windows. Preserve the strict finite requirements during the perturbation of part 2 above. Use the nested closed balls of §6 of the main proof, again requiring regularity on $[-n,n]$ and all intervening times. The resulting single orbit is complete and collision-free.

In each direction and for each net point a subsequence converges to a parabolic state by compactness in the slightly enlarged element band and vanishing normal coordinates. The distance to every target is at most $4\varepsilon$ in that direction. Reducing the exponential constant absorbs this factor and the fixed change of units. This proves the stated implication.
