# Sharp curvature thresholds for the displacement of a planar billiard iterate

## 1. Statements

Fix a bounded planar open set with smooth boundary. We use the outgoing collision section with arclength $s$, signed angle $\theta$ to the inward normal, and $d\mu=\cos\theta\,ds\,d\theta$. Work in the open domain $D_n$ of $n$ successive positive flights to transverse first hits. The map is smooth there by transversality and compactness of the middle of each open flight away from the boundary. Local reversal gives a smooth inverse along each itinerary. Different components of the boundary and repeated visits are allowed.

Write $Z_n=\{x\in D_n:B^n x=x\}$. For $x\in D_n$ let $\ell_i$ be the length from collision $i$ to $i+1$, counting from $i=0$. At collision $i$ put $c_i=\cos\theta_i>0$. Use the signed curvature $\gamma''=\kappa N$ for a unit-speed boundary chart with inward unit normal $N$. Define

$$
L=\sum_{i=0}^{n-1}\ell_i,\qquad
p_i=\frac{2\kappa_i}{c_i},\qquad
F_n=L\sum_{i=0}^{n-1}\max(p_i,0),\qquad
C_n=\begin{cases}8&n\ \text{odd},\\27&n\ \text{even}.\end{cases}
$$

In particular $F_n$ uses the starting contact and omits the final one. It is continuous on $D_n$, unchanged by a change of length unit, and cyclically invariant on $Z_n$. Equip the section with the product metric $ds^2+d\theta^2$, with different components separated. Only small distances within charts matter. Write $d_n(x)=d(B^n x,x)$.

**Theorem.** For every $n\ge5$ the following assertions hold.

1. If $x\in Z_n$ and $D B^n(x)=I$, then $F_n(x)\ge C_n$. At equality there are exactly $k$ positive powers, where $k=2$ for odd $n$ and $k=3$ for even $n$. Each is $C_n/(kL)$, the flight distances between consecutive positive powers are $L/k$, and every other power vanishes. These conditions also suffice for identity derivative at a fixed point.
2. The set $Z_n\cap\{F_n\le C_n\}$ lies in a countable union of smooth curves and has Liouville measure zero. For every compact $K\subset D_n$ with $F_n<C_n$ on $K\cap Z_n$,
   $$
   \mu\{x\in K:d_n(x)\le\epsilon\}=O_K(\epsilon).
   $$
   Section 4 gives the exact linear coefficient for continuous weights and examples attaining linear order.
3. For each prescribed $n$ there is a smooth table with an isolated fixed state $z$ of **least** period $n$ having $F_n(z)=C_n$ and
   $$
   d_n(x)\asymp d(x,z)^{n-1}
   $$
   throughout a neighborhood of $z$. On a sufficiently small closed disk $K$ centered at $z$, the near-return measure is asymptotic to $a\epsilon^{2/(n-1)}$ for some $0<a<\infty$. Thus no larger strict threshold works in part 2, even if $F_n$ is required to stay below that larger threshold throughout $K$.

The constants in the estimates may depend on the table and iterate. No estimate uniform up to grazing is asserted. The examples imply $N_*(2,n)\ge n-1$ for the least uniform order of a nonzero derivative of $B^n-\mathrm{id}$ in Peng and Wu's notation [1]. They give a lower bound on this order parameter, without identifying its maximum. The exponent $2/(n-1)$ describes the examples only. This theorem gives no new global nullity claim beyond [1,2]. Its proof uses neither preprint.

## 2. The second variation and its sign

At a fixed state let $\gamma_i(s_i)$ be separate arclength charts for successive contacts, even if a chart is visited twice. Use tangents $T_i$ for which rotation by $+\pi/2$ takes $T_i$ to $N_i$. In the cyclic perimeter

$$
S=\sum_i D_i(s_i,s_{i+1}),\qquad
D_i(s,t)=|\gamma_{i+1}(t)-\gamma_i(s)|,
$$

stationarity expresses equality of incoming and outgoing tangential velocities. The signs of their normal components persist locally. If $u_i$ denotes the outgoing unit direction, the gradient contribution at contact $i$ before projection to the tangent is $u_{i-1}-u_i=-2c_i N_i$. The transverse projections of the initial and terminal tangents onto the left normal of flight $i$ are $-c_i$ and $+c_{i+1}$. Twice differentiating distance therefore gives

$$
S''[v,v]=\sum_i\frac{(c_i v_i+c_{i+1}v_{i+1})^2}{\ell_i}
            -\sum_i 2c_i\kappa_i v_i^2 .
$$

In particular $D_{i,st}=c_i c_{i+1}/\ell_i>0$. Thus two successive positions are smooth local coordinates on the section, and each equation $S_i=\partial_{s_i} S=0$ determines the next position from the preceding two. Its linearization is the Jacobi recurrence. A cyclic solution of that recurrence is precisely a variation of the starting pair returning to itself after $n$ steps. This identifies $\ker S''$ with $\ker(D B^n-I)$, including for iterates of a shorter orbit.

Set $w_i=(-1)^i c_i v_i$ and $\sigma=(-1)^n$. The form becomes

$$
Q(w)=\sum_{i=0}^{n-1}\frac{(w_{i+1}-w_i)^2}{\ell_i}
       -\sum_{i=0}^{n-1}p_i w_i^2,\qquad w_n=\sigma w_0. \tag{1}
$$

When the derivative is the identity the kernel has dimension two. For odd $n$ use this two-dimensional nonpositive subspace. For even $n$ there is also a strictly negative direction. Indeed the lowest eigenvalue of (1) with periodic ends is simple. Taking absolute values of a minimizing unit vector cannot increase its energy. A nonnegative minimizer is strictly positive by its equation at a zero and connectivity. In a multiple lowest eigenspace some nonzero vector could be chosen vanishing at a site, contradicting this argument. Use the kernel plus a lowest eigenvector. In either case there is a $k$-dimensional nonpositive subspace, for the $k$ of part 1.

## 3. A sharp finite string estimate

For the two pairs $(\sigma,k)=(-1,2),(+1,3)$, take $m\ge k$ positive masses $a_i$ on a circle of circumference one with positive successive gaps $h_i$, where both lists sum to one. Consider the $k$-th eigenvalue in increasing order **counting multiplicities from one** of

$$
E(u)=\sum_{i=0}^{m-1}\frac{(u_{i+1}-u_i)^2}{h_i},
\qquad M(u)=\sum_{i=0}^{m-1}a_i u_i^2,\qquad u_m=\sigma u_0.
$$

We claim

$$
\lambda_k(E,M)\ \ge\ 4 k^2\sin^2\!\frac{(k-1)\pi}{2k}. \tag{2}
$$

Equality holds exactly at $m=k$ with uniform gaps and masses. The right sides are $8$ and $27$.

**Attainment with bounded support size.** Fix any upper bound $b\ge k$ on $m$. Minimize among configurations with at most $b$ sites. For a minimizing sequence take the first $k$ eigenvectors orthonormal for $M$, linearly interpolated along the circle with the prescribed sign at the cut. The trial configuration of $k$ equal masses and gaps gives a finite upper bound. Each interpolant has bounded integral of the squared derivative and has absolute value at most one at some site by normalization. Cauchy–Schwarz gives uniform boundedness and a uniform $1/2$-Hölder bound on $[0,1]$.

Take a subsequence with convergent positions and weights, uniformly convergent functions and weakly convergent derivatives in $L^2$. Products of two interpolants have matching end values even for antiperiodic ends. Thus merging coincident masses, including at the cut, and dropping zero masses preserves orthonormality of the limits. There are at least $k$ surviving sites. For each linear combination the limiting energy is at most the limiting eigenvalue bound times its squared mass norm, by weak lower semicontinuity. Replacing the limits by linear interpolation between surviving sites can only decrease energy. The minimum follows by the min-max principle. We can cut at a surviving site and use strictly positive variables for the resulting $m$.

**Stationarity at a possible multiple eigenvalue.** Put $\lambda=\lambda_k$ at a minimizer. It is positive since the energy kernel has dimension at most one. Write $V$ for its eigenspace, of dimension at most two by the second-order recurrence with nonzero gap coefficients, extended by the sign $\sigma$. In the tangent space of variations $\sum \dot h_i=\sum \dot a_i=0$, consider the linear functionals

$$
g_u=-\sum_i\frac{(u_{i+1}-u_i)^2}{h_i^2}\dot h_i
      -\lambda\sum_i u_i^2\dot a_i,\qquad u\in V,\quad M(u)=1.
$$

Their convex hull contains zero. Otherwise strict separation gives a variation for which $\dot E-\lambda\dot M$ is negative definite on $V$. On the sum of $V$ and the lower eigenspaces, $E-\lambda M$ becomes negative definite for small positive variation. Indeed its lower block was already strictly negative, its off-diagonal change is $O(t)$ and the correction to the $V$ block by elimination is $O(t^2)$. This would decrease the $k$-th eigenvalue. The hull is compact by finite dimensionality.

Choose convex weights realizing zero. Form vectors $U_i$ with components given by the corresponding $u_i$ times square roots of the weights. Their span has dimension at most two. The two sum constraints and normalization give

$$
|U_i|=1,\qquad |U_{i+1}-U_i|/h_i=\sqrt{\lambda},\qquad U_m=\sigma U_0 .
$$

If the span is a line, consecutive signs must alternate, so $\lambda=4m^2$, strictly above the trial value. Otherwise orient the plane of the $U_i$ so that

$$
\frac{\det(U_i,U_{i+1})}{h_i}>0.
$$

Indeed this ratio is independent of $i$ by taking determinants with $U_i$ in the vector eigen-equation
$$
(U_i-U_{i-1})/h_{i-1}+(U_i-U_{i+1})/h_i=\lambda a_i U_i.
$$
It cannot vanish since two collinear neighbors force the whole sequence into one line. If $\alpha_i\in(0,\pi)$ is the turning angle from $U_i$ to $U_{i+1}$, the ratio is $\sqrt\lambda\cos(\alpha_i/2)$. Hence all angles and all gaps coincide. The eigen-equation now forces equal masses. We have $m\alpha=j\pi$ with $j$ positive, odd for $\sigma=-1$ and even for $\sigma=1$. In particular $j\ge k-1$. Consequently

$$
\lambda=4m^2\sin^2(j\pi/(2m))
       \ge 4m^2\sin^2((k-1)\pi/(2m))
       \ge 4k^2\sin^2((k-1)\pi/(2k)).
$$

The last inequality is strict for $m>k$ since $\sin t/t$ decreases for $0<t<\pi/2$. For two uniform antiperiodic sites the spectrum is $8,8$. For three uniform periodic sites it is $0,27,27$. This proves the trial values, (2) and the equality statement for arbitrary $b$.

**Application to (1).** There must be a positive power, since otherwise the kernel has dimension at most one. Restriction of the nonpositive $k$-space to the positive sites is injective. A vector vanishing there would have nonnegative form, with equality requiring zero differences and thus the zero vector. Replace the other powers by zero and minimize the spring energy between positive sites by linear interpolation in flight distance. This cannot increase the form. Take $h_i$ to be the resulting gaps divided by $L$ and $a_i$ the positive powers divided by their sum. After multiplication by $L$ we get $E-F_n M\le0$ on a $k$-space. Thus $F_n\ge\lambda_k$, as required.

At equality the restriction is onto all $k$ surviving coordinates. Take a vector in the top eigenspace of the uniform reduced problem and lift it in the original nonpositive space. Its reduced form is zero, so every dropped cost is zero. The lift must interpolate linearly and vanish at every negative power. But at any interior point of any gap some such interpolant is nonzero. For two sites the top space is all pairs, and for three it is the plane of triples summing to zero, allowing arbitrary values at two neighbors. This excludes negative powers. Conversely the stated uniform configuration with only zero powers in the gaps has two-dimensional kernel by eliminating the gap interiors, whose Dirichlet energies are positive definite. This proves part 1.

## 4. Exact and approximate returns

At fixed points with $D B^n\ne I$ a scalar component of the displacement has nonzero differential. Its local zero curve contains the fixed points in that chart. For the remaining points with $F_n\le C_n$ use part 1 and select a positive site $i$. On this stratum

$$
L p_i=C_n/k.
$$

At an identity-derivative fixed point $dL=0$. Indeed the intermediate terms in the first variation of total flight length cancel by reflection. The endpoint terms are $t_n\,ds_n-t_0\,ds_0$ with $t$ the tangential velocity, and $t_n=t_0$, $ds_n=ds_0$ there. In the smooth section coordinates $(s_i,\theta_i)$, the angular derivative of $L p_i$ at such a point is $L p_i\tan\theta_i$. Away from normal incidence this gives a regular level curve. The remaining points are already on the smooth curve $\theta_i=0$. There are finitely many choices of $i$ and each of these subsets has a countable subcover of the local charts by second countability. Every such curve has zero area in a section chart. Countable subadditivity excludes positive measure even for sets with empty interior.

For the strict inequality on $K\cap Z_n$, compactness gives finitely many charts near these fixed points with one displacement component as a coordinate. In each chart the near-return set lies in a strip of width $2\epsilon$ in that coordinate with bounded density on smaller chart boxes. On the compact remainder of $K$, return distance has a positive lower bound. This proves the linear estimate.

More precisely, for continuous $f$ compactly supported in $D_n$ with $F_n<C_n$ at all fixed points of its support, put $A=D B^n-I$ at fixed points. Then

$$
\lim_{\epsilon\downarrow0}\frac1{2\epsilon}
\int_{d_n\le\epsilon} f\,d\mu
=\int_{Z_n\cap\operatorname{supp} f\cap\{\operatorname{rank} A=1\}}
\frac{f\cos\theta}{\|A\|_{\rm HS}}\,d\mathcal H^1. \tag{3}
$$

Here the Hilbert–Schmidt norm and length use the product metric. To see this, localize by a partition of unity and write the displacement as $(b,g)$ in local Euclidean coordinates, with $db\ne0$. Use a chart $x=X(u,b)$ and denote the second component there by $G(u,b)$. Substitute $b=\epsilon v$, $|v|\le1$. If $G(u,0)\ne0$ the indicator tends to zero. Where $G(u,0)=0$ it tends almost everywhere in $v$ to the indicator of $v^2(1+G_b(u,0)^2)\le1$. Dominated convergence applies on compact boxes. At almost every such zero in $u$, $G_u(u,0)=0$ since the exceptions are isolated zeros. There $\|A\|_{\rm HS}=|\nabla b|\sqrt{1+G_b^2}$ and the chart Jacobian at $b=0$ is $|X_u|/|\nabla b|$. Integrating in $v$ proves (3).

**Linear size occurs for each parity.** Use a regular convex $n$-gon as orbit, placing reflecting patches through its vertices tangent to the circumcircle. Smooth completion of the patches is described below. With even $n$ take all patches straight. Unfolding all $n$ reflections yields an orientation-preserving isometry whose linear part fixes the initial direction by periodicity. It is a translation. Nearby parallel starting rays from the first patch follow the same itinerary to the translated patch with the same displacement vector, giving a fixed curve with $F_n=0$.

With odd $n$ keep patches $1,\ldots,n-1$ straight. Unfold across those patches. The image of the starting patch has the form $gX$ for a direct isometry $g$. Write $u$ and $v$ for the original first and last flight directions. Then $Dg\,v=u$ and $u\ne v$, so $g$ is a rotation about some $O$. The distance $|gX-X|$ equals $2|X-O|\sin(\pi/n)$, since the angle between successive polygon directions is $2\pi/n$. At the original starting vertex its gradient is $v-u=-2\sin(\pi/n)N_0$. Thus $O$ is along the inward normal. Use the circular patch centered there. The unfolded distance is constant on it, and the zero tangential derivative is precisely the reflection condition at the returning point. Transversality keeps the ordered crossings and signs for nearby points. This gives a fixed curve with $F_n=4$ by $L=2|X-O|c_0$. In both constructions a small strip about a compact subarc gives the matching lower bound by local Lipschitz continuity.

## 5. Constructing equality for each prescribed least period

Choose a strictly convex cyclic polygon with the following consecutive lengths in order.

- For odd $n$, use $1/2,1/2$ and $n-2$ copies of $1/(n-2)$. The positive sites are $0,2$. Prescribe power $2$ at each.
- For even $n$, put $M=n-2$ and use $1,1$, then $M-1$ copies of $1/(M+1)$ and finally $2/(M+1)$. The positive sites are $0,1,2$. Prescribe power $3$ at each.

All other powers are zero. In both cases the two largest lengths coincide. At half the largest length as radius, the sum of the minor central angles exceeds $2\pi$, and it decreases continuously to zero as the radius increases. This gives the required polygon. At each vertex choose the inward normal along $u_i-u_{i-1}$. It points strictly into the supporting half-plane containing all other vertices, since the two adjacent rays lie strictly on that side and span the interior wedge. Set $\kappa_i=c_i p_i/2$. These are data for smooth reflecting germs. The resulting orbit has distinct vertices, hence least period $n$. The positive sites divide the path into gaps of length one. Part 1 gives $D B^n=I$.

**Completion of local germs.** At distinct vertices of a strictly convex polygon we may prescribe any finite higher normal Taylor coefficients as well. Choose an interior point as polar origin. Each germ with the stated strict support tangent is a smooth positive radial graph near that vertex and lies outside the adjacent polygon sides except at the vertex, by the strict tangent inequalities. Use disjoint small angular intervals. Interpolate there with smooth cutoffs between the local radial graph and a large constant radius outside the polygon, keeping the exact germ near the vertex. The interpolated radii are strictly outside the polygon except at the required vertices. This gives a bounded smooth table with genuine positive first-hit flights. Global convexity of this completion is unnecessary. The same argument applies to the patches of Section 4.

**Directions in the kernel.** The values $w_i$ in (1), regarded as linear forms on the two-dimensional kernel, are pairwise nonproportional. For odd $n$, write the values at the active sites as $a,b$. The gap interpolations run from $a$ to $b$, then $b$ to $-a$. Their interiors give disjoint sets of projective directions, with strict variation along each segment. For even $n$, the three active values are $a,b,-a-b$. Only the last gap has interior sites. The forms there are
$$
(2t-1)a+(t-1)b,\qquad t=j/(M+1),\quad 1\le j\le M-1.
$$
They are distinct projectively and could repeat $b$ only at $t=1/2$, impossible since $M$ is even. Neither endpoint direction occurs in the interior. The actual contact-coordinate variations differ from $w_i$ only by nonzero factors. This property persists in any smooth local boundary parameters with nonzero speed.

## 6. From prescribed curvature to the exact displacement order

Use local parameters $t_i=0$ at the vertices, without requiring arclength. Put $y=(t_0,t_1)$ and $z=(t_2,\ldots,t_{n-1})$. The perimeter in these coordinates is still denoted by $S$. Its Hessian has kernel of dimension two projecting bijectively to $y$ by the Jacobi recurrence. The interior block $S_{zz}$ is invertible. Indeed a vector vertical in $(y,z)$ annihilating the vertical subspace under the Hessian also annihilates its kernel. Together these subspaces span the ambient space, so that vector belongs to the kernel and must vanish.

Solve $S_z=0$ uniquely as $z=Z(y)$ near the origin. Define the reduced perimeter $R(y)=S(y,Z(y))$. The derivative of the graph parametrizes the kernel, by uniqueness of the linearized interior solution. Hence $R'(0)=0$ and $R''(0)=0$. Let $l_i(y)$ be the linear part of $t_i$ on the graph. These are the pairwise distinct projective forms from Section 5.

**Displacement and reduced gradient.** The displacement in starting-pair coordinates is a smoothly varying invertible matrix times $\nabla R(y)$ locally. To check this, let $P(t_1,t_2)$ be the pair $(t_n,t_{n+1})$ obtained by solving the successive reflection equations at sites $2,\ldots,n$. Write $\widehat t_2$ for the value on the stationary graph. Then the first component of $P(t_1,\widehat t_2)$ is $t_0$. Its second component differs from $t_1$ by a smooth nonvanishing factor times $R_{t_0}$, by solving the reflection equation at site $0$ and using its nonzero mixed distance derivative. The true next value $t_2^*$ from the initial pair likewise differs from $\widehat t_2$ by a smooth nonvanishing factor times $R_{t_1}$. Here $R_{t_j}=S_{t_j}$ on the graph. Each factor follows by integrating the partial derivative in the unknown along the segment between the two values.

The difference $P(t_1,t_2^*)-P(t_1,\widehat t_2)$ is the latter scalar difference times an averaged second column of $DP$. At the center this column has nonzero first entry. Otherwise varying $t_2$ with $t_1$ fixed would give a nonzero solution of the linearized interior equations with both endpoint values $t_1,t_n$ fixed, contradicting invertibility of $S_{zz}$. Thus the two columns multiplying the two derivatives of $R$ are independent. This proves the displacement assertion. On changing back to section coordinates the leading order and nonvanishing in every nonzero direction are preserved by the invertible linear parts.

**Prescribing higher coefficients.** For $m\ge3$ add $\beta_i t_i^m N_i(0)$ to the local position of vertex $i$, with a cutoff equal to one near zero. This keeps the orbit and Hessian unchanged. The change in the degree $m$ homogeneous term of $R$ is exactly

$$
-2\sum_i c_i \beta_i l_i(y)^m. \tag{4}
$$

Indeed, on the old graph this follows from the ambient vertex gradient $-2c_iN_i$. The new graph differs by $O(|y|^{m-1})$ by the interior equations. Replacing the old graph by the new one in the new perimeter changes its value by $O(|y|^{2m-2})$ since the new graph is stationary in $z$. This order exceeds $m$. No lower terms change.

For $3\le m\le n-1$ the powers in (4) span the real homogeneous polynomials of degree $m$ in two variables. Take any $m+1$ forms and choose coordinates so each is proportional to $x+\alpha_i y'$ with distinct finite slopes. The coefficient matrix is Vandermonde up to nonzero row and column scalings. We can successively cancel every term of degrees $3,\ldots,n-1$. At degree $n$ use just the two initial forms to add $A(t_0^n+t_1^n)$. The gradient of $t_0^n+t_1^n$ is bounded away from zero on the unit circle. Taking $A$ sufficiently large makes the resulting homogeneous gradient nowhere zero there, regardless of the old degree $n$ term. These are finite prescriptions realized by the smooth completion above.

Consequently the displacement has a leading homogeneous vector polynomial $H$ of degree $n-1$ with no nonzero real zero. This proves isolation and the two-sided bound in part 3. In centered product coordinates the coefficient in that part is

$$
a=c_0\,\operatorname{area}\{v\in\mathbb R^2: |H(v)|\le1\}.
$$

Indeed, rescale by $\epsilon^{1/(n-1)}$. The lower displacement bound confines the rescaled sublevel set to a fixed ball. The limiting boundary has area zero by radial homogeneity and nonvanishing, so dominated convergence applies. The coefficient is finite and positive. Since $F_n$ is continuous, any strictly larger threshold contains an entire small disk about this example. This proves sharpness for the strict sublevel guarantee. No assertion about the rate on a disk intersected with $\{F_n\le C_n\}$ at equality is needed.

## 7. Checks and relation to earlier results

The proof above is analytic. The companion script runs exact, finite tests directly on the reflection equations. See the README for its scope.

- [1] Q. Peng and P. Wu, [Finite-Order Nondegeneracy and Measure-Zero Periodic Trajectories for Smooth Euclidean Billiards, v2](https://hexagonmath.org/pdf/2612.02351v2), Theorem A, Theorem A.1 and Appendix A.7. They state nullity and finite order for all regular periodic states. Their general near-return bound on compact sets is $O(\epsilon^{1/N_*})$. Their $O(\epsilon)$ estimate for the distance **to the fixed set** concerns a different set. Our restriction gives a first-derivative criterion for the actual displacement, an endpoint classification and a prescribed-period obstruction to extending the linear estimate. Their examples for the fourth iterate include a two-bounce repeat with order seven.
- [2] H. Hu, L.-H. Huang and W. Zou, [Ivrii's conjecture and the two-term Weyl law in the plane](https://arxiv.org/pdf/2612.30032), Section 1.2 and Theorem 1.1. Their statement includes all of $Z_n$, with exactly the section density used here. We compare the stated theorems of the preprints. We do not independently certify the all-period proofs.
- [3] K. G. Callis, [Absolutely Periodic Billiard Orbits of Arbitrarily High Order](https://arxiv.org/pdf/2209.11721), Theorem 1 and Section 8. Callis obtains arbitrary finite orders in a density theorem for smooth strictly convex tables. Here the period is prescribed first, with exact order of the displacement and a prescribed extremal value of $F_n$. The construction does not claim density or strict convexity.
- [4] M. Bessa, G. Del Magno, J. Lopes Dias, J. P. Gaivão and M. J. Torres, [Billiards in generic convex bodies have positive topological entropy](https://arpi.unipi.it/retrieve/f71dfa8e-88c4-4304-a108-fea4f853e35e/1-s2.0-S0001870824001075-main.pdf), Section 4, especially Theorems 4.1–4.2. Boundary perturbation to control return jets has precedents. The construction here targets a specific exceptional jet at the sharp curvature threshold by interpolation in the reduced perimeter.
