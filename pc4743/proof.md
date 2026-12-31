# A path of simple bound fermionic ground states

## Statement and plan

**Theorem (PC-4743).** Fix positive integers $d,N$. Write $X=L^p(\mathbb R^d;\mathbb R)+L^\infty(\mathbb R^d;\mathbb R)$ with the infimum of the sums of the two norms. Take $p=1$ for $d=1$, $p>1$ for $d=2$, and $p=d/2$ for $d\ge3$. Fix an even nonnegative $w$ in the closure of $L^p$ in $X$. On the antisymmetric part of $L^2((\mathbb R^d)^N)$ let

$$
H(v)=\sum_{i=1}^N(-\Delta_i+v(x_i))+\sum_{i<j}w(x_i-x_j).
$$

If each of $v_0,v_1\in X$ gives a simple eigenvalue at the bottom strictly below the essential spectrum, there is a norm-continuous path of such potentials between them. Along the path the gap above the bottom has a positive minimum.

This answers the question in [Garrigue, Remark 3.3](https://arxiv.org/pdf/2012.04054). The argument is existential. The following are the main steps.

1. Positive exterior barriers reduce the problem to Dirichlet cubes. Rapidly oscillating scalar potentials on a cube allow a small open set of variable kinetic matrices as auxiliary parameters.
2. Failure of connection in that open set forces an analytic hypersurface of multiple ground levels. The order of contact can exceed one.
3. A local identity expressing this multiplicity propagates under volume-preserving rearrangements and then to averaged pair kernels. Only the identity is continued. No path of varying interactions will be used to join the endpoints.
4. At an averaged kernel, oscillatory differentiation tests the identity against higher powers of a sum over the other particles. Finite interpolation and refinement give all symmetric multiplication tests. These are incompatible with a hypersurface at analytic coefficients.

We count min-max values starting at 1, repeating multiplicities and using the essential threshold when the discrete values run out. Write $V_f=\sum_i f(x_i)$ and $W_J=\sum_{i<j}J(x_i,x_j)$. Put $J(x,y)=w(x-y)$. All forms for the fermion problem use the antisymmetric $H^1$ space, with zero boundary values on a bounded box. Complexification for resolvents does not change real multiplicities.

## 1. Reduction to a Dirichlet problem

The one-coordinate Sobolev inequality and Hölder give

$$
\int |f(x_i)|\,|u|^2\le C\|f\|_X\|u\|_{H^1}^2 .
$$

The same bound holds for a pair difference, by freezing the second coordinate and using translation invariance. On a cube, zero extension gives the displayed estimate for a kernel with the uniform first-coordinate $L^p$ slice norm in place of $\|f\|_X$. At the critical exponent this estimate alone does not give infinitesimal form boundedness for arbitrary kernels. We use bounded truncations with uniformly small remainders. For finite $p$ and $f=a+b\in L^p+L^\infty$, the $L^p$ norm of $f\,\mathbf{1}_{\{|f|>M\}}$ tends to zero by domination by $2|a|$ for $M>2\|b\|_\infty$. For $f=w$ this norm bounds every difference-kernel tail slice by translation, also after volume-preserving rearrangement (§4). Averaging the truncated kernel preserves its bound, and Jensen's inequality and the fixed marginals bound the averaged remainder in the same uniform slice norm (§5). Applying the estimate to these remainders and bounding the truncated parts by a constant times $\|u\|_2^2$ gives infinitesimal form boundedness. For $p=\infty$ boundedness suffices throughout. Thus the forms are closed and lower bounded. Small form changes give continuous finite min-max values by comparison after a common positive shift controlling the $H^1$ norm. In particular the desired condition is precisely $\lambda_1<\lambda_2$. The gap to the essential spectrum is at least this large.

Truncate each endpoint to be bounded, using the short straight segment in $X$ on which this strict inequality persists. Keep the notation $v_j$ for the bounded endpoints. On a common sufficiently large open cube $D$, the first Dirichlet value at each restriction is strictly below its original whole-space second value. Indeed compactly supported antisymmetric tests approximate the ground state in form norm. Zero extension bounds each Dirichlet second value from below by its whole-space counterpart. Raising the potential outside $D$ linearly from $v_j$ to **any** constant $M\ge\max_j\|v_j\|_\infty$ preserves the strict inequality by these same two bounds.

Suppose we have a continuous path in $L^\infty(D)$ with the prescribed restrictions at its ends and simple Dirichlet bottom. Extend by the same $M$ outside. For $M\to\infty$ the first two whole-space min-max values converge uniformly along this path to the Dirichlet ones. To see this, take any sequence with parameters converging and $M$ tending to infinity. The upper bounds follow by zero extension. Orthonormal bases of nearly minimizing subspaces of dimension one or two have bounded $H^1$ norms and mass $O(1/M)$ where some coordinate is outside $D$, by nonnegativity of $w$ and the common interior bound. Rellich compactness on bounded sets gives strongly $L^2$ convergent subsequences with orthonormal limits supported in the closed product cube, hence in $H^1_0(D^N)$. Weak lower semicontinuity, Fatou for the interaction and uniform convergence of the interior potentials give the lower bounds on every linear combination. Compactness of the parameter interval proves uniformity. Thus one finite $M$ suffices. This also explains why an essential-spectrum crossing cannot occur in the lift.

For $N=1$ or $d=1$ a straight line on the cube works. For $d=1$, restrict to the ordered chamber $x_1<\cdots<x_N$ with Dirichlet boundary. Antisymmetric functions have zero traces at the separating faces and odd permutation extension gives the inverse form identification up to normalization. In either case the scalar Dirichlet problem is on a connected domain with locally integrable potential $U$ bounded below. A ground minimizer may be replaced by its modulus. Any such nonnegative nonzero minimizer $u$ is positive almost everywhere. In fact testing its equation at energy $E$ with $\eta^2/(u+\epsilon)$ for a smooth interior cutoff gives

$$
\int \eta^2 |\nabla\log(u+\epsilon)|^2
 \le 4\int|\nabla\eta|^2+2\int |U-E|\eta^2 .
$$

This test is in the form domain. Poincaré on an interior ball rules out positive measure both for the zero set and for $\{u>\delta\}$ there for any $\delta>0$, by comparing the two averages of the logarithm as $\epsilon\downarrow0$. Overlapping balls propagate positivity. The two parts of a sign-changing real minimizer would both minimize, a contradiction. Orthogonality therefore excludes multiplicity. See also [Corso, Theorem 2.1 and Remark 2.5](https://arxiv.org/pdf/2503.18440) for the one-dimensional result.

Henceforth $d,N\ge2$. Inside $D$ we may join either bounded restriction by a short segment to a real polynomial in $x$. For finite $p$ use $L^p(D)$ approximation and the form estimate. For bounded data in dimension two any fixed finite exponent greater than one suffices here. Each segment is continuous even in the sup norm, since its two endpoints are bounded.

## 2. A family of kinetic matrices available from scalar potentials

On $D^N$ put

$$
H(A,v,J)=-\sum_i\operatorname{div}_i A(x_i)\nabla_i+V_v+W_J .
$$

Here $A$ is real symmetric positive definite, near the identity in $C^1(\overline D)$, and $v$ is continuous on $\overline D$. We show that it suffices to connect the polynomial endpoints at a common $A=cI$, $c$ arbitrarily close to 1, in a small open $C^1$ ball about $cI$. This extends the constant effective mass construction in [Abylkairov, PC-4746, §2](https://github.com/sultan11th/physics-commons-research/blob/ca1536dc8c4875255ec1448b7661a68c125bc4dd/pc-4746/proof.md).

Use the unit torus with normalized measure and the list of wave vectors

$$
\mathcal L=\{e_i\}_i\ \cup\ \{e_i+e_j,e_i-e_j:i<j\}.
$$

For small real parameters $a_k$ let $\rho_a(y)=1+\sum_{k\in\mathcal L}a_k\cos(2\pi k\cdot y)>0$. Define

$$
\xi^T C(a)\xi=\min_{\chi}\int_{\mathbb T^d}\rho_a|\xi+\nabla\chi|^2 ,
$$

over periodic $H^1$ functions of mean zero. The minimizer is linear in $\xi$ and analytic in $a$ by the Neumann series for the equation on gradients. More explicitly, with $\Pi$ the orthogonal Fourier projection onto mean-zero gradients,

$$
\nabla\chi=-\Pi((\rho_a-1)(\xi+\nabla\chi)).
$$

The series works also in any fixed sufficiently high Sobolev norm for small parameters, since the multiplier is a finite Fourier sum. Thus the correctors and fluxes below have all the finite regularity needed. Substitution to second order gives

$$
C(a)=I-\tfrac12\sum_{k\in\mathcal L} a_k^2\,kk^T/|k|^2+O(|a|^3).
$$

Indeed the first-order gradient is the negative projection of $(\rho_a-1)\xi$ and its squared norm is subtracted. At all $a_k=s>0$ the matrix is $c(s)I$ by signed permutations. The derivatives divided by $s$ approach $-kk^T/|k|^2$, which span all symmetric matrices using just the axes and the plus signs. Fix a small $s$ and invert in those entries, keeping the others fixed. This gives a smooth local right inverse taking $c(s)I$ to the all-$s$ vector.

The ramp from zero to the all-$s$ vector keeps the effective endpoint gaps positive by continuity for small $s$. Take the ball about $cI=c(s)I$ so small that the right inverse applies pointwise. A continuous simple path in that ball times $C(\overline D)$ can be replaced by a piecewise linear path through polynomial coefficients with unchanged endpoints. Use openness, compactness, convexity of the ball, and polynomial approximation in $C^1$ for matrices and in $C^0$ for potentials. For instance smooth extension and approximation on a box by Bernstein polynomials give this density. We therefore have a path $a(x)$ smooth in space, continuous with its needed spatial derivatives along the path, including the two ramps. At the outer ends $a=0$.

For fixed small $\epsilon>0$ use only the one-body potential

$$
v(x)+\frac{\Delta_x\phi_\epsilon(x)}{\phi_\epsilon(x)},\qquad
\phi_\epsilon(x)=\sqrt{\rho_{a(x)}(x/\epsilon)} ,
$$

with the total spatial derivative. It is bounded and sup-norm continuous along this path. Multiplication by $\prod_i\phi_\epsilon(x_i)$ preserves the antisymmetric form domain bijectively. Integration by parts changes the Rayleigh quotient to

$$
\frac{\int P_\epsilon (|\nabla u|^2+(V_v+W_J)|u|^2)}
     {\int P_\epsilon |u|^2},\qquad
P_\epsilon=\prod_i \rho_{a(x_i)}(x_i/\epsilon).
$$

We give the convergence details because uniform preservation of the gap matters. The weights have upper and strictly positive lower bounds independent of the path parameter and frequency. Write $X'=(x_1,\ldots,x_N)$ and $Y=(y_1,\ldots,y_N)$, and denote the corresponding product weight before substitution by $P(X',Y)$. Its cell mean is 1. For the coordinate vector indexed by $b=(i,\ell)$ the product cell corrector $\chi_b$ is the one-particle corrector for $e_\ell$ in $y_i$ at $a(x_i)$. Indeed

$$
q_b=P(e_b+\nabla_Y\chi_b)
$$

is divergence free in $Y$, since the other factors do not involve $y_i$. Its mean is column $b$ of $\mathcal A=\operatorname{diag}_i C(a(x_i))$. The mean of $q_b\cdot q_l/P$ is $\mathcal A_{bl}$ by integration by parts.

For the upper bound use smooth compactly supported antisymmetric tests and add $\epsilon\sum_b\chi_b(X',X'/\epsilon)\partial_b u$. This operation commutes with permutations. Differentiation and periodic averaging give the kinetic form with matrix $\mathcal A$, with the other terms unchanged in the limit. Averaging here and below follows by approximation by finite Fourier sums in $Y$ and the Riemann-Lebesgue lemma, also against $L^1$ tests. Use a finite-dimensional near-minimizing test space and density.

For the lower bound, bounded energy and weighted normalization bound $H^1$ uniformly. Extract weak $H^1$ and strong $L^2$ limits. The weighted mass and potential terms converge by averaging, strong convergence and the uniform slice truncation estimate of §1. For smooth compactly supported vector $G$ set $Q=\sum_b G_b q_b$ evaluated at $Y=X'/\epsilon$. Use

$$
\int P_\epsilon|\nabla u_\epsilon|^2
 \ge 2\int Q\cdot\nabla u_\epsilon-\int |Q|^2/P_\epsilon
$$

for real tests. In the divergence of $Q$ the fast derivative cancels. Integrating by parts and averaging gives the limit on the right $2\int \mathcal A G\cdot\nabla u-\int G^T\mathcal A G$. Take the supremum over $G$. Applying this to combinations of a weighted orthonormal minimizing basis gives the min-max lower bound. All arguments work for converging path parameters as $\epsilon\to0$, by uniform convergence of the slow coefficients and their required derivatives. Hence the two lowest values converge uniformly. A single finite frequency suffices to lift a simple effective path on the cube with the original $J$ and endpoints.

## 3. Separation would give a local analytic identity

Work in the open convex parameter set $\mathcal U$ of §2, a small $C^1$ matrix ball times $C(\overline D)$. Choose it close enough to $I$ for the elementary $H^2$ estimate in §6. Write $y=(A,v)$ and use the fixed pair kernel $J$. Assume the two polynomial endpoints at $cI$ cannot be connected in the simple locus. Let $b$ be their potential difference and $B=V_b$. If $b=0$ the conclusion already holds.

We describe the construction also for a gap between positions $r,r+1$ of a one-particle operator, for use below. For the interacting problem $r=1$. Denote the parameter direction $(0,b)$ by $e$. Use coordinates given by the line parameter $t$ in direction $e$ and the transverse parameter $z$ in a closed complement, with origin at the first endpoint. For every $z$ in a small open ball the segment $0\le t\le1$ remains in $\mathcal U$ and its ends are in the original two gap-open path components, by small straight segments. Each line thus has a first closed gap in its interior.

At such a point take the **entire** eigenvalue cluster containing positions $r,r+1$, of multiplicity $m\ge2$. On a neighborhood the cluster is isolated by a fixed contour. We use a local analytic matrix $F$ vanishing exactly when the whole cluster coincides. To specify it, let $P$ be the Riesz projection and $L=HP$ the first contour moment. For an orthonormal frame $E\colon\mathbb R^m\to L^2$ at the center set

$$
M=(E^*PE)^{-1}E^*LE,\qquad F=M-(\operatorname{tr}M/m)I_m .
$$

The frame $PE$ identifies the cluster with $\mathbb R^m$. For real parameters the restriction is diagonalizable. Other local frames yield analytic similarities, so vanishing through any prescribed order at a zero is intrinsic. The same applies under a fixed unitary conjugation preserving the cluster. These matrices are real analytic even in a neighborhood in the Banach space of real symmetric forms on the common form domain $Q=H^1_0(D^N)_{\rm as}$, normed as maps $Q\to Q^*$. Indeed a positive shift identifies the form domain with a Hilbert space, and on the contour $H-\zeta:Q\to Q^*$ is invertible by the spectral theorem. A Neumann series and contour integration give the asserted analyticity. We use the analogous one-particle space in that case.

On the line at its first closed gap the order $k$ of the zero of $F$ is finite, since the gap was open immediately before it. Choose a real entry functional $\ell$ with $\ell\partial_B^k F\ne0$. The scalar function

$$
g(H)=\ell\partial_B^{k-1}F(H)
$$

has a simple zero along $B$. The implicit function theorem gives a local graph in $(z,t)$ of $g=0$.

Here is the category argument making the whole graph a multiplicity locus on an open patch. Group the first closures by the first and last indices of the complete cluster and by $k$. Within each group cover the points by the implicit-function product neighborhoods just described, with the cluster indices fixed by the contour and a unique graph over the transverse ball. Use a countable subcover for each group, possible by second countability of these separable function spaces. In each chart the set of transverse parameters where

$$
\partial_B^j F=0\quad(0\le j<k)
\tag{1}
$$

on the graph is relatively closed in its open base. These relatively closed sets cover the starting transverse ball. Indeed a point of the given group in a chart of that group satisfies (1) there by change of frame, so lies on its graph. By Baire some such set has interior, since a relatively closed set with empty interior in an open set is nowhere dense in the ambient ball. Fix a point $H_0=H(A_0,v_*,J)$ on the resulting open patch.

By shrinking the ambient form neighborhood define a real analytic scalar $\tau$ there uniquely near zero by

$$
g(H+\tau(H)B)=0,\qquad \tau(H_0)=0 .
$$

Keep $\partial_B g\ne0$ and the same contour throughout. Define the matrix functions

$$
D_j(H)=(\partial_B^jF)(H+\tau(H)B)\quad(0\le j<k),\qquad D_0=\mathcal D .
\tag{2}
$$

All vanish for $H=H(y,J)$ with $y$ in a neighborhood of the chosen parameters. We will use a fixed open convex parameter ball $U$ there and a form radius $\delta>0$ for pair changes, centered at $(A_0,v_*)$ and zero pair change respectively, small enough that (2) is defined throughout the product, including room for the shifts near its center. In this neighborhood the implicit root is unique in a fixed interval about zero. In particular $\tau(H+tB)=\tau(H)-t$ whenever both points and the roots are sufficiently close to the center. As the pair change tends to zero the shifted central parameter tends to the center of $U$. Reduce $\delta$ so this shifted parameter always lies in the interior of $U$.

**Rank test.** At a point with $\mathcal D(H)=0$, put $\widehat H=H+\tau(H)B$. For directions $T$ on which $\mathcal D'(H)[T]=0$,

$$
F'(\widehat H)[T]=-\tau'(H)[T]\,F'(\widehat H)[B].
\tag{3}
$$

Thus on their linear span the rank is at most one. At a coincident cluster $F'$ is, up to a fixed change of basis, the trace-free part of compression to the eigenspace. This follows by differentiating the matrix of the restricted operator in a moving orthonormal frame, since the frame derivative contributions at a scalar matrix cancel.

At analytic coefficients on the connected product cube this rank bound is impossible for **all** symmetric continuous multipliers. Indeed in any real orthonormal pair of cluster states $u,v$ the two functions $u^2-v^2$ and $2uv$ are permutation invariant. If the two functionals of a symmetric multiplier obtained by integration against them were dependent, an orthogonal rotation would give two orthogonal eigenstates whose product vanishes almost everywhere. To see this, diagonal differences and twice the off-diagonal entry rotate through twice the angle, and symmetric tests suffice by averaging over permutations. Both states solve the full interior equation by antisymmetrizing tests. They are real analytic by [Costabel, Dauge and Nicaise, Theorem 1.7.1(i)](https://costabel.perso.math.cnrs.fr/publis/CoDaNi_Analytic_Part_I.pdf), so their product cannot vanish identically. This proves rank at least two. Here the required interior $H^2$ regularity follows from the estimate in §6. The one-particle version uses ordinary continuous multipliers.

If $J$ is constant almost everywhere on $D^2$, the interaction on the cube is scalar. The Slater basis shows that simplicity is equivalent to the **one-particle** gap at positions $N,N+1$, regardless of internal degeneracies below it. Apply the above construction to that gap instead. Choose polynomial $A,v$ in $U$. Since $b$ is polynomial, the recentered coefficients are analytic. The identity for $\mathcal D$ already holds in all continuous one-particle directions, contradicting (3). We may now suppose $J$ is nonconstant.

## 4. Propagation under rearrangements

For a smooth volume-preserving diffeomorphism $\phi$ supported compactly in $D$, put $J_\phi(x,y)=J(\phi(x),\phi(y))$. Suppose $\phi$ can be reached from the identity along a smooth volume-preserving isotopy for which

$$
\|W_{J_\phi}-W_J\|_{Q\to Q^*}<\delta
\tag{4}
$$

at all times. Then **all** the identities $D_j(H(y,J_\phi))=0$ hold throughout $U$.

Here are details to account for the fixed direction $B$ in (2). The property along the isotopy is closed by continuity in form norm. For this continuity truncate $w$, using the same slice estimate uniformly by volume preservation. For the bounded part use $L^1$ continuity by approximation by continuous kernels, and the fact that uniformly bounded weak-star convergent multipliers converge in form norm on a bounded box. The latter follows by taking finite $L^2$ nets of the $H^1_0$ unit ball and testing products.

For openness, suppose the property holds at $\phi$. On the graph $g=0$ inside this fiber, near the shifted center, (1) holds. In the $B$ coordinate the matrix $F$ has a factor $(t-t_*(z))^k$, where $t_*(z)$ is the graph value. This follows by Taylor expansion at $t_*(z)$ with analytic remainder. In particular **all** parameter derivatives of order less than $k$ vanish on this patch. A nearby isotopy member is $\phi\circ\psi$ with $\psi$ close to the identity in smooth norms. Pullback by $\psi$ in every particle is unitary and replaces the coefficients by

$$
A^\psi=(D\psi)^{-1}(A\circ\psi)(D\psi)^{-T},
\qquad v^\psi=v\circ\psi,\qquad J_{\phi\circ\psi}.
$$

For fixed $\psi$ the parameter transformation is a continuous linear isomorphism with continuous inverse. At the fixed patch center its image remains inside $U$ for $\psi$ close enough, and we can restrict the patch accordingly. The transformed hypersurface has the same vanishing of all derivatives of orders below $k$, by conjugation and analytic change of frame. In particular it lies in the new fiber's $g=0$ graph, with the **original** $B$. It contains a relatively open piece of that graph. Indeed the two tangent spaces are nested hyperplanes and therefore equal, so projection to the graph coordinates is locally invertible. By (2), $D_j$ then vanish on an open parameter set, obtained by short $B$ translations of this piece. Real analytic continuation on line segments in $U$ gives the property everywhere in $U$. The step uses an open set of matrix fields, which is why a single scalar effective mass would be insufficient for this argument. This proves openness and hence propagation. Neither differentiability of $w$ nor analyticity in the isotopy parameter was used.

There is $\eta>0$ such that (4) holds for every such map supported in a set of normalized volume less than $\eta$. Truncation again makes the tails uniformly small. The remaining bounded difference is supported where at least one coordinate belongs to that set and is small in form norm by the same compactness or by Sobolev. The next step uses the freedom to rearrange that small volume.

## 5. Averaging the identity

Let $\mu$ be normalized volume on $D$. A bistochastic kernel $K(x,dz)$ is a probability kernel preserving $\mu$. The identity kernel is denoted by $I$. Put

$$
J_K(x,y)=\iint J(z,z')K(x,dz)K(y,dz'),\qquad K_t=(1-t)I+tK .
$$

This notation includes deterministic rearrangements. All expressions are defined almost everywhere by the marginal conditions. We claim that (2) vanishes at $H(y,J_K)$ for all $y\in U$ whenever

$$
\sup_{0\le t\le1}\|W_{J_{K_t}}-W_J\|_{Q\to Q^*}<\delta .
\tag{5}
$$

**Continuity.** Weak convergence of the joint measures $\mu(dx)K(x,dz)$ implies form-norm convergence of $W_{J_K}$. For bounded continuous $J$ use weak convergence of products of the joint measures, then density of continuous tests in $L^1$ and the compactness argument in §4. For bounded measurable $J$ approximate in $L^1(\mu^2)$ with a common sup bound. The error in $L^1$ after averaging is no larger, since the marginals are fixed. Finally the $L^p$ slice bound for the discarded unbounded part is uniform, by Jensen in the two kernel variables and integration in the first spatial coordinate. Explicitly it is at most

$$
\operatorname*{ess\,sup}_{z'}\|J_{\rm tail}(\cdot,z')\|_{L^p(\mu)} .
$$

This tends to zero for the original difference kernel. The same argument works uniformly for the segments $K_t$ by taking subsequences with convergent $t$.

**Small-volume approximation.** For fixed $0<t<\eta/2$, $\mu(dx)K_t(x,dz)$ is the weak limit of graphs of smooth volume-preserving diffeomorphisms joined to the identity with support throughout of volume less than $\eta$. We give the construction.

Partition the cube into $m$ equal small cubes. The matrix of cell masses for $\mu K$, multiplied by $m$, is doubly stochastic. Approximate it by rational doubly stochastic matrices, for example by approximating in its rational affine constraints with the zero entries fixed and keeping the positive entries positive. In each cell subdivide into $L^d$ equal subcubes. Select the same number in each cell, a multiple of the common denominator, with selected fraction tending to $t$. Permute the selected subcubes so that the prescribed fractions go to each target cell. Equal column sums make this a bijection. Keep inner concentric closed cubes of relative volume arbitrarily close to one. Their union has a connected open neighborhood $O$ compactly contained in $D$ with volume less than $\eta$, by adding arbitrarily thin connecting tubes. The complement in $O$ of the inner cubes can be kept connected, since each has a surrounding collar and $d\ge2$.

The following details justify using smooth volume-preserving isotopies here. The isotopy may have very large spatial derivatives. Only its support volume enters (4).

* There is a smooth ambient isotopy supported in $O$ whose final map is a translation near each inner cube to its assigned location. First shrink all these congruent cubes concentrically by the same very small factor using cut-off dilation fields in disjoint collars and interiors. Move the small copies along paths of distinct centers by cut-off translations, then undo the shrinking at the destinations. Such paths exist by use of distinct temporary locations and moving one center at a time in an open connected set minus finitely many points. Choose the shrinking factor after fixing the paths, which have positive clearance. Smooth time changes permit concatenation.
* For a smooth function $f$ compactly supported in a connected open set with integral zero, a smooth compactly supported field $Z$ with $\operatorname{div}Z=f$ can be chosen linearly for a fixed compact support, preserving smooth parameter dependence. Cover that compact set by a finite connected family of interior boxes, adding chains if needed. Split by a partition of unity and transfer integrals up a spanning tree by bumps of integral one in the overlaps. On a box subtract from $f$ the product of a first-coordinate bump of integral one and the first-coordinate integral of $f$. The difference has a compactly supported primitive in that coordinate. Solve the remaining term in the other coordinates by induction, ending with the one-dimensional primitive.
* If the endpoint map pulls volume back to $\rho\,dx$, then $\rho-1$ is supported compactly in $O$ off the inner cubes and has integral zero. Solve $\operatorname{div}Z=1-\rho$ there. The time-$s$ flow from zero of $Z/(1-s+s\rho)$ pulls $(1-s+s\rho)\,dx$ back to $dx$, by differentiation. Precompose the endpoint with the time-one correction, preserving the translations. Append this deformation to the original isotopy. Its ends now preserve volume. To make the entire isotopy volume preserving, apply the same correction separately to the Jacobian density of each intermediate map, this time on all of $O$. The fixed compact support construction gives smooth dependence, and the correction is the identity at both ends.

The extra volume used outside the inner cubes can tend to zero. The resulting joint measures have the desired coarse cell masses up to arbitrarily small error, with the unselected part contributing the identity. Letting the mesh and the errors tend to zero proves weak convergence by uniform continuity of continuous tests.

It follows from §4 and continuity that the identities hold for $K_t$ at small positive $t$. The pair kernel is quadratic in $t$, also as a form, so under (5) the one-variable analytic identity theorem proves the claim at $t=1$.

**Choice of kernels.** We will use bounded densities $K(x,z)$ with respect to $\mu(dz)$ bounded below by a positive constant and satisfying (5). This class admits all sufficiently small bounded variations with zero row and column integrals. It contains a polynomial kernel $K_*$: on the cube rescaled to $(0,1)^d$ use the tensor Bernstein basis $p_\alpha$ of degree $l$ in each variable and the density

$$
(l+1)^d\sum_\alpha p_\alpha(x)p_\alpha(z).
$$

It is bistochastic and tends weakly to the identity coupling. Indeed given $x$ the index has independent binomial coordinates and given the index the output coordinates have beta densities proportional to the corresponding basis functions. Their conditional means are $(\alpha_i+1)/(l+2)$ and variances $O(1/l)$, so the mean squared displacement tends to zero. Mix in a small positive uniform density. The continuity already proved gives (5) for large $l$ and small mixing. The averaged pair kernel $J_{K_*}$ is polynomial even for the original rough $w$.

## 6. Two oscillatory derivatives

We prove a calculation for the analytic function $\mathcal D$ in (2). Work at any fixed $H=H(A,v,J_K)$ from §5 with $A$ polynomial in the parameter ball, $v$ continuous, and $K$ a bounded density satisfying (5). Thus all the zeroth-order terms are bounded, since $J\in L^1(D^2)$. Use the same $B$ as in (2). In this section $R=(H+\sigma B-\zeta)^{-1}$ for $\sigma$ near $\tau(H)$ and $\zeta$ on the contour.

Here and below one may use the full product cube for estimates on symmetric differential expressions. In particular $R$ on antisymmetric $L^2$ maps into $H^2\cap H^1_0$. To verify this on the box, the Dirichlet sine basis gives a bounded inverse for $-\Delta+1$ from $L^2$ to $H^2\cap H^1_0$ (sum the squared second derivatives). The change in principal part from $I$ has operator norm from this latter space to $L^2$ bounded by a constant times $\|A-I\|_{C^1}$. A Neumann series applies to the shifted kinetic part for the ball chosen in §2. Its strong inverse is the weak inverse by uniqueness. Move the bounded lower terms to the right to obtain the regularity assertion, uniformly on compact resolvent parameter sets. The argument applies to the antisymmetric subspace since the coefficients commute with permutations.

Write $s_i=x_{i,1}$ for the first spatial coordinate of particle $i$. Suppose two symmetric multipliers have the form

$$
U_n=\sum_i n\cos(ns_i)\,a_i(X'),\qquad
T_n=\sum_i n\cos(ns_i)\,b_i(X'),
$$

where each amplitude is bounded and a product of a smooth compactly supported function of $x_i$ with a bounded function of the other particles. Finite sums are allowed. Define

$$
L_{ab}=\sum_i a_i b_i/A_{11}(x_i).
$$

Then, entry by entry,

$$
\mathcal D'(H)[U_n]\longrightarrow0,\qquad
\mathcal D''(H)[U_n,T_n]\longrightarrow-\mathcal D'(H)[L_{ab}].
\tag{6}
$$

Also $\mathcal D'(H)[C_n]\to0$ for a symmetric sum of terms of the form

$$
n^2\cos(ns_i)\cos(ns_j)\,a(x_i)b(x_j)c(X'_{\ne i,j}),
\quad i\ne j ,
\tag{7}
$$

where $a,b$ are smooth compactly supported and $c$ bounded.

**Proof.** The single oscillations have uniformly bounded $Q\to Q^*$ norm by integrating once in $s_i$. They converge weakly as forms to zero by this integration and the Riemann-Lebesgue lemma. In particular $R U_n R f$ tends weakly to zero in $Q$ and strongly to zero in $L^2$ for fixed $f\in L^2$. For double insertions the key weak matrix-element limit, for fixed $u,v\in Q$, is

$$
\langle U_n u,R T_n v\rangle
 \longrightarrow \tfrac12\int \overline u\,L_{ab}\,v .
\tag{8}
$$

First suppose the spectator factors are smooth and $u,v$ are smooth with compact support. Replace $R T_n v$ by

$$
z_n=\sum_i \frac{\cos(ns_i)}{n}
       \frac{b_i v}{A_{11}(x_i)} .
$$

Use permutation-covariant amplitudes as in the application, or project this expression onto the antisymmetric space. Acting on the displayed expression with $H+\sigma B-\zeta$ leaves, after subtracting $T_n v$, a sum of bounded $L^2$ oscillations weakly tending to zero and $O(1/n)$ terms in $L^2$. The leading term is exactly from the two $s_i$ derivatives. The residual tends to zero in $H^{-1}$ by compactness, so the projected error tends to zero in $Q$. Pairing with $U_n u$ now gives (8) by averaging squares and distinct-coordinate products.

For bounded spectator factors approximate them in $L^2$ by smooth ones with common sup bounds, respecting permutations by averaging. For fixed smooth compactly supported $u$ the error in $U_n u$ in $H^{-1}$ is bounded uniformly in $n$ by a constant times the spectator $L^2$ error, again by integration in $s_i$ only. The same holds on the other side. Density in $Q$ and the uniform form bounds give (8) in general. Projection causes no change when paired with antisymmetric vectors. For (7) integrate by parts once in each of $s_i,s_j$ against products of $H^2$ resolvent outputs. The mixed derivative of the product with the two cutoffs is in $L^1$ by Cauchy-Schwarz. Neither derivative touches $c$. Riemann-Lebesgue gives zero, with uniform bounds in terms of the two $H^2$ norms.

For clarity we pass from these limits to (6) including the implicit shift. For a resolvent entry between fixed $L^2$ vectors, the first derivative is the entry of $-R U_n R$. Its mixed derivative is the entry of

$$
R U_n R T_n R+R T_n R U_n R.
$$

By (8) the latter tends to the entry of $R L_{ab}R$, the negative of the first derivative in direction $L_{ab}$. These statements and the first derivative limit for (7) hold after contour integration, also with the extra moment factor $\zeta$. They persist under any fixed number of $\sigma$ derivatives by the Cauchy formula on a small complex circle, using the uniform estimates above. Equivalently one can insert fixed bounded $B$ factors between resolvents. All these limits are for scalar entries. Sums, products and analytic finite-dimensional operations preserve the rule, since terms with two separate first derivatives tend to zero. This covers $F(H+\sigma B)$ and $g(H+\sigma B)$ before recentering.

In the scalar implicit equation for $\tau$, first differentiation gives $\tau'[U_n]\to0$ and likewise for $T_n$ or (7). In the mixed derivative the terms with first derivatives of $\tau$ tend to zero, leaving

$$
\partial_B g(\widehat H)\,\tau''[U_n,T_n]
   \longrightarrow g'(\widehat H)[L_{ab}],
\qquad \widehat H=H+\tau(H)B .
$$

Thus $\tau''[U_n,T_n]\to-\tau'[L_{ab}]$. The chain rule for $F(\widehat H)$ proves (6) and the assertion for (7). This proves the calculation. In particular (7) is used only for a first derivative, where the two derivatives of a product of resolvent outputs are available.

## 7. From one-body tests to all symmetric tests

Fix polynomial $A,v$ in $U$ for the rest of the proof. Choose a real bounded $g_0$ on $D$ of zero $\mu$-mean such that

$$
\beta=\iint g_0(z)J(z,z')g_0(z')\,d\mu(z)d\mu(z')\ne0 .
$$

Indeed otherwise polarization, using symmetry, annihilates all centered product tests. In particular all mixed distributional derivatives $\partial_{x_a}\partial_{y_b}J$ vanish by choosing derivatives of compactly supported tests. Hence all second derivatives of $w$ vanish on $D-D$, since the difference map is locally a coordinate projection there (localize in the remaining coordinate with a test of integral one). Thus $w$ is affine there and evenness makes it constant, contrary to the case under consideration.

Let $K$ range over bounded densities as in §5 with strict positive lower bound, satisfying (5). Use the abbreviation

$$
h(x)=\iint K(x,z)J(z,z')g_0(z')\,d\mu(z)d\mu(z'),
\qquad S_i=\sum_{j\ne i} h(x_j).
$$

For any bounded mean-zero $f$, the differential along $K+s f\otimes g_0$ is

$$
\dot H=\sum_i f(x_i)S_i,\qquad \dot h=\beta f .
\tag{9}
$$

The two marginals are unchanged. All sufficiently small real $s$ are allowed by strict positivity and (5). This uses only identities on an open interval about zero for each fixed variation, with no uniform interval required.

Use a finite partition of $D$ into open subcubes up to null sets. For the moment take kernels for which $h$ is smooth on each open subcube. For $a$ smooth with compact support in the union of the interiors, set

$$
P_q(a)=\sum_i a(x_i) S_i^q,\qquad q=0,1,\ldots .
$$

We claim for every such $K$ that

$$
\mathcal D'(H)[P_q(a)]=0\quad\text{for all }q .
\tag{10}
$$

For $q=0$ vary the external potential in $U$ in the identity of §5. Suppose the assertion holds at order $q$ throughout the stated class. Choose smooth $a,b_1$ supported compactly in the cell interiors. Writing $x_1$ for the first component of a single point $x\in D$, for each $n$ take

$$
a_n(x)=n\cos(nx_1)a(x),\qquad
f_n(x)=n\cos(nx_1)b_1(x)-c_n\theta(x),
$$

where $\theta$ is a fixed smooth interior bump of integral one for $\mu$, supported inside a cell, and $c_n$ makes the mean zero. Integration by parts shows $c_n=O(n^{-m})$ for every $m$. Apply the induction hypothesis with $a_n$ and differentiate along (9) with $f=f_n$. Smoothness inside the cells is retained under this variation. We get

$$
0=\mathcal D''(H)[P_q(a_n),P_1(f_n)]
 +q\beta\,\mathcal D'(H)
 \left[\sum_{i\ne j}a_n(x_i) f_n(x_j) S_i^{q-1}\right] ,
\tag{11}
$$

with the last term omitted for $q=0$. The mean correction contributes $o(1)$ even by the sup-norm bounds. In the last term expand $S_i^{q-1}$ in powers of $h(x_j)$ and of the sum excluding both $i,j$. The $x_j$ factor after multiplication by $b_1$ is smooth compactly supported, so (7) gives zero in the limit. In the first term (6) gives exactly

$$
-\mathcal D'(H)[P_{q+1}(a b_1/A_{11})].
$$

Such products give every desired test, by choosing $b_1$ equal to one on the support and absorbing $A_{11}$ into $a$. This proves (10). The exclusion of particle $i$ in $S_i$ is essential in both uses of oscillatory differentiation.

**Interpolation and refinement.** Take the polynomial kernel $K_*$ of §5 and average it in its first variable on finer and finer equal cube partitions. The resulting step kernels have both marginals and converge uniformly to $K_*$. On each partition perturb by $f\otimes g_0$ with an arbitrarily small centered step function $f$, keeping a common positive lower bound and (5). We may arrange that all sums of $N-1$ cell values of $h$, with repetitions and without regard to order, are distinct for distinct multisets. Indeed the vector of cell values changes by $\beta f$. Each collision excludes a proper affine hyperplane in the centered subspace, since the difference of the two count vectors is nonzero with sum zero. Only finitely many collisions need be excluded. Call these kernels $K_l$ and ensure their uniform errors tend to zero.

At a fixed such partition (10) holds also for cell indicators $a$, by bounded smooth approximation away from the faces and convergence in form norm as in §4. Every symmetric function constant on product cells is a sum of these tests with polynomial dependence on $S_i$. In detail, for each possible cell of the distinguished particle prescribe the desired function value divided by $N$ on each multiset of the remaining cells. Interpolate those values by a single-variable polynomial at the distinct sums for that cell. Sum the resulting expressions over distinguished particles. This proves that the derivative in (10) annihilates **every** symmetric product-cell step multiplier at $K_l$.

Now approximate any symmetric continuous multiplier by its product-cell averages, converging uniformly on the closed cube. Since $W_{J_{K_l}}\to W_{J_{K_*}}$ in form norm and $\mathcal D'$ is continuous there, we obtain

$$
\mathcal D'(H(A,v,J_{K_*}))[T]=0
\quad\text{for every symmetric continuous multiplier }T .
$$

No bound on interpolation coefficients as the mesh shrinks is needed. The equality holds before passing to the limit on each partition. At this same polynomial kernel $\mathcal D=0$ by §5. All coefficients at the recentered operator are analytic, including the polynomial one-body shift. This contradicts the rank test (3).

## 8. Conclusion

The assumed failure of connection in the auxiliary open ball is impossible. Section 2 realizes a simple path at the original kinetic energy by ordinary real bounded scalar potentials on the cube. Section 1 returns it to the full antisymmetric space by one finite exterior barrier and the short endpoint segments. Every actual potential is in the specified sum space, and every actual Hamiltonian along the resulting path has the original pair interaction. Continuity of the first two min-max values and compactness of the path give the asserted positive minimum gap. This completes the proof.
