# Exact Bartnik data at self-contact and a mass bound for separating the sheets

## 1. Results

We use [PC-6437](https://openrsi.foundation/openrsi-physics/commons/p/PC-006437/) and [Anderson, Conjecture 4.1](https://arxiv.org/pdf/1903.03822). Write $F:B\to\mathbb R^3$ for the immersion of the **closed** ball, $b=F^*\delta$ and $\Sigma=\partial B$. Its boundary restriction is noninjective. The data are the first fundamental form $\gamma$ and the trace $H$ of the second fundamental form for the outward normal, with matching exterior normal pointing toward the end. There is no sign hypothesis on $H$. Use smooth complete asymptotically flat (AF) exteriors up to their sole boundary, with nonnegative integrable scalar curvature and exact data. As usual take AF decay $O_2(r^{-\tau})$ from the Euclidean metric for $\tau>1/2$. The infimum excludes exteriors with an enclosing immersed minimal sphere. No outer area condition is imposed.

Here is a sufficient geometric condition for the conjecture. Let $K=F(B)$, $U$ the unbounded component of $\mathbb R^3\setminus K$, and $D$ the set of multiple image points. A simple point of $\Sigma$ is **exposed** if its local exterior is in $U$.

**Theorem 1.** Suppose $F$ is injective on the open ball. Assume there are smooth functions $A:B\to\mathfrak{so}(3)$ and $c:B\to\mathbb R^3$ which are locally constant near every boundary point that is not exposed, including all preimages of $D$. With $V(p)=A(p)F(p)+c(p)$, require

$$
(V(q)-V(p))\cdot \nu(p)>0
\qquad (p\ne q,\ F(p)=F(q)),
\tag{1}
$$

where $\nu$ is the outward Euclidean unit normal along $F$. Then the exact Bartnik mass is zero, the admissible class is nonempty and no exterior realizes the infimum. In particular no admissible static vacuum exterior with $u>0$, $\nabla^2u=u\,\mathrm{Ric}$, $\Delta u=0$ and $u\to1$ realizes it.

More precisely, there are smooth scalar-flat AF metrics $g_t$ on $\mathbb R^3$ for all sufficiently small $t>0$ and embeddings

$$
P_t(p)=\exp(tA(p))F(p)+t c(p),\qquad P_t^*g_t=b .
$$

The filled manifolds contain no closed immersed minimal surface. Write $E_t$ for the exterior and $d_{E_t}$ for its intrinsic length distance, including the boundary. Uniformly over all distinct coincident pairs,

$$
d_{E_t}(P_t(p),P_t(q))\asymp t,\qquad
m_{\rm ADM}(g_t)=\kappa t^2+O(t^3),\qquad 0<\kappa<\infty .
\tag{2}
$$

In particular Theorem 1 applies whenever the interior is injective and $D$ is totally disconnected. It also applies to examples with arbitrary compact planar contact sets, including a full disk and a circle trapping a bounded complementary region (§3).

The converse estimate below concerns **any** immersion in the question, including actual interior overlaps. It requires an additional metric comparison only for the estimate, never for the infimum in Theorem 1.

**Theorem 2.** Glue any exact exterior $E$ to $(B,b)$, identifying the boundary by the given data. Denote the resulting manifold and metric by $(N,g)$ and its length distance by $d_N$. Assume it has global smooth coordinates onto $\mathbb R^3$, AF at infinity, in which

$$
\Lambda^{-2}\delta\le g\le\Lambda^2\delta,\qquad \Lambda\ge1 .
\tag{3}
$$

Then with $m=m_{\rm ADM}(E)$,

$$
d_N(p,q)\le C_b\Lambda^{11}\sqrt m
\quad\text{if } F(p)=F(q).
\tag{4}
$$

For boundary pairs $d_N$ can be replaced by $d_E$ with a changed constant. The constants depend only on the fixed flat ball. There is no curvature bound, derivative bound or fixed AF radius in the constants. The estimate applies with or without horizons. The power of $\Lambda$ is not asserted optimal.

For two distinct interior points with a common image, one of the two preimages has a fixed ball about it disjoint from the other and from $\Sigma$. Any connecting path must exit that ball. Thus $m\ge c_F\Lambda^{-22}$ in (3). In particular a sequence of masses tending to zero with interior overlap cannot have uniformly comparable global coordinates. In the case of Theorem 1 the exponent of the sheet distance in the lower bound for mass is sharp, even for bounded $\Lambda$ and vacuum competitors.

**Scope and prior results.** [Anderson–Jauregui, Theorems 1.2 and 4.1, §4](https://arxiv.org/pdf/1611.08755) treat finitely many double points with the inequality on $H$ in the construction. Their Remark 4.10 in that version proposes equality. [Their author-hosted version, Remarks 4.10–4.11](https://www.math.stonybrook.edu/~anderson/bmass.pdf) indicates equality for the surrounding-horizon rule and explicitly raises the issue of excluding all immersed minimal surfaces after that correction. They also anticipate extensions beyond finite contacts. We use their idea of separating sheets by rigid motions. Our construction keeps a flat neighborhood of the entire ball, moves all scalar curvature errors into a fixed part of the exterior, and gives scalar-flat competitors with a matching quadratic estimate. Convergence of embedded data alone does not supply exact competitors. [Anderson, Remark 3.1](https://arxiv.org/pdf/2308.01202) recalls the degeneration. [Jauregui, Theorem 5](https://arxiv.org/pdf/1806.08348) gives equivalence under strict outward minimization, a different admissibility requirement.

The universal question remains open here. Neither the existence of a positive-mass static extension nor its global minimality for immersions outside Theorem 1 is decided by (4). Even for Theorem 1 we exclude attainment, without claiming nonexistence of other static extensions.

## 2. Strict positivity for each exterior

This part is the familiar zero-mass rigidity argument. Glue the abstract ball, using signed normal coordinates. The metric is Lipschitz across the seam. The surface contribution to scalar curvature is zero because the two traces agree with the same normal. In the oriented one-ended case the glued three-manifold is spin, and [Lee–LeFloch, Theorem 1.1 and Proposition 5.1](https://arxiv.org/pdf/1408.4431) apply. In their notation the metric has the required weighted $W^{1,3}_{-1/2}$ regularity. Their averaged flux agrees with ADM here since the end is smooth with convergent flux and quadratic flux errors are $O(r^{1-2\tau})$. Equality would give an isometry to Euclidean space. Its restriction to the open ball is a local Euclidean isometry in developing charts, hence a single rigid motion composed with $F$ by connectedness. By continuity this holds on the closed ball, contradicting injectivity of the isometry.

For completeness we give the spinor estimate also for finitely many ends. This avoids assuming that the compact piece stays connected when passing to an orientation cover. The oriented connected case with a connected compact side also follows directly from [Kazaras–Khuri–Lin, (1.9)–(1.10)](https://arxiv.org/pdf/2508.17585), with vanishing initial-data second fundamental forms and trivial crease identification.

On the oriented glued manifold use the spin structure and Dirac operator $\mathcal D$ of [Lee–LeFloch, §§3–4](https://arxiv.org/pdf/1408.4431). For a compactly supported spinor $\phi$ their local integrated identity, by density also for compactly supported $W^{1,2}$ spinors, gives

$$
\|\nabla\phi\|_2\le\|\mathcal D\phi\|_2 .
$$

Also $\|\phi/r\|_2\le C\|\nabla\phi\|_2$ with $r$ positive, equal to the radius far out on each end. Indeed integrate $|\phi|^2$ along each exterior ray with measure $dr$ by parts using the weight $r-R$ starting at radius $R$, and apply Cauchy–Schwarz and $|d|\phi||\le|\nabla\phi|$. This bounds the radial integral by four times the integral of $r^2|\partial_r|\phi||^2$. Metric comparison on the ends and the ordinary Poincaré inequality on a connected compact core with an overlapping annulus controlling the constant give the claim.

Consequently $\mathcal D$ on the completion in $\|\nabla\phi\|_2+\|\phi/r\|_2$ has closed range in $L^2$. An $L^2$ element $\zeta$ orthogonal to its range solves $\mathcal D\zeta=0$ distributionally and is locally $W^{1,2}$. For the latter assertion localize, then mollify in a frame. Commuting a Lipschitz leading coefficient times a derivative with convolution is uniformly $L^2$ bounded, by integration by parts and the uniform $L^1$ bounds on the mollifier and $|x|$ times its gradient. The zero-order coefficients are bounded. Thus the compact-support estimate on the mollifications gives the claimed regularity by weak compactness. Applied to a cutoff of $\zeta$ at radius $R$ with gradient $O(R^{-1})$, it forces $\nabla\zeta=0$, hence $\zeta=0$ by infinite volume. This proves surjectivity.

Start with a smooth background spinor constant of norm one far out on the chosen end and zero on the others, using the orthonormalized AF frame. Its Dirac derivative is square integrable by the decay. Subtract the solution for that derivative in the completion just described. The resulting harmonic spinor $\psi$ has the prescribed limits modulo $W^{1,2}_{-1/2}$. Apply Lee–LeFloch Lemmas 3.3–3.4 and 4.1 exactly as in their mass identity, with radial cutoffs on all ends. The annular terms add, a common subsequence eliminates the errors by applying Lemma 4.1 to their summed absolute values, and only the chosen end contributes a flux because the other asymptotic constants are zero. Hence $\int|\nabla\psi|^2\le 4\pi m$. When there is another end, equality $m=0$ is impossible since a parallel spinor cannot have these different limiting norms even modulo the weighted space. For a nonorientable filling take its connected orientation double cover. The AF ends lift in pairs with the same masses, the two ball seams satisfy the identical local inequality, and the preceding multiple-end argument applies.

## 3. Separating the sheets while preserving the whole ball

Interior injectivity excludes an interior and boundary point sharing an image, since the open image around the former would overlap the interior near the latter. At a multiple point the open inward tangent half-spaces must be disjoint for the same reason. There are exactly two sheets and the normals are opposite. The distinct coincident pairs form a compact set, since local injectivity excludes accumulation on the diagonal.

In a small cylinder about a contact, use $\nu(p)$ as vertical axis and write the two sheets as graphs with gap (upper minus lower) nonnegative at $t=0$. The lower body is below its graph. At the contact the derivative of the gap for $P_t$ is the left side of (1), since both graph slopes vanish there. On a smaller cylinder this derivative is bounded below by a positive constant for small $t$. Hence the bodies are separated there. Local injectivity is uniform for small $t$ by the inverse function theorem in extended charts. Any other failures of injectivity along a sequence $t\downarrow0$ would limit to a distinct coincident pair, already excluded. Thus $P_t$ embeds $B$.

**Fixed support.** There is a smooth family $h_t$ of ambient metrics for $|t|$ small, with $h_0=\delta$, equal to $\delta$ off a fixed compact set, such that

$$
P_t^* h_t=b,\qquad
\operatorname{supp} R(h_t)\subset L\Subset U
\tag{5}
$$

for a fixed compact $L$. Here and below pullback makes sense also when $P_t$ is only an immersion.

To see this, extend $F,A,c$ a little across the boundary, maintaining local constancy of the coefficients on smaller neighborhoods of the compact nonexposed set. For example extend $A,c$ constantly along a collar where already constant and use a cutoff supported in that region to blend with smooth extensions. On a slightly enlarged open ball $W$ any two distinct preimages of a point under $P_t$ lie in the rigid neighborhoods for all sufficiently small $|t|$. Otherwise, taking successively smaller enlargements and $t\to0$ would give a counterexample at $t=0$ or violate local injectivity. Consequently the pushforward of $F^*\delta$ by local inverses of $P_t$ defines a single flat metric on $P_t(W)$, equal to $\delta$ wherever sheets overlap. It depends smoothly on $(t,x)$ by the inverse function theorem. This holds on a fixed neighborhood of $K$ by compactness.

Use a smooth cutoff equal to one near $K$ and supported in that neighborhood to interpolate with $\delta$. Here is why the possible transition errors can all be kept in $U$. Near each nonexposed image all branches are rigid and the metric is $\delta$ on a fixed smaller neighborhood. Near each exposed image the portion outside $K$ is in $U$. Near any interior image there is no complement. Take a finite cover by these neighborhoods, shrink the cutoff support into their union, and use smaller rigid neighborhoods still covering the nonexposed images. The closed transition region outside the latter neighborhoods is a compact subset of $U$. This proves (5), and $P_t(B)$ lies in the uncut region. In particular no estimates on a shrinking strip are needed.

**Totally disconnected contact images.** Locally over $D$ the inverse image consists of two continuous graph lifts. A compact totally disconnected metric space has a basis of relatively clopen sets. One way to see this is to take the equivalence classes of chains with steps $<1/n$. The classes are clopen, and the decreasing classes of a point intersect in a connected set (a separation by positive distance eventually separates the chains), hence in that point. Take a finite disjoint clopen refinement of the contact charts. On each piece translate one lift in a fixed inward direction and keep the other fixed, shrinking the charts so that (1) holds. The finitely many lifted compact pieces are disjoint and the assignments extend smoothly by cutoffs.

Indeed all the other points of $\Sigma$ are exposed. The lifted contact set $Z$ is itself compact and totally disconnected. By Alexander duality for compact sets, $\Sigma\setminus Z$ is connected since $\check H^1(Z)=0$ by the disjoint refinements (see [Hatcher, §3.3, pp. 255–257](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf)). The adjacent component is locally constant there. A support plane at a maximum of a linear coordinate touches a simple point, because opposite inward half-spaces are impossible there. Its outside reaches infinity.

**Connected contacts and cavities.** Here is a model for any nonempty compact subset $T$ of the interior of a planar disk. Take a thin round solid tube along the long part of a smooth planar simple loop, cutting out the middle of a straight segment. The two ends are coaxial straight cylinders pointing toward each other. Extend them toward the midplane $x=0$, ending on the graphs $x=\pm h(y,z)$ over a cross-sectional disk, with the bodies on the sides away from the gap. Choose $h\ge0$ smooth with zero set $T$, a small positive constant near the rim. Such a function follows by summing nonnegative bumps on a countable cover of the complement, with coefficients making the series converge in every smooth norm, then using a cutoff near the rim. Round the two circular edges in disjoint collars away from $T$. Sizes may be chosen by scaling $T$ into the disk, taking the tube thinner than the tubular radius of the loop and keeping the graphs inside the deleted segment. Abstractly this is a cylinder with two capped ends, a smooth ball. Its map is locally an embedding everywhere and is injective in the interior.

Translate the two terminal portions apart along the axis and interpolate the translations in a single short tube segment on the far side of the loop. Its entire lateral surface is exposed. For example a slightly larger cross-sectional circle there misses the thin tube and connects each side to a ray perpendicular to the plane, away from the ends. Thus the coefficients can be constant even on all the walls of a trapped cavity. Taking $T$ a disk gives coincident patches, and taking $T$ a circle gives a bounded gap inside the circle. This construction does not require that the complement of $K$ be connected.

One can have a **whole segment of contacts with $H>0$ everywhere**. Take unit tube radius on a loop scaled so the tubular radius exceeds two and the centerline curvature is less than $1/4$. In the terminal disks $\rho^2=y^2+z^2<1$, take the smooth maximum of

$$
f=y^2/16+\psi(z),\qquad s=7/8-\sqrt{1-\rho^2}.
$$

Choose $\psi$ smooth convex, zero exactly on $[-1/4,1/4]$ and bounded by $1/16$ on $[-1,1]$. Integrate a smooth nonnegative second derivative positive off the interval, with zero initial value and slope at zero, and rescale. Use $(f+s+\theta(f-s))/2$ with $\theta$ the convolution of absolute value with a smooth even nonnegative unit-integral kernel supported in $(-1/32,1/32)$. This maximum is at least $f$, equals $f$ near its zero segment, and equals $s$ for $\rho\ge3/4$. It is convex with Hessian of positive trace, by the convex combination of the Hessians and the nonnegative term from $\theta''$. The two graphs have positive outward mean curvature by the graph formula $\operatorname{div}(Dh/\sqrt{1+|Dh|^2})$ with $h$ this maximum and the bodies as above.

At the equator the unit hemisphere meets a unit straight cylinder. In the axial variable the radius function there is positive, concave and $C^1$. Smooth it by one-dimensional convolution near the join, using a cutoff to the original function on fixed bands away from the join. On the central interval concavity is preserved. On the bands there is $C^2$ convergence, so positivity of $1+(r')^2-rr''$ persists, which gives positive mean curvature of the surface of revolution of radius $r$. The remaining tube has one principal curvature one and the other's absolute value is at most $(1/4)/(1-1/4)$, by differentiating the unit normal in a parallel normal frame along the centerline. This leaves the contact segment and the exposed translation transition unchanged.

## 4. Two ways to correct the exterior

### 4.1 A short proof for nonnegative scalar curvature

Together with §§2–3 and the convexity check in §4.3, this gives the qualitative conclusion of Theorem 1 without the gluing operator. Choose a smooth bounded function $f$ on $\mathbb R^3$ vanishing near $K$ with $\Delta f\ge0$ everywhere, $\Delta f>0$ on $L$ and $f=a-b_0/r$ near infinity, $b_0>0$. Start with a radial function zero on a large ball containing $K\cup L$ and with $r^2 f'$ increasing smoothly from zero to $b_0$ on the next annulus. Propagate strict positivity through $U$ as follows. In a ball compactly contained in $U$ centered at a point of strict positivity, add a small multiple of a nonnegative radial bump whose Laplacian is strictly positive off a small central ball up to the outer radius. One such bump for radius $R$ is

$$
w(r)=\exp(-M/(R^2-r^2)),\quad r<R,
$$

extended by zero. For $d=R^2-r^2$, $\Delta w/w=4M^2r^2/d^4-8Mr^2/d^3-6M/d^2$ inside. Choose the central ball in the strict set, $M$ large, and then the multiplier small enough to keep positivity there. Finite chains of balls along paths from the annulus propagate positivity to a neighborhood of each target point. Compactness of $L$ gives a finite construction, for instance by summing finitely many such functions.

For $t>0$ set $v=1-Ct f$. Then

$$
R(v^4h_t)=v^{-5}\big(R(h_t)v+8Ct\,\Delta_{h_t} f\big).
$$

On $L$ the negative part of $R(h_t)$ is $O(t)$ and $\Delta_{h_t} f$ has a uniform positive lower bound. Elsewhere one must still check the sign of the Laplacian since $h_t$ can differ from $\delta$ where it is flat. The original $L$ suffices. Every added bump has strictly positive Euclidean Laplacian outside its chosen core, up to its open support radius. On that region it continues to have positive $h_t$-Laplacian for small $t$ uniformly up to the radius. Indeed after division by $w$ and multiplication by $d^4$ the expression extends continuously with strictly positive value at the radius, and is strictly positive on the remaining compact annulus. On the finitely many closed cores the **sum** has strictly positive Euclidean Laplacian, so the perturbed sum does as well. The initial radial transition and tail lie where $h_t=\delta$ by taking the initial radius sufficiently large. Outside the cores all summands have nonnegative perturbed Laplacian. This proves the required sign everywhere.

With $C$ fixed large enough and $t$ small this yields a smooth nonnegative scalar curvature metric unchanged near $P_t(B)$, with scalar curvature supported in a fixed compact set. Normalizing the end by the coordinate dilation $y=(1-Cta)^2x$ gives mass $2(1-Cta)Ct b_0\to0$. The convexity check of §4.3 below applies directly before dilation.

### 4.2 Scalar-flat competitors and cancellation of the linear mass term

Choose a radial cutoff $\chi$ changing from zero to one on a distant annulus beyond the supports of $h_t-\delta$. Fix a smooth bounded connected domain $\Omega\Subset U$ containing $L$ and the closed transition annulus in its interior. Such domains follow by joining a finite cover by paths in $U$, thickening and taking a regular level of a cutoff. In particular $\overline\Omega$ misses $P_t(B)$ for all small $t$.

For four parameters $z=(a,d)\in\mathbb R\times\mathbb R^3$ put

$$
w_z=\chi\left(\frac a r +\frac{d\cdot x}{r^3}\right),\qquad
G=h_t+\big((1+w_z)^4-1\big)\delta+k ,
\tag{6}
$$

where $k$ is a symmetric tensor supported in $\overline\Omega$. For small inputs the scalar curvature vanishes off $\overline\Omega$, since the outer conformal factor is harmonic there and the inner seed is flat away from $L$. At the origin of parameter space its linearization in $(k,z)$ is

$$
\mathcal L(k,z)=\partial_i\partial_j(k_{ij}-\delta_{ij}\operatorname{tr}k)-8\Delta w_z .
$$

For $J(f)=\int (1,x_1,x_2,x_3)f\,dx$, Green's identity on a large sphere gives

$$
J(-8\Delta w_z)=32\pi(a,d).
\tag{7}
$$

Indeed the constant test sees flux $-4\pi a$ before multiplying by $-8$. The $x_j$ test sees $\int(x_j\partial_r w_z-w_z\partial_r x_j)\,dS=-3\int_{S^2}\omega_j(d\cdot\omega)\,d\omega=-4\pi d_j$.

**A supported right inverse.** Write $X^s$ for the closed subspace of $H^s(\mathbb R^3)$ with support in $\overline\Omega$. For $f\in X^s$ set $z(f)=J(f)/(32\pi)$ and $f_*=f+8\Delta w_{z(f)}$. Solve

$$
\partial_i\partial_j S_{ij}= f_*,\qquad
k(f)=S-\tfrac12\delta\operatorname{tr}S.
$$

We use a linear solution with each component of $S$ in $X^{s+2}$ and norm bounded by $C_s\|f_*\|_{H^s}$, valid for every nonnegative integer $s$. We describe the localization and regularity details because the domain can have thin connecting passages.

Use [Mao–Oh–Tao, Lemma 2.3, (2.9)–(2.10), and the proof of Lemma 2.2](https://arxiv.org/pdf/2308.13031). Their star-shaped double-divergence operator, with a smooth compact input cutoff, is a classical pseudodifferential operator of order $-2$. For input with zero affine moments it gives the required symmetric tensor. Its kernel only sends a source point toward the averaging ball, along segments. Cover $\overline\Omega$ by finitely many ambient patches whose intersections with $\Omega$ are star-shaped with respect to smaller interior balls. At a boundary point take a small cylinder above a graph with small slope and a ball near the top. Along a segment toward this ball the available height exceeds the Lipschitz variation of the graph, and the cylinder is convex. Use a smooth partition on a neighborhood of $\overline\Omega$ with compact supports in the patches. The graph of overlaps inside $\Omega$ is connected.

Split $f_*$ by this partition. In a spanning tree, at each leaf subtract a smooth function in its overlap with its parent having exactly the leaf's four moments, and add it to the parent. Such functions depend linearly on the moments by inverting the Gram matrix of $(1,x_1,x_2,x_3)$ against a nonzero nonnegative smooth bump in the overlap. Delete the leaf and continue. The root has zero moments too. Apply the star-shaped operators to the resulting pieces and sum. The segment property keeps outputs in $\overline\Omega$. Equivalently take smooth compact interior approximants and pass to the limit. Density for these supported spaces on a smooth domain follows by moving each boundary piece slightly inward in its graph chart before mollifying.

Denote the resulting right inverse by $(T f,z(f))$. In addition to the gain of two derivatives, $T$ extends to an operator on the whole space with compactly localized inputs and outputs for which every iterated commutator with coordinate derivatives still maps $H^s$ to $H^{s+2}$. Indeed, use fixed smooth cutoffs equal to one on the required compact sets for all moment integrals and local operators. The finite-rank terms have smooth kernels. For the order $-2$ terms commuting a derivative differentiates the symbol in the position variable, retaining the order. No projection by a characteristic function is used.

**Nonlinear equation and smoothness.** Put $s=3$. The map

$$
(t,f)\longmapsto \mathcal R(t,f)=R\big(G(t,Tf,z(f))\big)
$$

is smooth into $X^3$ near $(0,0)$ on $\mathbb R\times X^3$, by Sobolev multiplication and inversion on bounded sets and the exact support property. Its $f$-derivative there is the identity. The implicit function theorem gives a smooth curve $f_t\in X^3$, $f_0=0$, of size $O(t)$ solving $\mathcal R(t,f_t)=0$.

Here is a bootstrap ensuring spatial smoothness on a **single** parameter interval. On a fixed ball containing $\overline\Omega$ write the scalar curvature of $\delta+p$ as its linear part plus
$Q(p)=B(p)\partial^2 p+C(p)(\partial p,\partial p)$
with smooth coefficient contractions and $B(0)=0$. Extend this formula globally for (6), with $p=G-\delta$. For the solution,

$$
f_t=-L(h_t-\delta)-L\left(\big((1+w_z)^4-1-4w_z\big)\delta\right)-Q(p),
\quad Lk=\partial_i\partial_j(k_{ij}-\delta_{ij}\operatorname{tr}k).
\tag{8}
$$

The two terms with $L$ are smooth in space. Although $p$ itself may have a $1/r$ tail, the tail is smooth with square-integrable positive-order derivatives. All estimates involving $Tf_t$ can be localized to a fixed larger ball.

Assume $f_t\in H^{3+j}$. Apply an order $j$ coordinate derivative and then a first difference quotient $D_h$ in any axis to (8). Set $v=D_h\partial^\alpha f_t$, $|\alpha|=j$. The only term requiring a derivative beyond the induction hypothesis is, up to sign,

$$
B(p(\,\cdot+h))\partial^2 T v .
$$

Here $h$ denotes the translation vector. The $H^3$ norm of the displayed term is at most $C|t|\|v\|_{H^3}$ with **the same constant for all $j$**, since all derivatives hit the same factor in this single term. Every term where at least one derivative hits a coefficient, or with at most first derivatives of $p$ in the differentiated factor, is bounded in $H^3$ independently of small $h$ by the hypothesis and the algebra property. For $\partial^\alpha T$ use the commutators above. The additional $[D_h,T]$ has a uniform two-derivative gain by expressing it as an average of translates of $[\partial_i,T]$ between translations. This also works for the iterated commutators. Smooth tail terms away from the fixed ball have the same bounds by direct differentiation. Absorb the single top term for $C|t|<1/2$ and apply the difference quotient criterion. This gives $H^{4+j}$ and proves smoothness by induction.

At first order in $t$, $f'_0=-L(\dot h_0)$, whose moments vanish by integration by parts since $\dot h_0$ is compactly supported. Consequently $z(f_t)=O(t^2)$. Direct ADM flux for the harmonic end in (6) gives

$$
m(t)=2a(t)=O(t^2).
\tag{9}
$$

### 4.3 Admissibility and the separation scale

Both constructions have $g_t-\delta=O(t)$ in $C^1$ on fixed compact sets and $|x||\partial g_t|=O(t)$ throughout the end in the original coordinates. Thus $\nabla^2_{g_t}|x|^2=2\delta+O(t)$ everywhere. Its trace on any immersed minimal surface would be the surface Laplacian of $|x|^2$, strictly positive, impossible on a closed surface. This checks a stronger exclusion than required, even on the filled space. Completeness follows from uniform comparison. The exteriors are the ordinary smooth complements of embedded balls. The pullback equality on the whole ball and smoothness across the seam give precisely $\gamma$ and $H$ for every $t$.

For any fixed smooth compact ball the intrinsic boundary distance is at most a constant times the ball distance between boundary points. This follows in boundary charts locally and by compactness for distant pairs. Hence

$$
d_N(p,q)\le d_E(p,q)\le C_b d_N(p,q),\qquad p,q\in\Sigma ,
\tag{10}
$$

for any filling here. Replace each open interval of a rectifiable path inside the ball by a boundary path with the stated length control. For countably many such intervals continuity at accumulation points follows from the summable lengths.

Compactness of the double pairs and (1) give $|P_t(p)-P_t(q)|\asymp t$. Uniform comparison and (10) give the distance assertion of (2). Equations (5)–(9) and §2 already prove zero infimum and nonattainment. For the scalar-flat family, (3) holds with $\Lambda=2$ for small $t$, so (4) below gives $m(t)\ge c t^2$. The smooth parameter dependence in (9) then gives the positive quadratic coefficient in (2).

## 5. A quantitative inverse estimate for maps of degree one

All norms and balls in this section are Euclidean. Let $\mathcal K_{a,b}$ consist of positive-determinant matrices with all singular values in $[a,b]$, $0<a\le b$. Suppose $u\colon \mathbb R^3\to\mathbb R^3$ is locally $W^{1,6}$, with $Du-I\in L^6$, and put $\eta=\|\operatorname{dist}(Du,\mathcal K_{a,b})\|_6<\infty$. Use its continuous representative. Then

$$
|x-y|\le C\left(\frac{b^3}{a^4}|u(x)-u(y)|+\frac{b^5}{a^7}\eta^2\right).
\tag{11}
$$

**Proof.** First take smooth $u$. Morrey's inequality for $u-\mathrm{id}$ gives $u(x)=x+O(1+|x|^{1/2})$ at infinity, so the map is proper of degree one by straight-line homotopy. On a ball, bounding $|Du|$ by $\sqrt3 b+e$ for $e=\operatorname{dist}(Du,\mathcal K_{a,b})$ and using scaled Morrey gives

$$
|u(z)-u(x)|\le C(b|z-x|+\eta |z-x|^{1/2}).
\tag{12}
$$

Let $J=\det Du$. On the bad set $Q=\{e>a/2\}$ we have $|Q|\le C\eta^6/a^6$.

Let $J_-=\max(-J,0)$ and $P=\operatorname{cof} Du$. With singular values $\lambda_1\ge\lambda_2\ge\lambda_3$ we have $|P|\le C\lambda_1\lambda_2$. On the good set $J\ge(a/2)^3$ and $|P|\le C J/a$. On $Q$ we use $\lambda_i\le b+e$ and $e>a/2$, so

$$
\int_Q |J|\le C b^3\eta^6/a^6,\qquad
\int_Q |P|\le C b^2\eta^6/a^6 .
\tag{13}
$$

In particular $u_\#(J_-\,dx)$ has mass at most the first bound. Here the subscript $\#$ denotes pushforward of measures.

For a smooth compactly supported $0\le f\le1$, write $\rho_f\,dy=u_\#(fJ\,dx)$. At regular values this is the signed sum of $f$ over the preimages. This follows by change of variables off the critical set, which contributes zero because of $J$. By Sard's theorem the regular values have full measure. Similarly let $\rho_-$ be the density for $J_-$. For disjointly supported $f,g$,

$$
\min(\rho_f,\rho_g)\le \rho_- \quad\text{a.e.}
\tag{14}
$$

Indeed if there are $n$ negative preimages, there are $n+1$ positive ones. For $n=0$ at most one support contributes. For $n\ge1$ the smaller positive count is at most $n$.

For any target ball $B_s$ we have a bound for the total variation of the distributional derivative

$$
|D\rho_f|(B_s)
\le C\operatorname{Lip}(f)\left(s^3/a+b^3\eta^6/a^7\right).
\tag{15}
$$

In fact the row divergence of $P$ is zero by cancellation of mixed derivatives. For a test vector field $X$ supported in the ball, integrate $\operatorname{div}(P^T X(u))=J(\operatorname{div}X)(u)$ against $f$. This bounds the variation by $\operatorname{Lip}(f)\int_{u^{-1}(B_s)} |P|$. Apply (13) on $Q$, and on its complement use the good cofactor bound and $u_\#(J_+\,dx)=(1+\rho_-)\,dy$.

Let $D_0=|x-y|>0$ and take disjoint cutoffs $f,g$ equal to one on balls of radius $D_0/8$ around $x,y$ respectively, supported in balls of radius $D_0/3$ and with Lipschitz constants $\le C/D_0$. Suppose $|u(x)-u(y)|\le s/4$, where

$$
s=c_0 a^4 b^{-3} D_0 .
$$

Use the target ball $B_s$ centered at $u(x)$. Suppose also

$$
b^3\eta^6/a^6\le c_1(a/b)^3 s^3 .
\tag{16}
$$

Here $c_0,c_1$ are sufficiently small absolute constants. By (12) the balls of radius $c_2s/b$ at both points map inside $B_s$ for a fixed small $c_2$. Indeed (16) implies $\eta^2\le c_1^{1/3}a^3s/b^2\le c_1^{1/3}bs$. These source balls are in the plateaus. Deleting $Q$ costs at most $C\eta^6/a^6$ in volume, which is a small fraction of $(c_2s/b)^3$ by (16). Integrate the good lower bound for $J$ on each remaining source ball and subtract the total negative contribution in (13). Each of the averages of $\rho_f,\rho_g$ on $B_s$ is at least $c_3(a/b)^3$ for $c_1$ small enough.

The mean absolute deviations from these averages are each at most $Cs/(aD_0)$ by (15), (16) and the $L^1$ Poincaré inequality for functions of bounded variation on balls. This inequality also follows by mollifying on smaller concentric balls and passing to the limit. With $c_0$ small the average of the minimum is therefore at least $(c_3/2)(a/b)^3$, contradicting (14), (13) and (16) for sufficiently small $c_1$. Thus either the target separation exceeds $s/4$ or (16) fails. In the latter case $D_0\le C b^5 a^{-7}\eta^2$.

This proves (11) for smooth maps. For nonsmooth $u$ convolve with smooth compactly supported approximate identities. The derivatives minus $I$ converge globally in $L^6$, so the distance norms converge, and the maps converge locally uniformly. This proves the same estimate in general.

## 6. From ADM mass to sheet distance

Work in the global coordinates of (3). Constants denoted $C$ are absolute and $C_b$ can also depend on the fixed ball. By [Lee–LeFloch, Corollary 4.3 and the proof of Theorem 1.1](https://arxiv.org/pdf/1408.4431), there is a Witten spinor $\psi$ with unit constant asymptotic spinor and

$$
\int_N|\nabla^g\psi|^2\,dV_g\le 4\pi m .
\tag{17}
$$

The hypotheses were checked in §2. In the spin frame lifted from the orthonormalized coordinate frame $g^{-1/2}$ the difference from the limiting constant is in $L^6(dx)$ by the weighted $W^{1,2}_{-1/2}$ assertion and the Euclidean Sobolev inequality (cut off on expanding annuli, using the weighted $L^2$ term). Choose that constant as the unit quaternion $1$.

We give the construction of three real one-forms explicitly. Identify the three-dimensional spin group with unit quaternions, acting on spinors by left multiplication and on the imaginary quaternions by conjugation. Project $\psi$ radially onto the closed unit ball, calling the result $\xi$. Projection is equivariant and nonexpanding, so $|\nabla^g\xi|\le|\nabla^g\psi|$ a.e., by differentiating in a parallel frame or by the weak chain rule. In any oriented spin frame write $v_{\rm fr}$ for the imaginary quaternion of components of a tangent vector $v$ and set

$$
\alpha(v)=\overline{\xi}\,v_{\rm fr}\,\xi\in\mathbb R^3.
$$

Changing the spin frame leaves this expression invariant. Pointwise $\alpha$ is $|\xi|^2$ times an oriented isometric coframe (zero when $\xi=0$), and $|\nabla^g\alpha|\le C|\nabla^g\xi|$. Antisymmetrizing gives $|d\alpha|_g\le C|\nabla^g\xi|$ since the connection is torsion free. These identities hold weakly across the seam since the metric is Lipschitz and the spinor is locally $W^{1,2}$.

For a one-form or two-form $\omega$ in dimension three,

$$
\|\omega\|_{L^2(dx,\delta)}\le\Lambda^{3/2}\|\omega\|_{L^2(dV_g,g)} .
$$

Indeed if the metric lengths on orthogonal axes are $\ell_i\in[\Lambda^{-1},\Lambda]$, the factor for components indexed by $I$ is $\prod_{i\in I}\ell_i/\sqrt{\ell_1\ell_2\ell_3}\le\Lambda^{3/2}$. Applying this to $d\alpha$ and $d|\xi|$, then using the Euclidean Sobolev inequality for $1-|\xi|$, gives

$$
\|d\alpha\|_{2,dx}+\|1-|\xi|\|_{6,dx}\le C\Lambda^{3/2}\sqrt m .
\tag{18}
$$

Here $1-|\xi|\in L^6$ by the asymptotic statement. Also $\alpha-I\in L^6(dx)$ since $g-\delta$ is $O(r^{-\tau})$ and the spinor projection is bounded.

For each row put $\beta=d^*(-\Delta)^{-1}d\alpha$ in Euclidean coordinates, with $-\Delta$ the nonnegative componentwise Laplacian. Plancherel and the homogeneous Sobolev inequality give $\|\beta\|_{6,dx}\le C\|d\alpha\|_{2,dx}$, using the unique $L^6$ representative. The Fourier identity $d\beta=d\alpha$ follows from closedness of $d\alpha$ and $dd^*+d^*d=-\Delta$ (the identity holds in $L^2$). Hence there is $u\in W^{1,6}_{\rm loc}$ with

$$
Du=\alpha-\beta,\quad Du-I\in L^6(dx),\quad
\|\operatorname{dist}(Du,\mathcal K_{\Lambda^{-1},\Lambda})\|_{6,dx}
\le C\Lambda^{5/2}\sqrt m .
\tag{19}
$$

Existence of potentials follows, for example, by smoothing closed forms on balls and fixing the additive constants. The last bound uses (18) and the fact that replacing $|\xi|^2$ by one costs at most $C\Lambda(1-|\xi|)$ in matrix norm.

On the abstract ball use the global parallel frame from $F$, adjusted by a fixed reflection if needed for orientation. It lifts to a spin frame since the ball is simply connected. In this frame the ordinary derivative of $\xi$ has $L^2(b)$ norm $\le C\sqrt m$. The Sobolev–Poincaré inequality gives $\|\xi-\xi_B\|_{6,b}\le C_b\sqrt m$ with $\xi_B$ its mean. The quaternion formula is Lipschitz on the closed unit ball, so $\alpha$ on this ball differs from $M\,dF$ by at most $C_b\sqrt m$ in $L^6(b)$ for a constant matrix $M$ obtained from $\xi_B$. We do not need $M$ invertible. Also

$$
\|\beta\|_{6,b}\le\Lambda^{3/2}\|\beta\|_{6,dx}\le C\Lambda^3\sqrt m .
$$

The first inequality uses $\Lambda$ for covectors and $\Lambda^{1/2}$ for the sixth root of the volume factor. Apply Morrey's inequality up to the boundary of the fixed ball to $u|_B-MF$. For a coincident pair,

$$
|u(p)-u(q)|\le C_b\Lambda^3\sqrt m .
\tag{20}
$$

We identify points with their global coordinates in these estimates.

Insert (19)–(20) into (11), and use the straight segment in global coordinates to bound $d_N$. This gives

$$
d_N(p,q)\le C_b\big(\Lambda^{11}\sqrt m+\Lambda^{18}m\big).
$$

If $m\le\Lambda^{-14}$ the first term dominates. Otherwise the intrinsic diameter of the fixed ball already bounds $d_N$ by $C_b\Lambda^{11}\sqrt m$. This proves (4), and (10) proves its boundary version. In particular the lower estimate used in §4.3 holds for the exact scalar-flat family.
