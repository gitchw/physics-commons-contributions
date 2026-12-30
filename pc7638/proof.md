# A first-order neighborhood for boundary rigidity

## 1. Result and normalization

Fix a smooth compact simple Riemannian manifold $(M,g)$ of dimension $n\ge3$. Simplicity includes strict boundary convexity, nontrapping and smooth unique geodesics without conjugate points. Use the intrinsic distance restricted to boundary pairs. Write

$$
 I f(z)=\int_0^{\tau_g(z)} f_{\gamma_z(t)}(\dot\gamma_z(t),\dot\gamma_z(t))\,dt
$$

for the geodesic transform of symmetric covariant two-tensors. Here $z$ ranges over inward unit vectors based at the boundary, $\gamma_z$ is the unit speed geodesic, and $\tau_g$ is its first exit time. Use the incoming flux measure for a metric $m$,

$$
 d\mu_m(z)=|\langle v,\nu_m\rangle_m|\,dS_{m,x}(v)\,dA_m(x),\qquad z=(x,v),
$$

with unnormalized sphere area and outward unit normal. All tensor norms and orthogonal projections use $g$ unless indicated otherwise. Set $d^s a=\mathrm{sym}\nabla a$ with the factor $1/2$, $\delta=(d^s)^*$, and write $f^s$ for the orthogonal projection off $d^s H^1_0(T^*M)$. We assume **s-injectivity at $g$** throughout the theorem, meaning $I f=0$ on $L^2$ implies $f^s=0$.

Write $C_*^j=B^j_{\infty,\infty}$ for inhomogeneous Hölder–Zygmund spaces in smooth charts, using restriction norms at the boundary. In particular on Euclidean space the order-one norm is equivalent to

$$
 \|u\|_\infty+\sup_{x,\,0<|v|\le 1}
 \frac{|u(x+v)+u(x-v)-2u(x)|}{|v|}.
$$

For simple $m$, let $e_m(z)$ be the ordered pair of endpoints of its chord. With $\Delta=d_h-d_g$ on the boundary, set

$$
 D_m^\pm=\int (\pm\Delta(e_m(z)))_+\,d\mu_m(z),\qquad
 c_n=|S^{n-1}|/n,\qquad V_m=\operatorname{Vol}_m(M).
$$

**Theorem.** There exist $\varepsilon,C>0$ depending on the fixed reference and norm choices such that for every smooth Riemannian metric $h$ with $A=\|h-g\|_{C_*^1(M)}<\varepsilon$, there is a smooth diffeomorphism $F:M\to M$, pointwise the identity on $\partial M$, for which

$$
 \|F^*h-g\|_2^2
 \le C A\,\big[2c_n(V_h-V_g)+4D_g^-\big]. \tag{1}
$$

The bracket is nonnegative. If $h$ is simple one also has, with a possibly larger constant,

$$
 \|F^*h-g\|_2^2\le C A\,(D_g^-+D_h^+)
                 \le C' A\,\|\Delta\|_\infty. \tag{2}
$$

If $d_h=d_g$, then $F^*h=g$ **without any simplicity assumption on $h$**. If $d_h\ge d_g$, one has $V_h\ge V_g$, with equality only for a boundary-fixing isometry. No uniform higher derivative bound on $h$ is required. The assertion includes small $C^1$ perturbations.

The theorem is local in the space of metrics, global on $M$. It does not assert s-injectivity for every simple metric, give a uniform radius as $g$ varies, or resolve Michel's conjecture for distant competitors.

## 2. The estimate for a linear transform

The key inequality, with no boundary condition on the tensor, is the following. For each $\eta>0$,

$$
 \boxed{\ \|f^s\|_2^2\le C_\eta\|f\|_{C_*^1(M)}\|If\|_{L^1(d\mu_g)}
                    +\eta\|f\|_2^2.\ } \tag{3}
$$

In particular the last term can be absorbed for solenoidal tensors or for tensors with $\|f^s\|_2\ge\frac12\|f\|_2$. Sections 7–8 test the order-one norm in the linear and nonlinear estimates.

Take nested simple extensions $M\Subset M_1\Subset M_2$ with smooth metrics extending $g$, and a smooth cutoff $\chi$ supported inside $M_2$, equal to one near $M_1$. Denote zero extension by $E_0$ and set

$$
 U=\chi I_{M_2}^*I_{M_2}E_0 f.
$$

We also use cutoffs equal to one near $M$ on the input side when treating this as an interior pseudodifferential operator. The linear facts needed are

$$
 \|f^s\|_2\le C\|U\|_{H^1},\qquad
 \|U\|_{H^1}\le C\|f\|_2,\qquad
 \|U\|_1\le C\|If\|_{L^1(d\mu_g)}. \tag{4}
$$

The first is Stefanov's Theorem 1(a), [arXiv:0803.3958](https://arxiv.org/pdf/0803.3958v1#page=3), on $M_1$. Backprojection there is unchanged by the larger extension. The localized normal operator has order $-1$, giving the second inequality and the mapping $C_*^1\to C_*^2$ on interior-supported inputs (see [Paternain–Zhou, §4](https://arxiv.org/pdf/1511.04547v2#page=14) for the operator and [Johnsen, (1.10)](https://arxiv.org/pdf/1704.08555v1#page=5) for the function spaces). There is **no** Zygmund bound assumed for $E_0 f$.

For the third inequality, a chord of the extension intersects $M$ in at most one interval. Indeed the geodesic between any two of its points in $M$ is already given by the geodesic in $M$, by uniqueness in the extension. Thus on chords hitting the interior the extended integral is the original integral starting at first entry. Geodesic transport between the incoming sections preserves flux by Liouville invariance. Tangencies are null. The adjoint integrates over unit directions at each point with a tensor factor of norm one, so Santaló's formula bounds its $L^1$ norm by the maximum chord length in $M_2$ times the incoming $L^1$ norm. This proves (4).

We next prove two approximation estimates. Constants without subscripts in their proofs are independent of the large parameter $L$ below.

### 2.1. Separating the jump at the boundary

Let $B=\|f\|_{C_*^1(M)}$. For each sufficiently large dyadic integer $L$ we can write

$$
 E_0 f=a+b,\qquad
 \|a\|_{C_*^1}\le C_L B,\qquad
 \|b\|_2^2\le (C/L)\|f\|_2^2. \tag{5}
$$

Both terms are supported in $\overline M$. No trace of $f$ is required to vanish.

Localize by a fixed finite smooth partition and flatten the boundary. The interior pieces go directly into $a$. It suffices to treat one compactly localized array on $t>0$ in coordinates $(y,t)\in\mathbb R^{n-1}\times\mathbb R$, extended by zero away from the chart within the half-space. Work with a full-space extension of order-one norm at most $C B$ for approximation purposes only. On every ball of radius $r\le1$, the array on the positive side can be approximated by an affine function with uniform error $C B r$. To see this, split the extension at frequency $r^{-1}$ using a smooth dyadic partition. The sum of the high frequency suprema is $O(B r)$ and the second derivatives of the low sum are $O(B/r)$ by the frequency bounds $\|\Delta_j f\|_\infty\le C B 2^{-j}$. Take its first Taylor polynomial. For $r\ge1$ the zero polynomial suffices.

Divide the half-space into boxes $Q$ with $d\le t\le2d$ and tangential side $d$ on a grid, for dyadic $d$. Choose smooth nonnegative partition functions $\theta_Q$ supported in fixed slightly enlarged boxes $Q^*$, still at height comparable to $d$, with bounded overlap and derivatives through order two bounded by $C_j d^{-j}$. These follow by rescaling bumps and dividing by their sum. Call $Q$ bad if

$$
 \sup_{Q^*}|f|> K L B d
$$

for a fixed sufficiently large $K$. Put $b=\sum_{\rm bad}\theta_Q f$ and $a=\sum_{\rm good}\theta_Q f$ on the positive side, both zero on the other side.

For each bad box use a deeper box $R_Q$ with the same tangential center, tangential side $Ld$ and heights $[Ld,2Ld]$. An affine polynomial $P$ approximates $f$ on both boxes with error at most $C L B d$. Under dilation by $Ld$ and tangential translation the deeper box is fixed and the smaller box lies in a fixed bounded region. Equivalence of norms on affine polynomials gives

$$
 \sup_{Q^*}|P|\le C\left(\frac{1}{|R_Q|}\int_{R_Q}|P|^2\right)^{1/2}.
$$

Taking $K$ larger than twice the total approximation constant after this comparison, the error is absorbed into $\sup_{Q^*}|f|$ for a bad box. Consequently

$$
 \int_{Q^*}|f|^2\le C L^{-n}\int_{R_Q}|f|^2.
$$

At fixed $d$ the deeper boxes have overlap at most $C L^{n-1}$, and their vertical ranges have bounded overlap as $d$ varies. This proves the estimate for $b$ by summation.

For clarity, verify the regularity of $a$. It satisfies $|a(y,t)|\le C K L B t$ for $t>0$. Thus second differences of step length $r$ at heights at most a fixed multiple of $r$, including differences across the boundary, are bounded by $C K L B r$. At larger heights any contributing box has $d$ comparable to that height. Take the multiple large enough that the three points and the segment lie in a modest enlargement of the contributing box. On such an enlargement of a good box, affine approximation on scale $d$ and the bound on $Q^*$ give $\sup|f|\le C K L B d$ by affine norm equivalence. Approximate again at scale $r$. The affine approximant on the step ball has sup norm at most $C K L B d$ and slope at most $C K L B d/r$. Multiplying it by $\theta_Q$ gives second difference at most

$$
 C K L B r^2(d^{-1}+r^{-1})\le C' K L B r.
$$

The approximation error contributes $O(B r)$. Only boundedly many boxes meet the three points. The sup norm is controlled by bounded overlap. Summing the localized arrays in smooth frames proves (5), with the finite chart constants absorbed.

### 2.2. Interpolation allowing an $H^1$ error

For compactly supported $U=v+w$ in a fixed collection of interior charts, with $v\in C_*^2$ and $w\in H^1$, we claim

$$
 \|U\|_{H^1}^2\le C\|v\|_{C_*^2}\|U\|_1+C\|w\|_{H^1}^2. \tag{6}
$$

The first factor on the right may be large. Crucially the coefficient of the error is independent of that factor.

By a fixed partition it suffices to prove the claim on Euclidean space with fixed compact supports. Put $H=\|v\|_{C_*^2}$ and let $\mathcal M$ denote the centered Hardy–Littlewood maximal operator. For $0<r\le1$ at $x$, approximate $v$ on the ball $B_r(x)$ by a quadratic polynomial $P$ with errors $C H r^2$ in value and $C H r$ in first derivative. The dyadic proof above applies with block sizes $H 2^{-2j}$, third derivatives of the low sum bounded by $C H/r$, and second-order Taylor expansion.

Let $\bar w$ be the average over this ball. The size of the derivative at $x$ of the polynomial $P+\bar w$ is controlled by $C/r$ times its normalized $L^{1/2}$ quasi-norm on the ball. This follows by scaling and compactness of the coefficient unit sphere. The inequality $|p+q|^{1/2}\le |p|^{1/2}+|q|^{1/2}$ and the $L^1$ Poincaré inequality therefore give

$$
 |\nabla v(x)|\le C\left(Hr+\frac{Z(x)}r+\mathcal M(|\nabla w|)(x)\right),
 \qquad Z=(\mathcal M(|U|^{1/2}))^2.
$$

Indeed the normalized $L^{1/2}$ size of $w-\bar w$ is at most its mean absolute value. Choose $r=\sqrt{Z/H}$ when $0<Z\le H$, use $\|\nabla v\|_\infty\le C H$ when $Z>H$, and pass to the limit or use $v=0$ in the zero cases. Squaring and integrating yields

$$
 \|\nabla v\|_2^2
 \le C H\|U\|_1+C\|\nabla w\|_2^2
$$

by $L^2$ boundedness of $\mathcal M$ applied separately to $|U|^{1/2}$ and $|\nabla w|$. Poincaré on a larger fixed box controls the compactly supported $v$ itself. The triangle inequality, then localization (including the derivatives of cutoffs on $w$), proves (6).

### 2.3. Combination

Apply the localized normal operator to (5), obtaining $U=v+w$ from $a,b$ respectively. Then $\|v\|_{C_*^2}\le C_L B$ and $\|w\|_{H^1}^2\le C L^{-1}\|f\|_2^2$. By (4) and (6),

$$
 \|f^s\|_2^2\le C_L B\|If\|_1+C L^{-1}\|f\|_2^2.
$$

Choose $L$ before fixing the small metric neighborhood. This proves (3). The use of $U$ itself in the $L^1$ term of (6) avoids any need to control the sign or the ray integrals of the separate pieces.

## 3. Choosing coordinates with only first-order smallness

A simple manifold has smooth ball coordinates, for example by the exponential map at an interior point with smooth positive radial exit function. In these coordinates one can change the radial variable smoothly, keeping it linear near the center, to give a round ball. We use a single such chart and extend $g$ smoothly past its boundary.

We first construct a boundary-fixing map $\Phi$ for which

$$
 \delta_g k=0,\qquad k=h-\Phi^*g,\qquad
 \|\Phi-\mathrm{id}\|_{C_*^2}+\|k\|_{C_*^1}\le C A. \tag{7}
$$

Here only the fixed smooth metric is composed with an unknown map. Put $\Phi(x)=x+u(x)$ with $u=0$ at the boundary. The map
$u\mapsto\Phi^*g-g$ from this closed subspace of $C_*^2$ to $C_*^1$ is continuously differentiable near zero, with derivative $2d^s(u^\flat)$ at zero. Indeed $C_*^1$ is a Banach algebra and smooth pointwise functions act smoothly on it on bounded ranges. These facts follow from the second-difference product and Taylor formulas, since first differences are bounded by $C\|f\|_{C_*^1}r\log(e/r)$ for $r\le1$ (sum the dyadic derivative bounds through frequency $r^{-1}$ and then the tail). The same estimates on smooth derivatives and the integral Taylor remainder give the claimed differentiability. The pullback uses only $u,Du$ and smooth coefficients.

For precision, the linear Dirichlet map

$$
 u\longmapsto 2\delta_g d^s(u^\flat),\qquad
 \{u\in C_*^2:u|_{\partial M}=0\}\longrightarrow B^0_{\infty,\infty}(M)
$$

is an isomorphism. Here is how to apply the boundary theory at the integer exponent. After identifying vectors and covectors, the principal quadratic form at $\xi$ is $|\xi|^2|a|^2+|\xi\cdot a|^2$ in orthonormal coordinates. Dirichlet data are complementing by the energy identity on decaying solutions of the frozen half-space system (Fourier transform tangentially, with zero boundary value). The $H^2$ Dirichlet problem has zero kernel by the energy identity and the absence of boundary-vanishing Killing fields. In fact for such a field its covariant derivative is skew, kills tangent vectors on the boundary and hence is zero there. The field vanishes along geodesics by the Jacobi equation. The self-adjoint coercive Dirichlet problem is onto $L^2$ with zero trace by elliptic regularity. Equivalently the full operator including the trace is invertible from $H^2$ onto $L^2\times H^{3/2}(\partial M)$ by a trace lift. Coercivity on $H^1_0$ follows from the elliptic Gårding inequality, compactness and this kernel argument.

Use [Johnsen, Theorems 1.1 and 1.3, §5](https://arxiv.org/pdf/1704.08555v1), with interior order two, Dirichlet trace of order zero and class one, $s=2$, $p=q=\infty$. Equivalently apply the invertible tangential operator $1-\Delta_{\partial M}$ (nonpositive Laplacian) to the trace to put both rows at order two. The class condition $s>1+\max(1/p-1,n/p-n)$ holds at both $(2,2)$ and $(\infty,\infty)$ for $(p,q)$. The kernel and index are independent of the parameters. This gives precisely the isomorphism above at zero trace. Differentiation of restriction spaces gives $\delta_g:C_*^1\to B^0_{\infty,\infty}$ boundedly. Thus the Banach inverse function theorem applied to $\delta_g(\Phi^*g-g)$ with right side $\delta_g(h-g)$ gives (7).

Small $C_*^2$ norm implies small $C^{1,\beta}$ norm for any fixed $0<\beta<1$. In particular $\Phi$ is a $C^1$ diffeomorphism of the ball onto itself by the Lipschitz bound on $u$ and the fixed boundary (or degree). Write $F_0=\Phi^{-1}$ and

$$
 f=F_0^*h-g=F_0^*k.
$$

Then $\|f\|_{C_*^1}\le C A$ and $\|f\|_2$ is comparable to $\|k\|_2$. For the first assertion, composition of a $C_*^1$ function with a uniformly $C^{1,\beta}$ map preserves the order-one bound. Replace the two arguments at opposite increments by their first Taylor approximations about the center. The errors cost $O(r^{1+\beta}\log(e/r))$ by the modulus above, while the linearized increments are opposite. Use local extensions on both sides of the boundary, with the inverse extended in $C^{1,\beta}$. Now $DF_0=(D\Phi\circ F_0)^{-1}$ gives the required $C_*^1$ estimate for the matrix factors by smooth matrix inversion and multiplication.

We need only the following consequence of (7),

$$
 \|f-f^s\|_2\le C A\|f\|_2. \tag{8}
$$

For a smooth test covector $a$ vanishing at the boundary form $b_i(x)=a_i(\Phi(x))$ in the fixed chart. This is composition of **components**, with no Jacobian factor. By (7), $\langle k,d^s b\rangle_{L^2(g)}=0$. In $\langle f,d^s a\rangle$ change variables to $y=\Phi(x)$. Each tensor multiplier, metric coefficient, Christoffel symbol and volume factor differs from its identity-map counterpart by $O(A)$ uniformly. In comparing the first derivatives of the test components one uses
$\partial_j b_i=(\partial_\ell a_i)\circ\Phi\,\partial_j\Phi^\ell$.
Consequently the difference of the pairings is bounded by

$$
 C A\int_M |k(x)|\,(|Da|+|a|)(\Phi(x))\,dx
 \le C' A\|f\|_2\|a\|_{H^1}
 \le C'' A\|f\|_2\|d^s a\|_2.
$$

The last inequality is the coercivity just used. Density and orthogonal projection prove (8). In particular no estimate on $D^2\Phi$ in $L^\infty$ is needed. Taking $\eta=1/8$ in (3) and decreasing $\varepsilon$ so that $\|f^s\|_2\ge\|f\|_2/2$ gives

$$
 E:=\|f\|_2^2\le C A\|I f\|_1. \tag{9}
$$

## 4. From integrated data to rigidity

The comparison between chord lengths and volume follows the argument used in [Lefeuvre, Lemmas 2.1–2.2 and §3](https://arxiv.org/pdf/1804.02143v2). We keep track of one-sided data errors. Each $g$-chord, mapped by $F_0$, is an admissible curve for $h$. Concavity of the square root gives

$$
 2\Delta(e_g(z))\le I f(z).
$$

No minimizing property of the mapped chord is needed. Santaló's formula and the second moment of the unit sphere give

$$
 \int I f\,d\mu_g=c_n\int_M\operatorname{tr}_g f\,dV_g
               =2c_n(V_h-V_g)+O(E).
$$

Indeed $\sqrt{\det(1+g^{-1}f)}=1+\tfrac12\operatorname{tr}_g f+O(|f|_g^2)$ uniformly for the small perturbations in question. Since $|q|=q+2(-q)_+$ and $(-If)_+\le2(-\Delta\circ e_g)_+$, we obtain

$$
 \|If\|_1\le 2c_n(V_h-V_g)+4D_g^-+C E. \tag{10}
$$

Combining (9) and (10) and choosing $C_{9} C_{10} A\le1/2$ for the error coefficient gives (1) for $F_0$. If $A=0$ all the claims are immediate. Otherwise the bracket must be nonnegative.

When $h$ is simple, compare its minimizing chords to their images under $\Phi$ in $g$. Use the tensor $\Phi^*g-h=-k$ along these chords. Its squared $L^2(h)$ norm is bounded by $C E$. The same integration, now of $I_h(-k)\ge -2\Delta\circ e_h$, gives

$$
 2c_n(V_h-V_g)\le 2D_h^+ + C E.
$$

Substitute into (10) before absorption in (9), decreasing $\varepsilon$ once more. This gives (2) for $F_0$, since the total flux measures equal a dimensional constant times the respective boundary areas, uniformly bounded by $C^0$ comparability. No estimate for the inverse transform of $h$ is involved.

### 4.1. Equal distances and arbitrary smooth competitors

For completeness, here is a volume argument that uses no a priori simplicity of the competitor. This point is also discussed by [Burago–Ivanov, introduction](https://annals.math.princeton.edu/wp-content/uploads/annals-v171-n2-p10-p.pdf).

Suppose $d_h=d_g$. The induced boundary metrics agree by the first-order asymptotic along each smooth boundary curve (sandwich the distance between the ambient distance in a local extension and the boundary arc length). For distinct endpoints any minimizing $h$-path has no intermediate boundary contact. Such contact would give equality in a triangle inequality for three distinct boundary points in $g$, impossible by uniqueness and strict convexity. The path exists by compactness and is therefore an interior unit speed geodesic except at its endpoints. Its one-sided velocities extend to them by the smooth geodesic equation.

First variation with a variation tangent to the boundary at the endpoints gives the initial tangential covector as $-d_x d_g(x,y)$ and the terminal one as $d_y d_g(x,y)$. Indeed flows of vector fields tangent to the boundary provide admissible two-sided variations of the curve, and its length touches the smooth endpoint distance from above. These covectors have norm strictly below one, so both ends are transverse. Identify incoming unit hemispheres for the two metrics by the tangential covector. For each strictly inward direction the $g$-chord supplies an endpoint $y$ and the minimizing $h$-path to $y$ has the specified initial data under this identification. Hence **every** inward $h$-ray is minimizing to its first exit, with exactly the corresponding $g$ travel time, bounded by the $g$ diameter.

These rays cover the unit bundle over the interior for $h$. Their open segments give an open set by flow transversality. For a convergent sequence with limit based in the interior, take a subsequence of initial data in the closed incoming bundle and a subsequence of the bounded elapsed times. A glancing limit is impossible since the corresponding $g$ travel times tend to zero by strict convexity. For a transverse limit the times of first exit converge by the same identification with $g$. The limiting elapsed time is strictly between zero and the exit time because the limiting base point is interior. Smooth dependence of the flow in an extension gives relative closedness. Connectedness proves coverage.

In tangential covector coordinates the flux measures coincide, since orthogonal projection of a hemisphere onto its tangent unit disk has Jacobian equal to the absolute normal component and the boundary metrics agree. Integration in flow coordinates gives

$$
 |S^{n-1}| V_h=\int \tau_h\,d\mu_h=\int\tau_g\,d\mu_g=|S^{n-1}| V_g .
$$

Here flow coordinates are one-to-one by taking the first backward hit. This proves the needed equality even without invoking a separate theorem on detection of simplicity. In (1) both terms of the bracket now vanish.

### 4.2. Smooth maps in the conclusion

The construction so far gives $F_0$ of class $C^1$ up to the boundary. When $E=0$, the continuous tensors agree everywhere and the resulting $C^1$ isometry is smooth. In the interior use geodesic normal coordinates. Near the boundary the map sends inward unit normals to inward unit normals and takes their short geodesics to the corresponding geodesics, by preservation of length and the interior geodesic equation. Smooth boundary normal coordinates then prove smoothness up to the boundary.

When $E>0$, approximate $F_0$ in $C^1$ by smooth maps equal to the identity on the boundary. In ball coordinates, smooth its displacement in an extension, then subtract the smoothed boundary trace extended constantly in the normal direction with a fixed collar cutoff. The correction tends to zero in $C^1$. Smallness of the derivative of the displacement keeps the maps diffeomorphic. For fixed smooth $h$ choose the approximation so that the new squared error is at most $2E$. This only changes the constants in (1) and (2) by a uniform factor. This finishes the theorem.

## 5. What the neighborhood includes

The estimates apply without a convex foliation. Here are two ways to check the scope.

**References outside the foliation hypothesis.** Taking the simple examples of [Amar, Theorem 1.1, Proposition 2.1 and the paragraph following its proof](https://arxiv.org/pdf/2611.39351v1#page=3) as input gives such references in each $n\ge3$. In that construction a fixed interior domain has at each boundary point at least one strictly negative direction of its outward second fundamental form. This strict inequality persists under small $C^1$ perturbations by compactness and still obstructs the foliation by the first-contact argument of that proposition. Simplicity persists under sufficiently small $C^2$ perturbations. By [Stefanov–Uhlmann, Theorem 2](https://arxiv.org/pdf/math/0408075v1#page=3) we may perturb in sufficiently high finite $C^k$ to an s-injective metric and then smooth inside the open set. Thus there are smooth s-injective references retaining the obstruction. This application relies on the cited construction, independently of the proof of (1)–(3). It makes no claim of s-injectivity for the unperturbed examples.

**Competitors with unbounded curvature.** Even the $C^1$ part of the theorem permits simple competitors leaving every bounded $C^2$ set modulo changes of coordinates with uniformly comparable metrics. Fix an interior coordinate ball centered at zero, with coordinates normal at zero, and a nonnegative smooth cutoff $\chi_0$ supported in the ball and equal to one near zero. Choose any fixed smooth symmetric tensor $p$ supported in the interior and set, for $s>0$ small,

$$
 g_s=g+s p,\qquad u_s=s\chi_0\sqrt{x_1^2+s^4},\qquad h_s=e^{2u_s}g_s .
$$

The functions are extended by zero away from the chart. We have $\|h_s-g\|_{C^1}=O(s)$ and $\nabla^2_{g_s} u_s\ge -Cs g_s$. In fact the second derivative of $\sqrt{x_1^2+s^4}$ is $s^4(x_1^2+s^4)^{-3/2}\ge0$, and the first derivative is bounded by one. At zero the $11$ Hessian entry of $u_s$ is $1/s$. For a $g_s$-orthonormal pair $X,Y$ the conformal change gives

$$
 e^{2u_s} K_{h_s}(X\wedge Y)=K_{g_s}(X\wedge Y)
 -\nabla^2_{g_s}u_s(X,X)-\nabla^2_{g_s}u_s(Y,Y)
 +(Xu_s)^2+(Yu_s)^2-|\nabla u_s|^2_{g_s}.
$$

Thus sectional curvature diverges to $-\infty$ on a plane containing the first coordinate direction at zero. On every plane it is bounded **above** by the corresponding $g$ sectional curvature plus $O(s)$, uniformly.

Here are details that the examples remain simple. The boundary is unchanged on a collar. Unit geodesic segments have uniformly bounded lengths before exit for small $s$. Otherwise a sequence with lengths tending to infinity would limit on every fixed time interval to a forward $g$-geodesic in $M$, by uniform convergence of the geodesic vector fields to the smooth limiting one on a compact velocity range. This contradicts nontrapping and strict convexity. The same convergence holds for parallel orthonormal frames, by convergence of the connections.

If a sequence $s\downarrow0$ admitted conjugate segments, their lengths could not tend to zero by the uniform upper curvature bound and the Dirichlet Poincaré inequality for the index form. Pass to a subsequence with lengths tending to $\ell>0$ and limiting $g$-segment in $M$. Rescale the segments to $[0,1]$ and use parallel normal frames. Multiplying the index forms by segment length gives kinetic term $\int_0^1 |J'|^2$ and curvature term with the square of segment length. The sectional upper inequality for every plane, applied to all normal frame combinations, bounds the curvature matrices from above by the limiting matrix plus $o(1)$ times the identity, uniformly in time including the length factors. The limiting Dirichlet index form has strictly positive first eigenvalue since the segment has no conjugate points, including its endpoints. Hence the approximating forms are positive as well, a contradiction. This argument needs no uniform bound on the negative curvature. Finally nontrapping, strict convexity and absence of conjugate points on the ball give simplicity. For an interior base point the exponential map on vectors shorter than first exit is a proper local diffeomorphism onto the interior (exit is transverse and bounded). It is a covering and the interior is simply connected. The exit sphere maps likewise by a local diffeomorphism onto the boundary, with uniqueness also following by taking interior limits. For a boundary base point the same covering proof uses the open inward half of the radial domain, with zero length and glancing sequences escaping to the boundary. Transversality and nonsingularity give smooth dependence off the diagonal.

Thus a higher derivative bound cannot in general be recovered from the hypotheses here even on simple pairs. This family illustrates the size of the neighborhood. It is not a family of metrics with equal boundary distances.

## 6. An order-one neighborhood can also have unbounded first derivatives

To separate the norm in the theorem from $C^1$ in the chosen chart, multiply

$$
 b_m(x)=m^{-1/2}\sum_{j=1}^m 2^{-j}\sin(2^j x_1)
$$

by a fixed cutoff equal to one near an interior origin and by a fixed smooth symmetric tensor nonzero there. Add the resulting perturbation to $g$. Positivity holds for large $m$ by the sup bound. For a step of length $r$, second differences before the cutoff have size bounded by

$$
 C m^{-1/2}\sum_{j=1}^m 2^{-j}\min(1,2^{2j}r^2)
 \le C' m^{-1/2}r.
$$

Thus $A\to0$ while $\partial_1 b_m(0)=\sqrt m$. This example concerns the topology of the allowed input, with no assertion of simplicity, equal boundary data or a lower bound modulo diffeomorphisms.

## 7. A sharpness test for (3)

On the Euclidean unit ball with $n\ge3$, no estimate

$$
 \|f\|_2^2\le C\|f\|_{C^\alpha}\|I f\|_1,\qquad 0<\alpha<1,
$$

holds on all smooth compactly supported solenoidal two-tensors. Here is a direct example. Write $x=(x',x_n)$. Choose a nonzero smooth compactly supported symmetric divergence-free tensor $T$ in the tangential variables with support in $|x'|<1/4$. For instance use $T_{11}=\partial_{22}\psi$, $T_{22}=\partial_{11}\psi$, $T_{12}=T_{21}=-\partial_{12}\psi$ and all other entries zero for an appropriate bump $\psi(x')$. Take $a$ the second derivative of a nonzero smooth bump supported in $(-1,1)$, so $\int a=\int t a(t)\,dt=0$. For $0<\rho<1/4$ set

$$
 f_\rho=T(x')\,a(x_n/\rho)
$$

with no normal components. The divergence vanishes, $\|f_\rho\|_2^2=c\rho$ for $c>0$, and $\|f_\rho\|_{C^\alpha}\le C_\alpha\rho^{-\alpha}$ by the sup and gradient bounds.

Parameterize oriented lines by unit direction $v$ and orthogonal offset. Projection of the incoming hemisphere of the ball gives Lebesgue offset measure times sphere area, exactly the flux convention above. Put $q=|v_n|$. The offset volume of lines meeting the support is $O(q+\rho)$. Indeed projection of the enclosing cylinder on $v^\perp$ has bounded widths in $n-2$ horizontal directions and width $O(q+\rho)$ in the remaining direction in the plane spanned by $v$ and the vertical axis. The vertical case obeys the same bound. For $q\le\rho$ each integral is bounded, and the sphere area in this range is $O(\rho)$. For $q>\rho$ use $x_n/\rho$ as parameter. The integral is $\rho/q$ times an integral against $a(t)$ of $T$ evaluated at the horizontal crossing point plus $(\rho/v_n)t v'$, contracted with $v'$ twice. Its constant and linear Taylor terms vanish. The absolute bound is therefore $C(\rho/q)^3$. Since $q$ has bounded density for $n\ge3$,

$$
 \|I f_\rho\|_1
 \le C\left(\rho^2+\int_\rho^1(q+\rho)(\rho/q)^3\,dq\right)
 \le C'\rho^2 .
$$

The proposed lower-order right side is $O(\rho^{2-\alpha})=o(\rho)$. Adding an error $\eta\|f_\rho\|_2^2$ with fixed $\eta<1$ cannot repair the estimate. This sharpness statement concerns the linear inequality on general solenoidal tensors. It does not imply failure of nonlinear rigidity in any weaker topology or settle estimates restricted to nonnegative ray data.

## 8. Sharpness for the two integrated nonlinear estimates

The same obstruction survives the freedom to choose coordinates. Even at the Euclidean metric $g$ on the ball, each of the following proposed replacements fails for every fixed $0<\alpha<1$.

* Replace the factor $A$ in (1) by $\|h-g\|_{C^\alpha}$.
* Make that replacement in the **first** inequality of (2), with $D_g^-+D_h^+$ on the right.

In both statements we allow arbitrary smooth boundary-fixing diffeomorphisms in the conclusion, and we may restrict the tests to smooth simple metrics in any given smooth neighborhood of $g$.

Fix $\rho$ first, write $f=f_\rho$, and take $h_t=g+t f$ for $t>0$ tending to zero. These metrics are simple for sufficiently small $t$ depending on $\rho$ and agree with $g$ on a collar. For each distinct pair of boundary points the derivative of the distance at $t=0$ is $\tfrac12 If$ on the corresponding Euclidean chord. This follows by first variation since the minimizing geodesic varies smoothly locally in the endpoints and in $t$ by absence of conjugate points and simplicity. The difference quotient is uniformly bounded for fixed $f$ by metric comparison. For the moving endpoints in $D_{h_t}^+$ the same limit holds pointwise on strictly inward data by transverse exit, since the difference at $t=0$ is identically zero as a function of the endpoints. The flux measure is unchanged on the collar. Dominated convergence and the volume expansion therefore give

$$
 \begin{aligned}
 \lim_{t\downarrow0}\frac{D_g^-+D_{h_t}^+}{t}
   &=\tfrac12\|If\|_1,\\
 \lim_{t\downarrow0}\frac{2c_n(V_{h_t}-V_g)+4D_g^-}{t}
   &=\int If\,d\mu_g+2\int(-If)_+\,d\mu_g
    =\|If\|_1.
 \end{aligned}
$$

Either proposed estimate would give maps $F_t$ with $e_t=F_t^*h_t-g$ satisfying $\|e_t\|_2=O_f(t)$. We show that necessarily

$$
 \liminf_{t\downarrow0} t^{-1}\|e_t\|_2\ge\|f\|_2. \tag{11}
$$

Use Euclidean matrices $J=DF_t$ and $S=J^T J-\mathrm{Id}$. The identity
$e_t=S+t J^T f(F_t)J$ and $|J|^2=n+\operatorname{tr}S$ imply $\|S\|_2=O_f(t)$ by absorption. For any matrix with positive determinant,

$$
 \operatorname{tr} S\le 2(\det J-1)+C_n|S|^2 .
$$

Near $S=0$ expand $\sqrt{\det(\mathrm{Id}+S)}$ and elsewhere use $\det J\ge0$ and the linear bound on the trace. The maps have positive orientation by boundary degree. Their Jacobians integrate to the volume of the ball, and $\int\operatorname{tr}(J-\mathrm{Id})=0$ by the fixed boundary. Thus

$$
 \int |J-\mathrm{Id}|^2=\int\operatorname{tr}S
     \le C_n\int |S|^2=O_f(t^2).
$$

Poincaré gives $F_t\to\mathrm{id}$ in $L^2$. Pair $e_t$ with $f$. In $S$ the linear part $2\,\mathrm{sym}\,D(F_t-\mathrm{id})$ pairs to zero by solenoidality and boundary fixing. The quadratic part contributes $O_f(t^2)$. Also $J^T f(F_t)J\to f$ in $L^1$ by expanding $J=\mathrm{Id}+(J-\mathrm{Id})$, boundedness and Lipschitz continuity of the fixed $f$, and the preceding $L^2$ bounds. It follows that $\langle e_t,f\rangle/t\to\|f\|_2^2$, proving (11).

Divide either proposed estimate by $t^2$ and take the limit for fixed $\rho$. The constant in the proposed estimate is independent of $\rho$, so the resulting linear inequality contradicts Section 7 as $\rho\downarrow0$. The order of these limits matters. This argument does not address the sup-norm version of (2) or uniqueness at lower regularity.
