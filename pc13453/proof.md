# A local obstruction to rational first integrals of planar symplectic billiards

## 1. Result and conventions

Let $\Gamma$ be a smooth strictly convex closed plane curve with positive curvature, oriented counterclockwise. Write $n_x$ for its outward unit normal. The phase annulus consists of pairs $(x,y)$ with $\det(n_x,n_y)>0$. A scalar invariant $I$ satisfies $I(x,y)=I(y,z)$ when $z$ is the other endpoint on $\Gamma$ of the chord through $x$ parallel to $T_y\Gamma$.

Use the coordinate

$$
p_x(y)=n_x\cdot y,\qquad h_x=p_x(x).
$$

With Euclidean arclength $s$ and $x=\gamma(s)$ this is $-\det(\gamma'(s),y)$, the momentum from the area generating function [1, Lemma 2.7]. For fixed $x$ it decreases strictly from $h_x$ to the minimum support value as $y$ runs from $x$ to the opposite-normal point. Indeed its derivative in the arclength of $y$ is $-\det(n_x,n_y)$. Write $F_x(p_x(y))=I(x,y)$ on this interval. A **rational germ** means equality to a quotient of real polynomials in $p$ on some interval $h_x-\epsilon_x<p<h_x$. This condition is unchanged by any invertible affine change of $p$ depending on $x$. Neither extension to $h_x$ nor a uniform bound on degree or width is required.

Write $u$ for equiaffine arclength, so $\det(\gamma_u,\gamma_{uu})=1$, and define affine curvature by $\gamma_{uuu}=-\kappa\gamma_u$. This parameter exists since $du/ds=\det(\gamma_s,\gamma_{ss})^{1/3}>0$.

**Theorem.** On any open arc where $\kappa_u$ is nowhere zero, at most countably many $x$ can have a **nonconstant** rational germ of $F_x$. This part needs only invariance. If $I$ is differentiable and $dI\ne0$ almost everywhere, the set of $x$ on that arc with **any** rational germ is null and meagre. In particular, a first integral as in PC-13453 with rational germs for almost every base point forces an ellipse. The same conclusion holds if the set of rational germs has positive outer length in every open arc.

The theorem imposes no symmetry or algebraicity on the wall. Neither the topology of regular levels nor the behavior of $I$ away from the specified germs is used to obtain the countability bound. Section 7 explains why this gives a partial exclusion for the question.

Lengths on the wall refer to Euclidean arclength.

**Analytic walls.** On a real analytic nonellipse the countability bound for nonconstant rational germs holds on the entire wall. In fact $\kappa_u$ is real analytic there. It is not identically zero by the constant-curvature argument in Section 7, so on the compact wall its zeros are finite. Apply the theorem on the complementary arcs and add back these finitely many points.

### The two-point identity

If $x,y$ are sufficiently close and distinct, one of $(x,y),(y,x)$ is admissible. In the first case $p_y(z)=p_y(x)$, so invariance gives

$$
F_x(p_x(y))=F_y(p_y(x)). \tag{1}
$$

In the other case interchange the points. The argument uses the positive branch of the phase annulus throughout. In particular $F_y(p_y(x))$ in the first case is evaluated at the outgoing pair $(y,z)$.

Suppose there were uncountably many nonconstant rational germs on an arc as in the theorem. By taking a countable union over degree bounds and reciprocal lower bounds on widths, then subdividing into short arcs, obtain an uncountable set $S$ and nonconstant rational functions $R_x$ of degree at most $k$ with

$$
R_x(n_x\cdot y)=R_y(n_y\cdot x)\qquad (x,y\in S,\ x\ne y). \tag{2}
$$

Here the degree is the maximum of the two degrees after cancellation. All values in (2) are finite since the arcs can be taken so short that the support deficits in both directions are within the common width. This follows by uniform continuity and strict convexity.

We first prove an algebraic lemma. Its proof occupies Sections 2–4. Section 5 shows how rational functions on a set of points on a curve produce the polynomial in that lemma. Section 6 treats arbitrary smooth walls, including sets $S$ that lie on no algebraic curve.

## 2. A polynomial identity on an algebraic curve

**Lemma.** Let $C\subset\mathbb C^2$ be an irreducible algebraic curve other than a line. Suppose $K(x,y)$ on $C\times C$ is the restriction of a symmetric polynomial in two plane points. For generic $x$ assume

$$
 K(x,y)=P_x(\ell_x(y)), \tag{3}
$$

where $\ell_x$ is a nonzero linear form annihilating the tangent direction of $C$ at $x$, and $P_x$ is a nonconstant polynomial of bounded degree. Then $C$ is a conic.

Throughout, generic on a curve means outside a finite set. Work on the connected compact normalization $X$ of the projective closure, writing $r=(X_1,X_2)$ for the two meromorphic coordinate functions. Points over a finite point correspond to its local branches [7, Theorem 9.5]. In formulas involving points of $X$, $K$ is evaluated on their plane images. Let $N$ be the generic degree in (3).

To justify this use of generic degree, the direction of $\ell_x$ is meromorphic by taking the annihilator of $dr$. In a local chart take a holomorphic representative with no simultaneous zeros of the two components. Interpolate the polynomial of the given degree bound using fixed finite sample points of $C$ with distinct projected values at the chart center. Such points exist since $C$ is nonlinear. The Vandermonde determinant remains nonzero locally. The resulting coefficients are meromorphic, holomorphic at finite branches and, at a pole of $r$ of order $e$ (the larger coordinate pole order), have poles of order at most $Ne$ once the bound is reduced to $N$. For this last bound, each sample value $K(x,y_i)=K(y_i,x)$ can be taken with generic $y_i$ and has pole order at most $Ne$ by (3). The local interpolants agree after rescaling the argument on overlaps by uniqueness. Their identities continue to all finite branches. Equivalently, one can first interpolate over the function field with a rational representative of $\ell$ to get $N$, then interpolate locally with $N+1$ samples.

### Diagonal coefficients

The derivative of $K$ in its second argument along the curve vanishes on the diagonal by (3). Symmetry gives the same for the first argument. Thus $K(x,x)$ is constant. Subtract it. In local affine coordinates $(X_1,X_2)=(v,f(v))$ write

$$
K(x,y)=\sum_{j=m}^N a_j(x)
\big[Y_2-f(v)-f'(v)(Y_1-v)\big]^j,\quad y=(Y_1,Y_2), \tag{4}
$$

where $m\ge1$ is the first generically nonzero index. It is intrinsic since changing the tangent form just rescales the centered argument. For $y=(v+w,f(v+w))$ the bracket starts with $f''w^2/2+f'''w^3/6$. With the two points reversed it starts with $f''w^2/2+f'''w^3/3$. At generic points $f''\ne0$, since the curve is nonlinear. Comparing the terms of degree $2m+1$ gives

$$
 \frac{a_m'}{a_m}=-\frac{m f'''}{3f''},
 \qquad a_m^3(f'')^m=\text{a nonzero constant}. \tag{5}
$$

Primes here refer to $v$. In any fixed affine coordinates this is an identity of meromorphic functions on $X$ because differentiation with respect to $v$ is a quotient of differentials. In particular it applies on punctured branches in the coordinates chosen next.

## 3. Every finite branch is immersed and has ordinary quadratic contact

At any finite branch translate the point to zero and choose affine axes with the tangent horizontal. Using a local parameter on $X$ and rescaling the second coordinate gives

$$
r(t)=(t^a,t^b+O(t^{b+1})),\qquad b>a\ge1.
$$

This uses a local root of the unit in the first coordinate. The second coordinate cannot vanish identically. The slope $f'$ is holomorphic in $t$, of order $b-a$. Thus the centered coefficients $a_j(t)$ of (4) are holomorphic here by interpolation. The order of $f''$ is $b-2a$, so (5) implies $b\le 2a$.

### Ruling out $a<b<2a$

Set $\beta=b/a$. In $K(r(t),r(s))$ the initial homogeneous part of the bracket in (4) is

$$
B(t,s)=s^b-\beta t^{b-a}s^a+(\beta-1)t^b.
$$

Let $L$ be the minimum of $\operatorname{ord}_t a_j+bj$ over nonzero terms. In total degree $L$ the sum is nonzero, since at $t=1$ it is a nonzero polynomial in $B(1,s)$ with distinct powers. By symmetry, at $(t,s)=(1,z)$ it gives

$$
G(z)=P(z^b-\beta z^a+\beta-1)=z^L G(1/z),\qquad n=\deg P\ge1. \tag{6}
$$

The top exponent is $bn$ and the next is $bn-(b-a)$. The ratio of the next coefficient to the top one is $-n\beta$. Lower powers of $P$ cannot reach that exponent.

Put $d=b-a<a$. The bottom exponent is $ar$ where $r$ is the multiplicity of $\beta-1$ as a root of $P$, possibly zero. If $r=0$, there is no term of exponent $d$ above the bottom. If $r>0$, factoring out $(z^b-\beta z^a)^r$ shows the coefficient at distance $d$ above the bottom divided by the bottom coefficient is $-r/\beta$. The residual factor has no correction of degree less than $a$. In both cases (6) would require $r=n\beta^2>n$, impossible. Consequently $b=2a$ and $a_m(0)\ne0$ by (5).

### Ruling out a multiple parametrization at the finite point

Contact $b=2a$ alone does not prove $a=1$. We recover the slope holomorphically from the plane point. Use an uncentered polynomial $Q$ and a slope parameter $\lambda$ so the row is $Q(Y_2-\lambda Y_1)$. At $t=0$ we have $\lambda=0$ and a nonconstant $Q_0$ by the preceding paragraph. Varying the $N+1$ coefficients and the slope gives the following functions on $C$ as columns of the differential of the row map.

$$
 1,Y_2,\ldots,Y_2^N,\quad -Y_1 Q_0'(Y_2).
$$

They are independent. On the branch, any nonzero polynomial in $Y_2$ has order a multiple of $b$, whereas the last column has order $a+b\operatorname{ord}_0 Q_0'$. Choose $N+2$ finite sample points making this evaluation matrix invertible. This is possible because otherwise all evaluation vectors would lie in a proper linear subspace.

The holomorphic inverse function theorem now expresses the slope as a holomorphic function $H(x)$ of the ambient plane point near zero. Indeed the sample values $K(x,y_i)$ are polynomials in the ambient $x$, and the actual coefficients and slope on the branch converge to the central ones by interpolation. Write $r(t)=(t^a,V(t))$. Then

$$
V'(t)=a t^{a-1} H(t^a,V(t)),\qquad V(0)=0.
$$

For any $\zeta^a=1$, $V(\zeta t)$ solves the same initial value problem. Uniqueness (also immediate by Taylor recursion) implies $V(\zeta t)=V(t)$. If $a>1$ this contradicts injectivity of the normalization over nearby smooth points. Hence $a=1$. At every finite branch $dr$ is nonzero and the determinant of the first two derivatives is nonzero. We need no assertion that distinct branches have distinct images.

## 4. The direction map and the points at infinity

Let $E$ be the nonempty set of poles of $r$, with pole orders $e_P$ as in Section 2. Put $D=\sum_{P\in E}e_P$, $l=|E|$ and $g=g(X)$. Write $M$ for the degree of the nonconstant meromorphic direction map $x\mapsto[\ell_x]\in\mathbb P^1$.

For a generic fixed vector $v$ consider the top homogeneous coefficient of the row evaluated at $v$,

$$
 B_v(x)=[u^N]P_x(u)\ \ell_x(v)^N .
$$

It is independent of the local normalization of $\ell_x$. By interpolation it has no finite poles and pole order at most $Ne_P$ at $P\in E$. It is not identically zero. For generic $v$ the $M$ points where $\ell_x(v)=0$ are distinct and finite, each contributing at least $N$ zeros. Equality of zero and pole degrees gives

$$
 M\le D. \tag{7}
$$

For a generic constant linear form $b_0$, the meromorphic function $b_0(r)$ has exactly these poles with orders $e_P$ and degree $D$. Its finite ramification consists of the $M$ points where $[\ell_x]=[b_0]$, each simple by Section 3. At infinity the total contribution is $D-l$. Riemann–Hurwitz [8, Theorem 9.4.1] gives

$$
 2g-2=-2D+M+D-l,\qquad M=D+l+2g-2.
$$

Thus $g=0$ and $l\le2$. By [9, Proposition 12.1] use a parameter $t$ on $\mathbb P^1$.

**One pole.** Put the pole at infinity. The vector $r$ is polynomial and $\det(r',r'')$ is a polynomial without a zero, hence constant. Thus $r'''=q r'$ with $q$ polynomial, because the components of $r'$ have no common finite zero. Degree comparison gives $q=0$. The image is a parabola.

**Two poles.** Put them at zero and infinity. Now $r$ is a Laurent polynomial vector. For $\partial=t\,d/dt$ the determinant $W=\det(\partial r,\partial^2 r)$ is a nonzero Laurent monomial $c t^h$ since it has no zero on $\mathbb C^*$. Differentiation and the invertibility of $W$ in the Laurent ring give

$$
 \partial^3 r=h\partial^2 r+q(t)\partial r
$$

with Laurent polynomial $q$. If $q\ne0$, the largest and smallest exponents of $\partial r$ force the highest exponent of $q$ to be at most zero and its lowest at least zero. Thus $q$ is constant. Each nonzero exponent $j$ of $r$ satisfies $j^2=hj+q$. There must be a positive and a negative exponent and their vector coefficients are independent by nonlinearity. By an affine change write $r(t)=(t^p,t^{-q_0})$ with $p,q_0>0$ integers.

Here one final use of symmetry is essential. Normalize the tangent annihilator at $t$ to $(q_0t^{-p},p t^{q_0})$. Its evaluation at $r(tz)$ is $w(z)=q_0 z^p+p z^{-q_0}$. Thus

$$
 K(r(t),r(tz))=\sum_j t^j P_j(w(z)).
$$

This is a finite sum with polynomial $P_j$. Indeed the left side is Laurent in $t,z$ and for generic $t$ it is polynomial in $w$ of degree at most $N$. Interpolate at $N+1$ fixed $z$ with distinct $w(z)$ to obtain Laurent coefficients in $t$. Symmetry implies $P_j(w(z))=z^j P_j(w(1/z))$. Choose a nonconstant $P_j$ of degree $n$. The highest powers of $z$ on the two sides must satisfy $pn=j+q_0n$. Their coefficients, after division by the leading coefficient of $P_j$, give $q_0^n=p^n$, hence $p=q_0$. The image lies on $X_1 X_2=1$. This completes the lemma.

## 5. From rational rows on a curve to the polynomial lemma

First suppose an irreducible complex plane curve $C$ contains uncountably many points of $S$. It cannot be a line by strict convexity. At all but countably many such points we may assume $C$ is smooth and the tangent of the wall is the tangent to $C$. Indeed remove the finitely many singular points and the isolated points of the intersection set. Secants converging to any remaining member give the common tangent. Denote the remaining uncountable set by $S_0$.

Choose a rational representative $\ell_x$ of the tangent annihilator on $C$ (for instance the gradient of an irreducible defining polynomial). At $x\in S_0$ absorb the scaling from $n_x$ to $\ell_x$ into the univariate rational function. We claim that (2) yields a symmetric rational function on $C\times C$ of the form

$$
 R(x,y)=\frac{A_x(\ell_x(y))}{B_x(\ell_x(y))}. \tag{8}
$$

Here $A,B$ are relatively prime as polynomials in one variable over the function field of $C$. To see this choose $2k+1$ distinct $y_i\in S_0$. Generically the $\ell_x(y_i)$ are distinct since the tangent direction varies. The data $R_{y_i}(n_{y_i}\cdot x)$ are rational functions of $x$. Solve the linear homogeneous equations

$$
 A_x(\ell_x(y_i))=R_{y_i}(n_{y_i}\cdot x)B_x(\ell_x(y_i))
$$

over the function field, using polynomials of degree at most $k$. There are $2k+2$ unknowns, and $B$ cannot vanish identically in a nonzero solution. At generic $x\in S_0$ cross multiplication against the given row gives a polynomial of degree at most $2k$ with $2k+1$ distinct roots. Thus the solution recovers that row as a rational function, even if the original linear system produces common factors. Cancel them. Symmetry follows from (2) by density, since deleting the diagonal or finitely many exceptional rows does not destroy density. In particular (8) is nonconstant in the second argument.

### Removing the denominator without assuming unique factorization on the curve

On the compact normalization write $U(x,y)=A_x(\ell_x(y))$, $V(x,y)=B_x(\ell_x(y))$ and $k_0=\max(\deg A,\deg B)$. The rational function

$$
 H(x,y)=\frac{U(x,y)}{U(y,x)}=\frac{V(x,y)}{V(y,x)}
$$

has, as a function of $y$, a divisor independent of generic $x$. Here is a detailed verification.

* For generic fixed $x$, the minimum of the two orders of $U(x,y),V(x,y)$ is zero at every finite branch by coprimality. At $P\in E$ it is $-k_0 e_P$ since $\ell_x$ generically does not cancel the leading vector of $r$ at any of these finitely many poles.
* For the reversed pair $U(y,x),V(y,x)$ there is a fixed finite set of $y$ outside which this minimum is zero for every finite $x$. In fact omit the poles of the coefficient functions and of the representative, the points where the representative vanishes, the points over infinity, and the exceptional specializations of a univariate Bézout identity for $A,B$. At all remaining $y$ both evaluations are regular and cannot vanish simultaneously.
* At each of the omitted $y$ the two orders for the reversed pair are fixed for generic $x$. In the Laurent expansions at that $y$ the coefficients are polynomial functions of the finite point $r(x)$. For each expansion take its first coefficient that is not identically zero on $C$ and avoid its finite zero set.

The order of $H$ is the difference of these minima. Fixing a generic $x_*$, set $h(y)=H(x_*,y)$. The quotient $H(x,y)/h(y)$ has trivial divisor in $y$ and so is a constant $b(x)$ in that variable. Since $H(x,y)H(y,x)=1$, we have $b(x)h(x)=\sigma$ with $\sigma=\pm1$. Consequently

$$
 h(x)U(x,y)=\sigma h(y)U(y,x)
$$

and likewise for $V$. At least one left side is nonconstant in $y$. Choose it and square it to get a symmetric $K$ with nonconstant polynomial rows in $\ell_x(y)$.

For clarity, this $K$ is represented on $C\times C$ by an ambient polynomial. Its generic rows lie in the space of restrictions of plane polynomials of degree at most $2k_0$. Choose a basis of that space and generic sample points with invertible evaluation matrix. The coefficients of a row in the basis are fixed linear combinations of $K(x,y_i)=K(y_i,x)$, hence are also restrictions of polynomials in $x$. This produces a polynomial representative, which can be symmetrized by averaging. Section 2 now applies and $C$ is a conic.

A smooth real wall cannot meet such a conic in uncountably many points on our arc. Here and below, isolated points of any subset of the wall form a countable set, by assigning a distinct basic open set from a countable base to each of them. The conic is real up to scaling of its equation, since otherwise its intersection with its conjugate is finite. At a non-isolated member of the intersection, its equation evaluated on the wall has all derivatives zero by Taylor's theorem. Locally express both curves as graphs over their common tangent. Their graph functions agree to infinite order by the implicit function theorem. A nondegenerate conic has constant equiaffine curvature, as follows by parametrizing the standard parabola, hyperbola or ellipse and then applying a nonsingular affine change (which scales equiaffine arclength by a constant up to orientation). Since $\kappa_u$ depends only on a finite jet at positive curvature, it vanishes at that member. This contradicts the choice of arc.

## 6. The case of a set meeting every algebraic curve at most countably

The remaining possibility is that every nonzero polynomial in the plane vanishes at only countably many points of $S$. In particular $S$ remains Zariski dense after countably many deletions.

### Interpolating rational functions in the plane

Choose sample points $y_i\in S$ giving injective evaluation on plane polynomials of degree at most $2k$, possible by density and finite dimension. Over the real rational function field in $x=(x_1,x_2)$ solve for two plane polynomials $P_x(Y),Q_x(Y)$ of degree at most $k$ in $Y$ such that

$$
 P_x(y_i)=R_{y_i}(n_{y_i}\cdot x)Q_x(y_i).
$$

There is a nonzero solution. Otherwise a maximal minor of full column rank would be nonzero generically, contrary to the actual solutions provided by (2) on the dense set of nonsample $x\in S$. The denominator cannot be zero in a nonzero solution. Cross multiplication and injective evaluation recover the actual rational function of the **ambient** $Y$ at every $x\in S$ outside a proper algebraic exceptional set. By (2) we obtain a symmetric rational function $R(x,Y)$ on the product of two planes. After clearing denominators, for each retained generic $x\in S$ the symmetry identity holds for a dense set of $Y\in S$. Indeed one can omit the proper algebraic exceptional sets of the two denominators after fixing such an $x$. Now use density in $x$.

Write $R=P/Q$ with coprime real polynomials in all four variables. Swapping the variables multiplies both $P$ and $Q$ by the same sign, by uniqueness of a reduced fraction and the involution property. Choose a fixed real $Y_*$ such that $\eta(x)=\nabla_Y R(x,Y_*)$ is a nonzero rational covector generically. At the retained points of $S$ where defined and nonzero it is parallel to $n_x$. Therefore differentiation in the $Y$ variable along the kernel of $\eta(x)$ kills $R$ identically, by density. It also kills $P$ and $Q$ separately. Indeed over the field of rational functions of $x$ the two are coprime by Gauss's lemma, so each divides its own directional derivative, of strictly smaller degree if nonzero.

Choose a member of $\{P,Q\}$ that depends on $Y$ and let $K$ be its square. It is symmetric and, whenever the identities specialize with $\eta(x)$ defined and nonzero, its row is a polynomial in $\eta(x)\cdot Y$. Let $D(x)=K(x,x)$.

### Constant diagonal

Suppose $D$ is constant. On a nonempty algebraic open set normalize a component of $\eta$ to one. Expand $K(x,Y)-D$ in powers of $\eta(x)\cdot(Y-x)$. Its coefficients are rational and regular locally there, as one sees by substituting along the corresponding coordinate axis. Choose a non-isolated retained $x_0\in S$ in that open set, avoiding the zeros of the first coefficient that is not identically zero. Near $(x_0,x_0)$ the zero set of $K(x,Y)-D$ is precisely

$$
 \eta(x)\cdot(Y-x)=0.
$$

Let $T$ be a unit tangent to the wall at $x_0$. Symmetry with $Y=x_0+tT$ gives $\eta(x_0+tT)\cdot T=0$ for all small $t$. Hence $(d\eta_{x_0}[T])\cdot T=0$. On the other hand $\eta(\gamma(s))\cdot\gamma'(s)$ vanishes along a sequence of retained points converging to $x_0$, with $s$ Euclidean arclength. Differentiating at the limit gives $\eta(x_0)\cdot\gamma''(s_0)=0$, impossible at positive curvature.

### Nonconstant diagonal

Now suppose $D$ is nonconstant. By symmetry $\nabla D(x)=2\nabla_Y K(x,x)$. Thus every row of $K$ at $\nabla D(x)\ne0$ is a polynomial in $\nabla D(x)\cdot Y$. Indeed the directional derivative along $\ker\nabla D(x)$ vanishes generically and the identity with direction $(-D_{x_2},D_{x_1})$ is polynomial, hence holds everywhere.

Choose a non-isolated retained $x_0=\gamma(s_0)$ with $\nabla D(x_0)\ne0$. The gradient of $D$ at nearby retained points is parallel to $\eta$ and thus to the wall normal. Consequently $(D\circ\gamma)'$ vanishes on the retained set nearby, so all its derivatives vanish at $s_0$ by Taylor's theorem. The wall has infinite order contact with the smooth local level $D=D(x_0)$. Its irreducible complex component through $x_0$ cannot be a line by positive curvature. On this component the row condition of Section 2 holds generically because the gradient annihilates the tangent. The row is nonconstant even on the component, since $\nabla_Y K(x,x)\ne0$ generically there and a nonzero linear form varies on a nonlinear curve. The lemma makes it a conic. As in Section 5, contact forces $\kappa_u(x_0)=0$, a contradiction. This proves countability.

## 7. Constant germs, ellipses and scope

Let $w(x)>0$ be the full width of the momentum interval and use a smooth coordinate $\rho=(h_x-p)/w(x)$ in $(0,1)$. For each integer $j\ge2$ let $E_j$ consist of the base points whose rows are constant on $0<\rho<1/j$. These sets are closed by continuity. Cover the wall by finitely many short arcs on each of which (1) uses only these widths for distinct points of the arc. All constants at members of $E_j$ in any such arc coincide by (1). At every non-isolated member of $E_j$ in the arc, the derivative in the base direction at fixed $\rho$ vanishes throughout that strip by taking a sequence of equal values. The fiber derivative vanishes there as well. Since the isolated points are countable, positive length of $E_j$ would give positive area where $dI=0$. The momentum coordinates have smooth positive area density in the interior, so this contradicts almost-everywhere regularity. Thus the union of the $E_j$ is null and meagre. Together with countability this proves the asserted size bound. Even without the differential hypothesis, the category conclusion for constant germs follows whenever $I$ is constant on no open set.

If $\kappa$ is nonconstant, $\kappa_u$ is nowhere zero on some open arc. If $\kappa$ is constant, the periodic vector $v=\gamma_u$ satisfies $v''=-\kappa v$ and $\det(v,v')=1$. A nonpositive constant is incompatible with those two requirements. For positive $\kappa$, integration of the sinusoidal solutions gives an ellipse.

Conversely write an ellipse as $x=c+A(\cos t,\sin t)$ with $\det A>0$. In these parameters the admissible second point has parameter $t+\delta$ with $0<\delta<\pi$. Parallelism and orientation are preserved under $A$, so the circle calculation gives the map $(t,\delta)\mapsto(t+\delta,\delta)$. Explicitly the chord joining parameters $t$ and $t+2\delta$ is $2\sin\delta$ times the tangent vector at $t+\delta$ in the angular parameter. The integral

$$
 (A^{-1}(x-c))\cdot(A^{-1}(y-c))=\cos\delta
$$

is affine in $p_x(y)$ at each fixed $x$ because $A^{-T}A^{-1}(x-c)$ is normal at $x$. Its differential is nonzero throughout the open annulus, and the circles of constant $\delta$ give the excluded full foliation. The conclusion about foliation concerns the map itself, regardless of the original choice of invariant.

The obstruction also applies if a single scalar reparametrization of an invariant has nonconstant rational germs at uncountably many points on an arc where $\kappa_u\ne0$. This follows from the countability part, which uses no regularity of that reparametrization. For example, it applies when squaring the invariant produces such germs.

An invariant function preserves each level as a set. It may permute its connected components. In particular a contractible component in an island chain may return under an iterate. No argument above asks for individual components to be invariant under one step, or for a family of periodic orbits at any prescribed rotation number. A single periodic orbit supplies no almost-everywhere family of levels. The general differentiable case with unrestricted momentum dependence remains open here. An analytic germ need not be rational, and a formal expansion or a finite-order approximation does not meet the hypothesis.

References are listed in [README.md](README.md).
