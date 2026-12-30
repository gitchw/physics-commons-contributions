# Smooth Dirichlet determination by completing prescribed low Fourier modes

A partial result for [Physics Commons PC-10299](https://openrsi.foundation/openrsi-physics/commons/p/PC-010299/).

## 1. Result and scope

Write $v_k=(2\pi)^{-1}\int_0^{2\pi} v(\theta)e^{-ik\theta}\,d\theta$ and use real functions. Fix **any integer $N\ge 8$**. Let $E$ have Fourier support $2\le |k|\le N$, and let $Z$ be the closed subspace of $H^N(S^1)$ with support $|k|>N$. In $X=E\oplus Z$ put

$$
r(u)=\sqrt{1-\langle u^2\rangle}+u,\qquad
\langle w\rangle=(2\pi)^{-1}\int_0^{2\pi}w\,d\theta .
$$

This is the radial function of an area-$\pi$ domain near the unit disk. Setting the first harmonic to zero fixes the center locally.

**Theorem.** There is an explicit open dense, full Lebesgue measure, orthogonally invariant subset $G\subset E$ (Section 4). For each $f\in G$, for all sufficiently small $e>0$, one can construct $h(e,f)\in Z$ such that

$$
u_*=e(f+h(e,f)),\qquad \|h(e,f)\|_{H^N}=O_f(e).
$$

The boundary of the domain $D_*$ of radius $r(u_*)$ is real analytic, strictly positively curved and has trivial Euclidean symmetry group. **Every smooth bounded connected planar domain Dirichlet isospectral to $D_*$ is congruent to it.** In particular any deformation in PC-10299 containing $D_*$, or any scaled copy of it, is trivial up to rigid motions. No proximity, symmetry, curvature or analyticity restriction is placed on the smooth competitor. With a local choice of constraints the construction is real analytic in $(e,f)$ through $e=0$, with a common small range of $e$ on a neighborhood of each good profile. The modes $2,\ldots,N$ of the radius are prescribed exactly.

Here are sufficient data and a stability statement. Work at area $\pi$, recording the area separately if a rescaling was required. Record the perimeter $L$, Euler characteristic $\chi$, and the heat coefficients

$$
H_m=[t^{m+1/2}]\operatorname{Tr}\exp(-t(-\Delta_D)),\qquad 0\le m\le N-2.
$$

Also record the squared normalized frequency gaps $S_{n,l}$ of Section 3 for $1\le n\le 4$, $1\le l\le N^2+2$. These are functions of finitely many ordered Dirichlet eigenvalues. The heat coefficients use the full spectrum. Denote the maximum absolute difference of these recorded data between an area-$\pi$ competitor and $D_*$ by $d$. For fixed $N,f$, there are $C,c,e_0>0$ such that if $0<e<e_0$ and $d\le ce^3$, the competitor can be moved, possibly reflected, to have radius $r(u)$ with

$$
\|u-u_*\|_{H^N}\le C\left(\sqrt d + d/e^2\right). \tag{1}
$$

The square-root exponent at fixed $e$ is sharp for these finite scalar data. No stability claim is made in an unweighted distance on the sequence of all eigenvalues.

The result selects the tail by a constrained critical point equation in Section 5. In particular it does not establish rigidity for an arbitrary tail, even the identically zero tail. Section 8 gives a separate necessary condition for an open set of profiles, allowing the tail to vary freely in a small ball. It excludes all nontrivial continuous isospectral motions with tails in a fixed affine line after alignment. The parameter $e$ labels different reference drums. It is unrelated to the time of an isospectral deformation.

### Relation to earlier results

- [De Simoi, Kaloshin and Wei, §1](https://arxiv.org/pdf/1606.00230) discuss the deformation question and prove a length-spectrum result with reflection symmetry near a circle. [Hezari and Zelditch, Theorems 1.1 and 1.6](https://arxiv.org/pdf/1907.03882) prove global determination for nearly circular ellipses and Laplace deformation rigidity in an axially symmetric near-circle class. [Koval, Theorem 2](https://doi.org/10.1007/s00222-025-01397-y) treats local uniqueness for almost every ellipse. [Fierobe, Kaloshin and Sorrentino](https://doi.org/10.1007/s00039-026-00760-2) work with length data and dihedral symmetry, and [Vig, Theorem 1.1](https://arxiv.org/pdf/2310.05426) proves marked-length compactness. We use no passage from Dirichlet data to periodic lengths.
- [Marvizi and Melrose](https://pmc.ncbi.nlm.nih.gov/articles/PMC347276/) constructed a two-parameter family of isolated regions. [Watanabe, Theorem 2](https://www.researchgate.net/publication/27363865_Plane_Domains_Which_Are_Spectrally_Determined) obtains a determined oval with four vertices at given near-isoperimetric area and perimeter. We prescribe an arbitrarily long block of low modes, including their relative phases. At fixed area and sufficiently small fixed perimeter excess this still leaves $2N-4$ local real parameters modulo isometry (Section 7).
- [Hu, Hexagon 2612.02166v2, Theorem 1.1](https://hexagonmath.org/pdf/2612.02166v2) gives Hausdorff residual uniqueness for convex bodies, including on fixed area/perimeter slices. [Chen, PC-8246, pinned smooth module](https://github.com/bochencs/pc8246-generic-spectral-determination-smooth-planar-drums/blob/bd5ba99d50488d2d0bcc659248b1fca17d063f44/modules/SMOOTH-8246.md) claims smooth residual uniqueness. An ambient residual set can miss a whole finite-dimensional patch. Neither assertion is needed here.
- The closest technical input is [Wu and Peng, version 1.1.0](https://zenodo.org/records/25401391), abbreviated WP. Their Theorem 1 treats exact degree-ten radial perturbations with analytic competitors. We use their disk gap calculation (§§3.1–3.2) and the phase strategy of §5. Below we give the calculation needed here and replace the fixed-cutoff rank step by a proof for all $N$. A coercive combination of heat coefficients serves twice, to localize every competitor and to construct a stationary completion with a quadratic growth estimate. This avoids the higher-order alignment, orbit and jet arguments of WP. Even at $N=10$, the reference classes differ.

## 2. Heat coordinates and a positive quadratic form

Use [Melrose, (2.7), Proposition 1 and the proof of Theorem 1](https://math.mit.edu/~rbm/papers/isospectral/isospectral.pdf), also [Hezari and Zelditch, (3)–(6)](https://arxiv.org/pdf/1907.03882). In addition to area, $L$ and $\chi$ from the initial heat terms, we have, with $s$ arclength and $\kappa_j=\partial_s^j\kappa$,

$$
H_m=c_m\int \kappa_m^2\,ds+\int P_m(\kappa,\ldots,\kappa_{m-1})\,ds,\qquad c_m\ne0. \tag{2}
$$

Here $P_0=0$ and each lower monomial has weight $2m+2$ with $\kappa_j$ of weight $j+1$. We need neither a numerical value nor a sign convention for $c_m$. Orient the boundary with the domain on the left.

View the geometric formulas as real analytic functions on a small ball of $X$. Indeed for radial function $r$ the speed is $b=(r^2+(r')^2)^{1/2}$, $\partial_s=b^{-1}\partial_\theta$ and $\kappa=(r^2+2(r')^2-rr'')/b^3$. Up to order $N-3$ the curvature derivatives lie in the algebra $H^1$ or better, and the last derivative needed lies in $L^2$. The same formulas define the functionals on independent radial perturbations before fixing area. Smooth domains are the only ones on which we need to identify them with heat coefficients.

Subtract disk values. Each first derivative on $X$ vanishes by rotations. Their quadratic Taylor terms are Fourier multipliers, real polynomials in $k^2$, with exact degrees $1$ for $L$ and $m+2$ for $H_m$. To see this, before restricting to fixed area, subtract a multiple of area so that the *whole* first derivative vanishes. The second variation on the mean-zero space is then precisely the restricted one. Its constant-coefficient local form follows by expanding the radial formulas at $r=1$ and integrating by parts. For $m\ge1$ the top square comes from the linearization $-\partial_\theta^m(v+v'')$ of $\kappa_m$. No lower term has that order. For $m=0$ the $r''$ dependence of curvature is affine and the top square again has nonzero coefficient. The perimeter quadratic term at fixed area is $\frac12\int((v')^2-v^2)\,d\theta$. Each polynomial vanishes at $k^2=1$ by translations of the disk and the vanishing first derivative.

By triangular elimination these $N$ polynomials span the polynomials of degree at most $N$ vanishing at $1$. In particular choose a linear combination $F$ with quadratic term

$$
Q(v)=\sum_{k\in\mathbb Z}\prod_{j=1}^N(k^2-j^2)\,|v_k|^2,\qquad v\in X. \tag{3}
$$

Its nullspace on $X$ is $E$. On $Z$ it bounds the squared $H^N$ norm above and below by positive multiples (the multiplier divided by $(1+k^2)^N$ tends to one). Also choose $N-1$ combinations $A_j$, $2\le j\le N$, whose quadratic terms on $E$ equal $|v_j|^2$, by interpolation at $1,2^2,\ldots,N^2$ and accounting for both signs. This use of heat Hessians to read moduli follows WP §5. All the combinations have zero constant term.

## 3. Cubic data from doublets

For the $l$-th positive zero $a$ of $J_n$ with $1\le n\le4$, put $q=2n$, $x=a^2$. At the disk the cluster at $x$ consists of exactly the angular modes $\pm n$ by [Bourget's theorem](https://mathworld.wolfram.com/BourgetsHypothesis.html). Let $i,i+1$ be its two positions in the ordered eigenvalue sequence at the disk. Use those same indices everywhere and set

$$
S_{n,l}=\frac{(\sqrt{\mu_{i+1}}-\sqrt{\mu_i})^2}{4a^2},\qquad
T_{n,l}=S_{n,l}-S_{n,1}.
$$

Only finitely many clusters are used. All remain isolated from neighboring indices near the disk by domain monotonicity between concentric disks. Each $S$ is analytic there, including at collisions within the cluster.

For $v\in E$, the Taylor expansion at $u=ev$ is

$$
S_{n,l}(ev)=e^2 |v_q|^2+
 2e^3\operatorname{Re}\left(\overline{v_q}
 \sum_{j+k=q,\ jk\ne0}(-1/2-\rho_{|n-j|}(x))v_jv_k\right)+O(e^4), \tag{4}
$$

where $\rho_m=aJ'_m(a)/J_m(a)$ for $m\ne n$. Thus $T$ starts cubically, with the subtraction also removing the $-1/2$ term. The cancellation through degree two holds on all of $X$.

Here is a derivation following WP, equations (5)–(7). Pull back the Dirichlet operator to the disk by adding a smooth radial cutoff times $y=r(u)-1$ to the radius, with the cutoff one near the boundary and zero near the center. Use the square root of the Jacobian for unitary transport. This gives an analytic operator from $H^2\cap H^1_0$ to $L^2$ by the coefficient formulas and $H^N\hookrightarrow C^4$. The resolvent on a separating contour is analytic by a Neumann series. For cluster projection $P_y$ and disk projection $P$, transport the disk basis using $P_yP(PP_yP)^{-1/2}$ on the disk subspace. Compress the pulled-back operator in this orthonormal frame and take its positive square root divided by $a$, denoted by $I+D$. Use conjugate disk modes proportional with common real factor to $e^{\pm in\theta}J_n(ar)/(aJ'_n(a))$. Conjugation swaps the modes, so Hermiticity gives equal real diagonals and $S=|D_{+,-}|^2$ exactly.

For clarity, push the frame forward and divide out the common normalization. This row $U$ satisfies $-\Delta U=a^2U(I+D)^2$. At fixed interior radii its $m$-th Fourier row has the form

$$
C_m J_{|m|}(ar(I+D))/b_{|m|},\qquad b_n=aJ_n'(a),\quad b_p=J_p(a)\ (p\ne n).
$$

This follows from the regular radial ODE, for instance by diagonalizing the matrix at each shape. For each row one can solve for $C_m$ analytically on a small fixed interior circle avoiding the relevant zero. Only Taylor coefficients at the disk are evaluated at the boundary. For trigonometric directions the material derivatives are smooth up to the circle by differentiating the resolvent equation and elliptic regularity. Extending these material functions across a collar and applying the inverse change of variables yields the boundary jets of the fixed-point derivatives from inside. At each order through two only finitely many differentiated rows contribute, since rotations act equivariantly on the frame and a monomial in row $m$, column $p$, has total angular weight $m-p$. This justifies radial Taylor substitution at the moving boundary without assuming convergence of any exterior series.

Write $Y$ for multiplication by $v$ compressed to $\{\pm n\}$ and $D=eD_1+e^2D_2+\cdots$. The resonant rows of $C$ start at the identity. Their order-one correction $C^{(1)}$ commutes with $Y$ by rotation, reflection and conjugation equivariance (its diagonal is zero for mean-free $v$, its off-diagonals a common real multiple of those of $Y$). The linear boundary equation gives $D_1=-Y$ and $(C_m)^{(1)}_p=-v_{m-p}$ off resonance. At order two the scalar second-order radius correction affects only the diagonal. In the off-diagonal equation the resonant radial Taylor coefficients are $0,1,-1/2$ by Bessel's equation. With brackets denoting compression and $\rho$ zero on the resonant rows, the off-diagonal part of

$$
D_2+YC^{(1)}+C^{(1)}D_1+YD_1
-\tfrac12([v^2]+2YD_1+D_1^2)-[v\rho v]
$$

vanishes. The frame terms cancel and $Y^2$ is diagonal. Hence $(D_2)_{+,-}=\sum_{j+k=q}(1/2+\rho_{|n-j|})v_jv_k$, yielding (4). The linear calculation for all trigonometric directions extends by continuity to $X$. In particular the quadratic term of each $S$ is independent of $l$ on $X$.

## 4. Recovering all the low modes

We prove that the quadratic terms of $A_j$ and cubic terms of $T_{n,l}$ on $E$ separate a good profile from every other profile modulo $O(2)$ and have injective differential transverse to rotations there.

### Separating the rational functions

For fixed $n$, the cubic information comes from the following linear combination of multipliers, taken modulo constants in $x$.

| Pair of indices | Range | Multiplier | Coefficient before multiplicity |
|---|---|---|---|
| $j,q-j$ | $2\le j\le n$ | $\rho_{n-j}$ | $\operatorname{Re}(\overline{v_q}v_jv_{q-j})$ |
| $-j,q+j$ | $2\le j\le N-q$ | $\rho_{n+j}$ | $\operatorname{Re}(\overline{v_q}\overline{v_j}v_{q+j})$ |

The common factor is $-2$ from (4). The ordered sum counts distinct entries twice and equal entries once. We only infer individual coefficients after dealing with the dependence at $j=2$.

For $\sigma=\pm1$, set $R_1=0$ and $R_{j+1}=x/(2(n+\sigma j)-R_j)$ on the corresponding range. The Bessel ladder identities at a zero of $J_n$ give

$$
\rho_{n+\sigma j}=\sigma(R_j-(n+\sigma j)).
$$

The list for a fixed row $n$, with the **internal $j=2$ deleted** and the constant 1 added, is linearly independent. Here are details valid at every cutoff.

For external $j\ge3$, $R_j$ is $x$ times the last diagonal entry of the inverse tridiagonal matrix of size $j-1$ with diagonal $2(n+1),\ldots,2(n+j-1)$ and off-diagonals $-\sqrt{x}$. This follows by Schur complementation. Divide rows and columns by the square roots of their diagonal entries. The new matrix is $I-\sqrt{x}B$, with $B$ symmetric, zero on the diagonal and positive on the neighboring diagonals. The smallest positive pole is the inverse square of its largest eigenvalue. A positive eigenvector has nonzero last coordinate, so the pole survives in the inverse entry. This eigenvalue increases strictly with size by the Rayleigh principle (the padded positive eigenvector cannot be an eigenvector of the enlargement). Every row sum is strictly below $1/(n+1)$, hence every positive pole exceeds $(n+1)^2$.

For the internal $j\ge3$ the recurrence gives the entire pole list

| $n$ | $j$ | $R_j$ | Pole |
|---|---|---|---|
| 3 | 3 | $4x/(8-x)$ | 8 |
| 4 | 3 | $6x/(24-x)$ | 24 |
| 4 | 4 | $x(24-x)/(48-8x)$ | 6 |

These poles are distinct within each row and below the external bound. Their coefficients therefore vanish in any dependence. Remove the largest external index successively using its strictly smallest pole. What remains is at most the constant and one nonconstant affine function. This proves independence. Both $j=2$ multipliers when present are affine, explaining the deletion.

The argument applies to *finite* data. There are at most $N$ multipliers in a row, and each numerator and denominator has degree at most $N$ by the recurrence. After clearing denominators any dependence modulo constants has degree at most $N^2$. No denominator vanishes at the sampled zeros by the Bessel recurrence and Bourget's theorem (or use reduced fractions). Thus equality at the first $N^2+2$ distinct squared zeros, after subtracting the first value, implies the rational identity. All these operations are linear on the cubic coefficients.

### Phase choices and the good set

Require all $f_j\ne0$ for $2\le j\le N$. Rotate to make $f_2$ positive, write $f_j=|f_j|e^{i\phi_j}$ and set

$$
\beta_j=\phi_2+\phi_j-\phi_{j+2},\quad 2\le j\le N-2,\qquad
\gamma=2\phi_3-\phi_6,\quad \eta=\phi_3+\phi_5-\phi_8 .
$$

Work modulo $2\pi$. Require

1. $\sin\beta_j\ne0$ for every $j$ and $\sin(\beta_3-\beta_6)\ne0$.
2. For $3\le j\le N-4$, the value $\cos(\beta_j+\beta_{j+2}-\beta_2)$ changes under every choice of three signs on those three angles except the two common signs.

These conditions define $G$. For an explicit example set $|f_j|=1$, $\phi_2=\phi_3=0$ and $\beta_j=\pi/2^j$, using the recursion to define the later phases. In each triple the largest angle exceeds the sum of the smaller two, and the sum of all three is below $\pi$. Equality of the cosines would force equality up to common sign of the signed sums, which distinct binary powers preclude for any other signs. The defining exclusions are independent of the two rotation choices and invariant under reflection. In the gauge $\phi_2=0$ the $\beta_j$ and $\phi_3$ are independent circle coordinates by the recursion. Each excluded trigonometric equality is proper, proving the asserted openness, density and measure statement.

Now suppose the leading data agree with those of $f$. Quadratic terms give all moduli. The $n=1$ row gives $\cos\beta_j$ for every $j$. In the $n=2$ row the internal $2,2$ term is already known from $\beta_2$. After subtracting it the external terms give the cosines of condition 2. The triples $(j,j+2,2)$ connect all indices $2,\ldots,N-2$, already at $N=8$ via $(3,5,2)$ and $(4,6,2)$. Thus the signs are common, and after reflection all $\beta_j$ agree. In rows $n=3,4$ the internal $j=2$ terms are now known from $\beta_4,\beta_6$. The internal $j=3$ terms give $\cos\gamma,\cos\eta$. Since $\gamma-\eta=\beta_3-\beta_6$ has nonzero sine, the two cosines fix $\gamma$ modulo $2\pi$. They fix $\phi_3$ modulo $\pi$, the remaining choice being rotation by $\pi$. This proves separation.

For the differential, the moduli have independent derivatives, and holding them fixed the first row forces all variations of $\beta_j$ to vanish. The subtracted internal terms then have zero variation. At least one of $\sin\gamma,\sin\eta$ is nonzero, and either angle has variation $2\,\delta\phi_3$ in the gauge. This proves the rank assertion. Each good profile has trivial stabilizer in $O(2)$ since modes two and three exclude nonidentity rotations and $\sin\beta_2\ne0$ excludes reflection.

## 5. Choosing the high modes by stationarity

Fix a good $f$, in the gauge $f_2>0$, and let $E_0$ be the real hyperplane $\operatorname{Im}v_2=0$ in $E$. From Section 4 select $2N-3$ scalar constraints among the $A_j,T_{n,l}$ whose leading differentials on $E_0$ at $f$ form a basis of the dual space. Fix that choice on a small neighborhood. Use the rescaled functions on $X$

$$
B_e(v)=F(ev)/e^2,\qquad
C_e(v)=\big(A_j(ev)/e^2,\ T_{n,l}(ev)/e^3\big)_{\rm selected}.
$$

They extend jointly real analytically in $(e,v)$ near $(0,v)$ for every $v\in X$ by the orders of vanishing proved above. In particular $B_0=Q$. Write

$$
J(e,v,\lambda)=B_e(v)-\lambda\cdot C_e(v).
$$

First solve $D_ZJ(e,w+z,\lambda)=0$ in $Z^*$ for $z$, near $(e,w,\lambda,z)=(0,f,0,0)$ with $w\in E$. The derivative in $z$ is $D^2Q|_Z$, an isomorphism $Z\to Z^*$ by (3). The analytic implicit function theorem gives a unique small $z=z(e,w,\lambda)$, with $z(0,w,0)=0$. Rotating or reflecting $w$ transforms $z$ in the same way wherever both branches are in the uniqueness neighborhoods, by invariance of the data. In particular for small rotations $R_\alpha$ one has

$$
R_\alpha z(e,w,\lambda)=z(e,R_\alpha w,\lambda).
$$

The right side is analytic in the angle into $H^N$ because $w$ has finite support. This proves real analyticity in the spatial variable by continuous point evaluation at every angle. It also justifies differentiation along the rotation orbit, even though that operation is not generally differentiable on $H^N$. Locally, derivatives of any fixed angular order are $O(e+|\lambda|)$ in $H^N$ by joint analyticity.

Now impose $D_{E_0}J(e,f+z(e,f,\lambda),\lambda)=0$. At $e=0,\lambda=0$ this holds. Its derivative in $\lambda$ there is $-(D_{E_0}C_0(f))^*$, since $D^2Q$ kills $E$. The choice of constraints makes it invertible. We obtain $\lambda_*=\lambda(e,f)=O(e)$ analytically. Set $h(e,f)=z(e,f,\lambda_*)$ and $v_*=f+h(e,f)$. The full derivative of $J(e,\cdot,\lambda_*)$ vanishes at $v_*$. Indeed it vanishes on $E_0\oplus Z$ and on the rotation tangent by invariance, and the latter has nonzero imaginary second component. This prescription also extends analytically in $f$ off the gauge by the same equations near $f$ (or by locally rotating into the gauge). It gives the stated $O(e)$ tail estimate even in every fixed higher norm. For small $e$ the radius is positive and curvature is positive by the $C^2$ estimate.

The key estimate is a strict minimum on the slice for the *spectral* functional

$$
P_e(v)=J(e,v,\lambda_*)+\|C_e(v)-C_e(v_*)\|^2 .
$$

At $e=0$ its Hessian at $f$ applied twice to $a+b\in E_0\oplus Z$ equals

$$
2Q(b)+2\|DC_0(f)(a+b)\|^2.
$$

This bounds $\|a+b\|_{H^N}^2$ from below by a positive multiple. Indeed $\|a\|\le C(\|DC_0(f)(a+b)\|+\|b\|)$ by the low-mode inverse. The Hessians are continuous in operator norm, so this bound with a smaller constant holds on a fixed slice ball about $f$ for all sufficiently small $e$. Stationarity and integration along segments in that ball give

$$
P_e(v)-P_e(v_*)\ \ge\ c_1\|v-v_*\|_{H^N}^2. \tag{5}
$$

The constants and ball can be chosen uniformly near each fixed good profile, after reducing the parameter neighborhood. This argument uses the Hessian of a spectral functional at the reference. It imposes no stationarity on a competitor.

## 6. Bringing every competitor into the ball

We give the estimates to avoid assuming a priori regularity bounds on a moving sequence of competitors. For area $\pi$ and $d\le e^3$, the Euler characteristic agrees for small $e$, so a smooth connected competitor has one boundary component. By Section 2 and the size of $u_*$, its perimeter is $2\pi+O(e^2)$ and all $H_m$ through $m=N-2$ differ from disk values by $O(e^2)$. With $b=\kappa-1$ in arclength coordinates, total signed curvature $2\pi$ and $H_0$ imply

$$
\int b\,ds=O(e^2),\qquad
\int b^2\,ds=\int \kappa^2\,ds-4\pi+L=O(e^2).
$$

We claim $\|b\|_{H^{N-2}(ds)}=O(e)$. This is a finite-order version of the heat argument in Hezari and Zelditch, Proposition 2.1. Suppose the estimate holds up to order $m-1$, put $Y=\|\partial_s^m b\|_2$, and subtract the disk value in (2). In the lower polynomial expanded in $b$ the integrated constant difference and linear terms are $O(e^2)$ by length, periodicity and the mean estimate. For $m=1$ the powers of $b$ left have degree two to four, and their absolute integrals are bounded by $Ce^2(1+(e+Y)^2)$ using $\|b\|_\infty\le C(e+Y)$. For $m=2$ the top lower derivative $b'$ can occur cubically by weight. Its cubic absolute integral is at most $Ce^2(e+Y)$ by the same embedding applied to $b'$. The other terms are $O(e^2)$ using the inductive $H^1$ bound. For $m\ge3$ weight allows at most two copies of $\partial_s^{m-1}b$ and the other factors are controlled in $L^\infty$ by induction. Each integral of degree at least two is $O(e^2)$ by using two $L^2$ bounds, including any highest derivatives. Sobolev constants are uniform since the lengths stay near $2\pi$. In all cases $|c_m|Y^2$ is bounded by the stated errors and $O(e^2)$, giving $Y=O(e)$ by absorption.

In normalized arclength $\theta=2\pi s/L$ the tangent angle has derivative $(L/2\pi)\kappa=1+O_{H^{N-2}}(e)$. Integrating, rotating, then integrating the tangent with speed $L/2\pi$ and translating gives a parametrization $e^{i\theta}+O_{H^N}(e)$ in complex notation. The polar angle is $\theta+O_{H^N}(e)$, strictly increasing. To obtain the same estimate for the inverse, differentiate the inverse identity successively using the positive lower derivative bound and change of variables for the highest $L^2$ term. The same chain rule gives the radial estimate $1+O_{H^N}(e)$.

A final small translation kills the first harmonic. For precision, at center $p$ define the radial first coefficient by integrating $|X(\theta)-p|\exp(-i\alpha_p(\theta))\alpha_p'(\theta)/(2\pi)$, where $X$ is the parametrization and $\alpha_p=\arg(X-p)$. This map is $C^1$ in the center and the nearby curve, and its center derivative at the unit circle is the first coefficient of $-p\cdot(\cos\theta,\sin\theta)$, a real isomorphism. The implicit function theorem gives a unique small center of size $O(e)$ and preserves the radial estimate. Area now gives radius $r(ev)$ for some uniformly bounded $v\in X$. Any Euclidean symmetry of the centered reference fixes this unique nearby center (its image is nearby since the area centroid is $O(e)$ from the center and fixed by the isometry). It therefore acts orthogonally and preserves $f$, whose stabilizer is trivial.

We show that for some $c>0$ and all sufficiently small $e$, the competitor with $d\le ce^3$ can be placed in the slice ball of (5). Otherwise take $e\to0$ and $d/e^3\to0$ along a violating sequence. As $v$ stays bounded, $B_e(v)=Q(v)+O(e)$ uniformly by the Taylor remainder. The spectral data give

$$
Q(v)=B_e(v_*)+O(e+d/e^2)=O(e+d/e^2).
$$

Consequently the $Z$ component tends to zero in $H^N$. The $E$ component has a convergent subsequence, so $v$ converges strongly to some $g\in E$. Comparing every $A_j/e^2$ and $T_{n,l}/e^3$ evaluated on the two shapes gives equality of the leading data of $g$ and $f$. Thus $g$ is an orthogonal image of $f$ by Section 4. After this fixed orthogonal correction and a rotation tending to zero to enforce the gauge at mode two, the competitors lie in the ball, a contradiction. The same sequential argument is uniform on a sufficiently small closed parameter neighborhood inside $G$ with the same choice of constraints.

## 7. Conclusion, size of the class and sharpness

In (5), the absolute differences of the two $B_e$ values and of the two constraint vectors are bounded by $C d/e^2$ and $C d/e^3$ respectively. Since $|\lambda_*|\le Ce$, it follows that

$$
c_1\|v-v_*\|_{H^N}^2\le C(d/e^2+d^2/e^6).
$$

Multiply by $e^2$ and take square roots to obtain (1). In particular $d=0$ gives exact congruence. A constant full Dirichlet spectrum with multiplicities supplies all these equalities at each time, so the assertion for the entire family follows pointwise. A common dilation merely rescales every eigenvalue by the reciprocal squared scale.

For the parameter count fix a small $e$ and let $f$ vary on the rotation slice near one good profile. The prescribed low projection is exactly $ef$, the center is unique nearby, and the residual discrete rotation/reflection choices give no duplicates after shrinking the neighborhood. Indeed any congruence between these near-disks maps the chosen center to the other by the same centroid argument. This gives $2N-3$ local parameters modulo isometry at fixed area. To fix the perimeter too, let $f$ vary in a small patch of a unit sphere in that slice and solve for $e>0$. The perimeter expansion is

$$
L=2\pi+e^2\left(\tfrac12\int_0^{2\pi}((f')^2-f^2)\,d\theta+O(e)\right).
$$

The leading coefficient is positive and the remainder analytic. Taking the positive square root of the excess gives an equation with nonzero derivative at zero. The resulting patch at every sufficiently small positive excess has dimension $2N-4$, since normalizing the prescribed nonzero low projection recovers its direction.

Finally, for any fixed constructed drum the derivative of the finite data vector on the centered area and rotation slice has an infinite-dimensional kernel. Choose a nonzero real trigonometric polynomial $p$ in this kernel supported above $N$ by taking more independent modes than scalar data. The admissible radii $r(u_*+tp)$ stay smooth and strictly convex for small $t$, and their data differ by $O(t^2)$ by analyticity of the squared gaps and geometric formulas. The centered $H^N$ distance even after orthogonal alignment is bounded below by a positive multiple of $|t|$. Otherwise a sequence of aligning transformations with error $o(|t|)$ would converge subsequentially to a stabilizer of $f$, hence the identity. The unchanged second mode then forces their rotation angles to be $o(|t|)$, and the smoothness of $u_*$ makes their effect on it $o(|t|)$, contradicting $p\ne0$. This proves the stated sharpness for (1) at fixed $e$. The perturbations in this test are not isospectral.

## 8. An obstruction with freely varying high modes

This consequence does not require the starting domain to be a stationary completion. Keep a good profile $f$ with $f_2>0$, the choice of constraints and a fixed local gauge near $f$. For some $\delta,e_0>0$, take **any** smooth starting domain of radius $r(ew)$ with

$$
0<e<e_0,\qquad w\in E_0\oplus Z,\qquad \|w-f\|_{H^N}<\delta .
$$

After centering and orthogonal alignment, all smooth bounded connected isospectral partners have radius $r(ev)$ in one fixed small neighborhood of $f$ on this slice. There are a center $z_0\in Z$ with $\|z_0\|_{H^N}=O(e)$ and a scalar $R\ge0$, common to all those partners, such that their tails $z=\Pi_Z v$ satisfy

$$
(1-Ce)Q(z-z_0)\ \le\ R\ \le\ (1+Ce)Q(z-z_0). \tag{6}
$$

The center and scalar here are determined by the recorded data once the chart, $e$ and constraints are fixed. Moreover the tails lie on one level of a strictly convex function, and each tail gives at most one aligned shape. In particular there are at most two aligned possibilities on **any given affine line** in $Z$. A continuous isospectral family whose aligned tails stay on such a line is rigid. This allows a fixed arbitrary smooth high-frequency background plus a variable multiple of one arbitrary smooth high-frequency function in the chosen coordinates, with the low modes free to vary. The line must be common to the family.

**Proof.** Write $c=C_e(w)$. In a neighborhood of $(e,c,z)=(0,C_0(f),0)$ solve for the low modes by

$$
C_e(a(e,c,z)+z)=c,\qquad a(e,c,z)\in E_0 .
$$

The implicit function theorem applies by Section 5 and gives an analytic map. On a small convex ball in $Z$ define

$$
K(e,c,z)=B_e(a(e,c,z)+z).
$$

At $e=0$ this is identically $Q(z)$ for every nearby $c$, by (3). Analyticity on a sufficiently small product neighborhood gives a uniform bound
$\|D_z^2K- D^2Q|_Z\|_{\rm op}\le C e$ for positive $e$ there, by bounding the mixed derivative in $e,z,z$. In particular $K$ is strictly convex in $z$. The equation $D_zK=0$ has a unique solution $z_0(e,c)$ in this ball for all sufficiently near parameters, by invertibility at zero, the implicit function theorem and strict convexity. It is $O(e)$ uniformly since $z_0(0,c)=0$.

To justify the chart for every partner, first choose the preceding neighborhoods small enough for uniqueness, then decrease $\delta,e_0$. If no such choice sufficed, there would be $e\to0$, $w\to f$ and partners outside the chart in every alignment. The arclength estimates of Section 6 give bounded normalized $v$, since all heat deviations of $ew$ are $O(e^2)$. Equality $B_e(v)=B_e(w)\to Q(f)=0$ forces $\Pi_Z v\to0$. The same low-mode comparison as in Section 6 now gives convergence along a subsequence to $f$ after alignment, a contradiction. The chart gives a unique representative modulo congruence after shrinking it, by the center and stabilizer arguments in Sections 6–7.

Put $R=B_e(w)-K(e,c,z_0)$. Every partner satisfies $K(e,c,z)=B_e(w)$. Taylor expansion with integral remainder about $z_0$ and equivalence of $Q$ to the squared norm on $Z$ give (6). For a completion in Section 5 the reduced derivative vanishes by stationarity along the constraint surface, so $R=0$. For general $R$ strict convexity on each line gives the two-point bound, and a continuous path of congruence classes in a finite set is constant. Indeed the Hausdorff distance between compact closures minimized over rigid motions is a metric on these classes, and a smooth deformation is continuous in it.

For example, for a reference with $w=f$ exactly, the starting tail is zero, so (6) gives $R=O(e^2)$ and every aligned tail is $O(e)$ in the normalized variables. The low graph has bounded derivative in $z$, hence every aligned partner differs by $O(e^2)$ in the original radial $H^N$ norm. This comparison allows general smooth partners. The estimate leaves open whether the partners coincide. Strict convexity in the infinite-dimensional tail space permits curved paths on nonminimal levels, and the full deformation question remains open.
