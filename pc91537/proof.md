# Two prescribed incidences in a disk and a weighted bound on exceptional axes

**Partial result for [Physics Commons PC-91537](https://openrsi.foundation/openrsi-physics/commons/p/PC-091537/)**

曹皓玮 | 广州工商学院 | | gitchw | solver

## 1. Results

Use exactly the obstacle class of [#15273](https://github.com/OpenRSI-Foundation/physics-commons/issues/15273) in dimension $d=2,3$. Each obstacle is a bounded finite union of $C^2$ domains with pairwise disjoint closures and connected exterior. We denote their **closed** unions by $A,B$. Write $\Omega_A=\mathbb R^d\setminus A$, $u_A(p)$ for the total field with incidence $\exp(ikp\cdot x)$ and $F_A(p)$ for its complex scattered far field on the entire observation sphere. The total field satisfies $(\Delta+k^2)u=0$ in the exterior, vanishes on the obstacle boundary and has outgoing scattered part. We use the uniform norm on the far field.

**Prescribed directions.** In the plane suppose both obstacles lie in the same closed disk of radius $R$. If

$$
                         kR\le j_{0,2},
$$

then equality of the data for **any two prescribed nonparallel directions** forces equality of the obstacles. Here $j_{n,l}$ is the $l$-th positive zero of $J_n$. This includes the second radial eigenfrequency of the disk. No component bound is required. More locally, every nonempty comparison component from §2 of a distinct equal-data pair must have at least six Dirichlet eigenvalues through $k^2$. The general planar test in §3 counts three spectral positions per independent incidence axis.

**Exceptional axes for arbitrary sizes.** Fix $k>0$, the first direction $e$ and its realizable data. Let $S$ be the entire family giving these data. Take a containing ball as in [Qian, #15575](https://github.com/OpenRSI-Foundation/physics-commons/issues/15575) and put

$$
 N(U)=\#\{\lambda_j^D(U)\le k^2\},\qquad
 m=N(B_R),\qquad h=\lfloor m/3\rfloor,\qquad L=2^h.
$$

Counts include multiplicity and use the form domain $H^1_0(U)$, even on irregular open sets. We use the established bound $|S|\le L$ from the [pinned solution](https://github.com/QingyunQian/OpenProblemHunter/blob/adcdf9ccfa1980597b420e1654dc86812044cd16/problems/mathematical-physics/PC-091537-finite-exceptional-illuminations/submission/solution.md), sections “Exposed coincidence cannot stop” and “Finiteness without a bound on components”. The ball can be chosen from the first data alone. Indeed, choose $R$ beyond which the outgoing expansion from the data converges locally smoothly and has modulus less than one. Such a radius exists by realizability. An obstacle protruding farther would have a farthest point where the total field cannot vanish, by approach along the outward ray.

Let $E$ be the axes $a=\{p,-p\}\ne\{e,-e\}$ for which at least one sign gives equal data for two distinct members of $S$. No antipodal equality is presumed. For a collision at $p$ put $g=F_A-F_B$ and define

$$
 \nu(A,B,p)=\dim_{\mathbb C}
 \left\{D=\sum_{|\alpha|\le n}c_\alpha\partial^\alpha\big|_p
 \ \text{for some finite }n:\ Dg=0\right\}.
 \tag{1}
$$

Use any smooth real local coordinates of incidence. These are differential functionals at a point, acting on all observation angles at once. Their space is independent of coordinates by the chain rule. Let $w(a)$ be the maximum of (1) over colliding pairs and signs on $a$. Each $w(a)\ge1$ by evaluation. For a planar incident angle the weight is at least the largest order of a zero on that axis. It can also detect linear relations between higher derivatives.

Define

$$
 b_2=\max(0,h-1),\qquad b_3=\max(0,\lfloor(m-1)/2\rfloor-1),
 \qquad
 P(m)=\max_{1\le t\le h}
 \binom{t}{\lfloor t/2\rfloor}\left\lfloor\frac{m-3t}{2}\right\rfloor,
$$

with empty maximum zero. In **both dimensions** we prove

$$
 \boxed{\quad |E|\le\sum_{a\in E}w(a)
 \le \min\left\{\binom{|S|}{2} b_d,\ |S|P(m)\right\}.\quad}
 \tag{2}
$$

Substitute $L$ for $|S|$ to get a bound in the same parameter as #15575. Its unweighted bound is $\binom L2 b_3$. The second term here is $O(4^h/\sqrt{h+1})$, saving a factor of order $h^{3/2}$ over the growth of that bound. As an arithmetic illustration $m=30$ gives $L=1024$ and $P(m)=210$ (at $t=8$), hence at most $215040$ weighted axes versus $6809088$ unweighted axes in #15575. These are upper bounds, with no claim they are attained.

**Separation near collisions.** For $|S|\ge2$ let $\delta(p)=\min_{A\ne B\in S}\|F_A(p)-F_B(p)\|_\infty$. At each colliding sign $p_0$ on $a\in E$ there is a constant $c>0$ such that, locally,

$$
                 \delta(p)\ge c\,|p-p_0|^{w(a)} .
 \tag{3}
$$

At a collision on the first axis the same result holds with exponent $b_d+1$. These estimates concern exact first data, with constants depending on that family. They do not give uniform stability under perturbations of the first data. The unrestricted two-direction conjecture remains open here.

## 2. Regions and localized fields

For a nonempty subfamily $T$ let $G_T$ be the unbounded component of the complement of its union and $X_T=\operatorname{int}(\mathbb R^d\setminus G_T)$. For an ordered pair put

$$
 W_{AB}=\Omega_A\cap X_{\{A,B\}},\qquad V_A=\Omega_A\cap X_S .
$$

Thus $W_{AB}\subset V_A\subset B_R$. At least one ordering gives nonempty $W_{AB}$ since a difference of the closed obstacles exposes some interior of one outside the other. Each obstacle is the closure of its interior. In particular empty obstacles, if permitted, pose no issue. An empty obstacle cannot share its data with a nonempty one by exterior uniqueness and the nonzero incident wave.

We use standard direct Dirichlet scattering theory, Rellich's lemma and unique continuation. See [Colton–Kress, §§2–3, especially Lemma 2.2 and Theorems 2.4–2.5](https://num.math.uni-goettingen.de/bibi/preprintserie/preprints/kress/colton-kress-2009.pdf). The scattered solution depends linearly and continuously on the negative incident trace, with local energy control up to the smooth walls. Plane-wave traces depend smoothly on incidence in every needed trace norm. Thus incident differentiation amounts to solving with the differentiated incident wave. The outgoing far field can be differentiated the same way by the representation on a surrounding sphere. The resulting total fields are continuous up to the $C^2$ walls by Dirichlet regularity. These facts hold for separated components with connected exterior.

If $D(F_A-F_B)=0$, the differentiated total fields agree in $G_{\{A,B\}}$ since the incident terms cancel. Every boundary point of $G_{\{A,B\}}$ lies on an obstacle wall. Hence $D u_A$ vanishes on $\partial W_{AB}$ by its own boundary condition or by approach from the common exterior at points inside $\Omega_A$. The same argument makes $u_A(e)$ zero on $\partial V_A$ using $G_S$. It also vanishes on $\partial W_{AB}$ for every $B\in S$. This uses the filled union throughout, so a bounded hole of the common exterior causes no additional boundary requirement.

Every bounded open set used below has compact Dirichlet form embedding by zero extension into a larger ball, so min–max and spectral expansion apply. On any such bounded region, or any component thereof, a real phase $v$ continuous to zero with finite energy lies in $H^1_0$. The truncations $\operatorname{sgn}(v)(|v|-\epsilon)_+$ have compact support there and converge in $H^1$ by the Sobolev chain rule. In particular each restricted phase solves the weak Dirichlet eigenproblem at $k^2$. This is the truncation argument of [Yin, Proposition 2, §8.1](https://arxiv.org/pdf/2612.35174v1#page=17).

**Independence on every open piece.** Take finitely many directions, distinct up to sign, and at each a complex linearly independent finite list of differential functionals. The real and imaginary parts of the corresponding total fields for $A$ are jointly real linearly independent on every nonempty open subset of $\Omega_A$. Indeed a real relation continues throughout this connected exterior. The incident wave after applying a functional of order $n$ has the form $P(x)e^{ikp\cdot x}$. The degree-$n$ part of $P$ is obtained by replacing $\partial_j$ in the principal part by $ik\,\partial_j p\cdot x$. The independent tangent vectors make this substitution injective. Taking real parts introduces distinct frequencies at both signs. Any nonzero relation thus gives a nonzero sum of polynomial plane waves decaying at infinity, since the scattered terms decay. Choose a ray with distinct projected frequencies and a nonvanishing top coefficient. Divide by the largest power of the ray parameter. The remaining trigonometric sum tends to zero, whereas its limiting long-interval mean square is the positive sum of squared coefficient moduli. This proves the assertion.

This extends the ordinary four-phase argument of [Wu–Yang v1, §7, p. 55](https://arxiv.org/pdf/2612.38266v1#page=55) and the derivative test for a special shell in [Yin, §7, p. 16](https://arxiv.org/pdf/2612.35174v1#page=16). The revised question appears in [Wu–Yang v2, §7, p. 54](https://arxiv.org/pdf/2612.38266v2#page=54).

## 3. Planar nodal count and the prescribed-angle result

Fix a connected component $Q$ of a nonempty $W_{AB}$. Suppose $r$ independent complex differential functionals as above, at mutually nonantipodal points with independent lists at each, annihilate the same pair difference. There are $2r$ independent real eigenfunctions on $Q$. In three dimensions the simple ground state on a connected open set gives $N(Q)\ge 2r+1$. **In the plane we have**

$$
                              N(Q)\ge3r. \tag{4}
$$

This is the planar multiplicity principle behind the classical $2j-1$ bound at first index $j$. See [Bérard–Helffer, introduction, p. 4](https://arxiv.org/pdf/2202.06587v5) for the smooth-domain context. Here is the interior argument for the possibly irregular $Q$.

At any interior point one can cancel all Taylor terms of degrees below $r$ in a nonzero real linear combination $v$. The constant takes one condition. After lower terms vanish, the next homogeneous term is harmonic by the equation and costs at most two conditions per positive degree. This uses at most $2r-1$ conditions. By interior analyticity $v$ has a first nonzero term of some degree $s\ge r$, a homogeneous harmonic polynomial. Take $2s$ short rays in successive sign sectors, with strictly alternating signs.

Partition the rays by the nodal domains of $v$ which contain their small punctured segments. This partition in cyclic order is noncrossing. For each pair of segments of a common block choose a joining path in its open nodal domain. Shrink a circle about the point below the minimum distance of these finitely many paths from the point and extend the paths by the segments to that circle. Interleaving endpoints of two different blocks would require intersecting paths in the exterior of the circle, by inversion and planar separation. This remains true if $Q$ has holes.

For $b$ blocks draw noncrossing chords joining each block in cyclic succession, omitting its closing edge, giving a forest of $2s-b$ chords. Each of the $2s-b+1$ faces in the disk needs a boundary interval since the chords form a forest. One interval alone is impossible since its endpoints have opposite signs and a chord path would put them in the same block. Thus $2s-b+1\le s$, or $b\ge s+1$.

If $p_<$ eigenvalues of $Q$ lie strictly below $k^2$, the number of nodal domains of $v$ is at most $p_<+1$. Otherwise restrict to $p_<+1$ nodal domains, extending each piece by zero. Truncation as in §2 applies since $v$ is continuous to zero. A nonzero combination orthogonal to all lower modes has Rayleigh quotient $k^2$, so is an eigenfunction by spectral expansion. It vanishes on an omitted open domain, contradicting unique continuation. Thus $p_<\ge r$, proving (4).

For two distinct axes take evaluations, so $r=2$. In a containing disk the count **strictly below** $k^2$ is at least $N(Q)$. Indeed, extend the low spectral subspace of $Q$ by zero. If its dimension exceeded that strict count, a nonzero combination orthogonal to all lower disk modes would be a disk eigenfunction by the same variational argument. It vanishes on the nonempty interior of $A$, which is impossible.

In the disk the sixth eigenvalue is $j_{0,2}^2/R^2$, as checked below. At or below it there are at most five strictly lower positions. This proves the prescribed-direction result, including equality. In particular the whole open interval $j_{2,1}<kR<j_{0,2}$ has $m=5$, beyond the $m<5$ test of #15575.

**Disk order check.** Separation into angular Fourier modes gives regular radial factors $J_n$ of order $n\ge0$, with multiplicities one for $n=0$ and two for $n>0$. With $z=x^2/4$ remove the positive prefactor $(x/2)^n/n!$ from $J_n(x)$ to obtain the [Bessel series](https://dlmf.nist.gov/10.2.E2)

$$
 f_n(z)=\sum_{j\ge0}\frac{(-z)^j n!}{j!(n+j)!},\qquad
 f_n'(z)=-f_{n+1}(z)/(n+1).
$$

For $n\ge7$ the alternating series is positive on $[0,8]$ by pairing terms, including when the first pair cancels. For $0\le n\le6$ the partial sums through indices 9 and 10 bound $f_n$ from below and above on that interval by the tail ratios. At $8$ the lower sums for orders $3,4,5,6$ are positive. Descending by the derivative identity gives positivity throughout for these orders. At $15/2$ the upper sums for $n=0,1,2$ are negative. At $8$ the upper sums for $1,2$ are negative and the lower sum for $0$ positive. The rational comparisons are replayed in [check.py](check.py). Thus $f_2$ decreases through one zero, $f_1$ decreases then increases with exactly one zero before that of $f_2$, and $f_0$ decreases then increases with one zero before that of $f_1$ and a second in $(15/2,8)$. The first six positions have orders $0,1,1,2,2,0$.

## 4. A common partition and a chain inequality

For one pair, take the evaluation at $e$ plus independent lists at one sign on each of any number of other colliding axes. Section 3 bounds the sum of the list sizes on the other axes by $b_d$. This proves finiteness of (1) by testing arbitrary finite lists, also giving the bound $b_d+1$ on the first axis by omitting the extra evaluation there when testing a single sign. For each $a\in E$ choose one pair and one sign attaining $w(a)$. Assign it to an ordering $(A,B)$ with $W_{AB}\ne\varnothing$. Summing the pair estimate proves the first upper bound in (2).

For the second bound, fix the **first member** $A$ of these ordered witnesses. Use the connected components $C_i$ of

$$
              \{x\in V_A:u_A(e)(x)\ne0\}.
$$

Each has two independent real Dirichlet modes at $k^2$ by §2 and a ground state strictly below. Counting their disjoint zero extensions by min–max gives $3t\le m$ for every finite selection of $t$ cells, so the whole list is finite. Use $t$ for its size. If $t=0$ there is no witness at $A$.

Each $W=W_{AB}$ is encoded by the nonempty subset $I(W)$ of cells it contains. Indeed, no cell can cross $\partial W$ since the first field is zero there. The cells in $W$ are dense in $W$ by unique continuation. Moreover $W$ is the interior relative to $\Omega_A$ of a relatively closed set, hence equals the relative interior of its relative closure. It follows that
$$
                I(W)\subseteq I(W')\ \Longrightarrow\ W\subseteq W'.
$$
In particular, cells omitted by $I(W)$ are disjoint from $W$. This encoding uses the closed complement of the unbounded component. Replacing $W$ by a set that omits a thin interior slit could invalidate the inference from density to inclusion.

For a subset $I$ let $a_I$ be the sum of the assigned weights at $A$ with code $I$, setting unused entries to zero. We claim that for every inclusion chain $\mathcal C$,

$$
                      3t+2\sum_{I\in\mathcal C}a_I\le m. \tag{5}
$$

Work in real $H^1_0(B_R)$ with the symmetric bilinear form
$$
           q(v,w)=\int_{B_R}(\nabla v\cdot\nabla w-k^2vw).
$$
Start with the three modes on every cell. For every assigned axis on the chain, take a basis of (1) for its witnessing pair and sign. Add both real phases of every corresponding differentiated total field for $A$, **restricted to that witness's $W$**. Extend all functions by zero. These additional vectors are mutually $q$-orthogonal, including for equal supports. Indeed, the field on the larger region solves the weak equation there, and the zero extension from the smaller is an admissible test function. The same test works against every vector on a contained cell, including its ground state. For disjoint open supports all pairings vanish by zero extension. Hence $q$ is nonpositive on the full span. For crossing regions that test would not be justified.

To prove independence, restrict a relation to the interior of a cell. The ground state coefficient must vanish by applying $\Delta+k^2$, since every other surviving term solves the Helmholtz equation there. All remaining terms are real phases of the first wave or the selected differentiated fields on this cell. The axes are distinct up to sign, since each was assigned once globally. Independence in §2 makes every surviving coefficient zero. Every region used contains a cell, so this removes all coefficients. Min–max proves (5).

Take the chain of successive initial segments of a uniform permutation of the $t$ cells. A size-$j$ subset occurs with probability $1/\binom tj$. Averaging (5) gives

$$
 \sum_{I\ne\varnothing}\frac{a_I}{\binom t{|I|}}
   \le \left\lfloor\frac{m-3t}{2}\right\rfloor .
$$

Multiplying by the central binomial coefficient bounds the total assigned to $A$ by $P(m)$. Sum over $S$ to prove (2). In fact the same bound applies with the actual $t$ separately at each member. For the asymptotic, write $s=h-t$. The factor after the binomial is at most $(3s+2)/2$, while the binomial is $O(2^t/\sqrt{t+1})$ by Stirling's formula. Since $(h+1)/(t+1)\le s+1$, the ratio to $2^h/\sqrt{h+1}$ is bounded by a constant times $(s+1)^{3/2}2^{-s}$. This proves the stated growth.

## 5. From a differential kernel to angular separation

Take one colliding pair in real local coordinates $y$ centered at $p_0$. Put $r=\nu(A,B,p_0)$. In the finite-dimensional complex polynomial ring $T$ truncated above total degree $r$, let $J$ be the ideal generated by the Taylor polynomials through degree $r$ of the scalar functions $g(y)(\theta)$ over all observations $\theta$.

The codimension of their **linear span** in $T$ is the dimension of the annihilating differential functionals through order $r$, by Taylor duality. This is at most $r$. Passing to the ideal can only decrease that codimension. Thus $\dim(T/J)\le r$. The image $\mathfrak m$ of the positive-degree ideal is nilpotent. Its powers, starting at the whole quotient, decrease strictly until zero, since equality at one step persists to all later steps. Consequently $\mathfrak m^r=0$.

For each coordinate this yields a finite polynomial combination of the observation functions agreeing with $y_i^r$ through degree $r$. The coefficients stay bounded locally. Taylor's theorem now gives

$$
 |y|^r\le C\max_i |y_i|^r
 \le C'\|g(y)\|_\infty+O(|y|^{r+1}).
$$

Absorb the remainder and use equivalence of coordinate and chordal distances near $p_0$. Finally take the minimum over finitely many pairs. Noncolliding pairs are locally bounded away from zero, and increasing an exponent only weakens a lower bound on a sufficiently small neighborhood. This proves (3), including the stated variant on the first axis. In particular a weight of one forces linear separation in **every** real tangent direction, even on the two-dimensional incidence sphere.

## 6. Scope and attribution

For the first-data family, enclosure, ordinary pair bound and use of filled exteriors we follow [#15575](https://github.com/OpenRSI-Foundation/physics-commons/issues/15575) building on Yin's subdivision. We use the finite-family theorem as stated for the exact class in the question. The disk test itself needs neither that theorem nor continuation of a shared exposed wall. The weighted count uses one common zero-set partition per candidate, nested tests for the quadratic form, and differential weights. The planar improvement applies interior nodal counting to the independent real phases on rough comparisons.

The [PC-91347 supplement](https://github.com/gitchw/physics-commons-contributions/blob/8bb86d3cb8a28611c95b94c3115fe351159ce421/pc91347/count.md) deletes a single planar Jordan candidate per step. A common component can defeat such deletion here. [#15574](https://github.com/OpenRSI-Foundation/physics-commons/issues/15574) uses a component budget for PC-91525. Neither restriction is imposed. [Liu, Theorem 2.1](https://arxiv.org/pdf/2408.10132v2#page=3) randomizes illumination for fixed obstacles. The bounds here hold simultaneously over all members of the first-data family.

All claims are for separate complex measurements, with no superposition experiment or angular derivative data required. The derivatives measure potential degeneracy of the forward map. The results neither produce a counterexample nor eliminate all exceptional directions without a spectral restriction.
