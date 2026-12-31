# Creating simple prime-period orbits by changing one fixed-point action

**Physics Commons PC-2987 · Partial result**

## 1. Statement

Let $(M^{2n},\omega)$ be closed and connected, $n>0$. Put $b=\sum_j b_j(M;\mathbb Q)$. Use the spherical area group $G=\omega(\pi_2 M)$ and the field

$$
K=\left\{\sum_{g\in G}a_g T^g : a_g\in\mathbb Q,\quad
\#\{g<R:a_g\ne0\}<\infty\text{ for every real }R\right\}.
$$

Write $v$ for the least exponent, $v(0)=+\infty$, and $\nu=-v$. For vectors use the maximum of $\nu$ on coordinates in an ordinary rational homology basis. Fix an integral class $D\in H^2(M;\mathbb Z)$, possibly zero. On even homology over $K$, use the small quantum intersection product with the contribution in spherical class $A$ weighted by

$$
3^{\langle D,A\rangle}T^{\omega(A)}.
$$

We denote this algebra by $R_D$. The weight is an ordinary divisor deformation. The base field and the choice of coefficients matter.

**Theorem.** Suppose multiplication by some $u\in R_D$ has a minimal polynomial over $K$ with an irreducible factor of degree $m>1$. Then the maps in $\mathrm{Ham}(M,\omega)$ with infinitely many distinct simple periodic orbits contain a countable intersection of $C^\infty$ open dense subsets.

Here is a stronger local conclusion. There is a constant $C\ge0$ depending only on the algebraic data. Suppose for an integer $k\ge1$ that

$$
\mathrm{Fix}(\phi^k)=\mathrm{Fix}(\phi),\qquad
\#\mathrm{Fix}(\phi)=b,\qquad \phi^k\text{ is nondegenerate}. \tag{1}
$$

For at least $m$ of those points $x$, the following holds. Choose any smooth $0\le f_x\le1$ equal to one near $x$ and zero near every other fixed point. Let $\psi_x^s$ be its Hamiltonian flow. For every $s>0$ with $ks>C$,

$$
\mathrm{Fix}((\phi\circ\psi_x^s)^k)\setminus\mathrm{Fix}(\phi)\ne\varnothing. \tag{2}
$$

The eligible points may depend on $k$. If (1) holds for all $k$, fix one such function at each point. For every sufficiently large prime $k$ one may take $s=(C+1)/k$, obtaining a new orbit of **least period** $k$. The maps in this conclusion can depend on $k$. The final genericity argument is separate.

**Applications.** For the product symplectic form, the theorem applies to $X\times Y$ with $Y$ any closed connected symplectic manifold, including a point, and either of the following factors $X$.

- $X=\mathbb{CP}^d$, $d\ge1$, with line area $a>0$. One can take $m=d+1$ and $C=2da/(d+1)$.
- $X$ the standard one-point symplectic blowup of $\mathbb{CP}^2$, with line area one and exceptional area $0<\mu<1$. One can take $m=3$, $C=4/3$ for $\mu<1/3$, and $m=4$, $C=3(1+\mu)/2$ for $\mu\ge1/3$.

The diffeomorphism need not preserve the factors. Even the blowup alone, for $\mu\ne1/3$, has minimal Chern number one, even complex dimension, torsion-free even cohomology and a nonmonotone form. No discreteness of the period group is assumed. A common rescaling of the form scales the area bounds accordingly.

## 2. Floer inputs and coefficients

We use contractible Hamiltonian Floer homology, graded by parity. Our sign convention is $\iota_{X_H}\omega=-dH$, with action $\int H\,dt-\int w^*\omega$ for a capped loop with disk $w$. Recapping by area $g$ multiplies by $T^g$. The filtration level of a chain in a chosen capped basis is

$$
\ell_H\left(\sum_x a_x x\right)=\max_x(\mathcal A_H(x)+\nu(a_x)).
$$

Use [Usher, §§2–3](https://arxiv.org/pdf/1006.5390), especially (3) and its divisor specialization, (15)–(18), Propositions 3.9 and 3.13. We specify the coefficient issue because an extension to an algebraically closed field could destroy the hypothesis.

Take a closed real form $\theta$ representing $(\log 3)D$ and turn off every higher-codimension insertion. In the cited formulas the extra weight of a cylinder or cap $S$ is $\exp\int_S\theta$. Choose one reference disk $w_x$ per orbit and use the basis $e'_x=\exp(\int_{w_x}\theta)e_x$. A cylinder from $x$ to $y$ now has extra weight

$$
\exp\left(\int_{w_x}\theta+\int_S\theta-\int_{w_y}\theta\right)
=3^{\langle D,[w_x\#S\#(-w_y)]\rangle}.
$$

For a PSS cap only the output disk is subtracted. For a pair of pants the two input disks are added and the output disk subtracted. Thus the weights in these bases are rational, including for distinct classes with the same area, and all basis changes have valuation zero. The remaining signed virtual counts are rational. The product weights on closed spheres are exactly those of $R_D$. The unused incidence cycles in Usher's Definition 3.3 may be chosen disjoint from the finitely many orbit loops in each comparison, by their codimension at least four. No incidence conditions occur with the present deformation.

Consequently the chain maps used below are defined over $K$ and their identities can also be checked after extending to Usher's complex-coefficient Novikov field. The PSS isomorphism descends by linear algebra over a field extension. In particular the dimension bound for nondegenerate fixed points is $b$. If there are exactly $b$ fixed points then all are contractible for the chosen path, the chain dimension is $b$ and the differential vanishes. In that case each class has a unique chain and its spectral invariant $c_H(a)$ is precisely the level of that chain, unchanged by scalar extension. We only need spectral invariants at such endpoints. We use

$$
c_H(r*a)\le c_H(a)+\nu(r) \qquad (r*a\ne0). \tag{3}
$$

This follows from the triangle inequality with the zero Hamiltonian and $c_0(r)=\nu(r)$, by Proposition 3.13(i),(iii),(v),(vi). Removing a time reparametrization or a zero segment leaves the normalized path class unchanged and preserves the integral of the mean. We allow unnormalized Hamiltonians throughout. A time-dependent constant just shifts every level by its integral.

## 3. Uniform comparison inside a simple module

Let $p$ be the chosen irreducible factor and $U$ multiplication by $u$. By minimality $p(U)$ has nonzero kernel. Indeed, if the minimal polynomial is $p q$, then $q(U)$ has nonzero image in that kernel. Take $w\ne0$ there and put

$$
L=K[z]/(p),\qquad W=K[U]w\subset R_D.
$$

The map $h\mapsto h(U)w$ identifies $L$ with $W$ as a $K[z]$-module, since the annihilator of $w$ is $(p)$. In particular $\dim_K W=m$. We do not require an algebra decomposition of $R_D$.

Extend $v$ to $L$. For completeness, a valuation ring dominating the valuation ring of $K$ in $L$ exists by [Stacks, Lemma 10.50.2](https://stacks.math.columbia.edu/tag/00IA). It restricts to the original ring since the inverse of any excluded nonzero element of $K$ lies in its maximal ideal. The value group has finite index over the old one by [Stacks, Lemma 15.127.2](https://stacks.math.columbia.edu/tag/0ASF), so retains a real realization by division. Write $\nu_L=-v_L$.

Represent $h\in L$ by its unique polynomial of degree below $m$ and set $r(h)=h(u)$ with this representative. There is a finite $B\ge0$ such that

$$
\nu(r(h))\le \nu_L(h)+B. \tag{4}
$$

Indeed $K$ is complete for $\exp(-v)$, since below every exponent cutoff the coefficients of a Cauchy sequence eventually stabilize, with finite support there. The norm $\exp(-v_L)$ controls the maximum coefficient norm in the power basis. To see this inductively, the span of the preceding basis elements is complete by the induction hypothesis and hence closed. The next basis element has positive distance from it. Dividing a linear combination by its last nonzero coefficient bounds that coefficient in terms of the norm of the sum. Subtract the last term and apply induction. Evaluation at $u$ is bounded in the coefficient norm since there are just $m$ fixed powers. This proves (4), also for dense $G$.

For nonzero $a,b'\in W$, take $h\in L^\times$ carrying $b'$ to $a$. Then $r(h)*b'=a$ and $r(h^{-1})*a=b'$. For any two minimal endpoints $H_0,H_1$ as in §2 set $\Delta(a)=c_{H_1}(a)-c_{H_0}(a)$. Applying (3) at opposite endpoints gives

$$
\Delta(a)-\Delta(b')
\le \nu(r(h))+\nu(r(h^{-1}))\le 2B. \tag{5}
$$

Only the actions on $W$ must be inverse. Set $C=2B$.

## 4. An extremal term of the continuation map

Suppose (1) holds. Run a smooth pulse with Hamiltonian $s\beta(t) f_x$ in the first part of a unit time interval, then a reparametrized Hamiltonian for $\phi$ in the remaining part. Here $\beta\ge0$ is supported in the interior of the first part with integral one. Make the concatenation smooth by using functions flat near the junctions. Repeat the interval $k$ times and rescale to period one. Denote the result by $H_1$ and the version with the pulse omitted, keeping the waiting intervals, by $H_0$. Thus $H_0$ is independent of $x$ and

$$
H_1-H_0\ge0,\qquad
\int_0^1\max_M(H_1-H_0)\,dt=ks.
$$

The $b$ old points give the same loops and linearized flows for both Hamiltonians. On the pulse intervals they are stationary. Their action changes are $ks$ at $x$ and zero elsewhere, using the same caps. If (2) fails, both endpoints have exactly these $b$ nondegenerate generators. In particular the differentials vanish. No regularity of the intermediate time-one maps is needed.

A *carrier* here means any underlying orbit whose coefficient attains the maximum in the level of the unique PSS chain. Ties are allowed. We claim that for any nonzero class $a$:

1. If $x$ is a carrier at $H_0$, then $\Delta(a)=ks$.
2. If an orbit other than $x$ is a carrier at $H_1$, then $\Delta(a)=0$.

For the first assertion use the continuation equation for $H_\sigma=H_0+\chi(\sigma)(H_1-H_0)$, with $\chi$ increasing from zero to one and constant on the ends. Take the auxiliary Hamiltonian in Usher (15) to be zero. For a contributing trajectory from a capped generator $\bar y$ to $\bar z$, the energy identity is

$$
\mathcal A_{H_1}(\bar z)-\mathcal A_{H_0}(\bar y)
=\int_{\mathbb R\times S^1}\chi'(\sigma)(H_1-H_0)(t,u(\sigma,t))\,d\sigma\,dt-E
\le ks.
$$

Here $E$ includes bubble energies for a stable configuration and the energy of any breaks. Equality requires zero total energy. Thus there is no nonconstant bubble or nontrivial break, and the cylinder is independent of $\sigma$. A trivial cylinder on the chosen orbit exists, has unchanged cap, and realizes equality. It has coefficient $\pm1$. To check this last point, take the almost complex structure independent of $\sigma$ along the orbit. The Hamiltonians have identical germs there up to time constants. The linearized operator is $\partial_\sigma+A$ with $A$ the same invertible self-adjoint asymptotic operator at both ends. Its kernel and cokernel vanish by the spectral decomposition. The isolated cylinder has trivial stabilizer, no marked constraints and weight one. The same argument works for each unchanged orbit in the reverse comparison.

These are the usual unperturbed-support and regular-point properties of continuation counts. In virtual language an empty compactified moduli space contributes zero, and a compactified space consisting of this one regular point has its oriented point count. See [Usher, *Boundary depth*, §2, especially (3)–(4) and the identity continuation discussion](https://arxiv.org/pdf/0903.0903) for the corresponding facts with the opposite Hamiltonian convention. Here the concrete energy identity is [Usher (17)](https://arxiv.org/pdf/1006.5390). The auxiliary data can be fixed along the common loops, or one can use the regular local chart there. Divisor weights introduce no additional marked points.

No other input at or below the maximal input level can cancel this term. A contribution at its output level would also have equality, hence the identical capped input. This applies coefficient by coefficient even when $G$ is dense, by Novikov finiteness. Continuation takes the PSS class to the corresponding PSS class and there are no boundaries. This proves assertion 1. In reverse the maximum possible increase is zero and every other old orbit realizes it by its trivial cylinder. Applying the same argument proves assertion 2.

Now let $I$ be the set of all carriers of nonzero classes in $W$ at $H_0$. Projection of these PSS chains onto the coordinates in $I$ is injective, since every nonzero chain in this subspace has a carrier. Thus $|I|\ge m$. For each $x\in I$ choose a class $a$ carried there. If (2) fails for this $x$, the single $x$-coordinate of the PSS map at $H_1$ has a nonzero kernel on $W$ since $m>1$. Take $b'\ne0$ in that kernel. It has a carrier other than $x$. The two assertions give $\Delta(a)-\Delta(b')=ks$, contradicting (5) for $ks>C$. This proves (2).

## 5. Least periods and the smooth topology

When (1) holds for all $k$, the maps $\phi\circ\psi_x^{(C+1)/k}$ approach $\phi$ smoothly, uniformly over the finite list of chosen functions. They have no new fixed points for large $k$. Indeed the old fixed points are nondegenerate and unchanged on fixed neighborhoods, and on the compact complement the displacement of $\phi$ has a positive minimum. For prime $k$ a new point of (2) therefore has least period $k$. All its $k$ points count as one orbit.

To prove genericity, let $\mathcal O_N$ consist of maps with at least $N$ different simple cycles nondegenerate at their least periods. This is open by persistence, using disjoint neighborhoods of the finitely many distinct points of the selected cycles. In both choices below use a dense residual set $\mathcal G$ of strongly nondegenerate maps (all iterates nondegenerate) with **simple spectrum at each least-period return**. Here are the extra details of this choice.

For any bounded range of periods, use the standard smooth generic nondegeneracy theorem for Hamiltonian maps, as in [Ginzburg–Gürel, §§1–2](https://arxiv.org/pdf/0908.3286) and [Sugimoto, §§2–3](https://arxiv.org/pdf/2102.02513). The resulting finite-period condition is open by compactness, with only finitely many cycles. At one point of each cycle independently, the cut-off quadratic perturbation described below varies its return derivative over an open set in the symplectic group while keeping the cycle. Avoid the characteristic-polynomial discriminant locus. This is a proper analytic subset, as diagonal symplectic matrices with distinct reciprocal entries show. Keep the finite-period nondegeneracy by smallness. Simplicity is open on the continued cycles, and compactness excludes new cycles in this bounded range. Intersect these open dense sets over all bounds to get $\mathcal G$. Strong nondegeneracy alone would allow repeated irrational unit multipliers.

Start in any nonempty smooth open set with a map in $\mathcal G$. At a nonhyperbolic return the simple unit multipliers give the local perturbation step of [Ginzburg–Gürel, §2.4](https://arxiv.org/pdf/0908.3286). Specifically, [Sugimoto, Theorem 3.1 and the discussion following Example 3.1](https://arxiv.org/pdf/2102.02513) allow one to arrange nonresonance through order four and the nondegeneracy of the cubic normal form by a further arbitrarily small perturbation. Neither jet condition is inferred from strong nondegeneracy. The simple nonreal unit pairs persist, and the conditions hold on a neighborhood where the local theorem gives infinitely many periodic points. This is a statement about the symplectic return germ. The perturbation can be realized on a single leg of the orbit by cutting off the small local Hamiltonian isotopy in a Darboux ball disjoint from the other legs. Thus this use does not require contractibility of the original orbit. Choose a strongly nondegenerate map there to obtain arbitrarily many nondegenerate cycles.

We need only consider a map with finitely many periodic points, all hyperbolic. Take a common multiple of all least periods and double it. Each fixed point of that iterate has local Lefschetz sign $(-1)^n$: the real stable space has dimension $n$, the stable block contributes positively to $\det(I-P)$, and on the unstable block the determinant of the return map $P$ is positive after squaring. Factoring out $-P$ on that block gives the stated sign. Hence the number of all periodic points is $|\chi(M)|\le b$, since the iterate is isotopic to the identity. Already the original map has at least $b$ contractible fixed points by PSS. Thus every periodic point is fixed, there are exactly $b$ of them, and (1) holds for every $k$.

Choose a sufficiently large prime and apply (2) inside the given open set. Even if the new cycle is degenerate, one can preserve the cycle and make it nondegenerate by a further arbitrarily small Hamiltonian perturbation. Postcompose in a Darboux ball about a single cycle point, avoiding the other points of the cycle and all old fixed points. A cut-off quadratic Hamiltonian centered there realizes any symplectic derivative near identity by the local exponential map. Multiplying the return derivative by such a matrix can avoid eigenvalue one, since the vanishing locus of $\det(I-P)$ has empty interior in the connected real analytic symplectic group. Thus an open subset now has at least $b+1$ persistent cycles.

Choose a map in $\mathcal G$ in that subset. If it still has finitely many periodic points, they cannot all be hyperbolic by the preceding count. The local perturbation step applies. This proves density of every $\mathcal O_N$. Their intersection is the required residual subset of the Hamiltonian diffeomorphism group itself. For a disconnected space a result on one positive-dimensional component suffices by taking the product with the unrestricted groups on the other components.

## 6. Examples and quantitative bounds

We give the algebra over the **full** period group of the product. Let $D$ come from $X$. Multiplying classes from $X$ crossed with the fundamental class of $Y$ gives an embedded copy of the weighted algebra of $X$ after scalar extension. Indeed the genus-zero three-point product formula factors each contribution with fixed projected classes. The divisor weight depends only on the first projection and the area is additive. The unit on the second factor has square the unit. See [Hirschi–Swaminathan, Theorems 1.3 and 7.1, Corollary 7.2](https://arxiv.org/pdf/2212.11797) and the quantum homology inclusion preceding [Entov–Polterovich, Theorem 1.5](https://arxiv.org/pdf/0704.0105). This uses the standard rational quantum product and its Künneth formula. No product formula for equivariant operations is required.

We use the following elementary way to certify a field factor. Allow more exponents in an auxiliary series field and an algebraic extension of the rational coefficient field. If a polynomial relation for $u$ has a root $z$ of least exponent $r$ with leading coefficient of rational degree $m$, then

$$
v\left(\sum_{j=0}^{m-1}h_j z^j\right)
=\min_{0\le j<m}\{v(h_j)+jr\},\qquad h_j\in K. \tag{6}
$$

At the smallest exponent the sum of leading coefficients cannot vanish by rational independence of the first $m$ powers. In particular $[K(z):K]\ge m$. In each case below we also have an upper bound $m$ and the displayed relation is the minimal polynomial of $u$ (possibly reducible). Its degree equals that of the multiplication operator's minimal polynomial because one can evaluate on the unit. Thus the minimal polynomial of $z$ supplies the required factor. From (6) we can take in (4)

$$
B=\max_{0\le j<m}\{\nu(u^j)+jr\}. \tag{7}
$$

### Projective space

Use the hyperplane divisor for $D$ and its homology class for $u$, crossed with $[Y]$. The usual relation is given in [Ginzburg–Gürel, Example 2.1](https://arxiv.org/pdf/1208.1733). The coefficient of the line is $+1$ over the rationals, from the unique line through two general points with its intersection with a general hyperplane. Lower powers are the classical linear spaces by degree. Thus for $m=d+1$,

$$
u^m=3 T^a\,1,\qquad \nu(u^j)=0\quad(0\le j<m).
$$

Independence of the lower powers gives minimality. Take $z=3^{1/m}T^{a/m}$. Eisenstein at three gives coefficient degree $m$, even if $a/m$ already belongs to the full period group. Formula (7) gives $B=da/(d+1)$. This includes the sphere factor.

### The one-point blowup

Write $L_0,E,F=L_0-E,P$ for the line, exceptional sphere, fiber and point. Use the divisor dual to $L_0$, so $E$ has weight one and $F$ weight three before the area factors. Put $e=T^\mu$ and $q=3T^{1-\mu}$. The relevant entries of [Ostrover, §3.3](https://arxiv.org/pdf/math/0508090), with his $q^{-A}$ replaced by the weighted positive-area monomial, are

$$
F*F=eE,\qquad E*F=P-eE,\qquad P*F=eq\,1.
$$

These are class identities. In particular no rationality assumption from the quasimorphism result is necessary. To check them directly in the complex blowup, the effective cone is generated by $E,F$ of Chern numbers one and two. A nonzero class for a divisor pair can only have Chern number one or two. The embedded exceptional sphere contributes via the divisor axiom with $F\cdot E=1$, $E\cdot E=-1$. The class $2E$ misses a general point and the fiber contribution vanishes because $F\cdot F=0$. The ordinary intersections give the constant terms. For $P*F$, the Chern-one class misses the point, and at Chern two only the fiber can meet it, again killed by $F\cdot F=0$. At Chern three, $3E$ misses general points and the unique proper transform of a line through two general points contributes in $E+F$, with $(E+F)\cdot F=1$. The simple curves used here are regular, with normal degrees $-1,0,1$ respectively. Reducible curves in $E+F$ lie in the exceptional section and a single fiber and cannot contain both general points.

For $u=e^{-1}F$ the first four powers starting at $1$ are $1,e^{-1}F,e^{-1}E,e^{-2}P-e^{-1}E$. They are independent, and

$$
u^4+u^3=3 T^\delta\,1,\qquad \delta=1-3\mu.
$$

In particular $\nu(u^j)\le j\mu$ for $0\le j\le3$.

- If $\delta<0$, put $r=\delta/4$ and $z=T^r y$. The equation for $y$ is $y^4+T^{-r}y^3=3$. Its positive constant root $3^{1/4}$ at $T^{-r}=0$ is simple and has degree four.
- If $\delta=0$, take $r=0$. The polynomial $z^4+z^3-3$ is irreducible modulo two. Its reduction has no linear factor and has remainder $z$ modulo the only monic irreducible quadratic $z^2+z+1$ over the two-element field. Thus a constant root has degree four over the rationals.
- If $\delta>0$, put $r=\delta/3$ and $z=T^r y$. Now $y^3+T^r y^4=3$ has simple constant root $3^{1/3}$ of degree three. The original quartic also has a root in $K$ with constant term $-1$, simple at $T^\delta=0$. Therefore the chosen $z$ has degree at most three over $K$.

Every simple-root lift just used exists by equating coefficients in successive powers of the indicated positive-exponent variable. Each next coefficient is determined by division by the same nonzero derivative. These series meet the finiteness condition, including for irrational $\mu$. Consequently (6) gives exactly the asserted degrees. Formula (7) permits $B=(m-1)(\mu+r)$, giving the constants in §1.

## 7. Scope, prior results and tests of the argument

- The question is [Physics Commons PC-2987](https://openrsi.foundation/openrsi-physics/commons/p/PC-002987/). For background see [Ginzburg–Gürel, §2](https://arxiv.org/abs/1411.7723). [Their generic existence paper, Theorem 1.4](https://arxiv.org/pdf/0908.3286) assumes monotonicity or negative monotonicity. [Conley Conjecture Revisited, Corollary 5.7](https://arxiv.org/pdf/1609.05592) addresses strictly monotone manifolds under additional hypotheses. We make no priority claim for the monotone one-point blowup or for projective spaces by themselves. [Sugimoto, Theorem 1.1](https://arxiv.org/pdf/2102.02513) does not cover the nonmonotone blowup. The local Birkhoff–Moser step is prior work.
- [Bai–Xu, Theorem A](https://arxiv.org/pdf/2309.07991) on compact toric targets uses a strict excess in the homological fixed-point count. The pulse statement treats equality for a nondegenerate iterate. It produces a periodic point for the perturbed map. We assert neither infinitely many orbits for each unperturbed map nor density of periodic points in phase space. Compare the distinct spectral-norm question of [Çineli–Ginzburg–Gürel](https://arxiv.org/pdf/2310.00470) and the different hypotheses and aim of [Irie, §7](https://arxiv.org/pdf/2512.05523) and [Alizadeh–Shelukhin, §7](https://arxiv.org/pdf/2610.12279).
- [Bai–Shelukhin–Wilkins–Xu, Theorem 1.6 and Corollary 1.7](https://arxiv.org/pdf/2607.25960) relate the finite all-hyperbolic case to quantum Steenrod corrections. For the blowup alone the only nonzero ordinary classes above middle degree are point multiples. In the semipositive Steenrod theory, setting the equivariant parameters to zero gives a quantum power ([Seidel–Wilkins, §1](https://arxiv.org/pdf/2102.06432)). With **untwisted** coefficients the calculation $P*F=T^1\,1$ works over every prime field by the same unit count. Therefore every quantum power of $P$ is nonzero while the corresponding classical power vanishes. This illustrates why the undeformed-class test does not furnish this example. No comparison of equivariant virtual constructions is needed in the proof.
- [PC-2986](https://openrsi.foundation/openrsi-physics/commons/p/PC-002986/) asks whether one prime's point correction forces an ordinary nonzero invariant. Even a positive answer gives no contradiction on the blowup, where such invariants already occur. Compare [#16275](https://github.com/OpenRSI-Foundation/physics-commons/issues/16275) and its [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/6ba4b1ca3fb75d2681136e67c8cdcdc6d0c48aeb/pc2986/proof.md), and [#12698](https://github.com/OpenRSI-Foundation/physics-commons/issues/12698) and its [fixed proof](https://github.com/TianyuCodings/physics-commons-solutions/blob/f016dff0f84745bb0fa7ca1386cc4fb7afbb8a6f/PC-001148/submission/SOLUTION.md). We use neither submission. The new step here is to compare the action changes of two classes in a common simple module under a single pulse. It works in the presence of nonzero ordinary quantum products.
- If $m=1$, the single-coordinate map on $W$ can be injective and the second class in §4 need not exist. For example $z^2-T^{2g}$ splits over $K$ when $g\in G$. Passing to an algebraic closure before choosing $W$, or discarding the divisor weight in that example, would lose the argument. If either endpoint has extra generators, a top chain term can be changed by a boundary. A multiple period can also have new points of strictly smaller least period. These failures are why (1), the rational coefficient check and the final prime step matter.

The general question remains open here when the criterion gives no factor. The proof uses published Floer and Gromov–Witten machinery as specified above. The finite checks do not verify those inputs, transversality or the genericity argument.
