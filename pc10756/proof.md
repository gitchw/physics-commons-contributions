# Finite affine ambiguity for planar polynomial foliations of degrees 3 through 12

## 1. Result and strategy

**Theorem.** Fix an integer d with 3 ≤ d ≤ 12. For Lebesgue-almost every pair of complex polynomials P,Q of degree at most d, there are only finitely many affine equivalence classes of foliations in A_{d,2} topologically equivalent to the foliation of (P,Q). Equivalence is by a homeomorphism of the complex projective plane taking leaves to leaves and preserving orientation on the ambient space and on leaves. The quantifier on the comparison foliation is unrestricted within that class. Neither distance nor isotopy is prescribed.

This addresses part of [PC-10756](https://openrsi.foundation/openrsi-physics/commons/p/PC-010756/). There is no claim here of affine uniqueness, a numerical bound, a conclusion for affine-space homeomorphisms alone, or a result in higher dimension.

[Ilyashenko and Moldavskis, §4](https://arxiv.org/pdf/1010.5736) propose supplementing characteristic numbers with quadratic and cubic holonomy data. There are two obstacles to deducing finiteness from a rank calculation for this proposal. Holonomy involves periods, and the punctured line has infinitely many possible markings. We use a subspace in the space of **index variations**. It records the index variations possible while holding the marked third-order holonomy fixed up to conjugation. This subspace is rational in the field and the labelled singularities. At almost every source it agrees with the subspace at **every** equivalent target. The latter assertion uses critical values of countably many analytic incidence sets. The new rank test differentiates this subspace along the fibers of the ordinary index map.

The analytic and algebraic arguments below apply in each degree d ≥ 3 satisfying the rank tests in §7. Only the verification of those tests is degree-limited.

## 2. Parameter space and data

Work with the raw N = (d+1)(d+2) complex coefficients, without dividing by the field scale. Write m = d+1. On a Zariski open set the d² affine zeros and m singularities on the line at infinity are simple. Label both sets, using the associated finite algebraic cover. Locally these labels vary holomorphically. Simplicity and the degree count follow equivalently by looking at the affine equations and the equation on the line below. A generic field has no other invariant line. For any fixed affine line tangency identically imposes d+1 independent linear conditions, and the family of lines has dimension two.

Affine changes and scalar multiplication of the field form a group of dimension seven. Its orbits have dimension seven on this open set. An element of the identity component of a stabilizer fixes all labelled points. Its linear part fixes at least three directions, so is scalar, and it fixes two distinct affine points, so the affine map is the identity. The field scale is then fixed as well. The same dimension argument applies at every target with these singularity counts. Labelling introduces at most a finite ambiguity.

In coordinates t = y/x, u = 1/x write Pᵢ(t), Qᵢ(t) for the parts of degree d−i evaluated at (1,t), and Dᵢ = tPᵢ−Qᵢ. Put D = D₀ and X = P₀. Use a direction chart with deg D = m. Another affine linear change always permits this at a comparison field. We have

    du/dt = u (Σ Pᵢ uⁱ)/(Σ Dᵢ uⁱ) = a u + b u² + c u³ + O(u⁴),
    a = X/D,      b = B/D²,      c = C/D³,
    B = P₁ D − X D₁,
    C = P₂ D² − P₁ D D₁ + X(D₁² − D D₂).

Let ρ be the ordered list of residues X(tⱼ)/D′(tⱼ) at the m roots of D. They are the eigenvalue ratios normal over tangent. They sum to 1, since a = 1/t + O(t⁻²). Let I be the ordered list of the first d²−1 affine indices, using the convention

    Iᵢ = tr(Jᵢ)² / det(Jᵢ),     Jᵢ = derivative of (P,Q) at the labelled zero.

Here the numerator is the square of the trace. This index is the eigenvalue ratio plus its reciprocal plus 2. The list with one index omitted loses no information given ρ. The Baum–Bott formula gives the sum over all points as (d+2)², with contributions 2+ρⱼ+1/ρⱼ on the line. See [Lins Neto and Pereira, §§1.1 and 6.2](https://w3.impa.br/~jvp/bb.pdf). In particular, on variations fixing ρ, changing which index is omitted amounts to an invertible constant linear change of coordinates.

Use a base point and d free generators of the fundamental group of the punctured line. Let J³ denote the three-dimensional group of jets z ↦ αz+βz²+γz³ modulo z⁴, with α ≠ 0. Denote by h the tuple of the d holonomy jets. This is a holomorphic map locally in the coefficients. Indeed the loops can be fixed off small disks containing the moving punctures, and the transverse differential equation depends holomorphically on the parameters there. Changing transversal or base path conjugates the tuple. Replacing the marking acts by words giving an invertible holomorphic transformation of tuples, equivariant for simultaneous conjugation.

Define a space of coefficient directions and a subspace of the index space by

    E_F = {v : dh_F(v) is tangent to the simultaneous J³ conjugacy orbit},
    K_F = dI_F(E_F) ⊂ ℂ^(d²−1).

These definitions are independent of the marking, even if the transverse coordinate varies with parameters. In particular ρ is infinitesimally fixed on E_F, by differentiating the peripheral multipliers exp(2πiρⱼ). All seven group directions lie in E_F and annihilate I.

## 3. A rational computation of E and K

Suppose the residues are nonreal. An infinitesimal identification of the transverse equations over fixed t has the form u ↦ u + εV(t,u), with ε² = 0 and V = L u + R u² + S u³ modulo u⁴. For a variation v use δ for differentiation in that direction and a prime for differentiation in t. The transport equations are

    L′ = δa,
    R′ + aR = δb + bL,
    S′ + 2aS = δc + 2cL.                                      (1)

Indeed for the right side f of the transverse equation one has δf = V_t + f V_u − f_u V. The two contributions involving bR cancel.

A direction belongs to E precisely when (1) has a single-valued solution on the punctured line, in the transverse charts. To see this, choose the infinitesimal initial conjugator in the transverse fiber at the base point. Transport it by the varied forward flow and the original inverse flow. Independence of path is exactly the linearized conjugacy equation on generators. Conversely a single-valued solution gives that initial conjugator. This identifies the whole solution space, including freedoms in the initial value, with the space of pairs (direction, infinitesimal conjugator) satisfying the jet equation. Moving punctures create no extra boundary term, since each compact path in the complement can be used for all sufficiently small variations.

More precisely all the solutions are exactly of the form

    L = l/D,    R = r/D²,    S = s/D³,
    deg l ≤ m,  deg r ≤ 2m−1,  deg s ≤ 3m−2.                  (2)

At a finite puncture δa has at most a double pole. Its single-valued primitive has at most a simple pole. The next right sides in (1) have pole orders at most three and four. In a local parameter z, remove the regular part of the linear coefficient by a holomorphic unit. In the resulting equations zY′ + kρⱼY = G, k = 1,2, the Laurent coefficient of order j is obtained by division by j+kρⱼ. None of these divisors vanish. This gives pole orders at most two and three. At t = ∞ the regular chart has coordinates 1/t and u/t. In that chart the three coefficients of V are L, tR, t²S. Regularity of the transverse transport at this ordinary point gives (2). Conversely the stated bounds give precisely the required regularity there. This argument concerns the linearized equation and does not assume rationality of the holonomy itself.

Denote the coefficient matrix of (1) in the unknowns (v,l,r,s) by H after multiplying the three equations, written with variation terms positive, by D², D³, D⁴ respectively. There are 6m auxiliary columns. For clarity the left sides set to zero are

    D² δa − l′D + lD′,
    D³ δb + B l − r′D + (2D′−X)r,
    D⁴ δc + 2C l − s′D + (3D′−2X)s.                          (3)

Their degrees are at most 2m−2, 3m−3, 4m−4. Indeed a = 1/t + O(t⁻²), b = O(t⁻³), c = O(t⁻⁴) by the displayed formulas, and differentiation preserves these bounds with δa = O(t⁻²). The leading terms in the homogeneous differential expressions cancel at the maximal numerator degrees. Evaluation at respectively 2m−1, 3m−2, 4m−3 different t values in each block is an invertible substitute for coefficient comparison. There are 9m−6 rows.

Append A = [dI, 0] to H to form M. Then

    E = projection of ker H to v,        K = A(ker H).         (4)

These expressions are rational on constant-rank loci of the labelled cover. The first block alone, with just (v,l), describes δρ = 0. In fact the partial fractions of δa have residues δρⱼ, and with these zero the primitive is rational and bounded at infinity, unique up to a constant. Write R₀ for the first block stacked over A using only (v,l) columns.

## 4. Two ranks and a derivative of a hyperplane

The rank tests in §7 imply on a dense Zariski open set that

    rank H = 9m−6,     rank M = N+6m−7,     rank R₀ = 2m−1+d²−1.    (5)

Here and below generic rank assertions can first be read on the cover with any one ordering for which the tests succeed. They transfer to every ordering by the sum relation in §2. To see the upper bound on M, lift the seven affine and scale directions by their infinitesimal jet conjugators as in §3. This works on a Euclidean open set of nonreal residues, hence the rank bound holds algebraically. More explicitly each component of the finite étale ordering cover dominates the base and meets this set. The residues can be chosen freely subject to their sum, by choosing D and setting X/D = Σ ρⱼ/(t−tⱼ), Q₀ = tX−D. The degree of Q₀ is then at most d. The other two upper bounds are row counts.

Consequently ker M consists exactly of the seven lifts. There is no nonzero infinitesimal stabilizer of the holonomy tuple in J³, since it would give a kernel vector with v = 0. In particular the germs cannot be simultaneously linear in some coordinate, as the linear tuple would admit every dilation. The dimension of K is rank M − rank H = d²−2. Thus K is a hyperplane with a rational projective normal. The map

    Ψ(F) = (ρ(F), I(F), K_F)                                  (6)

takes values in the product of two affine spaces and a projective space of hyperplanes. Under affine equivalence with labels carried along, Ψ is unchanged. For the rational formula this follows on the nonreal locus from (4) and hence as a rational identity.

The rank of (ρ,I) is d²+d−1. Indeed projection of ker R₀ to the field coordinates has a one-dimensional kernel of auxiliary constants. The dimension of the projected space is 2d+3. This leaves 2d−4 directions after removing the seven orbit directions. For the index convention in §2, d(2+ρ+1/ρ) is nonzero for ρ ≠ ±1, so this also gives the affine Baum–Bott rank asked about in §6.2 of Lins Neto and Pereira for the degrees tested here.

To compute the last differential of (6), let λ = (η,ν) span the left kernel of M, in the H and A row blocks. There is exactly one such line by (5), and ν ≠ 0 since H has independent rows. Then ν annihilates K. For w in ker H differentiate λ M = 0 at F and evaluate on the **fixed** vector w. This gives

    (dν(v)) A w = −λ (dM(v)) w.                              (7)

The value on the right does not depend on the lift of A w, since it vanishes on ker M. A change of scale of λ rescales the test. The projective derivative vanishes exactly when dν(v) vanishes on K, since K has codimension one.

Take directions vᵢ projecting from ker R₀ and complementary to the seven orbit directions in ker d(ρ,I). Use any basis wⱼ of ker H. The last test is

    Tᵢⱼ = λ (dM(vᵢ)) wⱼ,          rank T = 2d−4.              (8)

Equations (7) and (8) give rank Ψ = N−7 generically. This test is stronger than infinitesimal rigidity of a fixed marked tuple. It measures what can be recovered algebraically after discarding the marking.

## 5. What a topological equivalence supplies

We give the details for the one-sided genericity needed here. The standard route through transverse holomorphy and characteristic numbers is described by [Ilyashenko and Moldavskis, Theorems 7–8](https://arxiv.org/pdf/1010.5736). The argument below uses the zero infinitesimal stabilizer from §4 to give an elementary version in our full-measure regime.

### 5.1 Singularities and the line

The source has simple singularities. Require their eigenvalue ratios to be nonreal and to avoid the countable set of roots of nonzero integer polynomials of degree at most two. These are full-measure conditions. For the line use the free residues of §4. At an affine zero one may vary the entire linear part keeping that zero fixed. Thus locally on the simple-zero cover no prescribed ratio, or real-ratio condition, can hold on a set of positive measure. One can first discard repeated eigenvalues and work locally with labelled eigenvalues. All such source singularities are analytically linearizable by the Poincaré linearization theorem, since the eigenvalues are in a common open half-plane and nonresonant.

Let G be any equivalent member. It has the same number d²+d+1 of singularities. A degree-d polynomial field gives a section of the tangent bundle of the projective plane twisted by O(d−1), by homogenizing its components with zero last component. Removing any divisorial factor lowers this twist. For projective degree e the isolated zero count with multiplicity is e²+e+1, by the second Chern class (also [Lins Neto and Pereira, §1.1](https://w3.impa.br/~jvp/bb.pdf)). Thus no degree loss is possible and all zeros are simple. In particular the invariant line at infinity remains, and its restricted tangent section has d+1 simple zeros. Equivalently these are the zeros of the degree-(d+1) direction equation. The other d² zeros are affine.

The inverse image of the target line is a projective line. Indeed away from the singularities it is a relatively closed embedded leaf. In local flow boxes a leaf homeomorphism takes sufficiently small plaques into plaques, also for its inverse. For example the transversal image of a connected plaque is connected and contained in a countable intersection of a leaf with a transversal. The inverse image is therefore locally a plaque there, using flow boxes for the map and its inverse. By Remmert–Stein it extends as an analytic curve across the finitely many missing points. It is irreducible by connectedness of the punctured leaf. By Chow's theorem it is algebraic, and its class is a generator up to sign of the second homology, since the ambient map is a homeomorphism. Complex orientation gives positive degree, hence degree one. The source has no second invariant line by §2.

### 5.2 Holomorphy of the transverse map

The induced homeomorphism ψ of transversal germs at the line conjugates the corresponding holonomies, with loops transported by the homeomorphism. It preserves orientation by the two orientation hypotheses. We can require the multipliers generated by two peripheral loops to be dense in the nonzero complex numbers. Indeed for almost all choices of ρ₁,ρ₂ the numbers 1,ρ₁ form a real basis of ℂ and the two real coordinates of ρ₂ in this basis are rationally independent together with 1. Apply the torus density theorem to the lattice generated by 1,ρ₁ and then exponentiate by exp(2πi ·). The free-residue parametrization justifies this full-measure restriction.

Take an attracting generator or its inverse with multiplier α. The corresponding target germ is also attracting with multiplier α′ of modulus less than one. Its iterates converge uniformly on a small closed neighborhood by the homeomorphic conjugacy, so their derivatives at zero tend to zero. In Koenigs coordinates both germs are linear. For any corresponding pair of holonomy germs g,g′ with multipliers μ,μ′, conjugate the pair by powers of the contractions and take the limit

    α^(−k) g(α^k z) → μz,         ψ(μz) = μ′ψ(z).

Indeed for z sufficiently small the inverse iterates stay in the chosen charts since their final values are bounded by a constant times |z|, and the same holds in the target. The resulting identity holds whenever z and μz are in a fixed small disk, by shrinking both with the contraction and cancelling its power. Thus for the dense subgroup the multiplier correspondence is well-defined, multiplicative and continuous at 1 by evaluating at any fixed small nonzero z. It extends continuously to a homomorphism of the full multiplicative group. For instance for each limiting μ use one small z to compute the nonzero limit ψ(μz)/ψ(z).

Consequently on a punctured disk

    ψ(re^(iθ)) = C₀ r^(s+iτ) e^(iθ),     s > 0,     τ real.

Indeed the restriction of the homomorphism to the circle has winding number one by orientation and injectivity, and the radial factor follows from continuous homomorphisms on the real logarithmic radius. There is some nonlinear g in these coordinates by §4. Write g(z) = μz(1+b₀ z^k+O(z^(k+1))) with b₀ ≠ 0 and k ≥ 1. For z on a small circle the expansion of ψ(g(z))/ψ(μz) has terms of order r^k

    (1+(s−1+iτ)/2) b₀ z^k + ((s−1+iτ)/2) conjugate(b₀ z^k).

The same quotient equals g′(ψ(z))/(μ′ψ(z)), which has no negative angular Fourier modes, as g′ here denotes the corresponding holomorphic germ. The negative k-th mode forces s = 1 and τ = 0. This proves transverse holomorphy at the base point, and transport along the line proves it near its regular part.

### 5.3 Propagation and index equality

Transverse holomorphy propagates along regular leaves by holonomy. Every regular affine leaf has closure meeting the line. Otherwise its closure is compact in the affine plane and saturated at regular points. On this compact set maximize the sum of squared moduli of three polynomials f, xf, yf where f vanishes at the finite singularities but is nonzero at a chosen regular point of the leaf. Such a polynomial is a product of suitably chosen linear polynomials. At the positive maximum f ≠ 0, the three functions give an immersion, and strict subharmonicity along the plaque contradicts the maximum.

If the closure meets the line only at singularities, use source linearizing coordinates near such a point, with the line given by z₂ = 0. If leaf points tend to the origin with z₁ ≠ 0, complex time along the diagonal linear field can increase |z₁| to a small fixed radius with |z₂| unchanged. Indeed the two real log-modulus velocities can be prescribed because the ratio is nonreal. The path stays in the chart and gives regular accumulation on the line. The only possible exceptions are therefore among the finitely many leaves containing the other local axes. On any transversal the failure set for holomorphy is relatively closed and at most countable, since each leaf has countable intersections with a small transversal. A nonempty such closed set has an isolated point by the Baire theorem. Continuity and the removable singularity theorem exclude this. Thus all induced transverse germs are holomorphic. As injective holomorphic germs they have nonzero derivative.

At a target simple singularity there is a smooth analytic separatrix. For a negative real ratio one can take the stable manifold after rescaling time. For a positive real ratio the convergent Poincaré–Dulac form has an invariant axis, also for a Jordan block or a resonant triangular term. For nonreal ratios use linearization. Its inverse image is an analytic branch by the local closed-curve and extension argument of §5.1. In the source the only branches are the two axes, as follows also by comparing leading orders of a branch in diagonal coordinates. The holonomy multiplier along a smooth separatrix is exp(2πi r), with r the transverse over tangent eigenvalue ratio, by integrating the linear transverse equation with residue r. A positive small circuit maps to a positive circuit of winding one by leaf orientation and the homeomorphism of the branches. Thus the target ratio must be nonreal as well, since the source multiplier is off the unit circle. Both singularities are now linearizable and both pairs of axes correspond.

For the corresponding choices r and r′, holomorphic conjugacy on both axes implies r′−r and 1/r′−1/r are integers. Any nonzero shift gives a nonzero integer polynomial of degree at most two for r, excluded above. Hence r′ = r. This gives equality of ρ and I for the transported labels, and §5.2 gives conjugacy of the marked third jets. No genericity hypothesis on G was used.

## 6. From countably many markings to one algebraic fiber

This is where full measure rather than just a local statement is essential. Set b = (ρ,I). Use countably many small parameter charts with labels, transversals and generators on each. We work throughout with the raw coefficient coordinates. A change of marking between two charts is described by an isomorphism of free groups of finite rank, so there are at most countably many choices even allowing all automorphisms. Include all label permutations. Holonomy changes by words and a transverse conjugator. For any pair of charts and a choice of words, absorb the words into the target tuple h₂. The necessary equations from §5 are among the following analytic incidence sets, in variables (x,y,g) with g in J³:

    b₁(x) = b₂(y),        h₁(x) = g h₂(y) g⁻¹.                (9)

The conjugator here is a jet. These sets need not consist of actual topological equivalences. They are finite-dimensional analytic sets. Cover each by countably many smooth complex strata, for instance by taking regular loci and descending in dimension on the singular remainders locally. Apply Sard's theorem to the projection onto x on **each** stratum. Outside a null set of x, at every triple satisfying (9) the projection of its stratum is submersive. Take the countable union of these null sets over all the choices. This step imposes a condition solely on the source. It does not assume a continuous choice of topological equivalences.

At such a triple use g to identify the tuple spaces, and quotient their common tangent space by the tangent to conjugation of that tuple. Denote the quotient projection by π. Differentiating (9) along the stratum shows

    image(db₁, π dh₁) ⊂ image(db₂, π dh₂).                   (10)

Indeed every source variation lifts, and the derivative of g contributes only an orbit vector. The left side has dimension N−7 by (4) and (5), since its kernel is the coefficient projection of ker M. The right side has dimension at most N−7 since the seven affine and scale directions always belong to its kernel. Thus the images coincide. In the common space, take vectors with zero jet component and project to the I component. These are exactly K₁ and K₂, because the word action is invertible and conjugation-equivariant. This proves equality of K with the matched labels for **all** equivalent targets of almost every x.

For precision about the domain of (6), the equivalent target has nonreal residues by §5. The infinitesimal jet stabilizer is zero there by conjugacy and invariance under invertible word changes. By (1)–(4), the projection of ker M at y is the kernel on the right in (10), and there is no auxiliary kernel. Thus dim ker M = 7. Since K₂ has dimension d²−2, rank H at y is rank M minus d²−2, hence is also maximal. Both points are in the same rank domain used to define (6). No rank assumption on dΨ at y is necessary.

Finally use the rational map (6) on the labelled algebraic parameter space of dimension N where (5)'s H and M ranks hold, with simple zeros and a valid direction chart. It is a morphism there, using minors in projective coordinates. Its image closure on each irreducible component has dimension N−7 by §4 and the seven orbit directions. For a generic point in each image closure the entire fiber has dimension at most seven by the algebraic fiber dimension theorem. More explicitly, discard from each image closure a proper closed set outside which that bound holds, and also the intersections of distinct image closures. There are only finitely many components, and the discarded sets have dimension less than N−7. Their preimages are negligible for a generic source. Equivalently, these assertions may be made component by component on a finite cover of the rank domain by minor charts.

Each such fiber has finitely many irreducible components. Through every equivalent target in it runs a seven-dimensional affine and scale orbit, restricted to the open chart and carrying along the labels. This part of the orbit is irreducible and constructible, hence contains a nonempty open subset of its closure in the fiber. That closure must be a component by dimension. Two distinct orbits cannot occupy the same component, since two nonempty open subsets of an irreducible component intersect. Thus there are finitely many affine classes. Targets needing different direction coordinates can first be moved into the chart by an affine map. Forgetting the finite labels preserves finiteness.

The infinite list of possible word changes entered only the exceptional null set in the projection argument. All remaining comparisons lie in the same algebraic fiber for a fixed source labelling. This is why the conclusion is finite even though a union of countably many finite sets could be infinite.

## 7. Exact certificates

Run from this directory with standard Python 3.9 or later, with assertions enabled.

    python -B -S check.py

The transcript is in [check_output.txt](check_output.txt). All arithmetic in the rank tests is exact. The following describes the certificate independently of variable names in [check.py](check.py).

1. Use p = 10007, verified prime by trial division. For each degree reset a 32-bit state to 47. Update it by multiplying by 1664525, adding 1013904223 and taking the residue modulo 2³². Reduce each updated state modulo p. Read successive pairs (a,b) as lines y−ax−b, the first d factors for P and the next d for Q. Enumerate their cross intersections in that order, outer loop over P. The code checks distinctness, the leading degree of D, coprimality with X and squarefreeness of D. Different cross slopes and distinct intersections already imply all d² zeros are simple. The last affine index is dropped.
2. In each component list monomials xⁱ y^(k−i) by increasing total degree k, then increasing i. Use increasing powers for the three auxiliary polynomials. For block j = 0,1,2 evaluate (3) at successive integers starting at 0, with the row counts of §3. All denominators are cleared before evaluation. For example in block 1 the field variation is

       −D D₁ δX + (2X D₁−P₁D) δD + D² δP₁ − XD δD₁.

   In block 2 the coefficients on (δX,δD), (δP₁,δD₁), (δP₂,δD₂) are respectively

       (D(D₁²−DD₂), −P₂D²+2P₁DD₁+X(2DD₂−3D₁²)),
       (−D²D₁, −P₁D²+2XDD₁),   (D³, −XD²).

3. At an affine zero z the variation of its location is −J⁻¹v(z). Thus the variation of J is Dv(z) plus the derivative of J along that displacement. For J with rows (a,b),(c,e) put s = tr(J)/det(J). The derivative of the index in its four entries is

       (2s−es², cs², bs², 2s−as²).

   The function bb combines these expressions. The base matrix and perturbed matrices are evaluated modulo p². Starting with each zero modulo p, one Newton step gives its unique lift for the given coefficients modulo p². The code checks the lifted equations. This lift matters also in the derivative of M.
4. Reduce the base matrix modulo p. Compute kernels and row ranks by modular elimination. The seven pivot coefficient columns of the projected basis of ker M choose seven coordinates to set to zero on ker R₀. After this restriction, projecting away the auxiliary columns leaves 2d−4 independent coefficient vectors. Choose those vectors by pivoting on the transpose of the list of projections. Take the left null vector of M and a right null basis of H. For each chosen v the derivative dM(v) is obtained modulo p by the exact congruence

       M(F+p v) − M(F) ≡ p dM(v)  (mod p²).

   Use the same original zeros modulo p on both sides before lifting. Division of representatives of the difference by p is integer division before reduction modulo p. The identity is the first-order Taylor formula in a square-zero ideal, including the implicit equations for the zeros. Compute (8), checking also that every contracted row annihilates ker M.
5. The outputs for d = 3,…,12 give respectively the rank formulas in (5), projection rank seven for ker M, and the ranks 2,4,6,8,10,12,14,16,18,20 for (8).

**Why this proves complex generic ranks.** Lift the factors of the two products to integer lines. Their cross intersections lift to rational points with denominators prime to p. Their reduction gives exactly the labelled affine points used here. The code uses a convenient lift of the coefficient vector modulo p², which need not agree modulo p² with the integer products. The derivative modulo p is independent of that choice by the congruence above. The matrices and their first derivatives are rational in coefficients and simple affine zeros with good reduction here. No splitting of the polynomial D over the finite field is required.

Nonzero modular minors are nonzero in characteristic zero. The row counts and the seven-dimensional bound give the opposite bounds for (5). Kernel bases, the left null line, and the coordinate complements used in (8) can be taken over the localization at p using the very pivot minors that are units modulo p. Thus the last nonzero minor lifts as well. Equivalently choose any bases by solving with those invertible submatrices and reducing the resulting formulas. The projected ker R₀ always loses one constant, since l′D−lD′ = 0 means l is a constant multiple of D in characteristic zero. The tested ranks therefore hold on a nonempty algebraic open set, and hence generically with the ordering observation in §4. The special products used for the certificate need not themselves be typical dynamical systems. The nonreal and full-measure hypotheses enter only in the complex argument.

As an additional check, audit_rows compares a deterministic direction in every row of (3) with direct power-series division followed by a difference modulo p². The fixed witnesses have no D roots among those sampling nodes. The same routine differences the actual index values including the lift of the points and compares the resulting vector with the action of A. It also checks that the coefficient projection of ker M is spanned by the field and the six infinitesimal affine changes (DY)F − (DF)Y for coordinate translations and elementary linear fields Y.

The included negative controls exercise a repeated direction root, a collision of affine intersections, dependent matrix rows and the incorrect operation of freezing the affine zeros in the index difference. They are tests of the computational conditions. Neither these controls nor a successful run decide the analytic lemmas, which require mathematical review.
