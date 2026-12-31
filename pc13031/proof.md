# Recovering an endomorphism from its fixed-point spectrum when 2 ≤ d ≤ N

## 1. Statement and plan

**Theorem.** Work over the complex numbers. For each pair of integers 2 ≤ d ≤ N there is a nonempty Zariski open subset of the full moduli space M_d^N with the following property. If [f] is in this open set and g is **any** endomorphism of the same degree on the same projective space, equality of the unordered multisets of characteristic polynomials at fixed points, counted with multiplicity, implies projective linear conjugacy.

The characteristic polynomial keeps the eigenvalues at one point together. The theorem uses only the n = 1 part of PC-13031, so it implies the requested all-period implication in this range. The case d > N remains outside the proof.

Write m = N + 1, r = d − 1 and V = C^m. Thus m ≥ r + 2. Let S_j be the forms of degree j on V, with dimension h_j = h_j(m) = binom(m+j−1,j). An element F in V ⊗ S_d denotes a homogeneous lift, whose components vanish simultaneously only at the origin. We vary lifts in this open subset of affine space. All statements about a general lift mean on a nonempty Zariski open set.

Two facts will be proved below.

1. For a general F, the infinitesimal changes preserving the spectra of Df − I **up to a separate scale at each fixed point** are precisely infinitesimal linear conjugacies and additions of L(x)x with L in S_r (§§3–5).
2. For r ≥ 2 and a general F, a form PQ − R² with P,Q,R in S_r that vanishes at all fixed points must vanish identically (§§6–8).

The first fact will recover a space of evaluations from the tangent space of the spectral image. The second will allow us to recover projective coordinates from that space. In particular a rank calculation by itself will never be used to deduce injectivity.

## 2. From the two facts to global uniqueness

### Fixed lifts and interpolation

For a fixed point choose x with F(x) = x. There are r choices, differing by r-th roots of unity. We first restrict to maps with only simple fixed points, equivalently with Df − I invertible at each. This is an open condition satisfied by the coordinate power map. In the quotient V/Cx the map induced by DF(x) is Df, and on Cx it acts by d. Thus DF(x) − I is invertible as well.

Here are two interpolation facts valid for **every** such lift. The equations

    F_i(x) − x_i t^r = 0       (1 ≤ i ≤ m)

in projective m-space have no solutions at t = 0. Their zero set is finite since a projective variety contained in an affine chart is finite. At t = 1 the origin is simple, and the preceding derivative test handles all other points. Bézout gives d^m points, hence s = (d^m − 1)/r projective fixed points. The homogeneous equations generate the vanishing ideal of these lifted points. Indeed they have height m in the polynomial ring in m+1 variables, hence form a regular sequence. The complete intersection is Cohen–Macaulay of dimension one as a graded ring, so has no embedded component at the irrelevant ideal. It is reduced off the vertex by simplicity, hence reduced. Equivalently t is a nonzerodivisor and the localization at t is reduced.

Consequently a positive-degree homogeneous form H(x) vanishing on the fixed points lies in this ideal (it also vanishes at the origin in the affine chart). Comparing degrees gives the following.

* Evaluation is injective in degrees 1 through d. In degree d only a constant combination is possible, and comparing the terms with t^r forces all constants to vanish.
* For degree 2r the coefficients of the generators have degree r−1. Comparing t-degrees 0 and r gives

      H = Σ_i F_i G_i,      Σ_i x_i G_i = 0,      G_i in S_(r−1).       (1)

  There can be no contribution to the second equation from any coefficient containing t^r.

### Ordered spectra and tangent spaces

Order the s fixed points temporarily. Use B_i = Df at the ith point minus I, T_i = tr B_i and

    C(F) = (tr(B_i^j))_(i, 1≤j≤N),
    D(F) = (tr(B_i^j)/T_i^j)_(i, 2≤j≤N).

The letters C and D here denote data maps. We use dC and dD for differentials in the parameter space. Newton identities and translation by I identify C with the ordered characteristic polynomials. Restrict also to T_i ≠ 0 for all i. This open condition is nonempty. To see it, the incidence of a lift and a fixed point is irreducible, being an open subset of a vector bundle over projective space given by F(x) in Cx. At a chosen fixed point the tangent linear part can be varied arbitrarily by the coefficients of x_1^(d−1) x_j in coordinates with point [1,0,...,0]. Thus trace zero, or repeated eigenvalues if desired, cuts out a proper subset there. Projection of the bad incidence has smaller dimension because the fibers over lifts are finite.

The space with all orderings is a finite étale cover of this open parameter space. Indeed simple roots continue uniquely, and the fixed scheme is proper with finite fibers. Each component of the cover dominates the base, and permutations act transitively on the components since they do so on each fiber. Let Y be the reduced closure of the union of ordered C-images. The component images have closures of equal dimension, so each closure is a component of Y, allowing coincidences. By generic smoothness in characteristic zero, for a general F with **any** ordering, C(F) is a smooth point of Y and

    image dC_F = tangent space of Y at C(F).                             (2)

Here one takes the smooth locus away from intersections of distinct components and the open locus of surjective differential on each dominating source. The exceptional loci can be removed for all orderings since the cover is finite. This uses the ordered images even when no individual ordering is globally defined.

Suppose now that g has the same unmarked data as this f. No eigenvalue is 1, so all its fixed points are simple, and the traces T_i are nonzero as well. Order its points to obtain C(G) = C(F), and choose fixed lifts y_i for G, x_i for F. Every tangent direction at G maps by dC_G into the right side of (2). Surjectivity at G is unnecessary.

### The radial directions

For L in S_r replace F(x) by F(x) + ε L(x)x. The projective fixed points stay in place. At a fixed lift x_i the derivative minus identity on the quotient becomes B_i/(1 + ε L(x_i)). This follows by differentiating before projectivizing and dividing by the new eigenvalue of the lift on x_i. In particular dD kills these directions, and their trace changes are −T_i L(x_i).

Take any such direction at G. By (2) its entire dC-vector is attained at F. As D is a function of C, the matching tangent at F is killed by dD_F. Fact 1 writes it as an infinitesimal conjugacy, whose dC is zero, plus a radial direction. Comparing traces and canceling T_i gives

    W_G ⊆ W_F,    W_F = { (L(x_i))_i : L in S_r }.

By interpolation both dimensions are h_r. Equality gives a linear isomorphism A of Sym^r V taking x_i^r to y_i^r exactly, by dualizing the two evaluation isomorphisms onto the same space. Superscripts on vectors here denote symmetric tensors. The chosen roots do not affect these tensors.

### Recovering coordinates

For r = 1, A already acts on V. For r ≥ 2, the projective Veronese image of [x] ↦ [x^r] is cut out set-theoretically by quadrics of the form

    Z(a^r) Z(a^(r−2)b²) − Z(a^(r−1)b)² = 0             (a,b in V*),

where the symmetric tensor Z acts on forms by the natural pairing. Indeed, writing P(a) = Z(a^r), the identities say that all second directional derivatives of a local r-th root of P vanish wherever P ≠ 0. This follows by two differentiations, using the factors r and r(r−1). Such a root is locally affine linear. Raising to the r-th power gives a polynomial identity and homogeneity removes the constant term. Thus a nonzero Z is a pure power.

Substitute Z = A(x^r) in each of these quadrics. The resulting form vanishes at every x_i and has the shape in Fact 2. Hence A maps the Veronese variety into itself, and onto it by dimension and irreducibility. It induces an automorphism of projective space, given by some invertible B on V. Up to a scalar A is Sym^r B. Indeed their projective ratio fixes each Veronese point, and the irreducible spanning Veronese cannot lie in a finite union of proper eigenspaces. Absorb the scalar into B. For r = 1 take B = A.

It follows that y_i = ζ_i Bx_i with ζ_i^r = 1, hence G(Bx_i) = Bx_i by homogeneity. The degree-d forms in G(Bx) − B F(x) vanish at every fixed point, so interpolation forces G(Bx) = B F(x).

All general-position conditions used on F hold together on a nonempty open set because the lift space is irreducible. Its image in moduli is dense constructible and contains a nonempty open set by Chevalley's theorem. The conclusion is invariant under conjugacy and rescaling, so it holds on that open set against every class. This proves the theorem subject to the two facts.

## 3. Fact 1. Gauge fixing and degree two

Use the family

    F_i(x) = x_i Σ_j a_ij x_j^r,       a_ii = 1,                        (3)

with the off-diagonal entries general. Write A = (a_ij) in §§3–4. All principal matrices are invertible generically, which excludes any nonzero common zero. A fixed lift of support S has

    u_i = x_i^r  (i in S),      A_SS u = 1,

where 1 denotes the vector of ones. The entries of u are generically nonzero. At such points the tangent eigenvalues of Df − I consist of

* the eigenvalues of M = r A_SS diag(u) with one radial copy of r removed,
* the numbers b_k = A_kS u − 1 for k outside S.

Indeed the active block of DF − I in relative coordinates δx_i/x_i is M, the lower left block is zero, and the normal block is diagonal. These tangent eigenvalues are generically distinct and nonzero, with nonzero sum. For a given S choose h in S, let A_SS be identity except for entries a_ih in column h for i ≠ h, and vary these entries. Then u_h = 1 and u_i = 1 − a_ih. The nonradial active eigenvalues are r u_i, while the normal rows allow the b_k to vary independently. These are tests on an irreducible affine family and there are only finitely many supports. The intersection of the resulting dense opens is therefore nonempty.

At a simple eigenvalue list, dD = 0 is equivalent to the variations of the eigenvalues being a common multiple of that list at the point. Indeed rescale by the trace, include the constant first power sum and use the invertible Vandermonde differential of power sums. The multiple may vary with the point. A necessary equation for any group of separated eigenvalues is the corresponding equation on their sum.

Let H be a tangent lift killed by dD. Infinitesimal conjugacies are

    H_B(x) = DF(x) Bx − B F(x).

Subtract a unique one of these to make H(e_j) = 0 at each coordinate vector. In fact component i of H_B(e_j) for i ≠ j is (a_ij − 1)B_ij. Once these are set, the jth component determines B_jj with coefficient r. At e_j the tangent block is diagonal with entries a_ij − 1. The remaining H has no pure powers. Its coefficients on x_i x_j^r in component i, for i ≠ j, must therefore be a common multiple of a_ij − 1 for each j. We can remove them all while keeping the axes fixed. The radial addition x_j^r x minus H_B for B with only B_jj = 1/r has precisely coefficients 1 − a_ij there and zero on the pure powers. It has no other terms.

This normalization also shows that the conjugacy and radial directions together have dimension m² + h_r at (3). Indeed the pure powers determine the conjugacy needed to compensate the pure part of L(x)x. The displayed axis coefficients then force the pure part of L to vanish in any relation. The remaining radial directions are independent. These directions always lie in the kernel. Hence it suffices to find the asserted kernel at a general member of (3), or to attain rank

    m h_d − m² − h_r                                                     (4)

at a different example. Ranks of differentials are at least a specified value on an open set whenever the relevant minor is nonzero.

### The case r = 1

Only terms c_i,jk x_j x_k with i,j,k distinct remain in component i. At support {j,k}, the first-order eigenvalue changes involve only the coefficients c_i,jk for i outside that pair. To check this, a perturbation with those coefficients zero vanishes at the fixed lift. Its derivative is zero on the two active columns and has zero normal diagonal. Thus it changes neither the active block nor the diagonal entries of the normal block to first order. Since the normal eigenvalues are distinct at general A, off-diagonal normal changes give zero first variations. Upper right entries do not change eigenvalues of a block upper triangular matrix.

For this pair specialize the active two by two matrix to identity, the normal block to identity, and the active-to-normal columns in the active rows to zero. In other words the only off-diagonal entries allowed are in the normal rows and active columns. At the lift with x_j = x_k = 1, the active projective eigenvalue of Df − I is 1. Choose the b_i distinct, nonzero, different from 1 and with 1 + Σ b_i ≠ 0. For the perturbations c_i,jk x_j x_k in normal rows, the two active coordinates stay fixed and the ith normal coordinate has variation −c_i,jk/b_i. The normal diagonal varies by −2c_i,jk/b_i from the square term in F_i. The active eigenvalue stays fixed, forcing the common scale variation to vanish. Hence all c_i,jk vanish.

This calculation gives a nonzero minor for the pair. The possible coincidence with the radial eigenvalue causes no problem because the computation takes place on the projective quotient, removing the constant radial eigenvalue first. The active projective eigenvalue is a single eigenvalue, and the other eigenvalues are simple. The calculation persists on an open set of A. Intersect these opens for all pairs. This proves Fact 1 for every quadratic degree case in the theorem.

## 4. Fact 1. Separation by characters for r ≥ 2

This section treats m ≥ r + 2 except (r,m) = (2,4). The diagonal group of r-th roots of unity acts by conjugation, fixes (3), permutes its fixed points and preserves the normalized kernel and the axis normalization. Averaging with the characters splits the remaining H into character vectors. A monomial x^α in component i has character q given by α − e_i modulo r, with each q_j in {0,...,r−1}. Its coordinate sum is a multiple of r. The only possibilities after normalization are as follows.

* If α_i ≥ 1, the nonnegative vector α − e_i has sum r. The zero character was removed at the axes, leaving exactly the terms c_i x_i x^q with Σ q_j = r.
* If α_i = 0, then q_i = r−1. With Σ q_j = r we have q = (r−1)e_i + e_l for l ≠ i. The extra monomials are β_ij x_l x_j^r with j outside {i,l}. The pure term was removed. With Σ q_j = 2r the only possibility is c_i x^(q−(r−1)e_i).

This list follows by reducing the r+1 exponents counted with repetition in the other variables. Put J = supp(q). We use only supports S containing J. Each component with index outside S is divisible by its own variable even after perturbation, so the fixed lifts continue in the coordinate subspace by the invertible active block. In particular only the active block and normal diagonal are needed.

### Equations and specializations

Divide first variations throughout at a given point by the nonzero common factor x^q. In an active row i a perturbing term has H_i/x_i = x^q w_i at the point. Write v for the exponent vector of the Laurent monomial H_i/x_i of this term. Thus w_i is its coefficient times the value of x^(v−q). Sum contributions if the row contains several terms, and put w = (w_i) on the active rows using these sums. The scaled derivative of u is

    u' = − A_SS^(-1) w.

Indeed the active equations are F_i/x_i = 1. The active matrix is their derivative in relative coordinates. At a fixed lift the partial derivative of F_i/x_i with respect to x_j times x_j is the ij entry of diag(x)^(-1)(DF − I)diag(x) on this block. Its scaled variation is

    M' = r A_SS diag(u') + matrix with row i equal to Σ_terms w_i v^t.    (5)

In the sum each w_i denotes the individual contribution. The normal variation is b'_k = A_kS u' + c_k in the sum-r case, and A_kS u' in the sum-2r case. The radial eigenvalue r is constant. At a general A there is a scalar t_S for which

    b'_k = t_S b_k,       (tr M)' = t_S (tr M − r),
    λ' = t_S λ for each simple nonradial active eigenvalue λ.             (6)

For clarity about specialization, the normal equations and the active trace equation are rational in A and remain necessary equations for a generic kernel vector. One may include the power traces of the active block through its size, subtracting the constant radial contribution, and use

    (tr M^a)' = a t_S (tr M^a − r^a).

These equations are regular wherever the chosen principal submatrices are invertible and the active u_i nonzero. They imply the individual active eigenvalue equations when the active eigenvalues are distinct by the same Vandermonde argument. Below, at an active collision we use only the trace equation or the equations on a simple spectrum after removing the constant radial eigenvalue. In the latter case the power sums with the radial contribution subtracted are exactly those of the quotient block. Normal equations are retained individually **as equations on this family** even if their values coincide at a specialization. We test the rank of this system valid at general A, with one auxiliary scalar per support. No differentiability assumption on repeated eigenvalues is used. At each support used the scalar is determined by a nonzero normal or active power sum. Thus full rank modulo a stated radial direction at a specialization implies the same upper bound on the kernel at general A. Different characters may use different specializations.

### Characters of sum r

Use A equal to identity except for entries in rows i in J and columns h outside J. At S = J the normal equations force all outside c_k equal. Subtract this common multiple of the radial direction x^q x, making them zero. The scale t_J is now zero. By the trace equation,

    Σ_(i in J) (q_i − r)c_i = 0.                                         (7)

For a support S = J ∪ {h} we have u_h = 1 and u_i = 1 − a_ih for i in J. Choose the entries so the u_i are distinct, nonzero and different from 1. There is a further outside index since |J| ≤ r ≤ m−2, so t_S = 0. In the active matrix the right and left eigenvectors for r u_i are e_i and e_i^t − e_h^t. Row h of M' is zero. Thus the eigenvalue variation is the ith diagonal entry of M', giving

    (q_i − r)c_i − (r+1)β_ih / u_i = 0                                  (8)

with β absent unless q_i = r−1. Here terms with j outside S restrict to zero and contribute nothing to the active block. The extra term with j = h has v = e_l + r e_h − e_i and w_i = β_ih / u_i. The term c_i gives v = q and w_i = c_i.

If no extra terms occur, (8) finishes the proof for this character. If r > 2 and extras occur, J = {i,l} and only i can have extras. Equation (8) first kills c_l, then (7) kills c_i and (8) for every h kills the extras.

For r = 2 with extras both rows of J can have them. Take two distinct outside indices h,k and use S = J ∪ {h,k}. Now u_h = u_k = 1 and u_i = 1 − a_ih − a_ik for i in J. The two bottom rows of M are unchanged, and the two copies of r from that block include one nonradial copy. Its variation is zero, forcing t_S = 0. Equivalently use the separated nonradial spectrum after removal of the constant radial copy. The top diagonal gives

    −c_i − 3(β_ih + β_ik)/u_i = 0.

The top eigenvalues are distinct from each other and from r by general choice, and the bottom rows of M' vanish. From (8), 3β_ih = −c_i(1−a_ih) and likewise for k. Substitution gives c_i/u_i = 0. All extras vanish by (8).

### Characters of sum 2r

Only indices i with q_i = r−1 can contribute. Set the other c_i to zero. In (5) each contributing row has w_i = c_i/u_i and v = q − r e_i.

If J is proper, choose h outside J. If J is full, choose h in J with c_h forced zero by q_h ≠ r−1. In this latter case at least two indices have q_i ≠ r−1. Indeed r = 2 would give the excluded m = 4, and for r ≥ 3 one has (m−1)(r−1) > 2r. Take S = J ∪ {h} and A identity except for entries a_ih for i in S other than h. As before, u_h = 1, u_i = 1 − a_ih and the active eigenvalues besides the radial one are r u_i with scaled variations

    −(r+1)c_i/u_i.

A remaining outside normal, or any i in S other than h with forced zero coefficient, makes t_S zero. This kills every coefficient.

If no such index exists, J must have size m−1 with every index in J contributing. Then (m−1)(r−1) = 2r and m ≥ r+2 force r = 2, m = 5. At S = J the outside normal fixes t_J = 0 and the trace gives Σ c_i = 0. At full support the preceding eigenvalue equations make c_i proportional to u_i². Choose Σ u_i² ≠ 0, which finishes the proof. This exhausts the characters.

## 5. Fact 1. The cubic in projective three-space

Here (4) is 80 − 16 − 10 = 54. For an independent certificate in this small case take

    y_i = x_i (x_i + Σ_(j>i) C_ij x_j),       F_i = x_i (A y)_i,

    A = [14 26 15 21]          C = [0 2 5 7]
        [ 7 11  5 30]              [0 0 3 1]
        [ 5 15 19 11]              [0 0 0 7]
        [21 18 16 21]              [0 0 0 0].

The exact finite arithmetic is in check.py, with its output in check_output.txt. Work modulo the prime 1009. The last nonzero coordinate of each listed point is normalized to 1. If s is that coordinate index, in this chart put

    V_i = F_i − x_i F_s    (i ≠ s),        M = Jacobian V,     T = tr M.

Each of the 30 points used has V = 0, F_s ≠ 0, det M ≠ 0 and T ≠ 0. A separate multiple fixed point [0,0,0,1] has M = diag(0,9,−10) and is excluded. No completeness of the list is needed.

For each of the 80 component monomials H of degree three set W_i = H_i − x_i H_s. Compute

    z = −M^(-1) W,     E = Jacobian W + derivative of M along z.

Append the following two entries in that column for each point, for j = 2,3.

    T tr(M^(j−1) E) − tr(M^j) tr E.                                       (9)

Indeed Df − I = M/F_s at a fixed point. The scalar cancels from the normalized traces. The entries are their derivatives with the nonzero row factor j/T^(j+1) removed. Row reduction gives rank **54** for the 60 by 80 matrix. An explicit order-54 minor uses rows 0 through 53 and columns 0 through 38 followed by 40,41,42,43,44,46,50,52,60,61,62,64,65,70,71. Indices start at zero. Rows follow POINTS in check.py with j increasing within each point. Columns run first by output component, then lexicographically by the nondecreasing triple of variable indices. Integer fraction-free elimination with row exchanges gives determinant **13 modulo 1009**.

For a cross-check the code also differentiates in homogeneous coordinates. Keep the nonzero scalar λ in F(x) = λx fixed, and solve (DF − λI)z = −H for the motion of the lift. The matrix K = DF − λI has constant radial eigenvalue 2λ. After removing it, differentiate the second elementary coefficient divided by the squared quotient trace and the determinant divided by its cube. These two invariants are equivalent to the two normalized power sums by Newton identities since 2 and 3 are invertible. The code uses the logarithmic differential for the nonzero determinant. It computes derivatives by exact symmetric differences of the unexpanded cubics, correcting for the cubic term. The two row spans agree at each point.

Here is why this is a lower bound in characteristic zero despite a multiple point elsewhere. The 30 chart roots are separately simple. Each lifts by the multivariate simple-root form of Hensel's lemma to the same integral-coefficient example over the 1009-adic integers. All denominators remain units and a minor of order 54 stays nonzero. Alternatively the incidence of these 30 distinct simple marked roots is étale over coefficient space at the given residue point, by the invertible block Jacobian in the point variables. The open conditions on denominators and the minor therefore project to an open subset of coefficient space over the integers meeting characteristic zero. In the Hensel description this incidence with the minor inverted has a characteristic-zero point and hence a complex point by finite type over the rationals. At such a point the marked roots persist on an étale neighborhood. Its image contains a nonempty open subset, meeting the general endomorphism locus with all roots simple and all traces nonzero. The 30-point rank lower bound persists there, hence also for the full ordered data. Together with §3 this proves Fact 1.

## 6. Fact 2. Turning a relation into a dimension problem

Throughout §§6–8 assume r ≥ 2, m ≥ r+2. We prove there is no **nonzero** polynomial PQ − R² in the ideal of the fixed points of a general F, where P,Q,R have degree r. By (1) a counterexample would satisfy

    Σ F_i G_i = PQ − R² ≠ 0,         Σ x_i G_i = 0.                        (10)

Let k be the dimension of the span of the G_i in S_(r−1). It is at least two by the linear relation. Put

    a = h_(r+1),    b = h_r,    c = h_(r−1),    e = h_(r−2).

We use two elementary consequences of monomial growth. The relevant results are Macaulay's theorem and the Clements–Lindström theorem as stated in [Mermin–Peeva](https://pi.math.cornell.edu/~mermin/papers/Hilbert_functions_and_lex_ideals.pdf), Theorems 2.18 and 2.20, with Lemma 2.7. In the ordinary polynomial ring, or in its quotient by equal pure powers x_i^(r+1), the first k surviving monomials of a given degree in decreasing lex order have the smallest number of surviving multiples in each higher degree. Indeed the one-step shadow inequality iterates since the shadow of a lex segment is a lex segment. Equivalently use the theorem on Hilbert functions on the ideal generated by the k monomials. These applications have standard grading, all exponents equal in the quotient, and monomial spaces over C. For an arbitrary subspace take a row-echelon basis of distinct leading monomials. Each surviving multiple of such a leading monomial leads a product, so counting distinct multiples gives a lower bound for the dimension. In the quotient this reasoning uses products whose leading monomial survives.

### Small spans, k = 2 or 3

Select the k-dimensional coefficient subspace in the dual of V containing the values of G = (G_i). This costs k(m−k) parameters. In adapted coordinates only G_1,...,G_k occur. The map from these k forms to Σ x_i G_i has image the degree-r forms vanishing on the subspace x_1 = ... = x_k = 0. Write b_0 = h_r(m−k). The admissible G therefore have projective dimension at most

    k(m−k) + k c − b + b_0 − 1.

Projectivizing is legitimate since a scalar multiple of PQ − R² has the same shape. Also all G_i vanish on this coordinate subspace, by taking the linear part in the first k variables of Σ x_i G_i.

For fixed G the map F ↦ Σ F_i G_i has rank at least

    L_2 = 2a − b,           L_3 = 3a − 3b + c,

respectively. The first k monomials in degree r−1 are x_1^(r−2) x_i for 1 ≤ i ≤ k, and inclusion-exclusion on their degree-2r multiples gives these numbers. Meanwhile the triples P,Q,R with PQ = R² on the coordinate subspace have dimension at most 3b − 2b_0 + 1. In the restriction, a nonzero R costs b_0 parameters and its square has only finitely many divisor pairs up to a scalar by unique factorization. For zero R one of the factors is zero. The three lifts add 3(b − b_0) parameters.

The dimension of the incidence projected to F is therefore strictly less than m a provided

    L_k − 2b − k c + b_0 − k(m−k) > 0.                                   (11)

This follows by summing the projective G bound, the triple bound and the kernel dimension m a − L_k on each normalization chart. The one exception to strictness in (11) is k = 3, r = 2, m = 4, impossible since a linear G with x·G = 0 has a skew-symmetric coefficient matrix of even rank. The inequalities are checked in §8.

## 7. Spans of dimension at least four

Suppose an irreducible component of the locally closed incidence (10) with k ≥ 4 dominates F-space. Use the reduced component. At a general smooth point every infinitesimal change δF can be lifted to a tangent vector of the incidence by generic smoothness over C. Evaluate the differentiated identity at the **original** fixed lifts. The term Σ F_i δG_i vanishes there by Σ x_i δG_i = 0. We obtain

    ev(Σ G_i S_(r+1)) ⊆ ev(P S_r + Q S_r + R S_r),                       (12)

where ev is evaluation at the fixed lifts. The right side has dimension at most 3b − 3. If P,Q,R are independent, the three pairwise commutation relations are independent kernel vectors. Otherwise 2b ≤ 3b − 3 suffices.

We give a uniform opposite estimate. For a general F and **every** four-dimensional U in S_(r−1),

    dim ev(U S_(r+1)) ≥ 4a − 6b + 3c − e − 3m + 10.                       (13)

It suffices to show this at the coordinate power map. Indeed on the simple locus we may pass to a finite étale cover ordering the points and choosing their fixed lifts. The low rank condition is closed on its product with the Grassmannian of four-planes, by minors of the multiplication and evaluation map on the tautological subspace. Projection is closed by projectivity of the Grassmannian and finiteness of the cover. The power map has simple points, and changing the root of unity on a lift does not affect degree-2r evaluation.

At the power map use the grid x_i^(r+1) = x_i. Homogeneous degree-2r evaluations have the same rank on this full grid as on the chosen projective lifts. The origin gives zero, and scaling a nonzero point by an r-th root of unity does not change the evaluation. Reduced monomials with each exponent at most r are independent on the grid by univariate interpolation in each variable. A degree-2r monomial either survives in that degree or reduces to degree r.

* For the degree-2r part use the quotient by x_i^(r+1) for all i. By the shadow bound the first four monomials x_1^(r−2)x_i, 1 ≤ i ≤ 4, give a lower bound. Their unrestricted multiples number 4a − 6b + 4c − e. To count forbidden multiples remove the factor x_1^(r−2). In the remaining degree r+2 a monomial must involve one of x_1,...,x_4. Exponent at least 3 on x_1 excludes c monomials. Exponent at least r+1 on any one of x_2,x_3,x_4 excludes m per variable. For each later variable it excludes four since the last factor must be among the first four. These exclusions are disjoint. Thus the degree-2r projection has dimension at least 4a − 6b + 3c − e − 7m + 16.
* The products U x_i^(r+1) reduce entirely to degree r, spanning U S_1 there. This supplies at least 4m − 6 further dimensions by the ordinary shadow bound in degree r. They lie in the kernel of the preceding projection.

This proves (13). Its right side exceeds 3b − 3 by §8, contradicting (12) upon choosing U inside the span of the G_i. No dominant component exists. There are only finitely many components and possible ranks, so the excluded images together have closure contained in a proper closed subset. This proves Fact 2 once the estimates below are established.

## 8. The integer inequalities

For (11) with k = 2 use b_0 = b − 2c + e. With k = 3 retain b_0 = h_r(m−3). Since a/b = (m+r)/(r+1) ≥ 2, the two left sides are bounded below, respectively, by

    2(b − 2c) + e − 2m + 4,       (b − 2c) + h_r(m−3) − 3m + 9.

At m = r+2, b − 2c equals the Catalan number C_r = binom(2r,r)/(r+1). Its increment when m increases by one is

    h_(r−2)(m+1) (m−r+1)/(r−1) ≥ 3,

by Pascal's identity and h_(r−2)(m+1) ≥ r−1. Both lower bounds increase strictly. At m = r+2 the first is positive since C_r ≥ r and e ≥ 1. The second is zero at r = 2, positive at r = 3, and positive thereafter since C_4 = 14 and C_r ≥ 3r for r ≥ 4. These Catalan estimates follow from C_(r+1)/C_r = (4r+2)/(r+2) ≥ 2.

The difference between the right side of (13) and 3b − 3 is

    4a − 9b + 3c − e − 3m + 13.

At m = r+2 this equals (r−1) C_r / 2 − 3r + 7, positive for r = 2,3 and for r ≥ 4 by the same estimates. The ratio

    (4a − 9b + 3c − e)/b
      = 4(m+r)/(r+1) − 9 + 3r/(m+r−1) − r(r−1)/((m+r−1)(m+r−2))

is positive at the starting value and increases by at least 4/(r+1) − 3r/((m+r−1)(m+r)) ≥ 3/(r+1) per step. Since b increases and b > r+1, the numerator gains more than 3 at every step. This proves the last strict inequality and completes the proof.
