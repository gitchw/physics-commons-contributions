# Counting hyperbolic approximants with prescribed critical orbits

## 1. Statement

Fix a degree d ≥ 2 and write k = 2d − 2. All maps are complex rational self-maps of the sphere. A superscript on a map denotes iteration, and lengths count single applications of the map. We work in the full space Rat_d, using three marked points to remove Möbius conjugacy when counting. Write M_d for the quotient and S for the support of its bifurcation measure. In particular S is nonempty, and it contains all flexible Lattès classes [BE, BG]. References in brackets are linked in [README.md](README.md).

### What is prescribed

Take a finite directed graph with k labelled critical vertices and possibly additional vertices called junctions. Every vertex u has one outgoing arrow to T(u), of positive integral length L_u. Use the following conventions.

- Each junction has at least two incoming arrows. Every directed cycle contains a critical vertex.
- The number b_v of incoming arrows at any vertex v is at most d. Loops count once toward the incoming degree.
- Expand each arrow into L_u steps by inserting L_u − 1 fresh vertices. Write E = Σ_u L_u, counting a shared path just once. At most k − 1 junctions are possible. Indeed each must receive at least two arrows, and at least one arrow ends at a critical vertex.

A realization is an **injective** assignment of sphere points to the expanded graph respecting each forward step, with the k labels marking the distinct simple critical points of the map. All other vertices are regular. Thus a junction specifies exactly where paths first coalesce. No unintended coincidences are allowed. For example two arrows ending at one critical vertex have different penultimate points. A merger earlier than this must be shown by a junction.

Equivalences are by Möbius conjugacies respecting the labels. All vertices are reached from critical vertices. To see this, trace arrows backwards from a junction until reaching a critical vertex, using the exclusion of cycles made entirely of junctions. Thus the labels determine every assigned point. In a realization all critical orbits are finite and end on superattracting cycles. The exact period of a cycle is the sum of its lengths, by injectivity. In particular every realization is hyperbolic in the sense of [PC-10769](https://openrsi.foundation/openrsi-physics/commons/p/PC-010769/).

### Theorem A. Growth in every neighborhood meeting S

Let U be any open subset of Rat_d containing a map whose class is in S. Let N_U count labelled classes having a representative in U that realizes the prescribed graph. Then

    log N_U = E log d + o(E)                                      (1)

as the minimum of L_i over the critical vertices tends to infinity. The lengths leaving junctions are unrestricted. In particular the count is positive for every sufficiently large choice of the critical lengths, uniformly over the other lengths. The logarithm is natural. Forgetting the labels on the maps counted changes the count by at most a factor k!, so (1) also holds for their unmarked classes. The hypotheses do not put an upper bound on the ratio of any two lengths.

For example in degree two prescribe a merger after a and b steps from the two critical points, followed by h shared steps to the first critical point. In every such U the number grows as 2^(a+b+h+o(a+b+h)) as min(a,b) → ∞, with arbitrary h ≥ 1. There is a single superattracting cycle of length a+h. Counting the common h steps twice would give the wrong exponent when h is comparable to a+b.

### Theorem B. A local count with its leading constant

Let f have k simple critical points c_i, all eventually on repelling cycles, with no positive critical image in the critical set. Exclude flexible Lattès maps. Fix a marking, and choose a_i ≥ 1 such that z_i = f^(a_i)(c_i) has period p_i. Coincidences among the z_i are allowed. Choose

    m_i = a_i + p_i t_i,    t_i nonnegative integral,    m = min_i m_i.

There are small coordinate disks W_i about z_i, a normalized local slice through f, and, for all large m, open neighborhoods Ω_mvec of f in that slice shrinking to f. The subscript mvec denotes the whole vector (m_i). On each neighborhood the actual critical images

    w_i(g) = g^(m_i)(c_i(g))

give a biholomorphism onto W = ∏ W_i. The construction in §2 is independent of the prescribed graph. Use this local marking throughout. Take open disks D_i compactly inside W_i, centered at z_i with μ_f(∂D_i) = 0, where μ_f is the probability measure of maximal entropy. Such radii exist since the boundaries are disjoint for distinct radii.

Cut the expanded portrait at each critical vertex, treating each as a root for its incoming paths and separately a leaf for its outgoing path. In the tree directed toward each root, shorten the edge leaving each leaf i from L_i to r_i = L_i − m_i. Let s_i be the full remaining distance from this leaf to the next critical vertex, including any shared steps. Put

    R = Σ_i r_i + Σ_{junction u} L_u = E − Σ_i m_i,
    κ = ∏_v [(d)_{b_v} / d^{b_v}],     (d)_b = d(d−1)…(d−b+1),   (d)_0 = 1.

Here the product includes one factor for each original vertex, with the division inside each factor. For m → ∞ assume

    min_i r_i → ∞,                   max_i s_i ≤ m.               (2)

Then the number of parameters in Ω_mvec realizing the graph and satisfying w_i(g) ∈ D_i for all i is

    κ d^R ( ∏_i μ_f(D_i) + o(1) ).                                (3)

Each such solution is simple for the k equations of first critical hits in the slice. More generally the discrete measure of their endpoint tuples on W, before imposing the D_i restrictions and divided by κ d^R, converges against continuous compactly supported tests on W to the restriction of the product of k copies of μ_f. This estimate applies in endpoint coordinates. It leaves counts in arbitrary spherical balls and Lebesgue density undetermined. The factor in (3) is positive since z_i belongs to the support J(f) of μ_f.

### Relation to the question

The two results prescribe whole critical orbits of nearby hyperbolic maps. When the outgoing critical lengths are at least two, immediate predecessors in the graph are all regular. In this range the bound b_v ≤ d is necessary by the fiber degree. Theorem A includes every neighborhood of a flexible Lattès map, without centering the chart of Theorem B at such a map. Neither theorem assumes density of hyperbolicity or absence of invariant line fields in general. They give no approximation statement outside the indicated locus of base parameters. They do not assert that every neighborhood has mostly hyperbolic maps.

## 2. The endpoint chart

For the rest of §§2–4 use the f of Theorem B. Its finite postcritical set P consists of the images f^q(c_i) for q ≥ 1, and avoids the critical set C. Normalize the ordered triple c_1, c_2, f(c_1) to 0, ∞, 1. They are distinct. Simple critical points move holomorphically, so this gives a smooth local slice of complex dimension k. Indeed nearby marked maps split analytically into the normalized map and the unique inverse change of coordinates carrying the standard triple to their triple. Within this slice each labelled class is counted once.

Use local parameters λ with f_0 = f on the slice, and write z_i(λ) for the periodic continuation of z_i. In local coordinates near the z_i the map

    H_i(λ) = f_λ^(a_i)(c_i(λ)) − z_i(λ),    H = (H_i)_i

has invertible derivative at 0 by [BE, Theorem 1]. That theorem applies to simple critical points and a finite postcritical set disjoint from them, excluding flexible Lattès maps. Its kernel before slicing consists precisely of the conjugacy directions.

Let B_i(λ,·) be the inverse branch of f_λ^(p_i) fixing z_i(λ). On a sufficiently small fixed disk W_i about z_i, and for all λ near 0, this branch maps the closed disk into its interior with derivative bounded in modulus by some ρ < 1. This follows from repulsion and continuity. All intermediate images in a return lie close to the corresponding periodic orbit. Choose the disks and parameters so these images, the disks themselves, and the initial critical images through time a_i stay in a fixed small neighborhood of P disjoint from all moving critical points. At time a_i the relevant initial image lies in the coordinate chart used for H_i.

Solve simultaneously for λ as a function of w ∈ W by

    H_i(λ) = B_i(λ,·)^(t_i)(w_i) − z_i(λ).                        (4)

The right side is uniformly O(ρ^(min_i t_i)) on a fixed parameter ball, by contraction. Its parameter derivative has the same bound on a smaller ball by Cauchy's estimate. Composing the right side with the local inverse of H therefore gives a strict contraction of a closed parameter ball into itself for large m. Its unique fixed point λ_mvec(w) is holomorphic by the implicit function theorem and tends uniformly to 0. It is 0 at w = (z_i). Forward iteration of (4) gives w_i(f_λ) = w_i. This left inverse makes λ_mvec injective with invertible derivative. Take Ω_mvec to be its image, identifying a parameter with its map.

Write g_w = f_{λ_mvec(w)}. In particular g_w → f uniformly in w and

    g_w^q(c_i(g_w)) avoids Crit(g_w) for 1 ≤ q ≤ m_i.             (5)

Only a common neighborhood of P is needed for (5). No linear approximation over an unbounded ratio of the m_i was made.

## 3. Moving inverse images and first hits

For a root j and 1 ≤ s ≤ m, the equation

    g_w^s(x) = c_j(g_w)                                          (6)

has d^s different points for every w. A critical point of the iterate would give a positive critical image meeting c_j within m steps, contrary to (5). By compactness of the sphere, projection of the solution set to W is proper over compact sets. The unramified finite covering splits over the simply connected W into holomorphic branches. Label them at w⁰ = (z_i), where g evaluated at w⁰ is the base map f. Forward iteration respects these labels at all depths by uniqueness of continuation. The trees for distinct roots have no point in common at these depths. Indeed equal points at unequal depths give a forbidden critical hit from the shallower root, and at equal depths force the same root and the same branch.

**Uniform small motion.** For each compact K inside W, the maximum spherical distance between x(w) and x(w⁰), over w ∈ K and all the branches in (6) at all depths up to m, tends to zero. For bounded depths this is the ordinary implicit function theorem at f. To treat depths tending to infinity, choose three distinct repelling periodic points of f and continue them holomorphically. The entire cycles stay disjoint from the moving critical points. Each branch and its iterates up to depth s omit the three moving points, since it must reach a critical point. Sending the three points to 0, 1, ∞ by a moving Möbius map gives a normal family by Montel's theorem. For a polydisk source, one can restrict to coordinate disks. On smaller products the one-variable theorem gives uniform spherical equicontinuity in each coordinate, hence jointly by changing coordinates one at a time. The coordinate changes converge locally uniformly to a fixed Möbius map.

Take a subsequence on which the branches converge on compacta to a holomorphic sphere-valued map x. If x is nonconstant then for each fixed q ≥ 0 the q-th iterates of the branches converge to the nonconstant f^q ∘ x. Hurwitz's theorem in local coordinates implies that this limit omits the three fixed points. The several-variable version used here follows by restricting to a complex line through a putative zero on which the function is not identically zero. Thus all iterates of f omit three points on the open image x(W). Yet x(w⁰) belongs to J(f), because the critical points of f and all their preimages lie there and J(f) is closed. This contradicts Montel's theorem on x(W). All limits are constant, proving uniform small motion by subsequence contradiction. In any coordinate disk containing the branch values on a slightly larger compact polydisk, Cauchy's estimate gives the analogous derivative convergence to zero on the smaller one, provided the values stay in a compact part of the coordinate disk.

**Tree assignments.** Embed the shortened trees of §1 backwards in the inverse trees (6), with the root j placed at c_j. At vertex v assign its b_v incoming arrows distinct first preimages, in (d)_{b_v} ways. Each further step along such an arrow has d choices. At a junction process its incoming arrows only once. The choices are independent because the inverse trees have no repeats within the permitted depths. There are exactly

    ∏_v (d)_{b_v}  ·  d^(R − number of arrows) = κ d^R           (7)

assignments. Each determines k holomorphic leaf functions x_i(w) at depths s_i. Different assignments give different leaf tuples at every w, since the ancestors of each leaf are recovered by forward iteration and every nonempty backward path extends to a leaf.

A realization requires w_i = x_i(w) for all i. Conversely, for any such fixed point, (5) excludes premature critical hits through m_i. The inverse paths thereafter meet no critical point before their roots by (5) and (6). At every vertex the prescribed immediate predecessors are distinct. For the first steps of the inverse construction this was imposed explicitly, and r_i ≥ 1 keeps all these steps inside the shortened trees.

Here is why there are no unintended identifications even on restoring the first m_i steps. Each noncritical vertex of the expanded drawing has a specified first future critical vertex and a distance to it. Two equal noncritical images must have the same distance and destination, by the first-hit property. Trace back from that destination along the two paths. At the first separation they would be distinct immediate predecessors of a common vertex, whereas forward iteration of the equal points forces those predecessors to agree. If there is no separation they are the very same vertex. Critical labels are distinct and are never internal regular points. This argument also applies to constructions with longer paths below.

## 4. Counting the fixed points

At w⁰ put equal mass on each of the assignments (7). Condition first on all junction paths and the first inverse step of every incoming arrow at every vertex. On each leaf edge there remain r_i − 1 independent inverse steps. The corresponding starting points y_i for these backward steps are in J(f). Conditional on the choices already made, the law of the leaf tuple at w⁰ is the product of

    d^(−(r_i−1)) (f^(r_i−1))* δ_{y_i},

where the star denotes pullback with multiplicity. The preimages are all regular by (5). The probability measures converge weakly to μ_f uniformly in y_i ∈ J(f) by [DS, Theorem 1.3]. Indeed the exceptional set of a rational map is contained in the Fatou set, since a finite completely invariant set is permuted with full local degree at each point. The theorem gives uniform convergence for smooth tests on this compact set of targets and uniform approximation gives continuous tests. Products converge uniformly as well by approximating continuous functions on a product by finite sums of products. Removing the conditioning preserves the limit even for growing lengths at junctions.

Fix a product of closed disks K inside W and a slightly larger such product K′ still inside W. For assignments with leaf tuple at w⁰ in K, uniform small motion maps K′ into its interior for large m. On K′ the derivative norm tends to zero uniformly over these assignments by applying the estimate of §3 on a still larger polydisk. By contraction on the closed polydisk in Euclidean coordinates, there is a unique fixed point in K′. It is o(1) from its base leaf tuple. Conversely every fixed point in K comes from a base tuple o(1) from K. These assertions apply with any fixed positive margin between the disks. At a fixed point the derivative of w − x(w) is invertible. For the equations with the next critical label j determined by i, namely g_w^(m_i+s_i)(c_i(g_w)) = c_j(g_w), differentiation using (6) multiplies the i-th row by the nonzero spatial derivative of g_w^(s_i) at the leaf, expressed in local coordinates. This proves simplicity.

For a continuous test with compact support in W choose nested products enclosing that support with positive margins. Only base tuples in the inner product can contribute for all sufficiently large m, and each has one fixed point in the larger product. Uniform continuity gives o(1) error after division by (7) compared to evaluating the test on the base tuples, extending it by zero outside W. This proves the measure assertion. Inner and outer approximation at the specified continuity disks gives (3), completing Theorem B.

## 5. A global upper bound

When all lengths leaving critical points are at least 2, every realization admits the normalization in §2, since the first image of the first critical point is regular. We prove the uniform bound

    N_{Rat_d} ≤ C(d) d^E.                                         (8)

We first check isolation after normalization. At a realization every critical orbit is finite, and the map is hyperbolic, hence is not flexible Lattès. By [LSV, Theorem 3.2], some collection of critical relations has derivative of rank k on Rat_d with the critical points locally marked. In that theorem the number of distinct critical points is k, the multiplicities are all one and the number of disjoint infinite orbits is zero. The common kernel is therefore just the three conjugacy directions, which always lie in it. On the normalized slice these relations isolate the map. Each such relation persists on the incidence set of our given expanded graph because the assignment at the realization is injective, so that any equality of actual critical iterates is an equality of graph vertices. The incidence equations propagate all those equalities. All junction locations are forced by forward iteration, and the ordered simple critical points move uniquely locally. Thus each realization is isolated even among complex solutions of the incidence equations in the open set under consideration.

To bound their number, keep variables for the original vertices only. Use homogeneous degree d forms F = (P₀,Q₀), in a projective coefficient chart, and one projective line coordinate per vertex. Impose the three normalization equations, vanishing of the homogeneous Jacobian determinant at every critical label, and the equations

    F^(L_u)(x_u) ∧ x_{T(u)} = 0                                  (9)

for all arrows, where ∧ is the two by two determinant. The Jacobian condition gives precisely criticality on the resultant complement, by Euler's identity, including at infinity. With V vertices there are 2d+1+V affine unknowns and 3+k+V equations, the same number. In any product of standard affine charts the equations other than (9) have degree bounded in terms of d. A component of the iterated homogeneous lift has degree (d^L − 1)/(d − 1) in the coefficients and d^L in its point. This follows by iterating the recursion for the coefficient degree, a ↦ 1 + da, starting at zero. Thus the total degree of (9) is at most 3d^(L_u), also for a loop. The affine Bézout inequality for isolated complex zeros bounds their number by the product of the degrees, irrespective of additional positive-dimensional components. For example, homogenize the equations and perturb them generically. Each isolated affine zero persists with positive total local multiplicity in a disjoint small ball by invariance of local degree on its boundary. The transverse projective intersection for the perturbation has the indicated product as its total count. There are boundedly many charts and vertices for fixed d. This gives (8).

## 6. Arbitrary lengths in a fixed neighborhood

We prove the lower bound in (1). The quotient map onto M_d is open because the saturation of an open set is a union of its Möbius translates. By [BE, Main Theorem, the set called X_d^* there], every open set of classes meeting S contains a class as in Theorem B. Choose such an f in the image of U. After normalizing it, work on a small slice whose classes stay in that image. Counts on this slice give distinct labelled classes counted in U. This use of the support theorem does not require transversality at the original point of U.

Fix 0 < ε < 1. Consider any sequence along which every length leaving a critical point tends to infinity. Passing to a subsequence, the graph before subdivision is fixed, and each arrow length is either constant or tends to infinity. This uses the bound on the number of junctions. Call the two kinds short and long. All arrows leaving critical points are long. We will get a lower bound along this subsequence with exponential rate at least (1 − ε) log d. Applying the same procedure to any alleged sequence of failures proves the required uniform liminf.

### Inverse branches between disks

Choose y ∈ J(f) outside P and C. Use a small open disk A about y with closure avoiding P and C. Here and below disks at sphere points are in holomorphic coordinates. We use the following facts at f.

Let V be a sufficiently small disk centered at a point of J(f), having closure disjoint from P. For any nonempty open disk O meeting J(f), for each sufficiently large integer b there are at least c d^b branches of f^(−b) taking the closure of V compactly into O, for some c > 0 depending on the disks. All branches extend across the closure. Indeed, choose a slightly larger simply connected disk still missing P and disjoint from three repelling periodic orbits. This last condition can be arranged when choosing V, by first choosing three cycles not containing its center. All inverse branches exist on the larger disk because critical values of every iterate belong to P. They omit three repelling points together with all their intermediate forward images up to time b, since their final images avoid those cycles. Their diameters on the closure of V tend uniformly to zero. As in §3 a nonconstant limit would give an open image touching J(f) on which every iterate omits the three points. Here we have used that limits of branches at the center of V belong to J(f), by complete invariance and closedness. By [DS, Theorem 1.3] a positive fraction of these center preimages lie in a fixed smaller disk compactly inside O meeting J(f), proving the assertion. The branches over a common disk have disjoint images for distinct sheets.

Every finite collection of the branches just used persists holomorphically for nearby parameters on the indicated closed disks, with the strict inclusions preserved. This follows from the implicit function theorem on a neighborhood of each compact branch graph, or by continuing the unramified covering over the disk and a small parameter ball. The inverse paths avoid all critical points before their final forward endpoint because that endpoint lies outside P. These finitely many exclusions also persist after decreasing the parameter ball.

### Short arrows and the last step of each long arrow

Cut at the critical vertices as in Theorem B, this time keeping the full lengths. Work backwards from the roots. At each vertex choose distinct immediate predecessors for incoming arrows, possible by b_v ≤ d. On a short arrow continue backwards for its entire fixed length. On a long arrow keep just the first backward step for now. The missing portion will start, in forward time, either at a junction inside A or at a leaf endpoint w_i in W_i after a fixed initial segment.

Here are details ensuring these choices can be made independently of all long lengths. Removing the unfinished portions leaves finitely many rooted pieces. At f their roots are either the critical targets or placeholders at y for the junctions at the starts of long arrows. All these points are in J(f) outside P. Each chosen inverse point is also in J(f) outside P by forward invariance of P, and is noncritical. These inverse choices exist since points outside P have d distinct preimages. The finite choices extend on small root neighborhoods and for nearby parameters. For each long arrow u choose a disk V_u as in the preceding paragraph around the selected immediate predecessor at f. Make A and the parameter neighborhood small enough that for any root location in the closed A, or respectively the moving critical target, each such predecessor stays in a compact subset of its V_u. The short paths keep their noncriticality and the siblings their distinctness. The disk A itself can be chosen to meet the conditions on V in the preceding paragraph. This order chooses the V_u first, using just the point y, and then fixes A. The placeholders are only used to select local branches. Actual junction coordinates are obtained from completed paths, with injectivity checked below.

### Long arrows

Choose a fixed integer B so large that there are K ≥ d^((1 − ε)B) inverse branches of length B sending the closure of A compactly inside A. This is possible by the disk assertion with V = O = A. Make two further choices.

- For each i choose a fixed inverse branch of length e_i taking the closure of A into a disk strictly inside W_i centered at z_i.
- Choose a fixed H large enough that for each long arrow u and each h from H to H+B−1 there is a chosen inverse branch of length h sending the closure of V_u compactly inside A.

The first item uses z_i ∈ J(f). Put e_u = 0 for junctions. We have made only finitely many choices. Shrink the parameter neighborhood to keep all continuations and inclusions from these choices and the previous paragraph. Choose the m_i of §2 once and for all sufficiently large that every g_w belongs to this neighborhood, and set m_u = 0 on junctions. For the subsequence sufficiently far out, write for each long arrow

    L_u − m_u − 1 − e_u = h_u + q_u B,
    H ≤ h_u ≤ H+B−1,       q_u ≥ 0.                              (10)

The term 1 counts the immediate predecessor already chosen. From that predecessor, in backward order, apply the branch of length h_u, then a word of length q_u in the K branches on A. At a junction the result lies in A, ready to be used as a root for the next piece. At a leaf i finish with the branch of length e_i into W_i. In particular every step before the final critical target in forward time is regular. This remains true through arbitrarily many blocks, because each of the finitely many individual branches has this property on its whole input disk. Critical targets themselves are allowed at the final step.

Processing these finite trees from their roots yields, for every tuple of words, a holomorphic map of W into a fixed product of smaller disks compactly inside W. Its i-th component is the required leaf position after m_i steps. On a closed product of disks inside W containing that smaller product, Brouwer's fixed point theorem supplies a fixed point. At this parameter (5) handles the initial m_i steps. The remaining paths give the exact first hits, and distinct immediate predecessors give injectivity by §3. No condition on the relative sizes of long arrows is used.

Different word tuples cannot realize the same labelled map in the slice. From such a map one recovers every step of every path by forward iteration of the labels. At any prescribed block boundary the next inverse choice is then determined by the disjoint branch images on A, which persist on shrinking the parameter neighborhood. This proves the assertion even for words on shared paths.

There are at least K^(Σ q_u) realizations. Along the chosen subsequence, (10) gives B Σ q_u = E − O(1), since the short lengths and all other costs outside the repeated blocks are fixed. Consequently the lower exponential rate is at least (1 − ε) log d. As ε can be arbitrarily small, (8) and the subsequence argument prove Theorem A.

## 7. Example and scope checks

For a concrete base point take f(z) = (z² + i)/(z² − i). Its critical points are 0 and ∞, both simple. They go to −1 and 1 respectively, both then go to i and then to the fixed point −i. The multiplier at −i is 2i. Thus P avoids C even though the two forward paths merge. Degree two excludes flexible Lattès maps, whose degrees are integer squares. In Theorem B take both m_i = M ≥ 3 and both critical lengths M+r. For the merger in §1 with shared length h, condition (2) holds as r → ∞ with r+h ≤ M. The factor is 1/2, the residual length is 2r+h and the limiting count in the two endpoint disks is

    (1/2) 2^(2r+h) ( μ_f(D_1) μ_f(D_2) + o(1) ).

Here the two endpoint disks are in normalized coordinates, transporting the base map and μ_f by the same conjugacy if needed. The number 1/2 comes from requiring two distinct predecessors of the junction. With three distinct immediate predecessors in degree two the pattern would be impossible. A directed cycle made entirely of regular vertices would also invalidate the superattraction conclusion. Neither possibility is included.

A stable neighborhood of an already hyperbolic map need not contain these portraits. For instance a chosen attracting cycle of nonzero multiplier persists with nonzero multiplier on a small neighborhood. In a realization all critical orbits are finite and converge to superattractors, and every attracting basin must contain a critical point. Thus the hypothesis on U matters. The general density claim in [YCZ] leaves critical relations unspecified. Conversely, (1) and (3) count special parameters and do not by themselves settle the general density question.

## 8. How the finite certificates work

The [checker](check.py) has two independent purposes. First, it compares (7) with exhaustive words on small rooted d-ary trees. Two leaves with the same root must have a common prefix exactly as long as their shared terminal path. This test uses the individual leaf paths, so overcounting shared steps in (7) would be detected. The checker also tests (10) and rejects invalid patterns.

Second, it certifies particular nearby hyperbolic maps for the example in §7, independently of the asymptotic proof. Here use coordinates

    g(z) = (z² + a)/(z² + b),       (a,b) near (i,−i).

They fix 0 and ∞ as the critical labels and 1 as the image of ∞, a different but equivalent normalization. If a ≠ b the degree is two. Let X_j and Y_j denote the two orbits at time j, starting at 0 and ∞ respectively. For critical lengths n and m with a single shared step the two equations used are

    F(a,b) = (X_{n−1} + Y_{m−1}, X_{n+1}) = (0,0).

The map is even, so the first equation gives X_n = Y_m. The second sends that junction to 0. The checker separates the rectangles of X_1 through X_n, Y_1 through Y_{m−1}, and 0 pairwise. All these points are finite because every denominator used is bounded away from zero. This proves the required injectivity, excluding a premature merger or any earlier critical hit. The period through 0 is n+1.

Each input seed is a decimal starting guess. The checker takes five Newton steps rounded to grid points to choose a center u. No accuracy property of those iterations is assumed. The certificate is on the closed real four-dimensional cube Q around u of radius r = 10^(−36) in the maximum norm. Real intervals have integer endpoints in units of 10^(−100), with products and positive reciprocals rounded outwards. For t = g(z), the differential is

    dt = [2z(1−t) dz + da − t db] / (z² + b).

This gives interval enclosures for F and the complex derivative matrix on Q. Let A be the exact inverse of DF(u), enclosed by the two by two inverse formula with a denominator check. For a complex coefficient, the sum of absolute real and imaginary parts bounds the induced real maximum norm. The program bounds the corresponding row sums and verifies

    ||A F(u)||∞ < r/2,       sup_{v in Q} ||I − A DF(v)||∞ < 1/2.

Consequently v ↦ v − A F(v) maps Q strictly inside itself and is a contraction. The root in Q exists and is unique. The reported distance is an upper bound on max(|a−i|,|b+i|). All five boxes are disjoint. These are finite examples, without an assertion that any particular example lies inside the asymptotic windows of Theorem B.
