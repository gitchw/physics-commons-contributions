# Ends and persistent obstructions in Anosov's affine problem

## 1. Statements

Fix an integer d ≥ 2. Write A for the open coefficient space of ordered pairs (P,Q) of complex polynomials in x,y with maximum degree d and no common nonconstant factor. Use ordinary complex coefficients, without quotienting by scalars. Leaves are maximal connected regular trajectories in C², with their intrinsic surface topology. Write G for the parameters for which the conclusion of [PC-10757](https://openrsi.foundation/openrsi-physics/commons/p/PC-010757/) holds. Every leaf must be simply connected or a topological cylinder, and the cylinders must form an at most countable family.

The omitted common-factor locus is algebraic in the exact-degree space. Indeed, homogenize both components to degree d and use the projective multiplication maps for common forms of degrees 1 through d. A common factor supported on the homogenizing line would force both degrees below d. The omitted locus is proper. Thus density, residuality and full measure for the original question are unaffected by working on A. The dimension here is N = (d+1)(d+2) over C. Multiplying the vector field by a nonzero constant changes no leaf. Full-measure and open dense theorems stated in scalar projective coefficient charts lift to A by the local product with C*.

Call a noncontractible loop with identity holonomy germ an **identity cycle**. Use ordinary based holonomy on a complex one-dimensional transversal. Let I be the set of parameters admitting such a cycle anywhere in affine space. Let J be the set where some affine leaf has nonabelian holonomy. Both tests concern affine leaves only.

**Theorem 1 (parameters).** A ∖ G = I ∪ J. Each of I and J is a countable union of subsets analytic in open coefficient neighborhoods, allowing whole neighborhoods. Outside a countable union of proper local complex hypersurfaces the following hold simultaneously.

1. Every identity return germ persists as an identity in both the coefficients and the transverse variable, locally along the given chain of plaques.
2. Any noncommuting pair of holonomy germs at a common fixed point persists locally with a holomorphic common fixed point, including when a displacement has a multiple zero.

In particular G is a countable intersection of open sets. The following conditions are equivalent.

- G has full Lebesgue measure.
- G is residual.
- G is dense.
- G contains the complement of a countable union of proper local complex hypersurfaces.

**Theorem 2 (ends).** On an open dense full-measure subset D of A, every affine leaf has a dense end. Across all affine leaves exactly

> 2d² + d + 1

ends converge to singularities of the extension to the projective plane. Each is an isolated puncture along a local separatrix. Every other end is dense. Here an end is dense if each of its tails is dense in C². The formula counts ends, allowing several on the same leaf.

**Theorem 3 (identity cycles and homology).** On D there is a dichotomy.

- Outside I, all but at most countably many leaves are simply connected. For any compact subset of the affine regular locus and any finite length bound, only finitely many nontrivial free homotopy classes on all leaves together have representatives there within that bound.
- In I, every leaf has exponentially many independent short loops in the following precise sense. There are a single compact subset K of the affine regular locus and a constant C > 0. For any leaf L, take U = L or take any tail of any dense end of L, cut off by an intrinsically compact subsurface. There is a point p in U such that for every n ≥ 1 there are at least 2^(n−1) pairwise disjoint simple loops in U ∩ K of length at most C. Their classes are independent in H₁(L, Q). Each is reachable from p by a path in U ∩ K of length at most Cn. All lengths use the induced Euclidean metric.

In the second case all leaves have infinite first Betti number. An isolated dense end must be accumulated by genus. If some holonomy-free leaf has a handle, every dense end on every leaf is accumulated by genus. Otherwise every holonomy-free leaf has genus zero and Cantor end space. At most countably many leaves have holonomy.

**Corollary (two separate density tests).** The assertion in PC-10757 is equivalent to the conjunction of the following two density statements in A. The dense sets need not coincide.

1. Parameters with at least one leaf of finite first Betti number are dense.
2. Parameters for which every affine leaf has abelian holonomy are dense.

An additional consequence of Theorem 2 is given at the end of §5. On D, if the asserted topology holds, exactly 2d² + d + 1 cylinders have one puncture end apiece and infinitely many more have both ends dense.

If the first test fails, there is an open coefficient ball where the exponential conclusion of Theorem 3 holds throughout, with common K and C. If the second fails, some fixed pair of return chains has a holomorphic common fixed point and noncommuting germs throughout an open ball. The existence of either kind of open ball remains undecided.

## 2. Relation to earlier work

The problem is the affine question in [Ilyashenko's foreword, pp. v–vi](https://content.e-bookshelf.de/media/reading/L-22725409-990c03d494.pdf). The distinction between affine and projective spaces is also explicit in [Dinh and Sibony, §4](https://arxiv.org/pdf/1807.05640). The dense examples of high genus in [Goncharuk and Kudryashov, Theorem 1](https://arxiv.org/pdf/1407.7878) are consistent with either outcome of Theorem 1. Density of the bad parameters does not decide whether they contain a ball.

[Firsova, §§4.1–4.3](https://arxiv.org/pdf/1105.2019) uses countable holonomy tests and simultaneous fixed points in the space of analytic foliations. We use that framework with a different parameter argument. The finite-order labeling below allows persistent multiple roots. We do not invoke the freedom to perturb by arbitrary holomorphic fields. The projective results of [Alvarez and Deroin, Theorem 9.5](https://arxiv.org/pdf/2303.09313) and [Gehlawat, proof of Theorem 1.2](https://arxiv.org/pdf/2609.35597) concern a different regime. In fact the punctured invariant line itself in §4 has fundamental group free of rank d, so a theorem giving only discs and annuli for **all projective leaves** cannot apply there.

For compact minimal hyperbolic laminations, [S. Alvarez and J. Brum, Proposition 2.3](https://arxiv.org/pdf/2005.09050) prove the isolated-end obstruction and propagation of genus. Here the affine space is noncompact and the compactification has singularities and an invariant line. The punctures in Theorem 2 really occur. We first prove recurrence separately for each remaining end, then use the affine maximum principle and two contracting returns to get a quantitative homology statement. The bounded complex limit cycles of [Goncharuk and Kudryashov](https://arxiv.org/pdf/1504.03313) have nonidentity holonomy and need not be on one leaf. Our exponential alternative concerns identity loops on **each** leaf and is conditional on membership in I.

## 3. Holonomy in the coefficient family

### Countable markings and nonvanishing

On C^N × C² take the vertical holomorphic field (0,P,Q), allowing all degrees up to d for this construction. Its zero set has codimension two since the two constant coefficients are independent coordinates in the evaluation map. At every zero the vertical direction can approach any line by varying just these coefficients. Thus the foliation cannot extend regularly there. Each regular leaf stays in one coefficient fiber and is exactly a regular trajectory there.

Cover the regular locus by countably many holomorphic flow boxes with coordinates (a,z,w), where a denotes coefficients, z the one transverse coordinate in a fiber, and w a disc coordinate on a plaque. Take sections w = 0. Refine every overlap by countably many small open sets where the change of transversal is a single map (a,z) ↦ (a,h(a,z)) and one can choose a local crossing section in the overlap. For a finite chain, join plaque centers to crossing points inside plaque discs. This supplies paths varying continuously with (a,z), piecewise smoothly in the path variable. Chains returning to the initial box give holomorphic return maps. Restrict to countably many product polydiscs in their domains. A loop can be subdivided inside such boxes and its crossings put in these overlap sets. Moving a crossing inside a connected overlap plaque and joining in simply connected plaque discs gives the same path class up to moving the base point to the initial section. One may use arbitrarily small product subboxes for the overlaps. Pairs of loops based together use the same initial section. This construction keeps track of paths even when different chains have identical maps.

This is a flow-box version of the Landis–Petrovskii countability argument in [Firsova, Lemma 4.1](https://arxiv.org/pdf/1105.2019). In a fixed fiber every nonidentity germ fixing a point gives an isolated zero of the transverse displacement. Each chain has at most countably many such zeros by second countability. Hence only countably many leaves have nontrivial holonomy. Each leaf meets any transversal in at most countably many points, since the intersection is discrete **in the leaf** and the leaf is second countable. Indeed the plaques reached from a single point using the countable chains cover its leaf.

We use [Ilyashenko, Theorem 1.1 and the path construction on pp. 363–364](https://www.tmna.ncu.pl/static/files/v11n2-11.pdf). For a singular holomorphic foliation by curves on a Stein manifold the based universal covers over a transverse section form a Hausdorff covering manifold. The ambient space here is the full affine product above, which is Stein, the singular set and nonextension were checked above, and our small product sections are transverse hypersurfaces. The endpoint map is locally biholomorphic. A marked path starting at the section lifts continuously for nearby starting points, as is seen by covering its compact lift by inverse charts of the endpoint map. In particular, if a closed marked path is essential, its lifted endpoint differs from the base section. Choose disjoint neighborhoods of the two points. After shrinking, whenever the marked path closes it is still essential. This is a local assertion and requires no continuation along long parameter paths.

Consequently an identity cycle gives a transverse disc of essential loops, and thus uncountably many nonsimply connected leaves. Conversely, without identity cycles holonomy on each leaf is faithful. A connected noncompact orientable surface has free fundamental group, and if that group is abelian the surface is a plane or an open annulus. Here the leaves are noncompact since both affine coordinate functions would be constant on a compact Riemann surface. These standard surface facts also follow by exhausting by compact connected subsurfaces with no relatively compact complementary components. In this exhaustion each inclusion adds free generators, by attaching surfaces with at least one outgoing boundary in each component. Rank at most one leaves just genus zero and one or two ends. Faithfulness and the countability result now give A ∖ G = I ∪ J.

### Projection of the two obstructions

For a chain with an essential closed path (so its universal lift is **not** closed), shrink to a product V × T on which this nonvanishing holds whenever it closes. Such products covering the relevant points may be chosen countably for each chain. Take V and T connected. Identity at any one point as a transverse germ is equivalent to

> h(a,z) − z = 0 for all z in T.

This is a common zero set of the holomorphic Taylor coefficients in z about the center of T. It is relatively closed and analytic in V. To recall the local finiteness argument, the coefficient germs at any common zero generate an ideal generated by finitely many of them by Noetherianity. Shrink the zero set of those finitely many to representatives of its finitely many irreducible germs through the point. Each other coefficient vanishes as a germ on each representative, hence on the whole representative by the identity principle. If the condition does not hold throughout V, the zero set of one nonidentically zero coefficient contains the exceptional parameters. The same argument on **all** return products, without essentiality, gives assertion 1 of Theorem 1.

For J choose two maps h,k at a common fixed point with noncommuting germs. Shrink so that h∘k and k∘h are defined on a common connected transverse disc and differ at a fixed test coordinate throughout V. Thus they differ as germs at any common fixed point in that disc. Put F = h − z. Its order m at the chosen fixed point is finite and positive. The equation

> ∂z^(m−1) F(a,z) = 0

has nonzero z derivative there, so locally its zero set is a graph z = s(a). Ensure that ∂z^m F is nonzero along this graph. The marked common fixed points of order m for F are then given exactly by

> (∂z^j F)(a,s(a)) = 0 for 0 ≤ j < m, and k(a,s(a)) − s(a) = 0.

This is analytic in V. Use a countable subcover **separately for each m** of the marked points of that order for each pair. This qualification matters because nearby split roots can have smaller orders. If any displayed equality is nonidentical, its proper zero set covers this piece. Otherwise the same common fixed point graph works throughout V. This proves assertion 2 without assuming a simple fixed point. Both persistence statements transfer to arbitrary markings by conjugating the initial section. Homotopic paths in a fiber are homotopic in the same leaf of the total foliation, hence have the same total holonomy germ.

Each relatively closed set in an open coefficient chart is a countable union of closed sets in A, by exhausting the chart by compact sets. A proper local complex hypersurface is null and meagre by the same exhaustion and the holomorphic zero set theorem. Hence G is a countable intersection of open sets. If G is dense, no failure piece contains an open set, so the hypersurface covers above apply to all failures. Conversely full measure and residuality each imply density. This proves Theorem 1.

## 4. An open full-measure set in the affine class

Take D to consist of parameters in an open dense full-measure set with the following properties.

1. All affine leaves are dense in C².
2. There are d² simple affine singularities and d+1 distinct singularities on an invariant line at infinity. All these points are complex hyperbolic, meaning two nonzero eigenvalues with nonreal ratio.
3. Two based peripheral holonomies along the regular part of the line at infinity do not commute.

For item 1 we use the classical affine density theorem of Khudai-Verenov, Ilyashenko and subsequent work, in the form stated by [Goncharuk and Kudryashov, Cheap Complex Limit Cycles, §2.3, Theorem 2](https://arxiv.org/pdf/1702.00897). It covers the polynomial class A for d ≥ 2, including d = 2, with complement contained in a nowhere dense real analytic set. We take the open complement of that exceptional set. This is an input about entire leaves. The passage to individual ends is proved below.

Here are direct checks of items 2 and 3. Use u = 1/x, v = y/x and write P̃ = u^d P(1/u,v/u), with Q̃ defined likewise. Multiplication of the transformed field by −u^(d−1) gives

> u′ = u P̃, v′ = v P̃ − Q̃.

Let p(v) = P̃(0,v), q(v) = Q̃(0,v) and h(v) = vp(v) − q(v). We may take h of degree d+1 with simple roots and p nonzero at those roots. These are open algebraic conditions with proper exceptional sets. They imply no common projective zero of the two leading forms and no singularity in the missing direction of this chart. At a root r of h the eigenvalues in the normal and tangent directions are p(r) and h′(r). With h fixed, p has prescribed leading coefficient and its terms of degree at most d−1 are free, since q = vp − h. In particular each ratio p(r)/h′(r) varies nontrivially. Real ratios are excluded on an open full-measure set, using local root labels.

The two homogenized equations have d² affine intersections counted with multiplicity by Bézout. Simplicity is generic, for instance the pair x^d−1, y^d−1 has simple affine zeros with no common leading direction. At any simple zero the linear part can be varied arbitrarily by adding linear terms centered at that zero. Repeated eigenvalues are exceptional, and either labeled eigenvalue ratio with distinct eigenvalues varies nontrivially. This proves the asserted openness and full measure using local labels for the finitely many zeros. The Poincaré linearization theorem applies at all these singularities because the eigenvalue ratio is nonreal, as in [Cheap Complex Limit Cycles, Definition 3 and following paragraph](https://arxiv.org/pdf/1702.00897). In linearizing coordinates the field is proportional to (x, λy) with λ nonreal. The two axes are the only local separatrices. Indeed an invariant analytic branch off the axes would have a parametrization with positive vanishing orders m,n, giving λ = n/m from the logarithmic derivatives. In particular the holonomy about either punctured axis has multiplier of modulus different from one.

Item 3 is a weak part of [Goncharuk and Kudryashov, Bounded limit cycles, Lemma 4](https://arxiv.org/pdf/1504.03313). We include a direct test family to make clear the fixed-degree issue. Work for a moment on the connected open set of the **full** coefficient space where h has degree d+1 with simple roots, imposing no other restrictions. This is a nonempty complex Zariski open set. Peripheral loops on the line, with paths to a common regular base point, can be transported along any coefficient path in this set by moving the distinct punctures. Locally one can keep the loops fixed across parameters and use holomorphic dependence of the returns. At a change of base point the germs are simultaneously conjugated by transverse transport. Thus commutation on a parameter neighborhood continues along the path by the identity theorem for the Taylor coefficients, using overlapping charts. The maps are defined as germs since the compact loops avoid the singularities. The line at infinity remains invariant and regular along the loops even at the auxiliary parameters.

Take

> h(v) = ∏(v−j) for j = 0,…,d, p(v) = v^d − v + i h′(1)v/8, q(v) = vp(v) − h(v).

Set P̃ = p + u and Q̃ = q + uv. The terms u and uv correspond to x^(d−1) and x^(d−2)y, which are allowed for every d ≥ 2. Near the line the transverse equation in X = 1/u is

> dX/dv = −(p/h) X − 1/h.

Around 0 the coefficient p/h is regular, so an integrating factor with value 1 at 0 gives a translation by −2πi/h′(0) in the normalized coordinate. It is nonzero also after affine transport to the base point. Around 1 the affine return has slope exp(−2πi p(1)/h′(1)) = exp(π/4). These maps do not commute, also as germs at X = ∞. The one degenerate normal eigenvalue at 0 is allowed **only in this test for nonidentity of the parameter function**.

Transport this pair to any chart by a path. Its commutation cannot hold throughout any open subchart, by continuation back to the example. Locally a nonidentically zero coefficient of the difference of the two compositions therefore cuts out a null set containing all commuting cases of that pair. A countable chart cover suffices. Existence of some noncommuting pair is open, proving item 3.

## 5. Why every other end returns

Use a compact subsurface exhaustion of L with nested interiors. An end e is specified by compatible nonrelatively compact components Uⱼ of the complements. Put E(e) equal to the intersection of the projective closures of these tails. It is nonempty, compact and connected. If E(e) is a singleton the tails eventually lie in every neighborhood of that point, by compactness. Every leaf admits such an exhaustion since it is a second countable smooth open surface.

We will use two elementary observations about the intrinsic topology.

- In a flow box a compact subset of L meets only finitely many plaques over a smaller **closed** box inside it. Indeed the part of the compact set in that closed box is compact in L and has a finite cover by intrinsic neighborhoods lying in individual plaques of the larger box.
- If a component U of L outside a compact cut B contains a sequence leaving every intrinsic compact and tending to an affine regular point q, then its projective closure is the whole plane. To see this, follow any fixed compact path in the leaf of q by nearby paths starting at the sequence. All sufficiently late paths avoid B. Otherwise a sequence of intersections with B has an intrinsically convergent subsequence. Subdivide the limit path into finitely many plaque steps with small overlap sections. Passing to a subsequence fixes the step of intersection and its limiting path time. In a box there the intersections eventually lie on the single plaque of the intrinsic limit. Reversing the finitely many local transverse maps forces the initial points into one plaque near q and hence into an intrinsic compact, a contradiction. Thus the endpoints approximate every point on the leaf of q from U. Apply item 1 of §4. The same argument works with B empty.

If E(e) meets the affine regular locus, such a divergent sequence exists in every Uⱼ by taking points in progressively deeper tails. Thus E(e) is the whole projective plane.

Suppose E(e) meets the regular line at infinity. Fix **one** Uⱼ and its cut B. The line is disjoint from B. From the accumulation point on the line one may transport along the regular line to the base point in item 3 of §4. Nearby affine paths avoid B, since the limit path is compact and disjoint from B. Hence Uⱼ meets the common transversal at arbitrarily small nonzero coordinates.

Choose one peripheral germ, reversing its loop if necessary, and linearize it as f(z) = αz with 0 < |α| < 1. This uses the hyperbolic local return and conjugation along the path to the base point. The other germ g has g′(0) = β ≠ 0 and is nonlinear in this coordinate, since it does not commute with f. For one sufficiently small nonzero z from Uⱼ the points

> zₙ = f^(−n) g f^n(z) = α^(−n) g(α^n z)

belong to Uⱼ. Indeed the three fixed loop lifts for f, its inverse and g stay away from B when their starting coordinates are small. Since |g(w)| ≤ M|w| near zero, all intermediate transverse coordinates are bounded by max(1,M)|z|. This controls the whole chain for every n. All its points stay affine by uniqueness along the invariant line.

Now zₙ tends to βz ≠ 0. There are infinitely many distinct values since the holomorphic function t ↦ g(tz)/t, extended at zero, is nonconstant and cannot be constant on a subsequence t = α^n. These distinct transversal visits escape every intrinsic compact by the first observation. The second observation applies at their **affine** regular limit. Thus the closure of Uⱼ is the whole plane. This argument can be repeated for every cut, with z depending on the cut. It does not require any fixed collar of the line to avoid all cuts.

The only remaining possibility is a single singularity s, by connectedness and finiteness. In the linearizing chart take a tail U lying in a small bidisc with closure inside the chart. Write B for the corresponding compact cut. If U is off the axes, take points (xₖ,yₖ) in U tending to s. Both coordinates are nonzero. In complex time t for (x,λy), move along the imaginary axis in the direction increasing |y| until it reaches a fixed radius outside the small bidisc but inside the chart. The modulus |xₖ| stays fixed. The path must meet B since it leaves U, yet its possible intersections with B lie in a fixed smaller closed bidisc of the chart. The part of B there has a finite cover by relatively compact plaque patches, each either in x = 0 or bounded away from x = 0. This contradicts |xₖ| → 0. At an infinite singularity one axis is the invariant line and the path off the axes remains affine.

Thus the tail is on a punctured axis. Conversely a sufficiently small such affine axis disc minus its center has just its outer circle as frontier in L, since its only other ambient limit is a deleted singularity. Cutting along this circle gives one isolated puncture end towards the center. Two distinct local branches give different ends by cutting off disjoint small punctured discs, even on the same leaf. There are two affine branches at each of d² finite singularities and one at each of d+1 singularities at infinity. Their peripheral holonomy is nontrivial. A holonomy-free leaf therefore has only dense ends.

Finally a dense leaf must have at least one dense end. Otherwise its ends form a finite list of these punctures. Outside their disjoint small neighborhoods there would be only a compact core, using a compact exhaustion with no relatively compact complementary components. The image of that core is a compact smooth surface with boundary of empty interior in the affine regular locus, and the puncture neighborhoods can be chosen to miss a common open ball there. This contradicts density. Theorem 2 follows.

**Consequences for cylinders.** A leaf with s puncture ends has first Betti number at least s. Cut off the s punctured discs by disjoint peripheral circles. Their complement has no relatively compact component, since the remaining core is connected and has a dense end. The elementary homology argument of §6.2 applies. If the proposed topology holds at a parameter of D, every puncture end therefore belongs to a cylinder, with just one puncture end on that cylinder. By [Goncharuk and Kudryashov, Cheap Complex Limit Cycles, Corollary 1](https://arxiv.org/pdf/1702.00897), there are infinitely many homologically independent complex limit cycles. Its assumptions hold on the complex surface C² by items 1 and 2 of §4. Under the proposed topology each cylinder carries at most one member of an independent set, so countably infinitely many additional cylinders have two dense ends.

**Degenerate comparison.** The linear field (x, iy) has the two affine punctured axes. Each has one end at the origin and one at infinity, with neither end dense. Its line at infinity has just two singular points and cyclic holonomy. Complex hyperbolicity by itself cannot replace the hypotheses of §4.

## 6. Uniformly short loops

### 6.1. Finiteness in the absence of identity cycles

Fix an ambient compact K in the regular locus and a length bound C. Suppose there are infinitely many different nontrivial free homotopy classes represented by loops as in the first alternative of Theorem 3. Reparametrize on [0,1] with speed at most C and take a uniformly convergent subsequence by compactness. The limit is leafwise, since arcs contained in a flow box have constant transverse coordinate and this passes to limits on smaller boxes. A single finite chain with prescribed small overlaps describes the limit loop and all sufficiently late loops up to free homotopy, by the construction of §3.

Their starting transverse coordinates must take infinitely many different values since the same chain at the same coordinate gives the same class. Hence the holomorphic return has fixed points accumulating in its domain and is the identity. Any one of the late essential loops is then an identity cycle. This contradiction proves finiteness. Countability of the nonsimply connected leaves in this alternative already follows from §3.

### 6.2. A family of independent circles

Assume a parameter in D ∩ I. By §3 uncountably many leaves are nonsimply connected and only countably many have nontrivial holonomy. Choose a nonsimply connected holonomy-free leaf L₀. If any holonomy-free leaf has positive genus, choose such a leaf for L₀.

We use a compact portion of L₀ that thickens to a product with a small transverse disc T. Here is the local justification. A compact embedded subsurface with boundary and a slightly larger collar in a leaf has a smooth normal disc tube. The ambient leaf tangent planes are transverse to its normal fibers near the zero section. Lift paths in the subsurface by these planes. On a finite triangulation, use plaque lifts on small triangles, joining to a base point along a spanning tree. There are only finitely many gluing discrepancies on the remaining edges, given by holonomy around loops in the subsurface. Each is the identity germ, so after one shrinking all pieces glue. Uniqueness of plaque lifts gives a smooth product, embedded after shrinking since projection to the subsurface recovers the first coordinate and each fiber map is injective. One may fix a holomorphic transversal at the base point. Compact pieces in an intrinsic leaf are embedded in the ambient space by injectivity and compactness. This is the compact-piece form of local Reeb stability, also used in [Alvarez and Brum, §2](https://arxiv.org/pdf/2005.09050).

We claim that in the product one can choose simple circles γₜ through the section points t, for t in T, such that **any finite selection with distinct parameters lying on one leaf is independent in that whole leaf**.

- In the positive genus case take a compact handle with two simple curves crossing once. Use the copies of the first curve. Their duals in the disjoint handle copies give a diagonal intersection matrix with diagonal ±1. This proves the claim.
- If no holonomy-free leaf has positive genus, L₀ is planar. Take an essential simple closed curve γ in it. Such a curve exists by decomposing a nontrivial loop with finitely many transverse double points into simple loops. It separates and neither side is relatively compact, since a compact planar side with one boundary would be a disc. Each side contains a tail of an end by the surface exhaustion. By §5 these ends are dense. Fix a Euclidean ball of radius R about the origin containing γ strictly inside. From the two sides of γ choose compact arcs starting on γ and reaching strictly outside the closed ball, disjoint from γ except at their starts. Use a compact subsurface containing the curve and both arcs in its interior for the product. Shrink T so all circles lie inside the ball and all copied arcs still reach outside. A copied arc misses every other circle by injectivity of the product.

For a finite selection in the planar construction, any relatively compact component of the complement on the receiving leaf would touch a side of a selected circle. Along that entire side the component is the same, by a thin collar disjoint from the other circles. It would therefore contain a point of norm greater than R by the corresponding arc, although its boundary has norm less than R. This contradicts the maximum principle for the strictly subharmonic squared norm on the leaf. The receiving leaf need not be planar.

Disjoint circles on an oriented open surface whose complement has no relatively compact component are homologically independent. Indeed, triangulate with those circles as edges. A null relation would bound a finite rational simplicial 2-chain. Its oriented triangle coefficient is constant across each complementary component, and must be zero there by finite support. This proves the claim. It explains why mere disjointness, which permits parallel circles bounding annuli, would not suffice.

### 6.3. Two returns and deletion of a compact cut

Shrink to a transverse disc compactly contained in the product domain. By density, a global leaf containing a local separatrix of a finite singularity meets that disc at a point o. Going from o to the separatrix loop and back gives a holonomy germ f fixing o, with 0 < |f′(o)| < 1 after possible reversal. Choose a small closed disc S about o on which f contracts strictly into the interior. This same leaf meets the interior of S at a second point o′ by density and the flow box. Let g be the holonomy along a path from o to o′. For a sufficiently large fixed integer m the two maps

> b₀ = f^m, b₁ = g ∘ f^m

are defined and injective on a neighborhood of S, with disjoint images of S strictly inside S. Indeed the two images shrink towards o and o′. Fix their compact path families by following these finite chains on S. The paths start at the input and end at the output. Take K containing the images of both families and all the selected product circles over S, and also their duals if using handles. These form a compact subset of the affine regular locus. Take C large enough to bound each path length and each circle length. The constant is finite by compactness and piecewise smooth dependence.

With no cut, any leaf meets the interior of S. Starting at such a point p, the 2^n words of length n have distinct endpoints, by disjoint images and injectivity, comparing the last step first. The path to each has length at most Cn. The corresponding circles are independent by §6.2.

For a tail U with compact cut B, call an input t in S forbidden if its circle, its dual when used, or either outgoing path meets B. The forbidden set is finite. For the paths, subdivide each of the two finite chains into finitely many pieces lying in smaller closed flow boxes inside larger ones, subdividing the compact parameter disc into finitely many patches as necessary. On each piece the plaque coordinate is an injective transverse transport of t after shrinking the patches. The first observation of §5 now gives only finitely many possible t per piece. The same argument applies to the circle and dual families.

Let M be the number of forbidden inputs and choose an integer r ≥ 0 with M 2^(−r) ≤ 1/2. All initial contacts that would encounter such an input at depths 0 through r form a finite set by injectivity of the word maps. There are infinitely many contacts of U with the interior of S outside this set. Indeed arbitrarily deep tails are dense, so one can approach any point of the section inside a flow box along a sequence escaping every intrinsic compact. Moving to the section along plaques still avoids B for late terms by the path argument of §5. Only finitely many such terms can lie on any fixed plaque of a smaller closed box. Fix a starting contact p in U avoiding all the early obstructions.

Remove words as soon as a forbidden node is reached, including at the final depth. At every depth j there are at most M forbidden nodes even in the full tree, since the endpoints at that depth are distinct. The proportion removed at depth n is bounded above by

> ∑ over r < j ≤ n of M 2^(−j) ≤ M 2^(−r) ≤ 1/2.

The surviving paths and their terminal circles stay in U since they avoid B and start in U. This proves the asserted estimate for a single p and every n. No disjointness across different depths is needed.

The exponential estimate excludes an annular tail at any dense end, since the image in H₁(L, Q) of the homology of an annulus has rank at most one. An isolated end without genus accumulation would have such a tail, by the classification of surfaces or by cutting off a planar one-ended neighborhood with a single boundary circle. In the handle construction every dense end has handles in every tail. Otherwise every holonomy-free leaf is planar with all ends dense and none isolated. Its end space is nonempty, compact, metrizable and totally disconnected by the exhaustion, so it is a Cantor space. This proves Theorem 3.

## 7. The two density tests and their limits

If G is dense, the two tests hold on G itself. Conversely suppose both tests hold. If J had interior the second test would fail. If I had interior, that interior would meet the open dense set D, and Theorem 3 would preclude the first test on a whole open set. Thus neither I nor J has interior. By their separate descriptions in §3 both are null and meagre, proving the corollary's equivalence.

Here are details about uniformity in the failure direction. If the first test fails, take an open ball disjoint from the finite-Betti-number test set. Outside I there are simply connected leaves by §3, so the ball lies in I. Choose a parameter there in D outside the exceptional hypersurfaces of Theorem 1. Perform the construction of §§6.2–6.3 at that parameter. For the finitely many gluing loops of the compact subsurface, Theorem 1 gives identity in both variables on a neighborhood. The same triangle construction therefore gives the products also for nearby coefficients. Strict inequalities on the two escape arcs, or transverse intersection of the dual curves in the handle case, persist. The two fixed finite path chains in §6.3 still have injective transverse maps with disjoint images strictly in S, by shrinking the parameter ball and using an extension past the closed disc. One can use a common section and the same closed disc in a flow box with parameters. Their compact traces and the product circles over a smaller closed coefficient ball give common K and C, with K avoiding all nearby zeros by initial compactness and shrinking. Stay in D. The cut, number of forbidden inputs and starting point may vary. If the second test fails, an open ball lies in J and assertion 2 of Theorem 1 supplies the claimed graph near a point outside the exceptional hypersurfaces.

These results rule out a positive-measure failure confined to a set of empty interior. They leave open the existence of persistent affine identity cycles and of persistent common fixed points of noncommuting affine returns. Countability of the exceptional leaves alone gives no cyclicity of their fundamental groups.
