# Connected escape from visits to translated ray sectors

## 1. Result and scope

Write E(z) = exp(z) + c, with c in the complex plane. Use E^j for the j-fold iterate, including E^0 = id. Write c_j = E^j(c) and

    I = {z in C | |E^n(z)| → ∞}.

A **ray pair** here consists of two different periodic dynamic rays with a common landing point v, together with v. Call the component of its complement that misses a sufficiently far left half-plane the **sector** U. For k in Z put U(k) = U + 2πik. The pair is a proper simple line. Its rays go to the right with bounded imaginary parts, so U has bounded imaginary parts and a lower bound on real parts. Outside a sufficiently large disk U runs to the right between the two tails. We allow rays whose first entries agree.

**Theorem.** Suppose all cycles are repelling and c does not escape. If there is a ray pair for which

    {k in Z | c_n belongs to U(k) for some n ≥ 0} is infinite,        (1)

then I is connected in C.

In particular this holds if the singular orbit is dense and there is a periodic ray pair. As a consequence the all-repelling parameters with connected I contain a dense Gδ in the exponential bifurcation locus. Section 8 proves this category statement. It gives no measure estimate.

For the normalization in [PC-14996](https://openrsi.foundation/openrsi-physics/commons/p/PC-014996/), take exp(c) = a. Translation T(z) = z + c satisfies T(a exp(z)) = E(T(z)). It carries 0 to c, preserves multipliers and takes the escaping set homeomorphically to I. The category statement also descends to the a-plane by local logarithms, as detailed below.

[Jarque, Theorem A](https://arxiv.org/pdf/1006.0222) handles strict preperiodicity. [Rempe, Theorem 1.2](https://arxiv.org/pdf/0910.4680) handles escape of c and also nonescape with access by an escaping arc and nonperiodic kneading. [Alhabib and Rempe-Gillen, Theorem 8.1](https://link.springer.com/article/10.1007/s40315-016-0169-8) give an explosion result for escaping endpoints under hypotheses on indifferent cycles and periodic landing. That result concerns a different space. For bounded postsingular orbits in the Julia set, [Benini and Lyubich, Theorem 4.1 and Corollary 4.6](https://arxiv.org/pdf/1208.0147) already supply periodic landing and singular accessibility. Condition (1) requires an unbounded orbit. Here we never assume a ray lands at c, or that every repelling point is accessible. The theorem applies under (1) even if c is inaccessible. We do not assert the existence of an inaccessible example. The criterion does not resolve the full range of parameters in [Bergweiler and Rempe, Question 7.54](https://link.springer.com/article/10.1365/s13291-025-00300-1).

The method uses two facts together. First, a closed unbounded connected subset of the nonescaping set cannot go through the vertices of the ray pairs used below. Second, first visits to new translates give arbitrarily long finite address prefixes. The parameter plane bounds the resulting address. This provides the particular escaping ray that we need on the same side of any putative separator as c. We make no landing inference from address convergence.

## 2. Ray facts and a logarithmic strip

We use the following published inputs. The numbering is that of the linked versions.

* [Rempe and Schleicher, Bifurcations in the Space of Exponential Maps](https://arxiv.org/pdf/math/0311480), abbreviated RS, §3, in particular Theorem 3.1, and [Benini, Expansivity properties and rigidity](https://arxiv.org/pdf/1210.1353), abbreviated B, §3. For nonescaping c the escaping points lie on dynamic rays, including possible escaping endpoints. A tail at address s = (s_0,s_1,…) goes to the right with imaginary part tending to 2πs_0. Images shift the address. Vertical order at infinity is lexicographic. The addresses realized are exactly the exponentially bounded ones, with indexing here starting at zero.
* We use F(x) = exp(x) − 1 and say that s is exponentially bounded when 2π|s_j| ≤ F^j(H) for some H > 0 and all j. A periodic or preperiodic ray means one with such a symbolic address of the indicated type. Rays pulled back finitely many times from periodic rays have eventually periodic addresses. For a parameter on a parameter ray G_s, its singular value lies on the corresponding dynamic ray with a tail to infinity. See also [Rempe, A landing theorem for periodic rays](https://arxiv.org/pdf/math/0307371), abbreviated L, §§2–3, and B §3.2.
* With all cycles repelling, c belongs to the Julia set, as recalled in [Rempe, Connected escaping sets](https://arxiv.org/pdf/0910.4680), abbreviated R, p. 2. Thus arbitrarily close to c there are escaping points on injective arcs in I going to the right (R, Proposition 2.1(b), or use the ray description). This does not require an arc starting at c.

Here is a useful substitute for a global partition. Let D be connected, disjoint from I and contained in Re z ≥ L₀. Take an escaping ray arc from inside the disk of radius δ < exp(L₀) about c to infinity. Keep the part after its last contact with the circle of radius δ, and join that contact to c by a radius. Denote the resulting proper arc by γ. Its initial radius misses E(D) by the modulus bound, and its escaping part misses E(D) by invariance.

The lifts of γ minus c are disjoint proper lines, permuted by translation through 2πi. They go left along horizontal half-lines and right with imaginary parts tending to consecutive multiples of 2π. Their complementary strips map one-to-one onto C minus γ by E, by taking logarithms on the slit plane. The set D lies in one strip. Thus Im D is bounded. In the far right part of this strip the imaginary parts lie between 2πh − ε and 2π(h+1) + ε for some integer h and any prescribed ε > 0 once sufficiently far right. Indeed the two bounding lines have these limiting heights and their initial parts are bounded on the right. The compact middle parts also give bounded height for the whole strip.

If D is closed, E(D) is closed. A converging image sequence has bounded preimages within D by the real lower bound, the modulus formula and the height bound. A component V of C minus D other than the one containing a left half-plane also lies in the strip of D and in Re z ≥ L₀. The boundary lines and all other strips communicate with the left half-plane. The image E(V) is a component of C minus E(D). It is open, avoids E(D) by injectivity on the strip, and every finite boundary point lies in E(D) by the same bounded-preimage argument applied to V. This image misses γ, in particular c. If V contains escaping points then E(D) again separates escaping points. E(V) contains their images, and the escaping part of γ is outside E(V).

## 3. Why a separator cannot cross a vertex

A continuum will mean a nonempty compact connected set. Put N = C minus I. For q in N let X(q) be the union of the continua in N containing q. Any two points in X(q) lie together in such a continuum, by taking a union through q, and E(X(q)) is contained in X(E(q)).

**Injectivity.** E is one-to-one on each X(q). For a continuum K in N, E(K) is compact, avoids c and misses I. Join c to infinity by a slit avoiding E(K), using the small disk and escaping arc construction in §2. A logarithm on the slit plane makes E injective on each lifted strip, and K is contained in one of them.

By passing to an infinite subcollection of the translates in (1), assume their closures are pairwise disjoint. This uses bounded height. Each X(q) meets at most one selected open sector. Indeed, to meet two it would have to meet both of their boundaries. The only available points there are two distinct translates of v, which have the same image. This contradicts injectivity.

For every preperiodic or periodic q we have

    c ∉ closure X(q).                                               (2)

Otherwise c_j would belong to the closure of X(E^j(q)) for all j. There are only finitely many such classes, and each closure meets at most one selected open sector since these sectors are open. This contradicts (1).

Suppose a closed unbounded connected A in N contains such a q. The union Y of the continua in A through q is unbounded. Indeed, in the sphere A together with infinity is a continuum. The component of its intersection with a closed disk centered at q that contains q reaches the circle by boundary bumping. For clarity, if it missed the circle, the equality of components and quasicomponents in a compact Hausdorff space would give a relatively clopen neighborhood of the component inside the disk intersection missing the circle, by a finite subcover of the circle intersection. This would be a nonempty proper clopen subset of the original continuum.

For every point p of the finite forward orbit of q, (2) applied to E(p) gives a lower real bound on X(p), since |E(z) − c| = exp(Re z). Section 2 gives a height bound as well. Thus E^j(Y) has a uniform lower real bound and a uniform absolute imaginary bound M for all j. It is unbounded to the right for every j, by induction using the modulus formula. Choose x_0 large compared with M, |c| and the finite orbit, and put x_{j+1} = exp(x_j). By connectedness choose y_n in Y with |E^n(y_n)| = x_n. Backwards induction gives

    x_j − 1 ≤ |E^j(y_n)| ≤ 2x_j + 1     (0 ≤ j ≤ n).                (3)

Indeed, the next modulus bound gives x_j − 1 ≤ Re E^j(y_n) ≤ x_j + 1 by taking log of the distance to c. Use x_{j+1} − 1 − |c| ≥ x_{j+1}/e and 2x_{j+1} + 1 + |c| ≤ e x_{j+1}, and add M ≤ x_j for the upper modulus bound. A convergent subsequence has a limit in A, escaping by (3) for each fixed j. This contradiction proves that A misses every eventually periodic point. The use of Y here avoids any continuum-wise connectedness assumption on A.

## 4. First visits produce a single address

Retain the disjoint subcollection in §3. The first hitting times n_i of these sectors by c_j can be ordered to tend strictly increasingly to infinity. Write U_i = U(k_i) for the sector first hit at n_i. Discard time zero if necessary. Neither the orbit of c nor c itself can lie on the boundary of any of these sectors. Indeed, this would give escape or eventual periodicity, both excluded.

For 0 ≤ j ≤ n_i let V(i,j) be the pullback of U_i along c_j,…,c_{n_i}, so V(i,n_i) = U_i. At every step the **closed** target sector avoids c. If c belonged to the closure of V(i,j) for j > 0, then c_{n_i−j} would be in the closure of U_i, contrary to first entry and boundary avoidance.

More explicitly, for a sector bounded by a proper ray pair and missing c even on its boundary, a branch of log(w − c) on the sector extends along each finite boundary arc and through the vertex. This follows also by slitting from c to infinity in the exterior, which is a Jordan domain on the sphere. A lifted boundary is a pair of rays landing at a preimage of the vertex. The lift of the open sector is precisely the sector between them. It has bounded height and a lower real bound. Indeed, compact portions of the closed sector lift to compact sets, and in the end between its two right-going tails a single principal logarithm plus a fixed multiple of 2πi applies. One can cut off this end by a compact crosscut joining the tails far to the right. The remaining initial closed part is bounded. This explains both the induction and the following two properties.

1. For j < n_i there is an integer d(i,j) such that Im z tends to 2πd(i,j) as Re z tends to +∞ in the closed sector V(i,j). This follows by applying the indicated logarithm to points of bounded height going to the right.
2. Both boundary addresses of V(i,0) start with d(i,0),…,d(i,n_i−1). Their entries at index n_i are the first entries of the two original rays plus k_i. Every address in the closed lexicographic interval between them has the same prefix of length n_i and its entry at n_i lies between those two translated entries.

We next show there is an exponentially bounded address t strictly between the boundary addresses for **every** i. The following parameter argument is included because merely obtaining a formal infinite word does not suffice.

### 4.1. A common finite-parameter approximation

Use the additive parameter d for E_d(z) = exp(z) + d. Let Bif be the bifurcation locus, equivalently the nonnormality locus of d ↦ E_d^n(d) (RS §2). By [Rempe and Schleicher, Bifurcation Loci](https://arxiv.org/pdf/0805.1658), abbreviated BL, p. 3, Bif is the boundary of the escape locus, which consists of parameter rays and possible endpoints. Hence points on parameter rays are dense in Bif.

If c belongs to Bif put b = c. Otherwise use a straight segment from c toward a point of the open attracting fixed-point locus. Stop at the first boundary point b of the stable component containing c. That component is nonhyperbolic since all cycles at c repel. Its interior contains no parabolic, escaping or postsingularly finite parameters (RS §2, BL pp. 3–4 and [Benini, Triviality of fibers](https://arxiv.org/pdf/0907.5460), §3). Choose the direction to miss all parabolic and postsingularly finite parameters. These are countable by RS Theorem 8.5 and the isolated zeros of preperiodicity equations, respectively. The latter equations are not identities, as seen at positive real parameters.

In this second case b is not in the interior of any parameter ray. Otherwise a sufficiently short final closed subsegment ending at b would meet no hyperbolic component, contain a ray point G(t₀) and omit a specified earlier point G(t) with 0 < t < t₀. BL Lemma 13 forces this subsegment to lie in the ray, impossible in the stable component. Thus in either case the segment [c,b], possibly a singleton, avoids all open parameter rays, all parabolic parameters and all postsingularly finite parameters.

Fix i. The two boundary addresses of V(i,0) and their shifts form a finite family of eventually periodic addresses. The associated parameter rays have only parabolic or postsingularly finite landing points (RS Theorem 8.5 and B §3.2). Their closures thus miss [c,b]. By L Theorem 3 and its holomorphic-motion proof, the corresponding dynamic rays move continuously with their landing points locally along this segment. In detail, the rays are unbroken there, points at positive potential move holomorphically and the motion extends to the closure by the λ-lemma, fixing infinity. Coincident landing points continue to coincide. Equivalently they solve the same equation E_d^{m+p}(z) = E_d^m(z) for common m,p and the root is simple since the eventual multiplier is not 1 and the derivative of E_d never vanishes. This gives the same pair throughout by continuation. For this step one may work in disks along the segment avoiding the closures of the finitely many shifted parameter rays, extending the motion of the open rays locally and including infinity as a fixed point.

The moving singular value cannot cross this line. A collision with the vertex is preperiodicity, and one with an open ray puts the parameter on that parameter ray. The between-tails side is preserved, for instance by orientation of the moving Jordan curve with its two labeled ends in fixed vertical order. Consequently d lies between the moving rays for d near b. This neighborhood may depend on i. Choose a sequence of points b_m on parameter rays tending to b, with addresses u(m). For every fixed i and all sufficiently large m, u(m) lies between the two boundary addresses of V(i,0). Indeed the escaping tail from b_m cannot cross the moving pair, and the vertical order is lexicographic. Here only the finitely many boundary rays need to move for any one i.

Property 2 now makes each digit of u(m) eventually constant. Call the limit t. Its first n_i entries are exactly the indicated d(i,j). At n_i its entry differs from k_i by at most a fixed constant. Thus t is unbounded and cannot equal any of the eventually periodic boundary addresses. It belongs to all the open address intervals.

### 4.2. Growth of the limit

We spell out a consequence of the **proof** of RS Theorem 7.2, pp. 25–26. If points on parameter rays remain bounded in the plane and their addresses converge entrywise to an infinite address, that limit is exponentially bounded. This uses the separating curves in that proof, not an application of the theorem about a single curve to a sequence of points.

Indeed suppose the limit t were not exponentially bounded. The first part of that proof, using RS Proposition 7.1, depends only on t. It gives wakes containing t in their open address intervals with periods N tending to infinity and record kneading entries of magnitude M_N (one-based indexing in RS) for which F^(−N)(2πM_N) tends to infinity. Here F^(−N) means N applications of log(1+x). In each such wake take the internal-ray separator of RS Proposition 6.2 as in the proof of Theorem 7.2. For clarity, t is different from the intermediate address of the component. On the side of that intermediate address containing t, choose a child address strictly beyond t but still in the wake, using RS Proposition 5.6(f) and Theorem 6.3. The two internal rays through their common parabolic parameter give a proper line whose ends bracket t strictly. It lies in the parent and child components apart from that parameter. The estimate there from RS Lemma 5.10 puts the whole line outside the disk of radius

    F^(−(N−1))(2πM_N − 3π) − 2  →  ∞.

For one sufficiently large N this disk contains all b_m and a point in the attracting fixed-point component far on the left. The latter is on the outside of the line. For this fixed N all sufficiently late u(m) are strictly bracketed by the same ends, by entrywise convergence. In the parameter-plane order at infinity (RS §3 and BL pp. 11–12), those parameter rays tend to infinity on the inside. They cannot cross a line made of hyperbolic and parabolic parameters. Hence b_m is inside, whereas the disk is on the outside. This contradiction proves the growth assertion.

We can therefore use an actual dynamic ray g_t at the original parameter. It lies in every V(i,0), by vertical order, disjointness of the rays and nonescape of the vertices. No limit at the finite end of g_t is required.

## 5. A barrier test for a closed connected set

The following fixed-depth version of the growth argument is useful because the thresholds for a sector to look horizontal need not be uniform. Compare R Proposition 3.2 and [Rempe, On Nonlanding Dynamic Rays](https://arxiv.org/pdf/math/0511588), Lemma 3.3.

**Lemma.** A closed connected set D in N cannot contain a sequence z_l with the following properties for each fixed j ≥ 0, for some H > 0.

    Re E^j(z_l) → +∞,
    limsup as l → ∞ of |Im E^j(z_l)| ≤ M_j = exp^j(H).

Here exp^j denotes j-fold iteration, with exp^0(H) = H.

**Proof.** By successive subsequences and diagonal selection we may prescribe integers h_j with

    E^j(z_l) = Log(E^{j+1}(z_l) − c) + 2πi h_j

eventually for each fixed j, using the principal logarithm. There are only finitely many choices at any fixed depth, and the argument on the right tends to zero. Hence 2π|h_j| ≤ M_j.

Choose a point z₀′ of D. Fix a single ray tail in I with imaginary parts within 1 of 0, using a vertical translate if necessary. Set x_j = exp^j(x_0), where x_0 is large enough that x_0 − 1 > |z*|, x_j ≥ M_j + 30 and x_j ≥ 10(|c|+2) for all j, and x_0 exceeds the starting real part of the tail. We may increase x_0 to ensure the two elementary exponential inequalities used in (3).

For each n ≥ 1 set k = ceil((M_n+3)/(2π)). Use translates of the tail by ±2πik, starting at their last intersections with Re w = x_n. Join the two starting points by the vertical segment S_n. These arcs form a proper simple line, since their height bands are disjoint and the open tails stay strictly right of the segment. Its right-hand region W_n contains

    {Re w > x_n, |Im w| < M_n + 1}

and is contained in Re w > x_n, |Im w| ≤ M_n + 11. This follows by Jordan separation, since the middle band connects to the right of the segment and the regions above and below the tails connect to the left. The tails are escaping by periodicity of E.

Pull W_n and its finite boundary back successively by Log(w − c) + 2πi h_j for j = n−1,…,0. These branches are defined throughout the closed regions since at stage j the real parts are at least x_j − 1, by the lower estimate in (3). They are injective and proper on the closed regions, since |w| → ∞ implies log|w−c| → ∞. Thus the resulting open region has boundary precisely the pulled-back line in the plane. It misses z₀′ by the choice of x_0 and contains z_l for all sufficiently large l at this fixed n. Connectedness makes D hit its boundary. The lifted tails are in I by complete invariance, so some y_n in D lies on the lift of S_n.

Now |E^n(y_n)| lies between x_n and 2x_n + 1. At the prior levels the absolute imaginary parts are bounded by M_j + π ≤ x_j. The backward estimates (3) follow unchanged. An accumulation point of y_n lies in D by closedness and escapes by the lower bounds for every fixed j, a contradiction. □

## 6. The singular side

Let D be a closed connected subset of N unbounded to the right. It misses all eventually periodic points by §3, as do its images by the definition of eventual periodicity. It therefore misses the boundaries of all V(i,j).

The set D cannot be contained in V(i,0) for every i. Otherwise take any sequence z_l in D with Re z_l tending to +∞. At fixed depth j choose i with n_i > j. The first j images remain in the indicated sectors, with bounded heights for this fixed i. They tend to the right successively by |E(z) − c| = exp(Re z) and the lower real bounds there. Property 1 gives Im E^j(z_l) → 2πt_j. Section 5 applies since t is exponentially bounded.

Hence D is disjoint from some V(i,0), by connectedness and boundary avoidance. This sector contains c and g_t. We have proved that **c and g_t lie in the same component of C minus D**.

## 7. Excluding separation of I

Suppose I is disconnected. By R Lemma 3.1 there is a closed connected set A in N such that two components of its complement meet I. Call such a set a separator. Every separator contains a sequence going to the right with bounded imaginary parts. Indeed choose escaping rays in the two components, using the paths from escaping points to infinity. On each sufficiently far right vertical line join points of these tails by a vertical segment. The tails have bounded heights and the segment must meet the separator.

**No separator can be unbounded to the left.** Otherwise let D be one, and note that E(D) accumulates at c. It misses each boundary of V(i,0) by §3 applied to D. As c is interior to V(i,0), connectedness forces E(D) into every V(i,0). Take the bounded-height sequence z_l in D just constructed. Its first image goes to infinity in modulus, hence to the right in V(i,0). The same argument as in §6 gives Im E^{j+1}(z_l) → 2πt_j for all fixed j. Increasing H to cover the initial height and the index shift gives the contradiction in §5. This argument does not take the closure of E(D) as a set of nonescaping points.

Thus all A_n = E^n(A) are closed connected separators bounded on the left, by induction using §2. In particular each has bounded height, possibly depending on n. Say a ray is surrounded at step n if it lies in a component of C minus A_n other than the one containing the left half-plane. Initially choose a surrounded escaping ray R₀ of address r. At every step we can keep a surrounded ray by the following rule.

* If the image of the current ray is surrounded, keep that image.
* Otherwise its component has mapped onto the left component by §2. That image component misses c. Thus c is surrounded and §6 allows us to choose g_t as the next ray.

Here the current component always means the component of the complement of A_n containing the ray. A ray tail suffices at each step. The ray at step n consequently has address equal to the n-fold shift of r or a shift of t by at most n entries. Denote its initial digit by e_n. Both source addresses have exponential bounds. In §2 the current ray and A_n belong to the same strip, so

    limsup as Re w → +∞ in A_n of |Im w| ≤ 2π|e_n| + 2π.

Take z_l in A with Re z_l tending to +∞. For each fixed j, E^j(z_l) goes to the right by induction, since A_j has bounded height and is bounded on the left. The displayed limsup bounds are at most exp^j(H) with one sufficiently large H, by monotonicity and exponential growth. Section 5 again gives a contradiction. This proves the theorem for I itself.

## 8. A category consequence

The following details establish that the hypotheses select a large family. Here dense Gδ is relative to Bif, and means a dense countable intersection of relatively open sets.

1. Misiurewicz parameters are dense in Bif (RS §2). Each belongs to a wake attached to the period-one component by [Benini and Lyubich, Corollary 4.13 in the arXiv version](https://arxiv.org/pdf/1208.0147). Indeed the singular orbit is finite and does not return to c, which is omitted. These open wakes have a common landing point of two periodic dynamic rays at each nonescaping parameter in them by RS Theorem 8.7. Their union is relatively dense in Bif.
2. Parameters with dense singular orbit form a dense Gδ in Bif. Compare L, p. 1. Here is a direct argument. For each disk in a countable base of the plane, hitting the disk is an open parameter condition. In any open parameter neighborhood meeting Bif, take a Misiurewicz parameter d inside it. At d the Julia set is the whole plane, and the eventual cycle of d is repelling (Benini, Triviality of fibers, §3). Two distinct preimages under suitable iterates of a point on this cycle can be found inside the target disk. Indeed its backward orbit is dense by Montel, since missing that orbit omits two distinct first preimages under every iterate. These two marked points move holomorphically near d, by repulsion and absence of critical points. Shrink the neighborhood so they remain distinct and inside the disk. By nonnormality of the singular orbit functions at d, some iterate at some parameter there must equal one of the two moving targets. Otherwise normalize the targets to 0 and 1 by a parameter-dependent affine map and apply Montel. This hit is again a Misiurewicz parameter, hence belongs to Bif. Baire's theorem on the closed set Bif gives the assertion.
3. For each period p and integer radius m, the condition that E^p have a fixed point in the closed disk of radius m with multiplier of modulus at most one is closed by compactness. It misses Misiurewicz parameters. For clarity, at such a parameter the eventual singular cycle repels. Any other periodic cycle avoids the finite forward orbit P including c. On C minus P the hyperbolic metric strictly expands under E wherever the image is also outside P. Indeed E is a covering from C minus E^(-1)(P) onto C minus P, and this source is a proper subdomain of the target. The covering is a local isometry in the respective metrics, and inclusion strictly contracts by Schwarz–Pick. Here P has at least two finite points. Multiplying around the cycle proves repulsion. Thus the closed conditions are nowhere dense relative to Bif.

Intersecting these dense Gδ conditions proves the asserted category consequence, since a dense orbit visits every nonempty open translate. For the multiplicative parameter a, the bifurcation locus pulls back under exp to Bif by conjugacy and local invertibility. The union of all 2πi-translates of the meagre exceptional set is still meagre. Its image is meagre in the relative locus by a countable cover by logarithm charts. The complement therefore contains a relative dense Gδ.

## 9. Limits

Condition (1) uses visits to actual open sectors. Arbitrarily large imaginary parts alone do not give the required visits in this proof. We leave open the general case outside the new criterion and the previously known classes. The argument proves neither path connectedness nor accessibility of the singular value. No computation is needed for any implication.
