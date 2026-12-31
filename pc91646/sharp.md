# Sharp dependence on the whole-site redraw probability

This continues [proof.md](proof.md), with its notation and equation numbers. It gives the quantitative improvement over the qualitative conclusion in [Shen, #16143](https://github.com/OpenRSI-Foundation/physics-commons/issues/16143). The sliding-window method and the use of translated exterior prices come from [Gladden, §§7–9](https://hexagonmath.org/pdf/2612.10070v1). We give the adaptation and proof here. The price tests must work with discrete ties, parity and the directed half-open convention.

**Theorem.** Let R_N(u) be the correlation in (1) and let D_total(u) be minus the derivative of the covariance including both endpoints. Write ≍ for two bounds with strictly positive finite constants depending only on the fixed geometric parameter. For N = 2n ≥ 2 and 0 ≤ u ≤ 1,

    R_N(u) ≍ (1−u)/(1+u Q_N),
    1−R_N(u) ≍ min(1,u Q_N),
    D_total(u) ≍ N/(1+u Q_N)².                                   (29)

By §8 the total covariance is C(u) + (1−u) Var W_o, so D_total(u) = D(u) + Var W_o = D(u) + q/p². At the two ends use one-sided derivatives. In particular, at fixed positive multiples of the critical time the correlation stays away from both zero and one. No limiting scaling function is asserted.

## 9. Uniformity and tests at mesoscopic scales

### 9.1 A uniform range of velocities

We first need the covariance upper bound of §8 for passage scores in subrectangles. For endpoints with velocity a of absolute value at most 1/20, separation b, it gives

    Cov(L_U,L_V) ≤ C Q_b² (1+u Q_b)^(−ε)                         (30)

with the same constants throughout that range. We spell out the changes needed for uniformity, since the displacements in the later grids can be many W_b.

Work in the coordinate z−ai, with bins and windows about lines of that velocity. Use ℓ_a instead of μ times duration everywhere in the reduced score, including in the exterior comparison. It is additive and deterministic at fixed endpoints. Its difference from F for a displacement v over d steps is comparable to (v−ad)²/d on the compact cone. On all feasible velocities the lower bound on that difference still holds by concavity. In §3.2 take the spatial grids about the moving line at each mesh time. The counts and the fixed-face upper estimate are unchanged. The lower construction follows the physical chord. In the chord comparisons with deviations at speed ≤ 0.4 the physical speed is now at most 0.45. The margin up to 0.7 in (7) still permits the quadratic improvement. The lower test for speed 0.6 still applies, taking the lower scale cutoff sufficiently large. In (11), (18)–(21) and §6.1 use displacements from the moving line. The factor 2^(−1/3) is unchanged and the deterministic speed bound in §6.1 becomes 1+|a|. In §6.3 the tangent for the candidate middle segment depends on its two face positions. Include that tangent inside the maximization over the two exterior positions. The high crossing beats the avoidance score for the selected pair. In §7 all replacements compare paths between the same two sites, so tangents cancel.

For the one-point input, [Dauvergne, Nica and Virág, Theorem 1.1](https://arxiv.org/pdf/1907.10160) applies along arbitrary sequences of dimensions with both lengths diverging in a compact ratio range. Their mean parameter is β⁻¹ = q/p. Their centering (1) equals F here up to O(1) for the inclusive dimensions, and their χ in (2) is comparable to Q_b. Take the first line at time zero. By a subsequence argument the diagonal nondegeneracy and positive chance above any fixed positive threshold used in §3 hold uniformly when centered at the actual shape throughout that cone. In the high-crossing construction the central link has displacement a times its duration up to O(1), so it costs only O(1) in centering. The strict deficit proof using (6) now works uniformly at the true chord velocity of any pair in that compact cone.

For (12), for a point pair with absolute physical velocity ≤ 0.6 apply that strict exponential-moment gap at its shape and then use F ≤ ℓ_a. For faster pairs the clipped-tangent estimate (7) with its quadratic improvement gives an exponentially integrable upper error in Q_l units and a loss at least c l. Indeed use §3.2 in a window of radius C l, so even the log allowance is O(log l) in Q_l units. This gives the same strict gap for large l. Append the fresh links in §4.1 along velocity a, rounding the anchors. Their expected loss relative to ℓ_a is again O((δ^(1/3)+δ) Q_l). In (13) the cell changes use the moving center. All planar order, time independence, translation by even integers and path substitution arguments still hold. For the sparse change, piece gains for fixed endpoints are the same in either convention. A near-optimal path at fixed endpoints has the same slack. Thus §§4–5 operate with exactly the same powers and uniform constants. The initial square in the end control becomes the rectangle between the specified endpoints. These changes prove (30) by the integration of §8 without dividing by a variance.

### 9.2 Conditional mixing of finite tests

The joint family of the two fields is associated, meaning that increasing functions have nonnegative covariance. At a site, condition on the first value. The conditional law of the second is stochastically increasing in that value. Use the one-variable covariance inequality first conditionally and then on the conditional means. Independence and induction over sites give the assertion for finite collections.

Let Z be a list of reduced passage scores divided by Q_l at lengths comparable to l and velocities as in (30). For a function G with coordinate Lipschitz constants c_j, put A(Z)=∑ c_j Z_j. Since A±G are increasing, add the two cross-covariance inequalities with opposite signs on the two copies. Conditional independence and Cauchy–Schwarz give

    Var E[G(Z(U)) | X] ≤ Cov(A(Z(U)),A(Z(V)))
                        ≤ C (∑ c_j)² (1+u Q_l)^(−ε).             (31)

Thus, for any polynomial list size and polynomial Lipschitz constants in H, the centered conditional mean has norm ≤ H^(−D) for any requested fixed D if u Q_l ≥ H^L with L sufficiently large. Conditioning on only a subset of the base preserves this bound. The constants are uniform for any fixed deterministic prices in the test.

### 9.3 A maximum over small intervals

Let w be an even positive integer, s = ⌈w^(3/2)⌉, and suppose

    u Q_s ≥ H^L,                  d/s ≥ H^L,                     (32)

for large H and sufficiently large fixed L. All polynomial requirements below are set before L. Choose a fixed large exponent B, put r = ⌈s H^B⌉, T = ⌈r H^(3/2)⌉ and h = W_T/w, so h ≍ H^(1+2B/3). Use patches P_j = I_j(T). For integer y let b_y = P(Y in [y,y+w) | X) and let b⋆_j be the maximum of these probabilities for starts in P_j or either neighbor. Then

    ‖(b⋆_j)_j‖ ≤ C H^(1/16) B_T / h.                             (33)

We include details giving the small power loss, which suffices. First, in an independent full band of radius l between T and H T, consider all optimizers between positions within A W_l of a fixed center on its two faces, A fixed. For an interval I of width w in a bounded multiple of this window there is a test G_I between 0 and 1 with

    E G_I ≤ C H^(1/32) w/W_l,      ‖E[G_I | X] − E G_I‖₂ ≤ H^(−D). (34)

Up to a common failure probability ≤ H^(−D) it dominates the indicator that some such path visits I at the middle time. Here D may be as large as needed after B. Use a grid on the two faces and the middle line of mesh at most H^(−J) W_l, with admissible parity. For triples of grid sites with middle position in I enlarged by one mesh, take the smallest deficit of passage via the middle site from the corresponding full pair optimum, divided by Q_l. Use a linear cutoff equal to one below H^(−J₀) and zero above twice that, with value zero for an empty list. Choose J₀ large for the diameter test below, then J larger for the continuity estimate in §3.3. Rounding gives the domination. Every positive test witnesses a path through the enlarged interval of slack at most 2H^(−J₀) Q_l. All lists are polynomial in H, velocities in the required range by (32), so (31) proves the second bound.

For the first bound, enlarge the endpoint window by 3 W_l and count intervals of radius w needed to cover the possible near-optimal middle visits there. Outside probability H^(−D′) their number is ≤ C H^(1/32) for any fixed D′, with J₀ and the length cutoff large enough. Indeed, use the fixed allowance and the exponential tails in §3.3 for polynomial range and score cutoffs H^ξ, where ξ is an arbitrarily small fixed positive number. Use the two flank covers from §4.1 at those cutoffs, increasing the failure power there. Their product mass is ≤ H^(1/32) for ξ sufficiently small, since the mass exponent is fixed independently of failure. Apply §4.5 with requested diameter w/2, a polynomial fraction of W_l, to bound the number of separated representatives. The cover masses are kept at the smaller cutoffs when choosing the finer diameter. Average the witness event over even spatial translations by up to W_l, exactly as in §5.1. Each covering interval accounts for O(w+1) shifts and the cost of the exceptional event is negligible for D′ large. This proves (34).

To use (34) for a **selected** crossing apply §6 at the patch center, starting at T. For a selected patch and first regular radius l, the exterior event of §6.3 holds. Also, filling the missing part of its band outside J_l independently, with the retained vectors fixed, preserves optimality of the actual crossing for its own endpoints with probability at least 1/2. To justify this, apply conditional Markov on each band of size v at threshold C H_reg (l/v)^(2α), where H_reg is the fixed regularity threshold of §6. The sum of failure probabilities is at most 1/2 by regularity and a geometric sum. Take 2α < 1/3. On this good extension all unrestricted optimizers between allowed positions stay in J_l. Indeed (18) holds with exponent 2α, and the chord lower comparison and splitting at the largest departure as in §3.3 give range at most a fixed multiple of W_l, smaller than K W_l by fixing K large in §6. The old piece is optimal in the box and hence also in the extension. Only the original field is needed for this step.

For a fine interval I within the selected patch the corresponding conditional mass at l is therefore at most twice the product of the exterior mark probability given the outside base and the inside conditional probability of the unrestricted visit event in the extension. This follows by first fixing the old sample, then using the extension probability and dropping selection. For the latter probability use (34) projected to the inside base, plus a common conditional error of L² norm ≤ H^(−D/2). Cover all sliding intervals by unions of at most two aligned intervals of width w, splitting also at patch boundaries. The maximum over O(1+h) fine intervals of the centered test errors costs at most their root sum of squares. Thus the maximum inside norm is at most C H^(1/32) w/W_l for D large. The exterior mark vector norm is at most C(l/T)^(2/3) B_T by (23), (16) and (15). Inside and outside are independent for each patch, so the cost per radius is ≤ C H^(1/32) B_T/h. Above H T discard the entire patch mass at cost O(H^(−D) B_T) by (24)–(25), taking the regularity powers large after B. Sum over O(log H) retained scales and the bounded number of patch shifts. This proves (33).

## 10. Comparing adjacent intervals without a constant loss at every scale

We prove

    ‖( (1/w) ∑_{integer y in P_j} |b_y−b_(y+w)| )_j‖
        ≤ C H^(−1/3) B_T.                                       (35)

The issue is that shifting an optimizer's endpoints by w need not shift its physical middle position by w. The comparison will keep the position fixed and shift its label. All estimates are in the original diagonal chart. We use (32) with L large depending on fixed powers chosen below.

### 10.1 Restricting the comparison to a patch

For patch P_j let J consist of the sites of P_j at times (i−r,i+r]. Keep U there and complete the rest of that time band by independent fresh weights, independent also of the old bases. Denote this full band by U⋆. Given the actual exterior o of J in U, it is an iid band. Given also the inside base it has the base-completion law on J and fresh weights elsewhere. Use the following estimates, in the norm over j.

* Take as gate G_j the union of the exterior events of §6.3 for the patch and its immediate neighbors at dyadic radii T through H²T. These events are outside J since their retained boxes contain J. The norm of the vector of conditional gate probabilities is ≤ C H³ B_T, by (23), (16) and (15) summed over those radii. If Y is in one of those patches, the gate can be absent only for conditional mass of norm O(H^(−10) B_T) by (24)–(25).
* Except for conditional mass of norm O(H^(−10) B_T), whenever Y is in the patch or a neighbor, or γ touches J, the path between the two r faces stays within H^(1/4) W_r of Y. To check this, start the regularity estimate at the selected r-bin. First regularity by radius H^(1/8) r implies the bound because the range is then O(H^(1/12) W_r). For later radii l the possible patches are within C(W_T+W_l) of the selected r-bin. The matrix of permitted assignments has at most C(H+(l/r)^(2/3)) input bins per patch and C(1+(l/r)^(2/3)/H) patches per bin. Its Euclidean operator norm is at most the square root of the product by Cauchy–Schwarz. Sum against (24) with arbitrarily high power, using B_r ≤ C B_T. For the top remainder the distance is bounded by C(W_T+(1+Z′)W_d) with Z′ as in §6.4. Apply (25) with the cubic shift weight there, or group by integer values of 1+Z′ and apply the same matrix bound with l=d and the additional range factor. In the latter case the exponential tail of Z′, combined with the two bounds on N_k by geometric means, makes the sum over that integer finite and leaves an arbitrarily large power of r/d. This proves the estimate.
* The seam consists of positions within 10 H^(1/2) W_r of either patch boundary. Its conditional mass has norm at most C H^(−1/2+1/16) B_T by (33), since each seam uses O(1+h H^(−1/2)) intervals of width w. Call positions inside the patch beyond the seam the core. Under the preceding path bound, a touch of J from outside the patch forces a seam position. The same is true for Y outside the patch lying in one of the intervals [y,y+2w) with y in the patch.
* A band test failing with conditional probability ≤ H^(−40) for every exterior costs at most C H^(−17) B_T on the gate. More generally, if a quantity E₀ has conditional mean given o and the inside base of L² norm at most δ in that base uniformly in o, the conditional mean of 1_{G_j} E₀ given X has norm at most δ times the norm of the conditional gate probability. Fix the outside base and average over o, applying the triangle inequality in the independent inside base. Then take the remaining norm. For the failure indicator use conditional Jensen.

### 10.2 Fixing the exterior prices and the physical position

Use positions x,z on the two faces inside the patch at distance at least 3 H^(1/2) W_r from its sides. For each pair let the price be the best original prefix including the first face position x plus the best original suffix after the last face position z. Both are exterior quantities. Drop impossible pairs. Let Z be the best original score avoiding J, possibly −∞. For a shift a′ = 0 or w let P(a′) be the maximum of price plus the U⋆ crossing from x+a′ to z+a′. The **same** prices and unshifted labels are used in both calculations. With no feasible pair both calculated measures below are zero. Otherwise choose a maximizing pair and its leftmost optimal crossing. The following comparisons hold outside tests of total conditional failure O(H^(−40)) for each fixed exterior.

First all allowed optimizers at both shifts stay inside the patch. Indeed, in units W_r the patch width is O(H), all physical chord speeds are small by (32), and splitting at the largest deviation as in §3.3 gives departure at most C(log H)^C in these units with the requested probability. Use Z in §3.2 of order a sufficiently large multiple of log H, absorbing the log of the range. This also supplies fixed polynomial range and reduced subscore bounds, independent of the choice of B. Consequently P(0) ≤ f(U). On a core selection with the path bound of §10.1, the actual segment is admissible, hence P(0)=f(U). On avoidance of J, P(0) ≤ f(U)=Z.

Let Δ = H^(−B₀) Q_r for a sufficiently large fixed B₀, specified before B. The shift splice of §3.3 gives

    |P(w)−P(0)| ≤ Δ/100.                                         (36)

Indeed change both endpoints by ±w and retain the entire middle half of any of the relevant optimal crossings. The cost in score is at most C(H+log(1/δ))^C δ^(1/3) Q_r where δ is a constant multiple of w/W_r, by (11) and the two short joins. One may take the short cuts at distance about 4δr, which is large by (32). The constants and powers here do not depend on B. Choose B large after B₀. The price does not change when correcting a shift. Taking the comparisons both ways proves (36).

For finite Z the chance that |P(0)−Z| ≤ 10Δ, on the range and score controls, is O(H^(−40)). Use §4.3 in the full fresh band with the given prices, exterior threshold Z and a polynomial radius R large enough for the optimal crossings. All substitutions between fixed short-piece endpoints are allowed. Choose m a sufficiently large power of H for (14) and the failure bound, then B₀ for its tolerance 10Δ. Thus on a good core selection P(0)>Z+10Δ if Z is finite.

We explain the use of §4.4 with prices. Its conclusion holds for two paths near the **same priced maximum**, possibly with different endpoints. The endpoints range over the allowed sets and the prices are fixed conditional on o. In the proof on a short piece, take Z₀ to be the maximum including prices over all allowed paths avoiding the larger region of that piece. The other path witnesses avoidance. The rest of the proof is unchanged since the local substitutions keep the two face labels fixed and prices are exterior. A path with priced slack at most λ has at most that slack for its own endpoints. This gives its range and subscore bounds from the one-field estimates when λ ≤ Q_r. All these tests are made on the independent full band conditional on o.

On a core selection, compare the actual U piece to the corrected shifted optimizer at shift zero. Both are within 3Δ of the same priced optimum. Use the priced diameter assertion in two slabs at signed distances [r/4,r/3] and [−r/3,−r/4]. First choose the polynomial precision for §5.1 at the available range and cost bounds, with failure H^(−42). Apply it with identical fields, which is allowed at redraw zero. Then choose the priced diameter and B₀ for that precision and the required failure power. These choices are independent of B. We get a common vertex in each slab. Both slabs are in the retained middle half, so these are meetings with the **uncorrected** shifted optimizer. Between the meetings both the original and shifted segments are leftmost optimal in the common patch. For the original this follows from consistency in the global field and for the shifted path from consistency in U⋆. They use the same weights there, and both lie in that patch. Hence they agree between the two meetings, including at time i. This also applies to the exact zero-shift chosen optimizer. Thus both physical middle positions are Y, even if other maximizing crossings exist. Their labels are Y and Y−w respectively.

### 10.3 Replacing the position by a Lipschitz test

For clarity, the exact optimizer need not itself be a Lipschitz function of passage values. We construct measures π(0), π(w) of mass at most one on a common grid of middle labels. Use grid cells of width at most H^(−B₂) W_r on both unshifted faces and the middle line. Choose admissible representatives, using the same labels for both shifts. Include all possible middle labels in the patch enlarged by W_T on either side. Use the largest finite price in each pair of face cells, discarding empty pairs. For each such cell pair and each middle representative form the sum of that price and the two full half-band passage values between the three representatives translated by a′, divided by Q_r. Denote the values v and their maximum m⋆. Choose λ = H^(−B₁), with B₁ large after B, and B₂ large after B₁. There are polynomially many triples. All tested physical pair velocities are at most 1/20 for L large.

By the rounding proof in §3.3 each of the two half-score errors is at most λ Q_r/10 except for conditional failure O(H^(−42)), simultaneously. Splitting an exact optimizer, then in the reverse inequality taking the actual endpoint pair realizing a cell price and keeping the tested middle site, gives

    |Q_r m⋆ − P(a′)| ≤ λ Q_r.

Every triple with v ≥ m⋆−λ gives an actual priced crossing of slack at most 3λ Q_r through the indicated physical middle site. Apply the priced diameter estimate now at precision w/H², a polynomial fraction of W_r. Choose B₁ for that tolerance and 3λ Q_r much smaller than Δ. Thus on the good core every supported middle label is within w/H² of Y−a′.

Give each triple weight max(0,1−(m⋆−v)/λ) and divide by the sum, at least one. Project onto the middle labels and multiply by a cutoff equal to one at Q_r m⋆ ≥ Z+4Δ and zero at Q_r m⋆ ≤ Z+2Δ, with linear interpolation and value one if Z = −∞. On the good core both measures have mass one. If γ avoids J both have mass zero by (36) and P(0) ≤ Z. These implications include the empty-pair convention. Each interval mass has polynomial coordinate Lipschitz constants in the normalized half-band scores uniformly in the exterior prices. Indeed the maximum changes by at most the maximum change of a triple, each raw weight has Lipschitz cost O(1/λ), and normalizing a vector of nonnegative weights of sum at least one costs at most twice the sum of their absolute changes. The final cutoff costs O(Q_r/Δ).

For each fixed exterior the two calculated measures have the same mean by translation of the full iid band through the even integer w. For any fixed label interval the centered conditional means given the inside base have L² norm at most H^(−D₄) by (31), introducing an independent base outside J in the new band and projecting it out. On the gate use §10.1 and sum over integer starts relative to the beginning of each patch, padding by zero. After division by w this costs at most C h H^(3−D₄) B_T in vector norm.

To compare with b_y and b_(y+w), use the indicators that Y−a′ belongs to [y,y+w). On the gated good core, moving a label by at most w/H² changes membership for at most 2(w/H²+1) integer starts. Divide by w and average over the measure. The core mass vector norm is at most B_T. On avoidance the measures are zero. Any remaining true interval mass there is covered by the seam or the path exceptions. On every exceptional sample the total discrepancy per shift, summed over starts and divided by w, is at most two, since each point belongs to exactly w sliding intervals. If the gate is absent only the true interval mass enters, covered by the first estimate of §10.1. Thus by conditional Jensen and the triangle inequality the left side of (35) is at most

    C [ H^(−1/2+1/16) + H^(−2) + 1/w + H^(−10)
        + H^(−17) + h H^(3−D₄) ] B_T.

Choose D₄ > 10+2B/3. This proves (35). In order, the coarse range and failure powers determine the bypass and two-meeting precision B₀, then B determines the shift size, then B₁,B₂ and the mixing and regularity powers can be fixed. Finally L in (32) can be taken large for all length and mixing conditions since u ≤ 1. No exponent is required to dominate itself.

## 11. Iteration and completion

Define a sliding squared mass at integer width w by

    A_w² = (W_d/w²) ∑_{y integer} E b_y².

This is comparable to (W_d/w) B_s² for s = ⌈w^(3/2)⌉ ≤ d. Indeed average over the w grids of starts modulo w, using bounded overlap for bins of comparable length. Moreover

    A_w² − A_(2w)² = W_d/(4w²) ∑_y E (b_y−b_(y+w))²,              (37)

by adding two adjacent intervals. In each square bound one factor by 2 b⋆_j. By (33), (35) and Cauchy–Schwarz, when (32) holds the difference is at most

    C H^(1/16−1/3) W_d/(w h) B_T² ≤ C H^(−1/4) A_w².

The last inequality uses ordinary grouping as in (15), so its constant multiplies only the error.

For fixed u>0 start at an even width w₀ comparable to u^(−2) and double. On widths with min(u√w,d/w^(3/2)) above a large fixed threshold, take H a small fixed multiple of this minimum to power 1/L, enlarging L if necessary for rounding. The error per step is ≤ 1/2 and the sum of errors is uniformly bounded. Indeed it is bounded by a constant times the sums of (u√w)^(−1/(4L)) and (d/w^(3/2))^(−1/(4L)) over eligible widths, geometric series from opposite ends. The product of reciprocal factors is bounded since −log(1−x) ≤ 2x for 0 ≤ x ≤ 1/2. At the upper cutoff A_w² ≤ W_d/w = O(1) by ∑ b_y = w. Reaching the lower cutoff from w₀ costs only a fixed grouping factor. If there is no eligible width, d/w₀^(3/2) is bounded, or the desired estimate below is trivial. It follows that for any fixed comparison constants,

    B_s² ≤ C (s/d)^(2/3)       when s ≍ u^(−3),  s ≤ d.          (38)

Indeed one can compare the aligned bins to those of w₀ by bounded overlap. The starting width can be rounded upward to an even integer, with no change of order. The even shift was necessary for the parity lattice.

Use (26) with s as in §8 on N^(−1/3) ≤ u ≤ u₀. At the j-th interior band from the nearer end the cost is at most C Q_s² j^(−2/3). Including the two end blocks, summing gives

    C(u) ≤ C Q_s² (N/s)^(1/3) ≤ C Q_N / u.

For smaller u use the variance bound. For u ≥ u₀ factor out (1−u)/(1−u₀) in (2) and use the bound at u₀. Restoring the initial site gives the upper correlation bound of (29).

For the derivative lower bound apply (27) on a bounded-overlap collection of order N/s central bands, now using the **lower** estimate in (15). This yields D(u) ≥ c N(s/N)^(2/3) on the same interval and D(u) ≥ c N below it by monotonicity. At u=1 use (4) on the scored sites at times 1 through N. By §6.1, with probability at least 3/4 the path stays in a fixed tube of width C W_N. By the path and subset count of §5.3 with K large, with probability at least 3/4 at least half its scored sites have weight ≤ K. The sum of those marginal visit probabilities in the tube is at least cN. Cauchy–Schwarz over at most C N W_N sites gives D(1) ≥ c Q_N. Monotonicity fills the remaining interval. For the upper bound use D_total(0) ≤ C N and, for u ≥ N^(−1/3), monotonicity and the covariance upper bound to get

    D_total(u) ≤ (2/u) Cov(T_n,T_n^(u/2)) ≤ C Q_N / u²,

where the superscript in this display indicates the redraw probability. This proves the derivative comparison including the origin. Integrating it from u to 1 and from 0 to u and dividing by Var T_n ≍ Q_N² gives the two assertions for correlation. In particular the relevant integral from u to 1 of (1+v Q_N)^(−2) is exactly (1−u)/[(1+Q_N)(1+u Q_N)]. The origin alone and an increase of comparison constants cover any bounded lengths excluded by the cutoffs.

For the original time parameter, (29) gives correlation comparable to exp(−t)/(1+(1−exp(−t)) n^(1/3)). This is a statement about the optimized energy, uniformly through the critical window and out to independent redraw. It makes no assertion that the covariance derivative equals the expected intersection size of two particular geodesics.
