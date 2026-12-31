# Scalar reduction for the three pair columns and three private columns

This appendix proves the step used in [Section 5.1](proof.md#51-from-a-linear-cost-to-prescribed-norms). It adapts the proof of [Zhen and Wang, arXiv:2612.35180v1, Supplement S3–S6](https://arxiv.org/html/2612.35180v1) (ZW), building on the variational method of [Adesso and Fang, Appendices D–G](https://arxiv.org/html/2612.26557v1). Equation numbers of the form (Snn) below refer to ZW. We use their local analytic estimates by reference, stating the inputs and output of each use. Their Lemma S1(ii) as stated has six positions. Its conclusion for the nine positions below requires an argument.

Let 𝒦Y place the matrices Yₑ in the indicated slots, all other slots zero.

    A  B  .  U  .  .
    C  .  D  .  V  .
    .  E  F  .  .  W

Let |Y|² = Σₑ ‖Yₑ‖₂² with Hilbert–Schmidt norms. Denote tr(X log X) by g(X) and g(XX†) by G(X). Given any nine real costs γₑ, define

    J₀(Y) = G(𝒦Y) − Σₑ G(Yₑ) − Σₑ γₑ ‖Yₑ‖₂².

**Lemma.** For every common block order n and |Y| = 1,

    J₀(Y) ≤ max { J₀(z) : z is a unit tuple of nine complex numbers }.      (A)

## 1. The incidence and the regularized problem

We use two graphs. In the bipartite graph the nine positions are edges from array rows to array columns. It is connected with nine vertices and nine edges. Its unique cycle passes through A,C,D,F,E,B in that order. In the link graph the positions are vertices. Use **every pair** of positions in a common row as a row link and AC, BE, DF as column links. This gives twelve links, with maximum degree three. The link graph itself has additional cycles. The three row triangles impose only identity transports. Section 4 makes explicit why they introduce no extra compatibility equations.

Write Aₑ = YₑYₑ† and Bₑ = Yₑ†Yₑ. For a map S summing coefficients Mₑ tensored with Yₑ, with orthogonal coefficients of squared norms qₑ, write

    F_S(Y) = G(SY) − Σₑ qₑ G(Yₑ).

Fix a, ε > 0 with a < 1/2 and α = 1/64. Use the following objective on the unit sphere, as in (S17)–(S23).

1. In 𝒦, tensor the matrix unit of each position e with the outer product of two unit vectors, one on each side. Each vector has component √(1−a) on a common label and √a on its private label e. Call the resulting map Sₐ. Replace F_𝒦 by F_Sₐ, retaining the cost.
2. For each link, use D,E equal to its two A matrices on a row and its two B matrices on a column. In both orders add ε times the integral from 0 to 1 of
   `[g(D+tE) − g(D) − g(tE)] t^(−1−α) dt`.
3. For each link add ε times the integral of F_S against exp(−|c|) dc dr, over real c and 0 < r < 1/2. In a fixed ordering e,f of the link put H = diag(uYₑ,vY_f), where u,v > 0, u²+v² = 1, u/v = exp(c/2). Use S Y = [1 r / 0 1] H on a row and S Y = H [1 r / r 1]^(1/2) on a column. A slash separates matrix rows.

Call the result J. Each term is homogeneous of degree two and additive on componentwise direct sums. All terms are invariant under independent left unitaries per row and right unitaries per column. For Sₐ the two matrices of flagged coordinate vectors have Gram matrices ≥ aI since the private labels are orthogonal. Vectors for different rows on the left or different columns on the right are orthogonal. Restricting to their spans gives invertible 9 by 9 outer factors around diag(Yₑ). In particular the rectangular array presents no invertibility issue after this restriction.

The uniform estimate (S24) applies. Indeed the two unit vectors of coefficients, before and after flagging, have overlap 1−a for a unit tuple, and the same marginal Σₑ Aₑ after tracing out the left coefficient space. Thus one needs continuity only for conditional entropy with fixed first dimension, here at most 30. The integral in step 2 is bounded by the scalar binary mixing bound (S20), whose integrand before weighting is O(t(1+|log t|)). Pinching the two labels of the probe Gram on the unmixed side in step 3 costs at most the trace times log 2. After subtracting the block terms only the bounded scalar weight terms remain. All counts are fixed. These estimates give uniform convergence J → J₀ as a, ε tend to zero and boundedness of J on unit tuples, independent of n.

For fixed a, ε let cₙ be the maximum of J at order n and c★ the supremum over n. We prove c★ = c₁. In the following estimates “rapid” means O(M^(−k)) for **every** fixed k > 0 as M → ∞. Polynomial bounds in M and rapid bounds are uniform in block size. Constants may depend on a, ε, γ and the fixed array.

## 2. Comparing Grams when a row has three entries

At a fixed-order maximum the left kernels agree within every row and right kernels agree within every column. Here is the kernel argument of ZW S3.4 in this setting. If a block is singular add ±sxy†, with unit left and right null vectors x,y. Both Grams increase by the corresponding rank-one term of weight s². Averaging the signs in J − cₙ|Y|², convexity of g bounds the loss in each F_S by O(s²). Indeed the averaged full Gram gains s² times a positive matrix of bounded rank and trace qₑ, so the possible qₑ s² log(s²) term cancels that of the block. All link mixing terms are nondecreasing by operator monotonicity of log. If x is outside the neighboring left kernel, for 1/2 ≤ t ≤ 1 the coefficient of s² log(s²) in the perturbed g(D+tE) is the squared projection of x onto ker D ∩ ker E, strictly below one. This follows by restricting to the old range and that projected direction and taking the Schur complement, with the old positive spectrum bounded below on this t interval. The resulting gain of order s² |log s| contradicts maximality. The right kernel has the same argument. Connectivity now gives a common positive rank, and removing null rows and columns in local bases preserves J and maximality at the reduced order.

For each ordered link write

    T_D(E) = ∫₀^∞ [log(D+tE) − log D] t^(−1−α) min(1,t^(2α−1)) dt.

This positive operator is the derivative in D of the sum of the two ordered mixing integrals, by the substitution t ↦ 1/t in one of them. To justify (S26) at a three-entry row, put one block in singular bases as √D. Let T_L be the **sum** of the two row derivatives for it and T_R the column derivative, or zero at a private column. Both are positive. On a spectral band Π of D from λ to 5λ/4, take p = xx† for a unit x in that band. Vary the block to √D(I ± i s p). With Z = i[D,p], the second order coefficient of the averaged mixing terms divided by ε is at least

    ⟨√D x,T_L √D x⟩ + ⟨x,Dx⟩ ⟨x,T_R x⟩ − tr(T_R Z D⁻¹ Z).

This is (S27) summed over incident links. The left Gram changes only at second order. The column estimate uses the resolvent derivative of log and is linear in the link derivative bound. The remaining objective can lose at most a constant times s² ⟨x,Dx⟩ to second order. For (S28), the lower bound on the full Gram by a times MₑMₑ† ⊗ D follows from the flagged right factor or the two-label probe. The log D contribution cancels the block derivative. The other coefficient depends only on bounded matrices of fixed size. Thus the displayed expression is ≤ C⟨x,Dx⟩.

Since Z is band supported and ‖Z‖₂ ≤ λ/2, the last term in absolute value is ≤ λ ‖Π T_R Π‖/4. First maximize the T_R expectation on the band, then vary x to bound the T_L compression, using D ≥ λΠ there. Each individual positive derivative now has a bounded band compression, including both row neighbors of a private block. This supplies precisely the hypothesis for the one-pair argument (S29)–(S31). In detail, (S29) represents T_D(E) as an integral of resolvents of D sandwiching an increasing matrix M_z with M_{bz} ≤ b^(1−α) M_z for b ≥ 1. Integration on [λ,2λ] bounds ‖Π M_λ Π‖ by Cλ. For bands λ ≤ μ, integrating the geometric mean of their diagonal bounds gives a summable geometric bound in λ/μ. This gives T_D(E) ≤ CI. For τ(R) = tr(E/R − D)₊ the interval [1/R,2/R] yields (S30), and the resolvent estimate following it gives −(log τ)′ ≥ c R^(α−1) almost everywhere while τ > 0. Consequently, uniformly at these maxima,

    tr(E − RD)₊ ≤ C R exp(−c R^α),         R ≥ 2.                  (B)

Choose a fixed-order maximizer Y⁰ within exp(−M) of c★ after kernel removal. Write Yₑ⁰ = √Aₑ Uₑ with unitary Uₑ. Put Vₑf = I for a row link and UₑU_f† for a column link. With R = M² solve for nonnegative corrections

    Zₑ = Σ_{f adjacent e} [(Vₑf A_f Vₑf†/R − Aₑ)₊ + Vₑf Z_f Vₑf†/R].

In the sum of trace norms the linear part has norm at most **3/R**. For R > 3 iteration from zero converges, with total trace rapid by (B). Replacing Aₑ by Aₑ + Zₑ and retaining Uₑ changes the tuple by a rapid amount since the squared Hilbert–Schmidt change in a square root is ≤ tr Zₑ by square-root monotonicity. For the corrected tuple Y, now using its Grams, we have in both directions

    Vₑf A_f Vₑf† ≤ M² Aₑ.                                         (C)

## 3. Transport on each link

Here we specify how the estimates underlying ZW Lemmas S4 and S5 apply to the changed objective. Let Nᵢ and Wⱼ be arbitrary matrices assigned to the three rows and six columns. Use Nₑ,Wₑ for the incident values. Suppose

    ‖Nₑ‖ + ‖Wₑ‖ + ‖Aₑ^(−1/2) Nₑ Aₑ^(1/2)‖ is polynomial,
    ‖NₑYₑ − YₑWₑ‖₂ is rapid.                                     (D)

The required conclusion, for bounded real t and each oriented link, is

    Pₑf(t) = Aₑ^(it) Vₑf A_f^(−it)
    ‖(NₑPₑf(t) − Pₑf(t)N_f) A_f^(1/2)‖₂ is rapid.                (E)

**Verification of the analytic hypotheses.** Each map in Section 1 intertwines left row and right column actions as in (S36), since its factors mix only equal row labels on the left and equal column labels on the right. The cost is diagonal. In particular this remains true for a column with just one incident position. Use the cutoff regularization (S38)–(S41) with

    ℓ = exp(−M) + |Y−Y⁰| + maxₑ ‖NₑYₑ − YₑWₑ‖₂.

It is rapid and |log ℓ| ≤ M. Specifically, keep t ≥ ℓ in the mixing integrals and replace the pair concatenation by the two-label factor with Gram [1 (1−2ℓ) / (1−2ℓ) 1], acting on the shared side. The entropy loss bound follows by mixing the original Gram with its sign flip in proportions 1−ℓ, ℓ. After subtracting c★|Y|² the resulting objective is everywhere ≤ 0, within O(ℓ^(7/8)) of zero at Y, and has rapid gradient there. For the last two estimates the gradient bound in (S38) and its half-Hölder estimate require only bounded coefficient factors with a bounded number of copies. Our maps have at most nine rank-one coefficients. The total integration mass is O(ℓ^(−α)). Thus the error for the omitted and changed integrals is O(ℓ^(1−α)(1+|log ℓ|)), the move from Y⁰ costs O(ℓ^(1−α)), and testing a step √ℓ along the gradient proves the assertion.

One further degree-dependent comparison must change. In (S42)–(S44) use ρᵢ = Σ_{row i} Aₑ and σⱼ = Σ_{column j} Bₑ. All incident pairs were included in (C), so

    ρᵢ/(1+2M²) ≤ Aₑ ≤ ρᵢ,        σⱼ/(1+M²) ≤ Bₑ ≤ σⱼ.

For a private column the latter upper bound is equality. On the restricted flagged spaces the outer factors mix only copies of the same ρᵢ or σⱼ. The two-label factors have inverse norms O(ℓ^(−1/2)), with squared middle weights ≥ const · ℓ exp(−|c|) as in (S43), taking c = 0 away from probes. For each regularized map S, the left Gram of SY therefore lies between const · M^(−2) ℓ³ exp(−|c|) ρ and const · ρ, using the repeated row references ρ. The right inequality with σ holds in the same two directions. Consequently the log differences in (S44) have the same bound O(1 + log M + |log ℓ| + |c|), with changed constants.

**Why these checks suffice for (E).** We record the rest of the deduction to isolate exactly which estimates are imported. Write Dₑ = NₑYₑ, define 𝒰 on tuples by left log Aₑ minus right log Bₑ, and define ℒ_S by left log((SY)(SY)†) minus right log((SY)†SY). Let λ be the positive measure on the regularized maps in (S39). Put E_S = ℒ_S(SD) − S(𝒰D). The two ways of multiplying the gradient by the actions give (S45) and (S46). In particular

    |∫ S† E_S dλ| is rapid.

Indeed replacing YₑWₑ by Dₑ in the difference of log terms costs at most a polynomial times ℓ^(1−α) by the comparison just verified. The cost commutes with both actions. In (S46) the scalar cost cancels the integrated difference between the two right logarithm quadratic forms up to rapid error.

Now use the two-copy test of ZW S4.2, (S47)–(S53). It applies separately to each S before integration. The only algebraic requirements are diagonal S† S, the intertwinings and the three-factor bounds above. For clarity, for a self-adjoint operator H and vector v let μ(H,v) put the squared projection norm of v at each eigenvalue. Use the signed measure

    ω = ∫ [μ(𝒰,(S† S)^(1/2) D) − μ(ℒ_S,SD)] dλ.

Its mass is zero and its first moment is rapid by the gradient difference. Testing upper triangular doubled blocks with diagonal Yₑ, exp(s/2)Yₑ and upper entry ℓ^(1/4)Dₑ gives

    ∫ k(z−s) dω(z) ≥ −rapid,      |s| ≤ L = |log ℓ|/8,
    k(u) = u/(1−exp(−u)),          k(0) = 1.

Here the Schur complement (S48) uses SD equal to the repeated row action on SY. The integrated fourth-order error after dividing by ℓ^(1/2) is at most a polynomial times ℓ^(3/8−α), while the initial deficit contributes at most a polynomial times ℓ^(1/4). The divided difference separates into k, a constant and the right log, so (S46) gives the claimed inequality. For the exponential moment (S53), the positive first exponential uses the same row action. On the right the discrepancy from the repeated W action has norm O(ℓ) in Hilbert–Schmidt norm. After multiplication by (SY)⁻¹ on the left, the inverse right factor in (S43) costs O(ℓ^(−1/2)) times a polynomial since Yₑ⁻¹NₑYₑ is polynomially bounded by (D). Interpolation as in (S53) gives ∫ exp(|z|/2) d|ω| ≤ poly(M) ℓ^(−α). None of these estimates counts neighbors.

Integrating the k inequality on [−L,L] yields a nonnegative second moment up to rapid error. Indeed the scalar integral is (z+L)²/2 plus a constant with error O(exp(−L/4+|z|/2)), and 1/32 > α. Expanding the second moment yields

    ∫ z² dω = −∫ ‖E_S‖₂² dλ − 2 Re ⟨𝒰D, ∫ S† E_S dλ⟩.

The individual exponential moments for Dₑ are polynomially bounded using both Nₑ and Yₑ⁻¹NₑYₑ. Thus |𝒰D| is polynomial and each individual probe has rapid integrated squared error, which is (S37).

Finally, the passage from (S37) to (S55) in ZW S5 is a **two-position** estimate. It uses only the probe of that link, (C), (D) and the bounded tuple norm. In mixed spectral bases with eigenvalues x,y, the off-diagonal first derivative at r = 0 of the conjugated log in (S56) has multiplier k(c + log(x/y)) on row links and u/(2 sinh(u/2)) at u = c + log(x/y) on column links. The relative perturbation bound after (S56) is polynomial for |c| ≤ B log M, by (C). It permits taking this derivative in the integrated estimate by averaging over r in [M^(−j),2M^(−j)] with j large at fixed B. The Fourier cutoff argument (S57)–(S59) differentiates the row kernel twice by integration by parts, leaving a nonvanishing Fourier multiplier on every bounded frequency interval in either case. Its tail bound uses ‖Aₑ^(±1/2) Vₑf A_f^(∓1/2)‖ ≤ M from (C). This proves (E) uniformly, including both orientations. No change to the Fourier argument or the two-copy kernels is needed.

## 4. Solving the compatibility conditions

Here the topology matters. The original claim that removing one link leaves a tree would be false for our full link graph. For the construction of the actions, retain just row links AB, AU, CD, CV, EF, EW and column links AC, BE. These eight links connect nine positions in a tree. The discarded row links BU, DV, FW follow by transitivity within a single row, including for exact equality of the actions. There remains precisely **one** column link DF to check.

Use Tₑf = I for a row and Tₑf = Yₑ Y_f⁻¹ for a column. Root the tree at any o, and let T_g transport from o to g by multiplying these matrices in order of action. Both the norm of each directed transport and the norm with weights Aₑ^(−1/2) on the left and A_f^(1/2) on the right are ≤ M by (C) and polar decomposition. This applies also to inverses. For the missing link f → e define

    B = Tₑ⁻¹ Tₑf T_f.

If N and A_o^(−1/2) N A_o^(1/2) are polynomially bounded and ‖[N,B] A_o^(1/2)‖₂ is rapid, set N_g = T_g N T_g⁻¹. These are constant along all row links. On a tree column put W = Y_g⁻¹ N_g Y_g using either incident position, and on a private column use its only position. On DF use f. The error on e is Tₑ [N,B] T_f⁻¹ Y_f. Inserting A_o^(1/2) A_o^(−1/2) after the commutator shows it is rapid. All norms in (D) have polynomial bounds.

For a product P along any path of bounded length and bounded frequencies, (C) bounds both weighted operator norms by M to the path length. Telescoping (E) therefore gives rapid transport error measured on the right by the starting square root. First choose N = B. Every unitary loop P based at o then satisfies ‖[B,P] A_o^(1/2)‖₂ rapid. Next choose N = P and use the estimate on a second loop Q. This proves

    ‖[P,Q] A_o^(1/2)‖₂ is rapid                                     (F)

at every root, uniformly on the bounded paths and frequencies. This is the two-use argument of ZW S6.1. The extra row links posed no equation on N.

## 5. Approximating the nine blocks simultaneously

We give the details connecting (F) to the dimension-independent approximation in ZW S6. Let A = A_o. Reversing a loop and shifting all frequencies by s gives a loop A^(is)P†A^(−is). Taking its commutator with P and tracing against A yields by (F)

    Σ_{x,y} (x−y) |P_xy|² exp(−is log(x/y)) = rapid,   |s| ≤ 1,

in an eigenbasis of A. Its second derivative is polynomially bounded by the two weighted operator bounds and log² u ≤ const · (u+1/u). Finite differences with step an arbitrarily high inverse power of M give rapid first derivative at zero. Since (x−y) log(x/y) ≥ 4(√x−√y)², this proves rapid ‖[P,√A]‖₂.

Delete position D from the **bipartite** graph, leaving a tree. Choose local bases along it to make all polar factors identity except U at D. The link transports change by the local left unitaries at their endpoints, preserving the estimates. The only nontrivial zero-frequency transition is now DF. For any starting position, go by the link tree to this link, traverse it and return by the tree. The resulting loop is U or U†. Going from f to e on the link tree at frequency t and back at zero gives Aₑ^(it) A_f^(−it). With Hₑ = √Aₑ we have, for every e,f,

    ‖[U,H_f]‖₂ + sup_{|t|≤1} ‖[Aₑ^(it),H_f]‖₂ = rapid,
    M^(−16) A_o ≤ Aₑ ≤ M^16 A_o.

The latter uses tree distances at most eight. Integrating the squared commutator on [−1,1] gives a rapid sum of |(H_f)_xy|² weighted by min(1,log²(x/y)) in the Aₑ basis. Multiplying entries instead by (√x−√y)/(√x+√y) gives a matrix Z of rapid Hilbert–Schmidt norm. Since [Hₑ,H_f] = Hₑ Z + Z Hₑ, its trace norm is rapid.

For completeness the binning argument of ZW S6.2 works for this fixed family as follows. Partition log A_o into intervals of width 1/M with common uniform random shift. Let ℰ pinch onto the intervals, and let D₀ be the scalar exp(left endpoint/2) on each interval. Then D₀ ≤ H_o ≤ exp(1/(2M)) D₀. The probability of separating x,y is min(1,M|log(x/y)|). Cauchy–Schwarz and the preceding weighted sum make the expected squared Hilbert–Schmidt loss for every Hₑ rapid. For U use

    (x+y) min(1,log²(x/y)) ≤ const · (√x−√y)²

and the commutator with H_o. The two losses for U, weighted by H_o on either side, are rapid in mean square. Choose a shift bounding the sum by its expectation. Set V = ℰ(U). The estimates with H_o also hold with Hₑ or ℰ(Hₑ) by the polynomial comparisons above and ℰ(Hₑ)² ≤ ℰ(Aₑ) ≤ M^16 ℰ(A_o).

On the pinched algebra use trace τ(X) = tr(D₀² X), of bounded total mass. The Hermitian matrices D₀⁻¹ℰ(Hₑ) and the real and imaginary Hermitian parts of V have polynomial norms and pairwise rapid τ two-norm commutators. Indeed, for the first nine matrices the two inverse factors cancel in τ one-norm, so use the trace-norm commutator bound and the pinching errors. For a mixed pair the single inverse cancels in τ two-norm, leaving the commutator of ℰ(Hₑ) and V, controlled by the weighted losses. Both I−V†V and I−VV† are positive with rapid τ traces from the losses for U. A rapid τ one-norm upgrades to rapid τ two-norm under polynomial operator bounds.

If the operator norms are O(M^d), choose an integer k > d+2. Within each current block partition the spectrum of the first Hermitian matrix on a shifted grid of width M^(−k). For any other matrix T the expected squared τ two-norm lost by pinching is at most M^k ‖[H,T]‖₂,τ ‖T‖₂,τ, where H is the matrix being partitioned. Pick the shift for the sum of losses, round H to midpoints and pinch the others. The remaining commutators stay rapid by the polynomial operator bounds. Repeating for a fixed eleven matrices yields common diagonal approximants with errors O(M^(−k)) plus rapid errors in τ two-norm. Multiplying by D₀ converts this norm to Hilbert–Schmidt norm. For position D the extra product with V costs at most O(M^d) in the error bound. Thus the corrected tuple is within o(1) of a simultaneously diagonal tuple in the chosen local bases.

The objective J is uniformly continuous on bounded balls by the cutoff estimates of Section 3, taking a fixed small cutoff before letting the distance tend to zero. The approximating tuples have squared norm tending to one and J tending to c★. For diagonal tuples J is the sum over diagonal coordinates of scalar objectives, at most c₁ times the squared norm by homogeneity. This proves c★ ≤ c₁. The other inequality is immediate. Finally take a, ε to zero using uniform convergence on the unit sphere. This proves (A).
