# Strong mixing on the closed disk beyond polynomial gaps

## 1. Statement and comparison

Let α in (0,1) be irrational, let qⱼ be its continued-fraction denominators, and put ℓⱼ = log qⱼ (natural logs). Ignore the initial terms with qⱼ = 1. Mark an increasing sequence of indices j(k), and write Xₖ = ℓ_{j(k)}. The successor **in the full continued fraction** of q_{j(k)} is q_{j(k)+1}.

**Theorem.** Suppose the marks can be chosen so that

```
ℓ_{j(k)+1} / Xₖ → ∞,             X_{k+1} ≤ Xₖ^1.05 eventually.      (A)
```

There is an orientation-preserving, normalized-area-preserving C∞ diffeomorphism of the closed unit disk, smooth up to its boundary, with rotation by α on the boundary, with 0 its only periodic point, and strongly mixing for area. In fact, it has the jets of rotation at 0 and on the boundary. For fixed Lipschitz observables the centered correlations are O(1 / log log log n).

The affirmative existence answer to [PC-15843](https://openrsi.foundation/openrsi-physics/commons/p/PC-015843/) is already in Jian Wang, Peizheng Yu and Qinglong Zhou, [*Smooth Mixing Pseudo-Rotations of the Disc*, arXiv:2612.39671v2](https://arxiv.org/abs/2612.39671v2), December 25, 2026 (WYZ). The contribution here is a larger sufficient class of rotation numbers for the **same** construction problem. It also gives partial progress on [WYZ §1.5, Question 2](https://arxiv.org/html/2612.39671v2#S1.SS5). Decimal section, lemma and equation numbers refer to that version of WYZ. We use ordinary real powers throughout, so for example tᵢ^1.05 means the 1.05 power of tᵢ.

[WYZ Theorem A, (1.1)](https://arxiv.org/html/2612.39671v2#S1.E1) imposes the first condition in (A) and X_{k+1}/Xₖ = O(k^B) for some fixed B. The first condition implies X_{k+1} ≥ 2Xₖ eventually. Thus k^B = o(Xₖ^0.05), proving inclusion. The earlier [Fayad–Saprykina weak mixing theorem](https://arxiv.org/abs/math/0502067) for arbitrary Liouville angles does not imply decay along every sequence of times.

**Strictness.** After any finite continued-fraction prefix ending with sufficiently large qⱼ, choose each next partial quotient as

```
a_{j+1} = ceil(exp(ℓⱼ^1.04) / qⱼ).
```

Then exp(ℓⱼ^1.04) ≤ q_{j+1} < exp(ℓⱼ^1.04) + 2qⱼ by the denominator recurrence. Consequently ℓⱼ^1.04 ≤ ℓ_{j+1} ≤ ℓⱼ^1.04 + log 3. All large indices can be marked in (A). For **any** subsequence the ratio X_{k+1}/Xₖ is at least Xₖ^0.04. This dominates every polynomial in k, since log ℓⱼ grows at least geometrically. Even thinning the sequence cannot recover (1.1). These examples are Liouville and Brjuno, since ℓ_{j+1}/qⱼ ≤ (ℓⱼ^1.04 + log 3) exp(−ℓⱼ) is summable. We make no claim of the slow derivative growth in WYZ Theorem B. Indeed for this family [WYZ Corollary 8.2](https://arxiv.org/html/2612.39671v2#S8.SS2) excludes that extra conclusion.

## 2. What is used from WYZ

We use the finite geometric and probabilistic constructions in [§§2–5](https://arxiv.org/html/2612.39671v2#S2) and the averaging argument in [§7](https://arxiv.org/html/2612.39671v2#S7). In particular, the replicated shears, the two-walk coupling, the cancellation of common factors and the random offsets are all due to WYZ. We use the estimates **inside their proofs**, identifying the scale hypotheses below. Invoking Theorem A or applying Proposition 7.5 outside its hypotheses without revisiting the estimates would leave a gap.

Work on the cylinder A = (R/Z) × [0,1] with probability dx dy. Write R(x,y) = (x+α,y). As in (2.1), with products denoting composition, put

```
Cᵢ = H_{i−1} Dᵢ,       Hᵢ = Cᵢ Kᵢ Wᵢ,       Fᵢ = Hᵢ R Hᵢ⁻¹.
```

Here Dᵢ shears the angle in a horizontal band and commutes with R. Kᵢ acts column by column, and Wᵢ makes localized quarter turns. We retain uᵢ = i+10, write u = uᵢ within a stage, and take λ = 30 in §2.3. The band Eᵢ has heights [0,λᵢ] with λᵢ = λ/i for multiples of 10 and is empty otherwise (λᵢ = 0). Write Iᵢ = [λᵢ,1], Lᵢ = 1−λᵢ. Start sufficiently far along the sequence. In particular λᵢ < 1/25. Indices needed before the initial stage are chosen in advance.

The new choice is a recursion with two growth exponents on **logarithms** of denominators. The larger exponent allows for the full derivative of earlier maps wherever Dᵢ can move the angle out of a small controlled strip. The smaller exponent keeps the number of factors within the available columns. We replace the estimates of Lemmas 2.1, 2.2, 3.1 and §5.4. We do not use the bounds for iterates in §6 or the correlation normalization in §7.7.

## 3. Selection and the cost of replication

Set b = 1.105 and c = 1.48. Start at any sufficiently late mark. Recursively let Qᵢ be the first marked denominator whose logarithm tᵢ satisfies

```
tᵢ ≥ t_{i−1}^γᵢ,         γᵢ = c if 10 divides i, and b otherwise.
```

If Qᵢ = q_{j(k)}, write Pᵢ = q_{j(k)+1} and Qᵢ⁻ = q_{j(k)−1}. The mark just below the threshold and (A) give

```
t_{i−1}^γᵢ ≤ tᵢ ≤ t_{i−1}^Bᵢ,    Bᵢ = 1.554 if 10 divides i, else 1.161.  (B)
```

Indeed 1.05c = 1.554 and 1.05b = 1.16025. The first condition of (A) gives log Pᵢ / tᵢ → ∞. Define Sᵢ as in §3.1, the first full denominator exceeding 2Pᵢ^(3/2). Since the next mark is at least Pᵢ and its full successor eventually exceeds its square, Sᵢ is at most the second subsequent mark. Two uses of (A) give

```
log Pᵢ < log Sᵢ ≤ tᵢ^1.1025.
```

Put d = 1.104. Every fixed power of u times log Sᵢ is o(tᵢ^d) by (B), and tᵢ^d = o(t_{i+1}). These strict inequalities absorb all fixed polynomial factors in the stage index, including the random walk length. Constants may depend on a fixed differentiation order.

Use eᵢ = ‖Qᵢ⁻α‖ (distance to the nearest integer), Uᵢ = floor(P_{i−1}^(3/2)), and the columns of §2.2, of width eᵢ with centers θᵢ+lα, 0 ≤ l < Qᵢ. Best approximation makes their interiors disjoint, and

```
1 − Qᵢ eᵢ = Qᵢ⁻ ‖Qᵢα‖ < Qᵢ / Pᵢ,     eᵢ ∼ 1/Qᵢ.
```

Thus Uᵢ = Qᵢ^o(1), Qᵢ = o(U_{i+1}), and Uᵢ/U_{i+1} decays faster than every inverse power of u. The intervals [Uᵢ,U_{i+1}) eventually cover all large integers.

Retain [§3.1](https://arxiv.org/html/2612.39671v2#S3.SS1). Let aᵢ be a nearest multiple of eight to Q_{i−1}, Aᵢ = aᵢ^100, cᵢ = 2aᵢ. Thus log Aᵢ ∼ 100 t_{i−1} and log cᵢ ∼ t_{i−1}. Use the initial length pᵢ = 0.02/M with M the least positive even integer giving pᵢ ≤ Sᵢ^(−3u). Recursively take

```
p_{i+1} = pᵢ / (4 Aᵢ cᵢ^kᵢ),    kᵢ the least integer ≥ 2
                                  with p_{i+1} ≤ S_{i+1}^(−3u_{i+1}).
```

Rounding at the start gives pᵢ ≤ Sᵢ^(−3u) < c_{i−1} pᵢ. If this holds at i, then log(4 Aᵢ cᵢ² / pᵢ) = o(tᵢ^d) = o(t_{i+1}). Hence kᵢ = 2 would give too large a cell. Minimality gives the same two-sided bound at i+1. Consequently

```
log(1/pᵢ) = 3u log Sᵢ + O(log c_{i−1}),
(1+kᵢ) t_{i−1} = O(t_{i+1}^d).
```

The second estimate follows by taking logs of the recursion. Call a stage fast when 10 divides its index and ordinary otherwise. No two consecutive stages are fast. Therefore

```
t_{i+1}^d ≤ t_{i−1}^(d · 1.161 · 1.554) = t_{i−1}^1.991830176.
```

In particular kᵢ = o(t_{i−1}). For every fixed C,

```
4^kᵢ Aᵢ^C = P_{i−1}^o(1),      Aᵢ = Qᵢ^o(1),
hᵢ := eᵢ/Aᵢ⁴ = Qᵢ^(−1+o(1)),  vᵢ := pᵢ/Aᵢ,     vᵢ Aᵢ^C → 0.           (C)
```

For the first estimate use log P_{i−1}/t_{i−1} → ∞. This is the needed replacement for the polynomial bound on kᵢ in (3.5). Merely proving that pᵢ is small would give no control over the length of the product.

## 4. Finite maps and placement in the columns

Here and below the local maps are defined by the cited WYZ recipes, with Qᵢ and its derived lengths as above. We specify which estimates allow their use, since the scale parameter Λ of WYZ is no longer fixed or needed.

1. **Replication.** Use [Lemma 3.2 and §§3.3–3.7](https://arxiv.org/html/2612.39671v2#S3.SS3) in the coordinates s = (x−x₀)/hᵢ, w = (y−y₀)/vᵢ on a selected strip. Its product of O(4^kᵢ) localized factors makes signed copies of a profile on 4 cᵢ^kᵢ subcells. For either sign the lemma requires a smooth profile compactly supported in (0,1), of sup norm below u^(−10)/100 and fixed-order norms ≤ Aᵢ^C. For J_{i+1} the amplitude factor is (e_{i+1}/A_{i+1}³)/hᵢ = Q_{i+1}^(−1+o(1)). The derivatives of the unscaled cutoff cost only powers of u. For Jᵢ⋆ in (3.13) the factor is wᵢ u_{i+1}^(−6)/(hᵢ L_{i+1}), with wᵢ ≤ hᵢ u^(−10) as below. The smoothing at scale u_{i+1}^(−60) also costs only powers of u. These verify both applications. In Lemma 3.2 the smallness for the local flows follows from vᵢ Aᵢ^C → 0 for every fixed C. The estimate for an incomplete product in [§3.6](https://arxiv.org/html/2612.39671v2#S3.SS6) is uniform in the replication depth. At depth l at most one subproduct is incomplete, so the log derivative cost increases by at most Cᵣ(l+1) log Aᵢ. Summation gives Cᵣ(1+kᵢ)² log Aᵢ. This uniformity matters here.

2. **Rectangles and alignment.** Let Δᵢ = ‖Pᵢα‖. Its bounds 1/(2Sᵢ) < Δᵢ < 1/Pᵢ follow from the next denominator after Pᵢ. In [§3.8, (3.12)](https://arxiv.org/html/2612.39671v2#S3.SS8), with w₀ = hᵢ u^(−10), take m = ceil(L_{i+1}Δᵢ/(w₀ pᵢ)) and wᵢ = L_{i+1}Δᵢ/((m+1/(2Aᵢ))pᵢ). Thus m → ∞, wᵢ ∼ w₀, and the offset in height is exactly m pᵢ + vᵢ/2. This is the half-cell alignment for Lemmas 3.3–3.5. The interval Iᵢ⁰ of §3.7 has length v_{i−1} after initialization, with log(1/v_{i−1}) = o(tᵢ). Hence
   ```
   wᵢ |Iᵢ⁰| = Qᵢ^(−1+o(1)),
   2/Pᵢ + (U_{i+1}/Pᵢ) Δᵢ = o(wᵢ |Iᵢ⁰|),
   log(1/(wᵢ vᵢ)) = O(tᵢ^d) = o(t_{i+1}).
   ```
   In particular e_{i+1} = o(wᵢ vᵢ). Also (2AᵢPᵢ+1)/U_{i+1} → 0. These verify (3.15) and its preliminaries. Taking consecutive centers spaced by Pᵢ iterates gives a progression in height modulo pᵢ with step ±vᵢ/2. In 2Aᵢ choices it hits the middle half of a selected interval. The second group has a representative congruent to this index modulo 2AᵢPᵢ, giving the same position in a cell. The first small-error bound keeps the whole progression inside Iᵢ⁰ when started within 2/Pᵢ of its angular midpoint. The second keeps each chosen column inside the selected subinterval. Thus the choice of two columns in [§3.10](https://arxiv.org/html/2612.39671v2#S3.SS10) still supplies identical translated vertical shears for insertion and removal. The quarter turns have fixed-order derivatives, in both directions, bounded by Qᵢ^C by §3.8 since wᵢ = Qᵢ^(−1+o(1)) and the inverse cutoff width is polynomial in u.

3. **Walks.** Use [§4, Lemmas 4.1–4.3](https://arxiv.org/html/2612.39671v2#S4) with step size u^(−6), Nᵢ = u^14, perturbation δᵢ = Sᵢ^(−u), separation parameter D = Sᵢ^(−2), edge width ξᵢ = u^(−20) and smoothing width εᵢ = u^(−60). The new cell in angle has width τ_{i−1} = w_{i−1}pᵢ/Lᵢ ≤ 2pᵢ. For every fixed C,
   ```
   Qᵢ^C Nᵢ δᵢ/eᵢ = o(Sᵢ^(−2)),
   Nᵢ (D + τ_{i−1}/(δᵢ D)) ≤ u^14 (Sᵢ^(−2) + 2 Sᵢ^(−2u+2)) = o(u^(−6)).
   ```
   Also Nᵢ εᵢ / u^(−6) = u^(−40) and Nᵢ (u^(−6))² = u². These verify (4.3), the coupling error bounds at the end of §4.3 and the walk length in Lemma 4.2. The one-step maps S,T of Lemma 4.1 and their inverses differ from the identity by at most δᵢ Qᵢ^C in any fixed Cʳ norm. For clarity, the walk proposes y+U with U uniform on [−u^(−6),u^(−6)]. If the proposal is in [λᵢ+3u^(−6),1−3u^(−6)], it subtracts an independent copy of U from the proposal. Otherwise it stays at y. The coupling of Lemma 4.3 uses the candidate angle x+δᵢ(A+B s+C y) of (4.1), where s is relative angle and A,B,C are fresh independent uniform coefficients on [−1,1]. For a pair in one block, separation by D in either relative angle or height gives, after conditioning on one coefficient, a parallelogram of area at least 4δᵢ²D. Its perimeter is O(δᵢ). The proportion lost to incomplete cell pairs is O(τ_{i−1}/(δᵢD)). On complete cell pairs the two unsmoothed profiles in Lemma 3.4(iii) give independent uniform increments. This explains why the coupling still uses the ratio above even for very small differences in angle. We use the full error and independence statements of Lemma 4.3, including the treatment of rejections and close heights.

4. **Capacity.** Use [§§5.1–5.3](https://arxiv.org/html/2612.39671v2#S5.SS1), including the localized initial shear of §5.1. Its scaled vector field has fixed-order norms O((eᵢ/Aᵢ³) u^C / e_{i−1}) = o(1) at the initial index. The cost of undoing the scaling is Oᵣ(t_{i−1}+log(1/pᵢ)) in logarithmic norms. To place a factor that needs no pair of aligned columns, 2/P_{i−1}+eᵢ = o(h_{i−1}) suffices. The paired case was checked in item 2. Each group for one factor has length 2A_{i−1}P_{i−1}+1. Each end of a block provides Zᵢ = floor(u^(−20) Uᵢ) columns. By (C),
   ```
   (4^kᵢ + Nᵢ)(2A_{i−1}P_{i−1}+1) = P_{i−1}^(1+o(1)) = o(Zᵢ).
   ```
   Hence both preparation blocks, and every walk block, fit with room for the first and last columns to stay free. In segments of length Bsegᵢ = u^20 Uᵢ = Qᵢ^o(1) use the independent uniform offsets of §5.3. The estimates (5.2)–(5.3) follow since the uncovered fraction is bounded by a constant times
   ```
   Qᵢ/Pᵢ + Bsegᵢ/Qᵢ + Uᵢ/Bsegᵢ + Zᵢ/Uᵢ + ξᵢ = O(u^(−20)).
   ```
   Here the good columns use the full walk product away from the edges in relative angle. The supports of Wᵢ and of the preparation part of Kᵢ have area at most Qᵢ wᵢ and 2 Uᵢ eᵢ respectively. Both are o(u^(−R)) for every fixed R by (B), (C) and the factor Aᵢ⁴ in hᵢ.

These checks give the same finite smooth area-preserving maps, identities on strips (5.1), and support properties of Lemma 5.1. For clarity, on the three designated strips Hᵢ agrees respectively with Tᵢ,₁, Tᵢ,₂ J_{i+1}, and Tᵢ,₃ Jᵢ⋆ Wᵢ (the last on heights I_{i+1}). Tᵢ,ₐ is the restriction of Cᵢ to a strip of radius 7eᵢ/2 about the designated column center. Each such wider strip lies over the first designated interval at the preceding step. This follows by the 2/P_{i−1} placement error and eᵢ = o(e_{i−1}). The third identity, together with (3.14), is what permits cancellation of the rapid vertical shear.

## 5. Derivatives at the new scales

Use the subadditive quantity Mᵣ of WYZ §3.6. It is the log of the least factor ≥ 1 bounding the change of the maximum of derivative norms of orders 1 through r of a test map under composition with a map or its inverse, evaluated at corresponding points. It bounds the logs of all those derivative norms in both directions, and a uniform derivative bound B ≥ 2 gives Mᵣ ≤ Cᵣ log B by the chain rule.

Write Kᵢ as its disjoint preparation and ordinary (walk) parts. The coordinate changes at the ends of a prefix in item 1 give [§5.4, (5.4)](https://arxiv.org/html/2612.39671v2#S5.SS4). The walk has at most 2Nᵢ factors, each of cost Oᵣ(tᵢ + log(1/pᵢ)), since log(1/τ_{i−1}) ≤ tᵢ + log(1/pᵢ) eventually. Thus

```
Mᵣ(Kᵢ prep) ≤ Cᵣ ((1+kᵢ)² log Aᵢ + log(1/vᵢ) + log(1/hᵢ))
             ≤ Cᵣ (t_{i+1}^(2d) / t_{i−1} + tᵢ^d),
Mᵣ(Kᵢ ord)  ≤ Cᵣ u^14 (tᵢ + log(1/pᵢ)) = o(tᵢ^d).
```

The last little-oh uses the explicit formula for log(1/pᵢ) and 1.1025 < d. Also Mᵣ(Dᵢ) = Oᵣ(log u) and Mᵣ(Wᵢ) = Oᵣ(tᵢ). In place of (5.5) we get

```
Mᵣ(Dᵢ Kᵢ Wᵢ) ≤ Cᵣ t_{i+1}^1.66      for every pair,                (D)
Mᵣ(Dᵢ Kᵢ Wᵢ) ≤ Cᵣ t_{i+1}^1.47      for an ordinary pair.
```

Indeed the exponent in the first term is at most 2d − 1/(Bᵢ B_{i+1}). It is below 1.66 for the pair (1.161,1.554) in either order and below 1.47 for (1.161,1.161). Subadditivity and t_{j+1} ≥ 2tⱼ eventually give Mᵣ(Hₙ) ≤ Cᵣ t_{n+1}^1.66.

**Local control, Lemma 5.2(i).** For i divisible by 10, split H_{i−2} after H_{i−10}. Every pair (j,j+1) with i−9 ≤ j ≤ i−2 is ordinary. Thus

```
Mᵣ(H_{i−2}) ≤ Cᵣ(t_{i−9}^1.66 + t_{i−1}^1.47) = o(tᵢ),
```

because b⁸c > 1.66 and c > 1.47. On the band over Eᵢ, W_{i−1} is the identity and the preparation factors are supported away from this band. Dᵢ preserves the band. Here Cᵢ therefore equals H_{i−2} D_{i−1} (K_{i−1} ord) Dᵢ and has cost o(tᵢ). Off Eᵢ the strip inclusion and (5.1) reduce the estimate on Tᵢ,ₐ to that on T_{i−1,1}. This also covers ordinary stages throughout. The restrictions agree with smooth maps on the respective open pieces, so the inverse estimates apply on the images and pass to their boundaries by continuity. Induction from the finite initial maps gives Mᵣ(Tᵢ,ₐ) ≤ Cᵣ tᵢ. This supplies the required Qᵢ^C bounds in both directions.

**Control off a small set, Lemma 5.2(ii).** In Cᵢ leave H_{i−14} unchanged. For i−13 ≤ j ≤ i−1 omit Wⱼ and the preparation part of Kⱼ. Call the result Ĉᵢ. All maps preserve area, so the area of disagreement is at most the sum of the omitted support areas, o(u^(−R)) for every fixed R. Furthermore

```
M₁(Ĉᵢ) ≤ C (t_{i−13}^1.66 + t_{i−1}^d + log u) = o(tᵢ)
```

since b^13 > 1.66 and b > d. In particular ‖DĈᵢ‖∞ ≤ Qᵢ^o(1), as in (5.6). Both parts of Lemma 5.2 have now been obtained without the polynomial gap condition.

## 6. A smooth limit with only the central periodic point

For fixed r, apply the cancellation argument of [§5.5, Lemma 5.3](https://arxiv.org/html/2612.39671v2#S5.SS5) using the local bounds just proved. We recall its inputs to clarify why the much larger global bound (D) does not enter here.

* Omit Wᵢ temporarily. The relative map compared to F_{i−1} is Cᵢ (Kᵢ R Kᵢ⁻¹ R⁻¹) Cᵢ⁻¹. On each translated column all common factors cancel. The one remaining insertion or removal is localized in one of the three controlled strips. In strip two the Jᵢ in (5.1) cancels the conjugation of the elementary shear. In strip three the identity J_{i−1}⋆ W_{i−1} = W_{i−1} V_{i−1} from (3.14) cancels the conjugation of T. By Lemmas 3.5 and 4.1 the relevant relative horizontal coordinate of the quarter turn lies within 1/20 of its midpoint, and heights in the support of T stay at least 3u^(−6)−εᵢ from both ends of Iᵢ. Undoing V_{i−1} changes height by at most u^(−6), leaving both points in the inner rectangle as required in §5.5. The elementary maps cost at most vᵢ Qᵢ^C or δᵢ Qᵢ^C in Cʳ distance to the identity, using (C) and §3.6 for the former. Formula (5.7) uses derivatives only on the local conjugating strips and their images. These and the quarter turn cost at most Qᵢ^C. Disjointness lets us take a maximum over columns.
* Restoring Wᵢ leaves its first copy and the inverse copy translated by Qᵢα. The translation distance is below 1/Pᵢ = o(eᵢ). These supports stay in column zero where Kᵢ is the identity. Differentiation in that translation parameter costs at most Qᵢ^C, by the same local estimate.

Thus on the cylinder, also in the fixed lifts from §5.5, (5.8) gives for both signs

```
‖(Fᵢ F_{i−1}⁻¹)^(±1) − id‖_{Cʳ} ≤ Cᵣ Qᵢ^C (vᵢ + δᵢ + 1/Pᵢ).
```

Use Φ(x,y) = √y exp(2πix). Each Hᵢ is the identity near both ends, with the neighborhoods allowed to shrink. By [Lemma 5.4](https://arxiv.org/html/2612.39671v2#S5.SS6), on collars of width c₀ u^(−6) the two successive F maps equal R. Indeed the non-shear factors for stages up to i are trivial there and the remaining angle shears commute with R. The support margins in that lemma use only u, the band lengths and the fixed cutoffs. The relative maps are therefore the identity on the collars. Elsewhere Φ and local branches of its inverse cost at most fixed powers of u in each order, absorbed in Qᵢ^C. The estimate holds on the closed disk as well.

The right side is eventually at most exp(−2tᵢ) in every fixed order, since log Pᵢ / tᵢ → ∞. By (B) these bounds sum to O(exp(−2tᵢ)) from i on. The product estimate of Lemma 5.5 bounds the relative tails and their inverses in each order by that sum. In particular both sequences of maps and inverses have bounded derivatives in every fixed order by composing with a fixed initial segment. The relative tails then give Cauchy convergence of maps and inverses by the chain rule (use one extra bounded derivative for left composition). Their limits are inverse smooth maps preserving the area form. Denote them in the forward direction by F on the cylinder and f on the disk. We have Φ F = f Φ by continuity. The Jacobian in polar coordinates gives normalized disk area dA/π as the pushforward of dx dy. The jets of f at 0 and along the boundary equal those of rotation because the same holds at every finite stage. In particular f fixes 0.

**Rotation of the lift.** Following [§5.7](https://arxiv.org/html/2612.39671v2#S5.SS7), take p a multiple of 10 and use lifts commuting with integer translations. No D acts at stages p+1 through p+9. The angular displacement of G = Hₚ⁻¹ H_{p+9} and its inverse is at most 2 times the sum of the nine widths eⱼ, since each lifted Kⱼ and Wⱼ preserves each lifted column and fixes the exterior. Hence G R G⁻¹ differs from R in angle by o(1). For the passage from F_{p+9} to F we have

```
‖Hₚ⁻¹ F Hₚ − Hₚ⁻¹ F_{p+9} Hₚ‖∞
    ≤ C exp(C t_{p+1}^1.66 − 2t_{p+10}) = o(1).
```

Here the cylinder tail estimate is for the chosen lifts, and t_{p+10} ≥ t_{p+1}^(b⁸c) by (B). Thus the one-step angle increment of Hₚ⁻¹ F Hₚ differs uniformly from α by at most some ρₚ → 0. Its n-step error is ≤ nρₚ. Returning to F adds at most twice the bounded angular displacement of the fixed lift of Hₚ on a fundamental domain. Divide by n, let n tend to infinity first and then p tend to infinity. All rotation numbers on the cylinder are α. A periodic point there would have rational rotation number. Since Φ is one-to-one for y > 0, no point of the punctured closed disk is periodic.

## 7. Decay at every large time

We give the transfer of [WYZ §§7.1–7.6](https://arxiv.org/html/2612.39671v2#S7.SS1) in some detail. The number of times to be controlled at once changes with the schedule.

Take real mean-zero tests a,g on the cylinder bounded by 1 with 1/2-Hölder seminorm at most 1. Write

```
Vᵢ(a)(x) = (1/Lᵢ) ∫_{Iᵢ} a(Cᵢ(x,y)) dy,
Jᵢ(n)    = ∫ a(Hᵢ z) g(Hᵢ Rⁿz) dz,
Rᵢ(n)    = ∫_{T×Eᵢ} a(H_{i−1} z) g(H_{i−1} Rⁿz) dz.
```

Here Vᵢ(a), Jᵢ(n) and Rᵢ(n) denote averages only, distinct from the geometric maps. Dᵢ fixes Iᵢ pointwise, so Vᵢ(a) can equivalently use H_{i−1}. The law of the walk in §4.2 is stationary for uniform height on Iᵢ. Its Nᵢ-step averaging operator brings bounded tests of sup norm at most 1 to within O(u^(−3)) of their mean in L² by Lemma 4.2. Lemma 4.3 gives two walks independent **conditional on the initial heights**. The error event has probability O(u^(−6)) averaged over the specified initial heights. On its complement the spatial error is O(Nᵢ δᵢ/eᵢ). With Ĉᵢ from Section 5 above, the resulting error in test values is at most

```
C Qᵢ^o(1) (Nᵢ δᵢ/eᵢ)^(1/2) = o(u^(−10)).
```

Replacing Cᵢ by Ĉᵢ inside area integrals costs o(u^(−R)) for fixed R since all the maps used to change variables preserve area. The small-area bound on the replacement cost is used only after integrating over the angular variable as well.

**Vertical averages.** With offsets fixed, apply Lemma 4.3(c) to two independent uniform heights at the same good angle in a walk column. For B = Iᵢ or Iᵢ ∩ E_{i+1}, weight each height by Lᵢ times its indicator of B. As in Lemma 7.1, for the modified test h(y) = a(Ĉᵢ(x,y)) the expected square of the integral over B after the walk, centered by |B| times the mean of h, is at most
```
|B| ‖P^(Nᵢ) h − mean(h)‖₂² + O(u^(−6)) = O(u^(−6)),
```
where P is the walk operator. Indeed the product expectation for the coupled walks is the square of the integral of P^(Nᵢ) h − mean(h) over B. Cauchy–Schwarz, integration in x, the bad fraction O(u^(−20)) and the support bounds for Wᵢ give
```
E ‖∫_B a(Hᵢ(·,y)) dy − |B| Vᵢ(a)‖₁ = O(u^(−3)).             (E)
```

**Two times.** Fix 1 ≤ n ≤ U_{i+1}. As in [Proposition 7.5](https://arxiv.org/html/2612.39671v2#S7.SS5), extend the full product of each walk block to every column of that block by translation, retaining Kᵢ elsewhere and ignoring Wᵢ. This changes the correlation by O(u^(−20)). These products fix Eᵢ, where Dᵢ can be removed by a common change of variables commuting with Rⁿ. This gives Rᵢ(n).

On Iᵢ, if column l and column l+n are in the same walk block, translation identifies their two products. A common area-preserving change of variables removes the product on the whole column. For interior positions of a segment and n < Uᵢ, uniform offset makes the probability of this case βᵢ(n) = max(1−n/Uᵢ,0). Excluding the segment ends and unused segments costs O(u^(−20)) by the estimates in Section 4. For n ≥ Uᵢ this case is empty. The contribution in expectation is βᵢ(n)(J_{i−1}(n)−Rᵢ(n)) up to that error.

For the remaining good pairs let j be the actual column index difference. Distinct blocks have independent coefficients. In the same block we have |j| < Uᵢ and j ≠ n. The relative angles s,s′ then satisfy

```
0 < |n−j| < Uᵢ + U_{i+1} ≤ 2Pᵢ^(3/2) < Sᵢ,
|s′−s| ≥ eᵢ |s′−s| ≥ ‖(n−j)α‖ > 1/(2Sᵢ) ≥ 4 Sᵢ^(−2).
```

The penultimate inequality uses best approximation up to the convergent just preceding Sᵢ. Thus Lemma 4.3(b) applies even at closest returns. Start both walks at one uniform height. Conditional independence gives the integral of the product of the two Nᵢ-step averages against uniform height. Their centered parts have mean zero and L² norms O(u^(−3)), so the error from replacing both by their means is O(u^(−6)). Undoing the replacement by Ĉᵢ in the integrated estimate, the product of means contributes at most ‖Vᵢ(a)‖₁ since |Vᵢ(g)| ≤ 1. We have proved (7.8) at the new scales,
```
E Jᵢ(n) = βᵢ(n) J_{i−1}(n) + (1−βᵢ(n)) Rᵢ(n)
          + O(‖Vᵢ(a)‖₁ + u^(−6)).                                (F)
```

**Simultaneous choices.** At fixed H_{i−1}, first choose Dᵢ as in Lemma 7.3. When 10 divides i the L¹ error between the integral over Eᵢ of a(H_{i−1} Dᵢ(·,y)) and its angular mean is O(u^(−3)) for all tests. The lemma uses only the band sizes and the u^40 independent angular shifts. For the remaining independent choices, group the offset and walk coefficients by segment. Changing one segment changes the random norm in (E) by at most 2 Bsegᵢ/Qᵢ and the correlation by at most 4 Bsegᵢ/Qᵢ, by area preservation. The sum of squared bounds is at most 16 Bsegᵢ/Qᵢ. The bounded-differences estimate in §§7.2 and 7.5 gives a tail of at most 2 exp(−u^(−6) Qᵢ/(8 Bsegᵢ)) at tolerance u^(−3). For a sup-norm u^(−4) net of the tests the log size is O(u^16 log u), by rounding values on a mesh of order u^(−8) as in §7.2. The log of the number of choices of test pairs, bands and times is
```
O(u^16 log u + log Pᵢ) = o(u^(−6) Qᵢ/Bsegᵢ)
```
by (B), log Pᵢ ≤ tᵢ^1.1025 and Bsegᵢ = Qᵢ^o(1). Passing from the net to all tests costs O(u^(−4)). Hence one can choose parameters sequentially with (E) bounded by O(u^(−3)) without expectation and |Jᵢ(n)−E Jᵢ(n)| = O(u^(−3)) throughout the time range. The choices do not presuppose decay of Vᵢ.

**Closing the induction.** Let zᵢ be the supremum of ‖Vᵢ(a)‖₁. If Eᵢ is empty, subtract the two instances of (E) to integrate over I_{i+1}. If Eᵢ is nonempty, I_{i−1} and I_{i+1} are full. The Eᵢ integral of a(H_{i−1}) over both coordinates is O(u^(−3)) by (E) at i−1 and mean zero. The Dᵢ estimate, Kᵢ = id on Eᵢ, and the small support of Wᵢ give the same bound in L¹ of the angle for the Eᵢ integral of a(Hᵢ). Thus as in Lemma 7.4,
```
z_{i+1} ≤ (1−λᵢ) zᵢ + O(u^(−3)).
```
In ten steps this gives z_{i+10} ≤ (1−30/(i+10)) zᵢ + O((i+10)^(−3)). Comparison with C/i² for large C gives zᵢ = O(i^(−2)), using 1−20/(i+10) ≤ (i/(i+10))². Hence (F) holds for the chosen deterministic correlations with error O(i^(−2)).

Now let Uᵢ ≤ n < U_{i+1}. The first coefficient βᵢ(n) vanishes. For every j > i the same n is still in range, both coefficients are nonnegative and sum to one, and |Rⱼ(n)| ≤ 30/j. Thus for every M ≥ i,
```
|J_M(n)| ≤ 30/i + C ∑_{j≥i} j^(−2) = O(1/i).
```
For each fixed n we may pass to the limit M → ∞ by uniform convergence of F_Mⁿ, since J_M(n) is the correlation for F_M by change of variables. This proves decay on the entire tail. Also log log log n = O(i) on each such interval, since n ≤ Pᵢ^(3/2), log Pᵢ ≤ tᵢ^1.1025 and log tᵢ ≤ C (1.554)^i by (B). This proves the stated rate for fixed 1/2-Hölder tests after scaling. Lipschitz disk tests pull back by Φ to 1/2-Hölder tests.

Finally apply the semiconjugacy and pushforward identity from Section 6. Centered Lipschitz functions are dense in centered L² of disk area. The error in a correlation on replacing two observables by approximants is bounded uniformly in n by the sum of each L² approximation error times the L² norm of the other factor, by invariance and Cauchy–Schwarz. Taking centered indicators of B and A gives m(B ∩ f^(−n)(A)) → m(B)m(A) for all measurable A,B. This proves the theorem.
