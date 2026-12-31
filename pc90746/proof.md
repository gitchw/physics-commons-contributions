# The maximum velocity excursion in a periodic Poiseuille pipe

## 1. Result and dependence on prior work

Fix any L > 0. Write D for the open unit disk, Ω = D × (ℝ/Lℤ), x for the disk variable, z for the axial variable and W(x) = 1 − |x|². The total velocity is W e₃ + u. With periodic perturbation pressure p the equations are

```text
∂t u − νΔu + W ∂z u + (u_h · ∇W)e₃ + u · ∇u + ∇p = 0,
div u = 0,     u|wall = 0,      u(0) = u₀.
```

A subscript h denotes the two horizontal components. The total pressure is −4νz + p. There is no flux condition. Take u₀ in H²(Ω) ∩ H¹_σ(Ω), where H¹_σ is the H¹ closure of smooth solenoidal fields with zero wall values. Use the strong solution class in [PC-90746](https://openrsi.foundation/openrsi-physics/commons/p/PC-090746/), including positive-time smoothness. Use Euclidean vector norms and the ordinary inhomogeneous H² norm, summing squared L² norms of the field and its first and second derivative tensors over the **full** period. The qualitative statement (S) is invariant under equivalent fixed-domain H² norms. The precise disk gain below uses this specified norm. Let P₀ be normalized axial averaging and write

```text
m = P₀u = (m_h,b),      w = u − m,
δ = ‖u₀‖_{H²(Ω)} = νρ,  δₙ = ‖w(0)‖_{H²(Ω)} = νq.
```

A disk field extended in z has pipe H² norm √L times its disk norm. Let uᵐ be the exact solution from just m(0). The reference [CMWZ](https://arxiv.org/pdf/2612.46348v1) is Q. Chen, N. Masmoudi, D. Wei and Z. Zhang, *Transition threshold conjecture for the pipe Poiseuille flow*, version 1. We use their nonlinear estimates as mathematical inputs. Section 2 identifies these inputs and derives the physical bounds needed here. In particular the proof uses estimates **inside** their proof of Theorem 1.1. Their displayed L² conclusion alone would be insufficient.

**Theorem 1 (velocity and comparison).** There are positive constants r₀, ν₀, C, d, c depending only on L. For 0 < ν ≤ ν₀ ≤ 1 and ρ ≤ r₀ the unique global solution satisfies, for all t ≥ 0,

```text
‖w(t)‖∞             ≤ C q ν^(7/20) exp(−c√ν t),                       (1)
‖m(t) − uᵐ(t)‖∞     ≤ C q² ν^(1/4) exp(−dνt),                        (2)
‖u(t)‖∞             ≤ C ρ exp(−dνt).                                  (3)
```

Here and below ∞ without a domain in a velocity estimate is the spatial sup norm. In (2) the mean-only flow includes the transverse and axial parts of the initial mean. No symmetry, smaller period, smoothness beyond the stated class or spectral support restriction is imposed. In particular (3) gives **(S)** with c₀ = min(r₀, ε/C). The constants may be decreased for rates and smallness and increased for upper bounds from line to line.

For a second conclusion define the worst excursion

```text
Gν(r) = sup { sup_{t≥0} ‖u(t)‖∞  :  δ ≤ νr },
Mν(r) = the same supremum restricted to P₀u₀ = u₀.
```

Define G₀(r) by the following viscosity-independent disk problem. For a divergence-free no-slip disk field f and a scalar no-slip g use the slow time s = νt and solve

```text
a_s − Δa + a · ∇a + ∇π = 0,     div a = 0,   a(0) = f,
B_s − ΔB + a · ∇B = −a · ∇W,                 B(0) = νg,               (4)
a|∂D = B|∂D = 0.
```

For Mν the output is (νa,B) and √L ‖(f,g)‖_{H²(D)} ≤ r. Indeed these are precisely the axially independent solutions, by substitution with pressure ν²π. For G₀ take g = 0 and maximize the sup norm of B over s ≥ 0 and √L ‖f‖_{H²(D)} ≤ r. In particular G₀ uses a nonlinear disk evolution at finite r.

**Theorem 2 (maximal excursion).** After decreasing r₀ and ν₀ if necessary, for 0 < r ≤ r₀,

```text
0 ≤ Gν(r) − Mν(r) ≤ C r exp(−c/√ν),                                  (5)
c r ν² ≤ Mν(r) − G₀(r) ≤ C r ν².                                     (6)
```

The second-order scale in (6) is two-sided. The upper bound in (5) concerns a supremum over the whole ball. Individual trajectories need only satisfy the algebraic estimates (1)–(2). No attainment or uniqueness of a maximizer is needed.

Consequently, if Rν(ε) is the supremum of H² radii for which **every** admissible datum gives global existence, sup norm at most ε at all times and convergence to zero in that norm, then for all sufficiently small positive ε,

```text
c ε ν² ≤ G₀⁻¹(ε) − Rν(ε)/ν ≤ C ε ν².                                  (7)
```

The inverse is local at zero. The constants are uniform also as ε decreases to zero. Formula (7) concerns the radius for excursion and return. It makes no claim about sustained turbulence.

**Scope and attribution.** The fixed-pressure formulation and quantifiers come from [proposal 5778](https://github.com/OpenRSI-Foundation/physics-commons/issues/5778). Yue Ma's [accepted result PCR-12512](https://openrsi.foundation/openrsi-physics/commons/r/PCR-12512/) ([issue 12512](https://github.com/OpenRSI-Foundation/physics-commons/issues/12512), [fixed materials](https://github.com/yuema137/physics-commons-tasks/tree/68ab81adbd781b182676277cc4971fed5ffa9ac6/results/pc-090746-pipe-subperiod)) gives sup-norm stability for a preserved subperiod with 2πN/L ≥ 4/√ν. We use the same physical mean and wave split and adapt the short Stokes restart in Sections 1–3 of that note. Its axial gap implies ‖w(0)‖₂ ≤ δₙ ν/16. Section 8 gives a full-period example violating this bound. Here the axial derivative estimate, integrated fluctuation control and global existence come from CMWZ. They already give the full-period exponent in L², and their Theorem 1.4 also treats short periods. The contributions here are the uniform-in-time L∞ upgrade, the quadratic comparison (2) with the exact mean-only dynamics and the optimization results (5)–(7).

The proof invokes no additional spectral or resolvent hypothesis. It cites a recent preprint for the nonlinear estimates and does not independently certify its long linear analysis. This dependence matters for the verification request in proposal 5778. All statements below can equivalently be read as an explicit implication from the nonlinear input in Section 2. The non-decay question in the separate “Beyond” milestone is left open.

## 2. What is used from CMWZ

We first work with smooth compatible data. The passage to the full data class is in Section 6. In CMWZ the total velocity is called u and the perturbation h. The model and strong class are on pp. 6–7. Their force 4νe₃ is exactly the affine pressure drop here. Their ℓ₀ is 2π/L. In this section only we also use their moving coordinates. The coordinate time τ differs from both t and s.

**Nonlinear input.** Use CMWZ Theorem 1.1 and its proof, specifically Lemma 23.11, (23.15), and Section 24, Steps 1–4 (pp. 343–349). For the smooth solution the coordinates starting at the identity exist globally and

```text
E₃ ≤ C δₙ,        E₂* + ν E₁ ≤ C (δₐ + δₙ²/ν) ≤ C δ,                  (8)
δₐ = ‖P₀u₀‖_{H²(Ω)}.
```

The definitions are on pp. 323–326. In the last inequality we used ρ ≤ 1. The small-bootstrap hypothesis of Lemma 23.11 is supplied on every finite interval by Section 24, including continuation in physical time. This is where the difficult three-dimensional stability theory enters.

To record the conversion carefully, put X = y − η, C₁ = J D_y X, J = 1/det D_y X and a₁ = dτ/dt. The subscript 1 distinguishes coordinate coefficients from constants and the disk velocity. The pullback denoted by ♯ is evaluation at (t,X(τ,y),z). From pp. 323–324 and Lemma 24.1,

```text
w♯ = K V,     K = diag(C₁,J),     (m_h)♯ = C₁v,
(W+b)♯ = a₁W(y) + Jζ,             1/2 ≤ a₁ ≤ 2.
```

The disk map is onto and uniformly bi-Lipschitz, with Jacobian bounded above and away from zero. By Lemma 23.3, K and its first spatial derivatives are bounded in L∞. Write F₀ = ‖V‖_X and F₁ = ‖∇V‖_X in the **norm** X on p. 326. Then for some β > 0 independent of ν,

```text
sup_τ exp(β√ν τ) F₀ + √ν ‖exp(2β√ν τ) F₁‖_{L²_τ} ≤ C δₙ.
```

The X norm includes ‖|y|^(−1/2) ∂z V‖₂. Hence ‖V‖₂ + ‖∂z V‖₂ ≤ C F₀ by axial Poincaré, and likewise ‖∇V‖₂ ≤ C F₁. By (23.4) on pp. 327–328 and the two one-dimensional Sobolev embeddings in angle and z, ‖V‖∞ ≤ C F₁. These are estimates on the whole disk, including the axis. The coefficients have no z dependence.

Set λ = c√ν with c small enough. We obtain

```text
sup_t e^(λt) (‖w‖₂ + ‖∂z w‖₂)
     + √ν ‖e^(λt) (‖∇w‖₂ + ‖w‖∞)‖_{L²_t} ≤ C δₙ.                     (9)
```

Here and throughout, norms inside a time norm are evaluated at the running time. For the mean write W+b = P + Z, where P♯ = a₁W(y), Z♯ = Jζ. Then

```text
sup_t ‖P‖_{W^{1,∞}(D)} ≤ C,
sup_t (‖m_h‖∞ + ‖∇m_h‖₂ + ‖Z‖_{H¹(D)})
     + √ν ‖ ‖Z‖∞ ‖_{L²_t} ≤ C δ.                                    (10)
```

Indeed the transverse trace I_s(v) on p. 326 controls the H¹ and sup norms by (23.6) and the radial trace argument on pp. 329–330 (also p. 339). The ζ terms of E₂* are the L∞ in time H¹ bound and √ν times the L² in time H² bound. Use the disk H² embedding, the bounds for K and the bounded time change. In particular P can be order one.

One more bound concerns the physical acceleration F = P₀(w · ∇w). In the pulled-back variables V is divergence free, and

```text
F♯ = J P₀[V · ∇_{y,z}(K V)].
```

In fact the horizontal derivative transforms by (D_y X)⁻¹ C₁ = J I and the axial velocity by J. When the derivative misses K the average is K times the vector of divergences of the two stresses in CMWZ Lemma 23.7, pp. 335–336. Its L²(D) norm is at most C F₀ F₁ since the weight there dominates 1. When the derivative hits K use ‖D_y K‖∞, Jensen, ‖V‖∞ ≤ C F₁ and ‖V‖₂ ≤ C F₀. Thus, reducing c if necessary,

```text
‖e^(λt) F‖_{L²_t L²(D)} ≤ C δₙ²/√ν.                                 (11)
```

Here the estimate on the divergence in Lemma 23.7 saves a time integration. Estimating both factors of w · ∇w only in time-integrated norms would give an insufficient bound for the transverse comparison.

## 3. A pointwise wave estimate in the physical pipe

Let S be the positive no-slip Stokes operator on Ω with periodic pressure potentials. The Leray projection and S commute with axial translations and averaging. We use the gradient form, ‖S^(1/2)w‖₂ = ‖∇w‖₂, and ‖w‖_{H²} ≤ C ‖Sw‖₂ (CMWZ Lemma D.3). Spectral calculus and Sobolev interpolation give the Stokes smoothing estimates below.

Write w_t + νSw = H. Up to sign and orthogonal projection on solenoidal nonzero axial modes the terms of H are

```text
m_h · ∇_x w,    (P+Z)∂z w,    w_h · ∇_x(m_h,P+Z),    w · ∇w.
```

With Y = ‖∇w‖₂² and U = ‖w‖∞ we have by (9)–(10)

```text
‖H‖₂ ≤ C [δₙ e^(−λt) + δ U + (δ + ‖Z‖∞ + U) √Y].
```

Test by Sw and apply Young's inequality. This yields

```text
Y' ≤ C ν⁻¹ [δₙ² e^(−2λt) + δ² U² + (δ² + ‖Z‖∞² + U²) Y].
```

On any interval of length at most one the integral of the coefficient of Y is bounded by C(δ²/ν + δ²/ν²), uniformly bounded. For e^(2λt)Y the extra coefficient is 2λ and the integral of the weighted inhomogeneous term is bounded by C δₙ²/ν, using (9). For t ≥ 1 start at a point of [t−1,t] where the weighted Y is at most C δₙ²/ν by (9). For t < 1 start at zero. Gronwall gives

```text
sup_t e^(λt) ‖w(t)‖_{H¹} ≤ C δₙ ν^(−1/2).                          (12)
```

The next interpolation uses the axial derivative again. For any f on the pipe,

```text
‖f‖∞ ≤ C ‖f‖_{L²_x H¹_z}^(2/5) ‖f‖_{H^(15/8)}^(3/5).               (13)
```

For clarity, extend in the disk variables by a fixed Sobolev extension bounded at orders 0 through 2 and commuting with ∂z. On the extended cylinder, writing ξ for horizontal frequency, k for axial frequency and ⟨·⟩ for (1+|·|²)^(1/2), one has

```text
⟨ξ⟩^(81/80) ⟨k⟩^(41/80) ≤ ⟨k⟩^(2/5) ⟨(ξ,k)⟩^(9/8).
```

The reciprocal of the left side is square integrable in frequency with counting measure in k. Fourier inversion, Cauchy–Schwarz and Hölder give (13), since 9/8 = (3/5)(15/8). Both embedding inequalities are strict.

Suppose δₙ > 0, and let N be the supremum of e^(λt) ‖w‖_{H^(15/8)} divided by δₙ ν^(−13/12) on a finite interval from 0. It is finite for smooth solutions. By (9) and (13),

```text
e^(λt) U ≤ C δₙ ν^(−13/20) N^(3/5).
```

For the Z term use instead ‖Z∂z w‖₂ ≤ C δ ‖w‖_{H^(15/8)} by the disk H¹ to L⁴ embedding and the three-dimensional H^(7/8) to L⁴ embedding for ∂z w. Equations (9), (10), (12) now give

```text
e^(λt) ‖H‖₂ ≤ C δₙ [1 + ρ ν^(−1/12) N + ρ ν^(−3/20) N^(3/5)].       (14)
```

In particular the wave product costs at most C δₙ² ν^(−13/20−1/2) N^(3/5) after weighting. For the order-one axial velocity coefficient we use (9) for ∂z w. The full gradient estimate (12) would lose an extra factor ν^(−1/2).

Use Duhamel over the last T = ν^(1/3) units of time or from 0 if t < T. The homogeneous contribution for t ≥ T, after weighting, is bounded by

```text
C (νT)^(−7/16) δₙ ν^(−1/2) = C δₙ ν^(−13/12).
```

Here S^(1/2) controls the starting data and smoothing gains 7/8 of a derivative. For t < T use the initial Stokes domain norm C δₙ. The weight ratio is at most exp(λT). From L² the integrated kernel is bounded by

```text
C ∫₀ᵀ (νy)^(−15/16) dy = 16 C ν^(−11/12).
```

These estimates follow by bounding S^α exp(−νyS) by C(νy)^(−α) and interpolating at orders 0, 1 and 2. Inserting (14) gives

```text
N ≤ C [1 + ρ ν^(1/12) N + ρ ν^(1/60) N^(3/5)].
```

Choose r₀ small and absorb the linear term. Young's inequality bounds N uniformly, proving (1). If δₙ = 0 the wave vanishes by (9). Jensen, (1) and (12) also give

```text
sup_t e^(2λt) ‖F(t)‖₂ ≤ C δₙ² ν^(−23/20).                          (15)
```

## 4. Disk estimates

Put |f| = √L ‖f‖_{H²(D)}, also for scalars and tuples. Use the norm X_d given by sup_{s≥0} e^(ds) ‖·‖_{H^(3/2)(D)}, choosing 2d below the disk heat and Stokes gaps. The unit-diffusivity Dirichlet heat and no-slip Stokes semigroups map L² to H^(3/2) at cost C s^(−3/4) e^(−2ds) by spectral calculus and elliptic regularity. On domain data they control X_d by the H² norm. All Stokes forces are projected in L².

For |(f,g)| ≤ r ≤ r₀ the solutions of (4) satisfy

```text
‖a‖_{X_d} + ‖B‖_{X_d} ≤ C r,
‖∇B(s)‖∞ ≤ C r (1+s^(−1/4)) e^(−ds)         (s>0),                   (16)
‖B(s)‖∞ ≤ C r (ν+s)                           (0≤s≤1).
```

For g = 0 the gradient bound holds without the singular term. These conclusions include the auxiliary case ν = 0 in (4), where only the scalar initial condition changes.

Indeed Duhamel convolution of a product v · ∇h is a bounded bilinear map on X_d by H^(3/2)(D) embedding into L∞ and the integrable weighted kernel above. The response to −a · ∇W is bounded linear in a. Contract first for a in a ball of radius C r, then for B at fixed a. This gives the first estimate and Lipschitz dependence in X_d on the initial data, by subtracting and absorbing C r times the difference. The last estimate follows by the maximum principle. The mild solutions are continuous in H^(3/2) by the integrable kernel and continuity of the initial evolution. They agree with the strong mean solutions by uniqueness, since the right sides are locally in L² in time with values in L² and the initial data are in the form domain.

For the gradient bound use heat smoothing into H^(5/2), at cost C s^(−3/4) e^(−2ds) from H¹₀ and C s^(−1/4) e^(−2ds) from H² ∩ H¹₀. The 3/2 power of the Dirichlet Laplacian controls H³ by elliptic regularity with Laplacian in H¹₀. Interpolate with the domain bound in H² and use spectral calculus. The source a · ∇(W+B) has zero trace and H¹ norm bounded by C ‖a‖_{H^(3/2)} (1 + ‖B‖_{H^(5/2)}) by the disk H^(3/2) algebra property. In the norm

```text
sup_{s>0} e^(ds) min(1,s^(1/4)) ‖B(s)‖_{H^(5/2)}
```

the transport convolution therefore has norm at most C r. Near zero the integral of (s−y)^(−3/4) y^(−1/4) over (0,s) is finite and constant in s. For large s use the exponential gap. Thus the contraction also works in the intersection with X_d. For g = 0 one can omit the time power. Embed H^(5/2)(D) into W^{1,∞}.

We record a consequence for optimization. For fixed |(f,g)| ≤ 1 let Yν(r) denote the whole output (νa,B) from (rf,rg), and let Lν be the output at unit input with both bilinear terms suppressed, retaining the linear forcing −a · ∇W. In the space-time sup norm,

```text
Yν(r) = r Lν + Eν(r),
‖Eν(r₂) − Eν(r₁)‖ ≤ C r₂ (r₂ − r₁),       0 ≤ r₁ ≤ r₂ ≤ r₀.           (17)
```

The remainder in a is the bilinear convolution of a with itself. Apply Lipschitz dependence and (16) to its difference between two radii. The scalar remainder is the sum of the linear response to that transverse remainder and the bilinear convolution of a and B. This proves (17) even in X_d uniformly over the input and 0 ≤ ν ≤ 1.

## 5. Feedback from arbitrary axial modes

Put A(s) = m_h(s/ν)/ν, b̃(s) = b(s/ν), f = A(0), g = b(0)/ν. Solve (4) for a,B. Averaging the physical equations gives

```text
A_s − ΔA + A · ∇A + ∇π₁ = −H_h,     H_h(s) = F_h(s/ν)/ν²,
b̃_s − Δb̃ + A · ∇b̃ = −A · ∇W − H₃,    H₃(s) = F₃(s/ν)/ν.               (18)
```

All velocities have zero trace. A is solenoidal and ‖A‖∞ ≤ C ρ by (10). Periodicity of p eliminates the axial mean pressure term.

By (11), ds = ν dt and δₙ = νq, the L²_s L²_x norms of H_h and H₃ weighted by exp(c s/√ν) are at most C q² and C q²ν respectively. Taking d sufficiently small, the following bounds hold for the norms of the indicated products.

```text
                              L¹_s L²_x                  L∞_s L²_x
e^(ds) H_h                    C q² ν^(1/4)               C q² ν^(−23/20)
e^(ds) H₃                     C q² ν^(5/4)               C q² ν^(−3/20).   (19)
```

The first column follows by Cauchy–Schwarz since the spare exponential costs C ν^(1/4) in L²_s. The second follows from (15).

Write D₁ = A − a. Its equation has convection A · ∇D₁ + D₁ · ∇a, forcing −H_h and zero initial data. In the energy identity the first convection vanishes. The second is bounded by

```text
‖∇a‖₂ ‖D₁‖₄² ≤ C ρ ‖∇D₁‖₂²
```

by (16), disk Sobolev and Poincaré. Absorb for small r₀. Taking the scalar norm inequality, regularizing the square root at zero if needed, gives

```text
d/ds ‖D₁‖₂ + 2d ‖D₁‖₂ ≤ ‖H_h‖₂,
sup_s e^(ds) ‖D₁‖₂ ≤ C q² ν^(1/4).                                    (20)
```

For the physical horizontal velocity we have an extra factor ν available. Interpolate the weighted L² and L∞ time norms of H_h into L⁵_s L²_x, at cost C q² ν^(−69/100). The weighted disk Stokes kernel from L² to H^(3/2) belongs to L^(5/4) since (3/4)(5/4) < 1. The convection in L² is at most C ρ ‖D₁‖_{H^(3/2)} by (10) and (16). Duhamel and absorption using the L¹ kernel for convection, first on each finite interval, give

```text
ν ‖D₁‖_{X_d} ≤ C q² ν^(31/100).                                       (21)
```

For the scalar difference E = b̃ − B we have zero initial data and

```text
E_s − ΔE + A · ∇E = −D₁ · ∇(W+B) − H₃.                               (22)
```

The evolution for the left side from y to s with zero wall values maps L² to L∞ at cost

```text
C (s−y)^(−1/2) e^(−2d(s−y)).                                         (23)
```

Indeed the divergence-free drift gives the usual L² energy identity and L¹ contraction by testing with smooth approximations of the sign vanishing at zero. Both facts hold for the adjoint in reversed time. The two-dimensional Nash inequality ‖v‖₂² ≤ C ‖v‖₁ ‖∇v‖₂ follows by zero extension and splitting the Fourier integral at a variable radius. For Y = ‖v‖₂² this gives Y' ≤ −c Y²/‖v_initial‖₁². Integration gives L¹ to L² cost C time^(−1/2). Apply this to the adjoint and use the L² spectral gap on half the interval to obtain (23). Smooth drift suffices here.

The first forcing in (22), weighted by e^(ds), has L²_x norm at most C q² ν^(1/4) (1+s^(−1/4)) by (16) and (20). Its convolution with y^(−1/2) exp(−dy) is uniformly O(q² ν^(1/4)), since 1/2+1/4 < 1 at zero. For H₃ use

```text
sup_s ∫₀ˢ (s−y)^(−1/2) h(y) dy ≤ 3 √(‖h‖₁ ‖h‖∞),     h ≥ 0.
```

Split at distance ‖h‖₁/‖h‖∞ from the upper endpoint, with the zero case immediate. For h(s) = e^(ds) ‖H₃(s)‖₂ this costs C q² ν^(11/20) by (19). Thus sup_s e^(ds) ‖E‖∞ ≤ C q² ν^(1/4). Together with (21) this is (2). The exact reference solution (νa,B) at time νt is bounded by C ρ exp(−dνt) by (16). Combining with (1) and (2) proves (3).

## 6. Data at the wall and time zero

CMWZ Lemmas D.3, D.7, D.9 and D.10 supply the Stokes domain identification, strong uniqueness, H² continuity at the initial time and positive-time smoothness. The admissible data belong to that domain. The solenoidal form class agrees with H¹_σ here, for instance by approximation in the form norm by smooth Stokes eigenfields. The projection uses periodic potentials and leaves the prescribed driving force unchanged.

For general data use the positive restarts of CMWZ Lemma 23.13. At fixed ν take tⱼ decreasing to zero. The restarted perturbations u(tⱼ) converge to u₀ in H². Reserving a factor two in the smallness constant allows application of the smooth-data bounds. Uniqueness identifies the physical solutions. Both ρ and q at restart converge to their initial values. The exact comparison flows converge at each fixed positive time by the disk Lipschitz estimate and time continuity in Section 4 with elapsed slow time ν(t−tⱼ). Therefore (1)–(3) pass at every t > 0 with uniform constants, and at zero by H² continuity. No convergence of the moving coordinates at different restarts is required. The solutions are continuous into H¹_σ and locally square integrable into H², with periodic perturbation pressure and smooth interior for t > 0.

## 7. Optimization on the critical ball

**Uniform increase of the disk gains.** For this paragraph set M₀ = G₀. There exist κ,K > 0 independent of 0 ≤ ν ≤ ν₀ such that

```text
κ(r₂−r₁) ≤ Mν(r₂) − Mν(r₁) ≤ K(r₂−r₁)        (0 ≤ r₁ ≤ r₂ ≤ r₀).     (24)
```

For positivity choose a normalized disk field proportional to

```text
f = (∂₂ψ,−∂₁ψ),      ψ = x₂ (1 − |x|²)².
```

It is solenoidal with zero trace and x · f = x₁(1−|x|²)² before normalization. With g = 0 the linear scalar output has nonzero derivative 2x · f at s = 0 in L², by the semigroup formula. It is independent of ν. Thus (17) gives Mν(r) ≥ 2κr for some κ > 0 on a sufficiently small interval. The upper Lipschitz bound follows from the uniform one on the individual outputs. For the lower bound take r₁ > 0 and fixed unit-ball inputs approaching the supremum at r₁. At each such input, (17) and Eν(0) = 0 give

```text
‖Yν(r₂) − (r₂/r₁) Yν(r₁)‖ ≤ 2 C r₂ (r₂−r₁).
```

Pass to the supremum using the reverse triangle inequality and take 2 C r₀ ≤ κ. The case r₁ = 0 follows by positivity. This argument avoids differentiating a supremum.

**Proof of (5).** The full input bound ρ ≤ r implies that m(0) has normalized size at most √(r²−q²), by H² orthogonality. More explicitly, ρ² = |(f,g)|² + q² because P₀ commutes with every Cartesian derivative. Thus (24) bounds the reference output by

```text
Mν(r) − κ q²/(2r).                                                     (25)
```

There exists a fixed s₀ > 0 such that times νt ≤ s₀ cannot improve Mν(r). Indeed (16) and the small-time maximum principle give a reference output at most C r (ν+s₀). The two errors in (1) and (2) are at most C r (ν^(7/20) + r₀ ν^(1/4)). Choose s₀, then ν₀, so their sum with the reference bound is at most κr.

For νt ≥ s₀ the total excursion at that time is bounded by

```text
Mν(r) − κ q²/(2r) + C q² ν^(1/4) + C q ν^(7/20) exp(−c s₀/√ν).
```

Absorb the quadratic error into half the loss in (25). Maximizing −κ q²/(4r) + hq over q ≥ 0 gives r h²/κ. This proves the upper bound (5) with a possibly smaller c. The lower bound is inclusion of the mean-only data. The quadratic loss makes the bound on the supremum much smaller than the error estimates for individual trajectories.

**Upper bound in (6).** Put b₀ = |g|, so |f| ≤ √(r²−b₀²). Relative to zero scalar initial data, the change of B at fixed f is at most C ν b₀ by the maximum principle. By (24),

```text
sup_s ‖B(s)‖∞ ≤ G₀(r) − κ b₀²/(2r) + C ν b₀ ≤ G₀(r) + C r ν².
```

The physical transverse velocity is bounded by Cνr. Its square adds to the square of the axial velocity pointwise. Taking square roots and using G₀(r) ≥ 2κr proves the claim. A triangle bound for the two perpendicular components would lose a power.

**Lower bound in (6).** Use g = 0 and inputs f with observation points (s,x) such that |B(s,x)| approaches G₀(r). We may require |B(s,x)| ≥ κr. Uniformly in r these points lie in s ≤ S and dist(x,∂D) ≥ h for some finite S and h > 0. Indeed (16) gives exponential decay and the gradient bound C r for g = 0, and B vanishes at the wall.

Let φ be a positive multiple of (1−|x|²)² normalized by |φ| = 1. For all admissible small disk velocities in (4),

```text
−Δφ + a · ∇φ ≤ K₁ φ
```

with K₁ independent of the input. In a common wall strip the left side is negative since the unnormalized Laplacian is −8 + 16|x|² and ∇φ vanishes on the wall, with ‖a‖∞ uniformly bounded. On the remaining compact disk use positivity. Thus the drifted heat evolution of φ is at least exp(−K₁s)φ by comparison. At the chosen points this has a uniform positive lower bound m₁.

With a small fixed k > 0 replace f by f' = √(1−k²ν²) f and choose g' = sign(B(s,x)) kνr φ. This input satisfies |(f',g')| ≤ r. With zero scalar initial data the change caused by f' is at most C k²ν²r in sup norm by the disk Lipschitz estimate. At fixed f' the additional scalar initial value νg' contributes at least m₁ kν²r in the chosen sign at the observation point. Choose k so that m₁ k − C k² > 0, then pass to the supremum. This proves the strict lower bound in (6).

**Inversion.** From (5)–(6), reducing ν₀ if necessary,

```text
G₀(r) + c r ν² ≤ Gν(r) ≤ G₀(r) + C r ν².
```

For small ε > 0 put r★ = G₀⁻¹(ε) < r₀/2. By (24), r★ is comparable to ε. At r = r★(1−K₂ν²) with K₂ sufficiently large the upper bound is at most ε, and (3) ensures return for every input. At r = r★(1−k₂ν²) with k₂ sufficiently small and positive, the lower bound is strictly above ε. Thus some input violates the cap, and larger balls also fail. This proves (7) by monotonicity without assuming continuity of the three-dimensional supremum. The constants r₀, ν₀ have been reduced only finitely many times.

## 8. Scope checks and related results

- A fixed fundamental wave is allowed. For example take the transverse field in Section 7 times cos(2πz/L), with zero axial component, scaled to H² size ρν. It obeys no slip and incompressibility, has no shorter pure axial period and has L² norm a positive constant times ρν. For this example the small initial L² estimate of the subperiod argument fails as ν decreases. Equation (2) applies with uᵐ = 0.
- A high-pass restriction alone would be problematic even at the first nonlinear interaction. Take the same unnormalized transverse f multiplied by cos(Nθ) + cos((N+1)θ), where θ = 2πz/L and N ≥ 2. The square has coefficient 1 at cos θ. The transverse curl of (f · ∇)f at (1/4,1/4) is 35/64, as checked by exact polynomial differentiation in [verify.py](verify.py). Hence the fundamental component of the acceleration cannot be canceled by a pressure gradient. The linear terms preserve each frequency. This tests the support assumption only and gives no instability claim.
- The exponent in the small-ball assertion cannot be lowered. Fix a small nonzero normalized multiple of the transverse field in Section 7 with g = 0 and physical amplitude proportional to ν. Equations (4) and (17) give a fixed positive departure in the slow time variable. Such data fit every c₀ν^β ball for β < 1 eventually. This familiar lift-up observation is already in the problem and CMWZ. These returning solutions do not answer the non-decay question.
- The reference [Chen, Wei and Zhang](https://arxiv.org/abs/1910.14245) concerns linear pipe stability. The background results for [Couette](https://arxiv.org/abs/2006.00721) and [plane Poiseuille](https://arxiv.org/abs/2310.11694) concern different domains. [Goel, Theorem 1.2](https://hexagonmath.org/pdf/2612.09807v1#page=5) has a smaller sufficient H³ size in the periodic pipe. None is used for the nonlinear input here.
- [S. He, comparison of excursion radii](https://hexagonmath.org/2612.12536v1) motivates using a disk problem to characterize the radius. His setting is an infinite pipe, Hᵐ data with m ≥ 6 and energy output. The finite-radius limiting problem here retains nonlinear transverse evolution, and the H² budget splits orthogonally into an actual mean and a discrete fluctuation. [Bian, Grenier, Iooss and Yang](https://arxiv.org/abs/2612.46018) discuss nondecaying traveling waves measured in L². Their L² size does not supply an H² counterexample.

The displayed powers in the comparison proof are sufficient estimates. No optimality is claimed for the powers in (1) and (2) or for the constants in the exponentials.
