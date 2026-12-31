# PC-7637 · Marked length rigidity under logarithmic Ricci control

**Partial result for expert review.** Fix any smooth negatively curved metric g on a closed connected manifold of dimension at least three. Mark each length by the original nontrivial conjugacy class, including powers. Assume a fixed two-sided strictly negative sectional curvature bound on the smooth competitor h.

The [proof](proof.md) gives two criteria under which equality of the marked lengths implies isometry.

- **Local criterion.** It suffices that h−g be small in C^(1,3/4) and that Ric(h)−Ric(g) be small in sup norm plus its modulus of continuity weighted by log(e r₀/d). In particular, sufficient C^(2,α) closeness works for 0 < α < 1. The isometry is isotopic to the identity. Equations (3) and (4) also bound the squared H^(1/2) size of a solenoidal metric difference by a marked length error times the size of the neighborhood.
- **Intrinsic criterion.** Assume a common intrinsic modulus of Ricci continuity that is little-o of 1/log(1/t). Either small unmarked Gromov–Hausdorff distance or small mean inner distortion excess of a diffeomorphism homotopic to the identity suffices. Inner distortion is the absolute Jacobian divided by the nth power of the smallest singular value. This second test allows arbitrary pointwise conformal scale subject to the geometric bounds.

All thresholds are existential. The results concern a fixed smooth reference. They leave arbitrary pairs in the question unresolved.

## What changes

The global surface case, the case of a locally symmetric reference, the conformal case and deformations with constant marked spectrum are known. Local results of Guillarmou–Lefeuvre and successors apply to general negatively curved references. Guedes Bonthonneau–Lefeuvre Theorem 1.2 gives C^(3+ε) proximity and a linear estimate involving a Hölder quotient norm of geodesic stretch. The proposed improvement concerns the proximity required for rigidity. The stability norms differ. Section 8 constructs smooth competitors meeting the new local smallness test while escaping bounded C^(2,α) neighborhoods even after pullback, for every fixed α > 0. It makes no isospectrality claim about those examples.

The related PC-15665 solution [PC] uses nonnegative periods to bound a quadratic volume error and develops compactness arguments in dimension three. We adapt its choice of coordinates, the use of a positive representative in a correlation integral, and part of its distance argument. The new test pairs the normal operator with the Ricci difference and recovers a half derivative in the energy norm. Two smoothing scales control the time needed for mixing. A normal graph in the universal cover and a short geodesic average bound the cost of moving the minimizing curve in the very same norm. This closes the estimate without assuming equal volumes or taking results of [PC] as black boxes. Both directions of marked equality then control volume and distance from one averaged distortion test in arbitrary dimension n ≥ 3.

## Reproduction

The problem has no checking program. The main verification is a reading of [proof.md](proof.md). A supplementary [checker](check.py) uses Python 3.10 or newer and the standard library. From this directory run

```sh
python -I -B check.py
python -I -B -c "import pathlib,subprocess,sys; a=subprocess.check_output([sys.executable,'-I','-B','check.py'],text=True); sys.exit(0 if a==pathlib.Path('check_output.txt').read_text(encoding='utf-8') else 1)"
```

The second command compares the result to [check_output.txt](check_output.txt) up to line endings. All tests use exact rational arithmetic.

1. Differentiate the connection symbol on projected symmetric tensors and test cancellation on potentials. Reverse the trace sign as a negative control.
2. In curvature −1 at distance R from an axis, the metric in normal coordinates to the line is dR² + cosh²(R) dt². The equidistant curve has L/P = sech(R), inward acceleration tanh(R), inward displacement R and displacement derivative of norm R tanh(R). Test (15) with coefficient 1/4 on the 13 widths with j from 4 to 16, enclosing R = 2 atanh(2^(−j)) by a positive series. Reversing the first variation sign fails.
3. Test the integration by parts in (18) on scalar frequencies with a polynomial model cutoff (1−t)² on [0,1]. Only one integration by parts is needed here. The proof of the kernel bound uses a smooth cutoff instead. Changing the sign of the remainder fails.
4. Test the singular value inequalities of §7 after taking nth powers. Reducing the exponent on the distortion by one fails.

These finite checks do not verify the analytic estimates. See the [method record](log.md) for scope and dates. AI-assisted analysis and drafting used OpenAI Codex.

## Sources

- [Physics Commons PC-7637](https://openrsi.foundation/openrsi-physics/commons/p/PC-007637/) and Burns–Katok, [Manifolds with non-positive curvature](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/3EC4CBD6E75CBB3A81DAF7FE43D63928/S0143385700002935a.pdf/manifolds_with_nonpositive_curvature.pdf), §3, Conjecture 3.1.
- Burns–Matveev, [Open problems and questions about geodesics](https://arxiv.org/pdf/1308.5417), §5.1. Alvarez–Lowe–Smith, [Rigidity of the hyperbolic marked energy spectrum and entropy for k-surfaces](https://jep.centre-mersenne.org/item/10.5802/jep.309.pdf), §1.4.1, Conjecture 1.9.
- Guedes Bonthonneau–Lefeuvre, [Radial source estimates in Hölder-Zygmund spaces for hyperbolic dynamics](https://www.numdam.org/item/10.5802/ahl.175.pdf), Theorem 1.2, p. 645. Butt, [Quantitative marked length spectrum rigidity](https://arxiv.org/abs/2203.12128), abstract, for the locally symmetric comparison.
- DeWitt–Durham–Marshall Reber–O’Hare, [A finite Livshits theorem and local length spectrum rigidity](https://arxiv.org/pdf/2609.23762), introduction for the survey of known cases and the distinct unmarked problem.
- **PC** · Physics Commons [#14766 on PC-15665](https://github.com/OpenRSI-Foundation/physics-commons/issues/14766), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/6a46a48c36260f6a7af1039f71024f08ae3be495/pc15665/proof.md), §§2–5. The [related correction #14518](https://github.com/OpenRSI-Foundation/physics-commons/issues/14518) concerns the local nature of a volume theorem.
- **GL** · Guillarmou–Lefeuvre, [The marked length spectrum of Anosov manifolds](https://annals.math.princeton.edu/wp-content/uploads/annals-v190-n1-p06-s.pdf), Propositions 2.2 and 4.5, proof of Theorem 4, p. 340. The injectivity, positive Livšic and finite outer automorphism inputs are used as recorded there.
- **GoL** · Gouëzel–Lefeuvre, [Classical and microlocal analysis of the X-ray transform on Anosov manifolds](https://arxiv.org/pdf/1904.12290), §4, especially Theorem 4.4, Lemma 4.5 and Theorem 4.7.
- **GKL** · Guillarmou–Knieper–Lefeuvre, [Geodesic stretch, pressure metric and marked length spectrum rigidity](https://arxiv.org/pdf/1909.08666), §2, equation (2.4), properties of the augmented operator and Lemma 2.1.
- **Liv** · Liverani, [On contact Anosov flows](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n3-p06.pdf), Theorem 2.4 and the correlation bound following it.
- **DK** · Dai–Knieper, [Maximal stretch and Lipschitz maps on Riemannian manifolds of negative curvature](https://arxiv.org/pdf/2507.02617), Remark 3.2(2), periodic orbit approximation.
- **And** · Anderson, [Cheeger-Gromov theory and applications to general relativity](https://arxiv.org/pdf/gr-qc/0208079), Theorem 2.2.
- **MT** · Matveev–Troyanov, [The Myers-Steenrod theorem for Finsler manifolds of low regularity](https://arxiv.org/pdf/1605.03850), Theorem A in the Riemannian case.
