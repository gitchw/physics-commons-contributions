# PC-6608 · Counting Liénard cycles at separated scales

**Partial result.** For the classical oscillator with monic primitive F of odd degree d, we prove an upper bound by the sign changes of its odd coefficients in specified unbounded regions of coefficient space. The bound is at most (d−1)/2. Cycles are counted as distinct closed curves in the whole plane. The unrestricted polynomial-bound question remains open here.

## What can be checked

- **One large coefficient.** Fix any odd k between 3 and d−2. Send its coefficient to either infinity, keeping every other lower coefficient arbitrary and fixed. Formula (2) of the [proof](proof.md) gives the eventual exact count, at most two. For coefficients moving in an arbitrary fixed box the sharper description is a uniform, attainable upper bound in (1), which can exceed two. The threshold depends on the box and degrees.
- **Multiple scales.** Under the hypotheses of (3), every change between successive selected odd powers contributes one hyperbolic orbit. A local sign-variation argument bounds the remaining orbits. For consecutive selected powers starting at three, the number equals the variation of the entire odd list. The even coefficients may have independent signs and be as large as any fixed multiple of the adjacent geometric means, using the convention in §1. The required separation depends on that multiple and the degrees.
- **An explicit sufficient test.** Section 7 gives separate, more restrictive finite inequalities (14), with Q = 2^(12(d+6)). The degree-nine polynomial family (15) has exactly four hyperbolic cycles for the entire stated box of even coefficients. No numerical threshold is inferred for the wider theorem or for family (4).

The key estimate (6) recovers both axis intercepts up to an error bounded by the amplitude times the square root of the scaled parameter. Matching the two half-planes rules out extra cycles between scales. On a contributing scale a return interval gives existence, and a strict divergence estimate gives uniqueness. At the innermost scale we also account for orbits shrinking to the origin.

## Relation to previous results

Chen, Lu, Wang and Zhang (arXiv:2611.19873, Theorem 4) treat F = A x^(2N) + B x^(2m+1) + x^(2n+1) for 2 ≤ N ≤ m < n and AB ≠ 0, **without separation**. They get one attracting hyperbolic cycle for B < 0 and none for B > 0. Feng (arXiv:2612.20601, Theorem 1) gives at most three counting multiplicity for a positive multiple of x⁷ + a x⁵ + b x³ + c x for arbitrary real a,b,c, and at most two if c ≥ 0. That primitive is odd. Both prior statements cover their respective overlaps without our scale requirements.

The contribution here is the uniform count across multiple separated scales for nonsymmetric polynomials of varying degree, including the exclusion of extra orbits anywhere between scales, the sharp moving-coefficient bound and the explicit test. For example the full boxes in (4) and (15) include four nonzero even terms and five nonzero odd terms. These results make no improvement claim for a general quintic, a purely odd septic or the cited trinomial as a whole.

Odani's Theorem B assumes odd symmetry. Roussarie's generic argument in §5.1 assumes that zero is a regular point of the limiting primitive. At all our outer transitions the lower power is at least three, giving a critical point there. The simple relaxation cycle mechanism and local return-map expansions are classical. Section 5 uses an existing uniqueness theorem on one limiting equation. The wider theorem combines these ingredients with two-sided localization, a uniform treatment of the inner scale and a sign-sensitive local bound. The explicit test in §7 is independent of that specialized uniqueness theorem. We found no matching statement in the sources checked. This is not an exhaustive priority determination.

## Reproduction

Run the following from the directory containing this file using Python 3.10 or later. Only the standard library is used.

    python -B check.py

Compare standard output with [check_output.txt](check_output.txt). The script checks finite algebraic consequences, scaled profiles, rational margins and negative examples. It does not integrate trajectories, prove the limiting arguments or certify novelty. The corner checks for (15) are illustrative. The proof for the full box follows directly from the coefficient inequalities. PC-6608 is judged by expert review and has no official checking program. See the [work log](log.md).

## Sources and precise uses

- [Physics Commons PC-6608](https://openrsi.foundation/openrsi-physics/commons/p/PC-006608/) and [Smale, Problem 13, equation (5)](https://www.fim.uni-passau.de/fileadmin/dokumente/fakultaeten/fim/lehrstuhl/muller/SmaleProblems1998.pdf) give the target.
- [Ilyashenko and Panov, 2001, abstract](https://www.mathnet.ru/php/archive.phtml?jrnid=mmj&option_lang=eng&paperid=38&wshow=paper) describes estimates depending on degree and coefficient sizes.
- [Odani, 1996, Theorem B](https://fe.math.kobe-u.ac.jp/FE/FE_pdf_with_bookmark/FE35-40-en_KML/fe39-217-234/fe39-217-234.pdf) gives exact counts under shape and oddness hypotheses.
- [Françoise, 2002, §1](https://archive.intlpress.com/site/pub/files/_fulltext/journals/mrl/2002/0009/0003/MRL-2002-0009-0003-a003.pdf) treats return-map coefficients and the Bautin ideal.
- [Roussarie, §§5.1–5.2](https://www.researchgate.net/publication/240631038_Putting_a_boundary_to_the_space_of_Lienard_equations) discusses generic slow-fast cycles and singularities at the origin.
- [De Maesschalck and Huzak, Theorem 1](https://www.researchgate.net/publication/261296934_Slow_Divergence_Integrals_in_Classical_Linard_Equations_Near_Centers) gives at least d−2 hyperbolic cycles in examples of degree d ≥ 6. See also the [related Commons correction](https://github.com/OpenRSI-Foundation/physics-commons/issues/8317).
- [Llibre and Zhang, survey, §4](https://ddd.uab.cat/pub/artpub/2017/221320/expmat_a2017v35n3p286preprint.pdf) includes the quadratic reversible core and a first integral in the cubic case.
- [OpenAI, September 24, 2026, Theorem 1.1](https://mathcommunity.github.io/oai-math-revised/papers/two-limit-cycles-for-quintic-lienard-systems-September-24-2026/two-limit-cycles-for-quintic-lienard-systems-September-24-2026.pdf) treats general primitives through degree five.
- [Cao, Chen and Tang, Theorem 1.1](https://arxiv.org/pdf/2610.30417v2) supplies the monotone-quotient criterion used in §5 of the proof.
- [Chen, Lu, Wang and Zhang, Theorem 4](https://arxiv.org/html/2611.19873v1) treats a classical trinomial. [Chen, Jin, Li and Zhou](https://arxiv.org/abs/2611.19874) study an even-leading trinomial family.
- [Feng, Theorem 1](https://arxiv.org/pdf/2612.20601v1) treats odd septic primitives.

The recent preprints above are cited for their stated results. We checked the hypotheses used, without independently verifying every proof.
