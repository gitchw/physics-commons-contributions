# PC-10748 | Thickness bounds for zero exponents of physical measures

**Partial result.** Near the time-one map of a smooth exponentially mixing volume-preserving Anosov flow in dimension three, the physical zero-exponent locus has a quantitative restriction in the full diffeomorphism space. In a chart ball of radius $d$ in $C^r$, for integers $p\ge2$ and $r\ge p+5$, its intersection with **each** line parallel to one fixed smooth direction is covered by two intervals of total length $O(d^{(p+1)/2})$. The direction and constants are independent of the line. This covers every ergodic measure with a positive-volume basin, however small. The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010748/) requires a full-volume basin.

For example, in $C^7$ the length is $O(d^{3/2})$. More generally the proof gives $O(\sqrt{\tau+d^{p+1}})$ if one allows center exponents within $\tau$ of zero. Larger orders use stronger norms. These estimates alone allow very small open subsets.

With a common exponential decay estimate for zero-mass smooth initial densities on a whole neighborhood, the proof gives **at most two points per parallel line** on a smaller ball. Every map there has an ergodic full-basin measure, and its center exponent is strictly concave in the chosen direction. This rules out a robust example there. Section 8 gives a sufficient high-frequency criterion. The unrestricted existence question remains open.

## What is new in the argument

The [proof](proof.md) constructs a common Taylor polynomial to each prescribed finite order for the center exponents of all positive-basin measures near the reference map. It requires neither a chosen continuous family of such measures nor a lower bound on their basin volumes. The finite-time estimate differentiates integrals on expanding curves after moving the curve parameter to control the final unstable displacement. A split of the orbit into an early block and a shorter final block makes the derivatives of successive differences summable at the reference map. A localized change in travel time gives a negative second derivative equal to minus a strictly positive variance. The argument bounds the width even along lines that miss the reference map.

## Prior results and scope

- [Ilyashenko, 2008, bibliographic record](https://api.crossref.org/works/10.1088/0951-7715/21/7/T01) is the source listed by Commons. Only metadata and the public problem statement were available for this comparison.
- [Bonatti, Díaz and Kwietniak](https://arxiv.org/abs/1810.02384) and [Łącka](https://doi.org/10.1007/s00605-022-01776-0) establish robust nonhyperbolic measures with full support and positive entropy. These properties alone give no volume bound for a basin. [Hua, Yang and Yang](https://arxiv.org/abs/1812.03818) include a zero-center alternative for empirical limits, which need not give one ergodic limit.
- [Obata](https://arxiv.org/abs/2107.12916) treats open sets of skew products with a hyperbolic full-basin measure. [Costa and Poletti, Section 2](https://arxiv.org/pdf/2610.20946) describe generic negative center exponents for the circle-skew-product class studied there. Restricting perturbations to such a class changes the topology in the question.
- [Dolgopyat, Theorem 2 and Corollary 3](https://math.umd.edu/~dolgop/DifSRB4.pdf) give a quadratic expansion along smooth families through geodesic time maps of negatively curved surfaces and consequences for generic directions. [Saghin, Valenzuela-Henríquez and Vásquez, Theorem F](https://arxiv.org/pdf/2002.08459) address varying invariant measures with regularity or response hypotheses. Theorem A here gives uniform higher orders and the parallel-line bound directly from mixing at a single flow, including for arbitrary nearby choices of positive-basin measure.
- [Tsujii and Zhang on endomorphisms](https://arxiv.org/pdf/2203.15240) exhibit smooth statistical dependence and a change of center sign. Their [2026 time-map preprint](https://arxiv.org/pdf/2604.18891v1) supplies the high-frequency theorem used only in Section 8. That section derives the common constant needed in Theorem B and states precisely the template assumption. It does not rely on a genericity argument for that assumption. [Tsujii, Theorem 1.1](https://arxiv.org/pdf/1601.00063v5) provides exponentially mixing reference flows for Theorem A.

## Verification

This is an expert-review problem with no official checking program. Read Sections 2–6 for Theorem A, Section 7 for Theorem B, and Section 8 for the separate application. From this directory run

```text
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The [standard-library script](check.py) tests finite algebra in (9), (11), (13), (15), the midpoint bound and (18), including four deliberately incorrect variants. It cannot check the analytic estimates, the cited theorems or novelty. The [methods log](log.md) records the source and verification work. No third-party code or data are required.
