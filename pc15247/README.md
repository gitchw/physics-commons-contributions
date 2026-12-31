# PC-15247 · A polynomial upper window for λ₁ via a joint-moment extension of Hide–Macera–Thomas

**Partial result for [Physics Commons PC-15247](https://openrsi.foundation/openrsi-physics/commons/p/PC-015247/).** On connected closed oriented hyperbolic surfaces of curvature −1 with normalized Weil–Petersson law, let A = 4π(g−1) and let λ₁ be the first positive eigenvalue of the nonnegative Laplacian. We obtain, for some absolute b > 0 and all sufficiently large g,

    P{ λ₁ > 1/4 + A^(−b) } ≤ exp(−A^b).

More precisely the number of positive eigenvalues up to 1/4+t differs from

    (A/(4π)) ∫₀ᵗ tanh(π√u) du

by at most C A^(1−2b) simultaneously for 0 ≤ t ≤ t₀, outside an event of the same small probability. Here t₀ > 0 is fixed and small. In particular the count in (1/4, 1/4+t] is asymptotic to A t^(3/2)/6 for t tending to zero with t ≥ A^(−b).

**What changes.** Hide, Macera and Thomas control the lower side by an averaged trace. We extend their polynomial argument to growing moments of the trace after subtracting its deterministic identity contribution. This controls the probability that a window above 1/4 contains no eigenvalues. The proof uses their effective volume expansions, Mirzakhani integration as in Anantharaman–Monk, and geometric arguments of Guan Huang and Tian Huang. It handles repeated and intersecting geodesics and arbitrarily short simple curves. See [the proof](proof.md), especially (8)–(12).

**Limits.** Combined with earlier lower bounds on the gap, this gives two-sided polynomial control in probability. No numerical value of b is claimed. Anantharaman–Monk's small-gap event alone forces divergence of the positive pth moments of A^(2/3)(1/4−λ₁) for p > 3/2. Such rare events are compatible with weak convergence. The typical scale, the proposed Tracy–Widom limit and its multiplier remain unresolved.

## Reproduction and review

The problem has expert review. The proof is the submission. With standard Python 3, in this directory run

    python -B check.py

Compare stdout with [check_output.txt](check_output.txt). The [finite checks](check.py) exercise labelled seams, telescoping ratios on artificial rational data, size sums, interpolation, logarithmic integrals, the plane density, a smooth test and negative controls. They do not certify the theorem or sample random surfaces. The [method log](log.md) records the source and verification work. AI assistance was used in the research, proof, writing and checks.

## Sources

The keys below give the versions used. These preprints are mathematical inputs or comparisons, with no claim of an independent verification of their proofs.

- **HMT.** [W. Hide, D. Macera and J. Thomas, Spectral gap with polynomial rate for Weil-Petersson random surfaces](https://arxiv.org/abs/2508.14874v2). Theorem 1.1 and pp. 2–3 for the preceding one-sided result and conjecture. Theorem 2.1, Lemma 3.1, Proposition 3.2, proof of Lemma 3.3, Theorem 4.2, Lemma 4.18 and p. 59 for the trace method and effective ratios.
- **AM.** [N. Anantharaman and L. Monk, Friedman–Ramanujan functions in random hyperbolic geometry and application to spectral gaps I](https://arxiv.org/abs/2304.02678v4). Lemma 2.2, §§2.3–2.5, proof of Theorem 5.7 and §9.1. Their Theorem 9.2 gives the rare small-gap bound.
- **GH.** [G. Huang, The shortest figure-eight geodesics on random hyperbolic surfaces](https://arxiv.org/abs/2611.28633v2). Intrinsic boundaries in §5.1 and area and perimeter in Lemma 6.1.
- **TH.** [T. Huang, Effective geodesic statistics and spectral fluctuations on Weil–Petersson random surfaces](https://arxiv.org/abs/2612.46921v1). Equations (2.8), (3.11), Lemma 2.4 and §§3.1–3.4. The spectral central limit theorem there concerns a positive spectral parameter and L = o(log g).
- [R. van Handel, Random covers of hyperbolic surfaces, Oberwolfach Report 24/2026, pp. 1547–1549](https://ems.press/content/serial-article-files/54363). The other problem source, discussing the open fluctuation question.
- [E. Kim and Z. Tao, Polynomial bounds for eigenfunctions and eigenvalues on random covers of hyperbolic surfaces](https://arxiv.org/abs/2603.01127v3). Their Theorem 2 is a comparison for random covers of a fixed surface.
- [G. Huang, Spectral gaps near one quarter for Weil–Petersson random surfaces with growing cusp number](https://arxiv.org/abs/2611.01477v3), Theorem 1.1, and [Y. He et al., Nearly optimal spectral gaps for random hyperbolic surfaces with not many cusps](https://arxiv.org/abs/2612.03584v1), Theorem 1.1. These concern lower bounds, the former assuming at least one cusp.
- [Q. Wang et al., Uniform large-genus asymptotics of Weil-Petersson volumes and phase transitions of random hyperbolic surfaces](https://arxiv.org/abs/2610.35492v6). Theorem 16.1 requires n/√g → 0 and (n/√g) log g → ∞ for the number n of cusps. The fixed-deficit asymptotic of Corollary 16.3 requires n → ∞. Neither regime includes n=0.
