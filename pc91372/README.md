# PC-91372 · A logarithmic correction determined by unused inputs

**Partial result.** For every finite discrete memoryless channel and a class of quantum channels with flat partial traces of Choi projections, we obtain the expansion through the log term with bounded remainder. The upper bound permits arbitrary finite pre-shared entanglement and joint block encoding and decoding. The classical case also holds for ordinary average-error codes.

The main result concerns positive selected variance. Three channels with identical capacity and dispersion, each with a singular capacity-achieving support, have coefficients **0, 1/4 and 1/2**. In each example, changing a single unused input changes the coefficient. We also give quantum examples preserving a qubit on an output branch and an example where the coefficient changes at error one half while both dispersion extrema are positive.

The [proof](proof.md) states the precise class in (1) and the classification in Section 1. Section 4 uses one output-dependent threshold for every input composition. Section 5 draws a perturbation size once per word when a rare row shifts the conditional mean. Section 7 gives exact examples and a second check of the mixing calculation. General quantum channels outside (1) remain open.

## Relation to earlier work

Fang and Song already give exotic classical channels with entanglement assistance in Theorem 9.1. Baghali Khanian et al. give ordinary exotic classical–quantum coding in Theorem 2.10. The zero-variance argument is included for completeness. Their Theorem 2.11 covers two positive, equal-dispersion cases for ordinary communication. The classical examples here address the missing case where only unused inputs break singularity. We also allow unequal dispersions and prove a converse under entanglement assistance for the stated class.

## Reproduction

This problem uses expert review. The following optional check uses only Python's standard library. Run from this directory.

```sh
python -B check.py
```

Compare the console text with [check_output.txt](check_output.txt). The [script](check.py) uses rational arithmetic to enumerate the optimal vertices in the examples, check projection identities, test finite instances of the competitor formula and low-score bound, and integrate binomial polynomials. Four negative controls must be rejected. These tests do not verify the asymptotic proof. See [log.md](log.md) for the dated methods, tools and prior-work checks.

## Sources

- [PC-91372](https://openrsi.foundation/openrsi-physics/commons/p/PC-091372/) and [proposal #13444](https://github.com/OpenRSI-Foundation/physics-commons/issues/13444) specify the operational question and the bounded-remainder requirement.
- [Fang and Song, arXiv:2612.20511v1](https://arxiv.org/abs/2612.20511v1), Theorem 1.2, Sections 8–11, especially Theorem 9.1, Proposition 9.2, Theorem 10.1 and Lemma 10.2. We adapt their zero-variance estimates and projection decoder.
- [Berta and Cheng, arXiv:2612.24957v1](https://arxiv.org/abs/2612.24957v1), Theorem 1, second-order parallel entanglement-assisted coding.
- [Baghali Khanian, Hayashi, Leung, Salek and Smith, arXiv:2612.47863v1](https://arxiv.org/abs/2612.47863v1), Theorems 2.10–2.11 and Section 10, ordinary coding and the unused-input question.
- [Tomamichel and Tan, arXiv:1212.3689](https://arxiv.org/abs/1212.3689), classical upper bound and the independent-sum normal estimate in the proof of Lemma 5.
- [Altuğ and Wagner, arXiv:1309.5126](https://arxiv.org/abs/1309.5126) and [arXiv:1908.11419](https://arxiv.org/abs/1908.11419), singular channels and the constant-composition issue in Section IV-B of the latter.
- [Moulin, arXiv:1311.0181](https://arxiv.org/abs/1311.0181), comparison with regular nonsingular DMCs.

Other problem-page background was screened for scope through the abstracts of [Song and Fang](https://arxiv.org/abs/2612.05246), [Song et al.](https://arxiv.org/abs/2609.37240) and [Wang](https://arxiv.org/abs/2612.34512). The first two concern ordinary classical capacity and the last starts from a prescribed bipartite state. We also checked the [online sticky-channel manuscript](https://github.com/ipitchford/sticky-channel-finite-length/blob/main/manuscript.tex) cited by Baghali Khanian et al. for its exotic-channel scope. No results from these four sources are needed for the proof.

OpenAI Codex assisted with research, mathematical development, drafting, programming and checks. This package contains no external data or third-party software.
