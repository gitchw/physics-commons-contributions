# PC-91387 · Candidate lists for quantum state discrimination

**Partial result.** [The proof](proof.md) obtains a sharp constant for two spectral values of the block Gram matrix and strictly lowers the general upper bound at every $2\le k<N$. It leaves simplex optimality open for arbitrary spectra. The original masses are retained, and the pretty good measurement (PGM) is formed separately on each list.

## What changes

- For $G=\lambda(I-\theta Q)$, $Q$ a projection and $0<\theta\le1$, the best coefficient of $B_k$ is $((1+\sqrt{1-\theta k/N})/(1+\sqrt{1-\theta}))^2$. The proof uses a scalar spectral measure in each row and a weighted mean inequality for a block projection. It identifies all nonzero-error equality cases in this class. In particular the simplex bound is sharp for arbitrary families whose weighted sum is proportional to a projection.
- For arbitrary finite ensembles the pair coefficient is at most $(1+\sqrt{1-1/N})^2-1/(64N^2)$. The proof bounds the deficit in the block pinching inequality.
- For $3\le k<N$ use $(1+z)^2$ with $z$ from equation (3) of the proof. Retaining two diagonal terms in the weighted trace identity strengthens even the final remark of the pinned preprint. At $N=6,k=3$ the upper bound falls from about $3.223933$ to $3.211129$, with simplex lower bound about $2.914214$.

The first hypothesis concerns the Gram matrix after removal of redundant directions **within** each label. A zero eigenvalue from dependencies **across** labels still counts.

## Reproduction

Read Sections 1–2 of [proof.md](proof.md) for the sharp subclass. Sections 3–5 give the two universal estimates. No computation is required for the proofs. Physics Commons specifies expert review.

With Python, NumPy and SymPy available, run the following in this directory.

~~~sh
python -B -X utf8 verify.py
~~~

The [recorded output](check_output.txt) was produced with Python 3.13.9, NumPy 2.3.5 and SymPy 1.14.0. The verifier checks exact scalar identities and compares two independent floating-point evaluations of the errors on small deterministic examples. It uses an eigenvalue cutoff of $10^{-12}$ times the larger of one and the spectral radius for the examples. It exercises four deliberate mistakes. These checks are supplementary. [The work log](log.md) records scope, dates and limitations.

## Sources

- [Physics Commons PC-91387](https://openrsi.foundation/openrsi-physics/commons/p/PC-091387/) and [Xiaotian Li's proposal and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13624).
- [Lee and Lami, Appendix D](https://arxiv.org/pdf/2609.28440) gives the normalization and the simplex lower example.
- [Rødgaard, pinned source](https://raw.githubusercontent.com/FSD-roedgaard/fsd-research/eae163b3d3db884fabc7e0426cba7885360cd984/papers/candidate-list-discrimination/main.tex) supplies the compression step, remainder and trace balance used for general spectra. [C25](https://openquantumproblems.com/p/C25) and its [review comment](https://github.com/jpbruneton/open_quantum_problems/issues/177#issuecomment-7930291727) discuss the scope of the hierarchy result.
- [Kolli, Section 6](https://hexagonmath.org/pdf/2612.08558v1) studies another comparison in which the pair tests are optimal.

Research, proof writing and verification code were assisted by OpenAI Codex (GPT-6 family). No private session transcript is included.
