# PC-91392 · Bounding the mean cover time at criticality

For the elephant walk with repeat probability $3/4$ on a ring of $L$ sites, the limiting prefactor satisfies

$$
0.705 < C = \lim_{L\to\infty} \frac{\sqrt{\log L}}{L^2}\mathbb E T_L < 0.709.
$$

This is a computer-assisted bound of width **0.004**. Shmalo already established existence and a Brownian representation. His supplementary draft gave $0.52<C<0.90$ and asked for width $0.01$. The result here concerns the same mean and normalization. There is no claim of priority for existence, of a closed form, or of a finite-size error estimate.

## What changed

| Work | Scope |
|---|---|
| Qin | Order of the critical mean and a different scale for typical cover times. |
| Mohamed | Constant for leaving a symmetric interval. Ring coverage tests the range of the path. |
| Shmalo | Limit for ring coverage and a representation by Brownian oscillation. The supplement also gives corrections, interval averaging and quantitative bounds. |
| This contribution | A bound on the integrated effect of a local error by the remaining lifetime of a reversed killed diffusion. Applying it to rational piecewise polynomials narrows the interval for $C$. |

The [proof](proof.md) verifies the reduction in Sections 1–2. Sections 3–5 give the new argument, including both scale tails and the jumps at all polynomial interfaces.

## Reproduce the certificate

Use Python with NumPy and SciPy. The recorded run used CPython 3.13.9, NumPy 2.3.5 and SciPy 1.16.3 with one numerical thread. Run from this folder in a terminal with the numerical libraries set to one thread.

```text
python -B -I test_verify.py
python -B -I verify.py
```

[generate.py](generate.py) uses floating point to propose one dyadic block at a time. [verify.py](verify.py) validates the rounded coefficients with arbitrary-precision integers and rational arithmetic. The program regenerates its input without a network connection, external data files, a random seed or an assumed PDE solver tolerance. Different solver builds can propose different coefficients. Only candidates meeting all exact tests certify the same interval. No external checker is supplied for this expert-reviewed problem.

[test_verify.py](test_verify.py) checks the polynomial identities against direct rational evaluations and exercises seven rejection cases. The [recorded output](check_output.txt) shows each strip and the aggregate, with nine decimal places displayed as scaled integer floors. The split between the proof and computation is important. The script checks the finite inequalities in Section 5. The Brownian reduction and error estimates in Sections 1–4 require mathematical review.

## Sources

- [Physics Commons PC-91392](https://openrsi.foundation/openrsi-physics/commons/p/PC-091392/) and [proposal #13431](https://github.com/OpenRSI-Foundation/physics-commons/issues/13431).
- [S. Qin, arXiv:2609.17264v1](https://arxiv.org/pdf/2609.17264v1), Theorem 1.1, Proposition 1.2(ii), Question 1.
- [H. Mohamed, arXiv:2612.09061v1](https://arxiv.org/pdf/2612.09061v1), Theorem 1.7 and Open Question 8.3.
- [Y. Shmalo, Zenodo 25389002](https://zenodo.org/records/25389002), Theorem 1.1 and Corollary 1.2 ([PDF](https://zenodo.org/api/records/25389002/files/elephant-walk-cover-exit-critical-window.pdf/content)).
- [Y. Shmalo, supplementary draft at c632466352e7729fc8ab29249c50ad6b814d10be](https://raw.githubusercontent.com/yspennstate/elephant-walk-cover-exit-critical-window/c632466352e7729fc8ab29249c50ad6b814d10be/supplement/correction.pdf), Theorem 1.1, Appendix J and p. 36, Question 1.

## Credit and methods

曹皓玮 | 广州工商学院 | | gitchw | solver

OpenAI Codex with GPT-6.3 Astra (xhigh) assisted with the research, proof, code and verification. See the [UTC log](log.md).
