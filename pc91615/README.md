# PC-91615 · Five spin measurements

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091615/) · [Proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15869) · [Proof](proof.md) · [Method log](log.md) · [Verifier](verify.py) · [Recorded output](check_output.txt)

The universal visibility is $\gamma_5=0.54216597086942458092\ldots$. **Amos J. Maley already determined this value and the minimizing orbit** in [Theorem 1.1](https://doi.org/10.5281/zenodo.25576216). Section 4 of the proof gives the exact algebraic expression. The earlier [Nechita–Laurent preprint](https://arxiv.org/abs/2612.36545) supplied the equivalent vector problem and numerical candidate.

## What changes near the worst tuple?

At the minimizing tuple a parent needs exactly **12** nonzero effects. Arbitrarily small changes to two axes can force **13** physical outcomes even at the same common visibility, with arbitrary classical randomization allowed. Thirteen suffice for every five-tuple in that model. We prove a strict finite obstruction slightly below the universal visibility as well.

| Quantity maximized over the five axes | Common visibility $\gamma_5$ | Each tuple's own threshold |
|---|---:|---:|
| Minimum physical parent size with randomized responses | 13 | 13 |
| Minimum number of nonzero sign-labeled effects in the problem | 13 to 15 | 15 |

Both minima are 12 at the minimizing tuple. The range in the table is a bound. A single physical effect can be split into multiple sign-labeled effects by classical post-processing.

The proof also determines the local variation of the visibility for **all five axes**. At each point of the minimizing orbit the seven curvatures after removing common rotations are positive and enclosed to width $10^{-6}$. In the original vector maximization with unrestricted column lengths, the sharp asymptotic lower coefficient of the objective loss per squared Frobenius distance to the maximizing orbit lies in $(0.241555,0.2415555)$. These are local sharp constants. See Theorems C and D for the metrics and limits.

## Verification

From this directory, with Python 3.10 or later, run

```sh
python -B -I verify.py
```

No external packages, input files or network access are needed. The verifier enumerates the relevant sign dependencies and uses outward-rounded integer interval arithmetic for the finite inequalities and spectral tests. It runs three negative controls. The analytical reductions and identities are in [proof.md](proof.md). The problem is evaluated by expert review. There is no official checker.

This contribution uses the existing global classification as an input. No claim of priority is made for the threshold, its polynomial, the minimizing lines or the symmetric parent from Maley’s Section 5.5.
