# PC-91521 · Exponential collision bounds under local graph conditions

**Partial result.** Count every impact in a finite history of identical unit disks under the rules of [PC-91521](https://openrsi.foundation/openrsi-physics/commons/p/PC-091521/). At each impact time take all pairs that collide somewhere in the history and are within center distance $1.01$ at that time. Let $k$ be the maximum over these times of the fewest edge deletions needed to make the resulting graph outerplanar or of maximum degree at most three. Either choice is allowed at each time.

$$
\log_2(1+N)\le 738n+(784+224\log_2 n)k .
$$

Thus $k=O(n/\log n)$ gives a uniform exponential bound for each fixed constant in this condition. In particular every history with at most three distinct partners per disk qualifies. For outerplanar graphs throughout, the sharper bound is $\log_2(1+N)\le322n$. No cutoff on weak or repeated impacts is used.

[The proof](proof.md) controls missing pairs in nested blocks by ratios of Gram determinants. For outerplanar graphs a path construction supplies a large minor. For degree three an extra term controls signed cancellation and a spatial partition bounds the number of small singular values. A packing argument extends the bounds to any finite interval. Section 6 explains why the hypotheses retain exponential examples and gives a family outside the small-$k$ regime. The unrestricted question remains open.

## Verification

Physics Commons specifies expert review. The [method log](log.md) records the source checks and finite tests. From this directory run the following with Python 3.13 or a compatible interpreter.

```text
python -B verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The [script](verify.py) needs only the Python standard library. It checks exact examples, constants, and negative cases including a singular wheel and a mixed-sign cancellation. It cannot certify the theorem or replace review of the argument.

## Sources opened

- [Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091521/) and [proposal #15285](https://github.com/OpenRSI-Foundation/physics-commons/issues/15285) for the counting convention and baseline.
- [A. Shelley, The number of hard ball collisions in fixed and growing dimension, v1](https://hexagonmath.org/pdf/2612.01653v1), especially §2 and Lemma 13. The proof adapts the short-time reduction and path comparison. The general bound in Theorem 1 is cited as reported in the preprint.
- [H. Qiu, arXiv:2610.14282v2](https://arxiv.org/pdf/2610.14282v2), Lemma 3 and §4, and [D. Burago and S. Ivanov, arXiv:1809.02800](https://arxiv.org/pdf/1809.02800), Lemma 2.2, for the lower-bound comparison and moving realizations.
- [K. Burdzy, arXiv:2107.10362v2](https://arxiv.org/pdf/2107.10362v2), Theorem 1.1 and §3, and [D. Serre, arXiv:2002.09157v1](https://arxiv.org/pdf/2002.09157v1), Theorem 1.1, for general bounds and the distinction between impulse and count.
- [D. Duncan, Hard-ball collisions beyond a single packing](https://zenodo.org/records/24597215), Theorem 4, for comparison with extra collisions outside a cone segment.
- [H. Bosch and A. Shelley, Theorem B](https://hexagonmath.org/pdf/2610.00601v1), [J. S. Athreya, K. Burdzy and M. Duarte, Corollary 6.4](https://arxiv.org/pdf/1807.08320) and [K. Burdzy and M. Duarte, arXiv:2203.09013](https://arxiv.org/abs/2203.09013) concern related point-particle or pinned models. They are background only.
