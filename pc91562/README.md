# PC-91562 · Cubic strong monogamy for parity states with arbitrary focus filters

**Partial result.** Let $T=4\det\rho_A$, $C_i=C(\rho_{Ai})$ and $R_i=R(\rho_{Ajk})$, where $i$ is omitted from the triple. For any pure four-qubit vector supported on one parity in local bases, also after any linear filter on the focus and renormalization, we prove

$$
T-\sum_i C_i^2\ge \frac{\sum_i R_i^3}{\sqrt T}\qquad (T>0).
$$

At $T=0$ all terms vanish. Since $T\le1$, this proves the proposed power $3/2$ of $R_i^2$ in that family. The [proof](proof.md) gives exact roofs by pairing quartic zeros, assigns each cube to two complementary pairings and classifies equality with a positive roof. It includes the focus-filtered states of ROA Eq. (13) and goes beyond their generating family.

**Where this adds coverage.** A full-rank example has all six terms positive, squared residual $-3/121$ and cubic residual $303/1331$. The signs persist under arbitrary normalized perturbations of Euclidean size at most $10^{-6}$. Qian's two sufficient conditions imply a nonnegative squared residual and cannot apply there. The unrestricted conjecture is still open.

## Reproduction

From this directory with Python 3.10 or newer, run

~~~sh
python -B check.py
~~~

Only the standard library is needed. Compare with [check_output.txt](check_output.txt). The program checks the phase example from the amplitudes over the Eisenstein integers, the ball estimates, the polynomial bookkeeping, the graph cases and negative controls. The analytic inequalities and the frame argument require mathematical review. Physics Commons specifies expert review and supplies no checking program.

An optional [numerical cross-check](stress.py) uses NumPy. With single-thread BLAS, run `python -B stress.py` to compare spin-flip computations, zero frames, supporting lower bounds and filter scaling on deterministic random inputs. See the [UTC work log](log.md) for the environment, scope and limitations.

## References

- [Official problem PC-91562](https://openrsi.foundation/openrsi-physics/commons/p/PC-091562/) and [Xiaotian Li's proposal #15717](https://github.com/OpenRSI-Foundation/physics-commons/issues/15717).
- Qian, [issue #15886](https://github.com/OpenRSI-Foundation/physics-commons/issues/15886), [fixed manuscript](https://github.com/QingyunQian/OpenProblemHunter/blob/98bbd3901d6c1e664adadc21c9d47e5dfb7bcaac/problems/quantum-information/PC-091562-product-kernel-strong-monogamy/submission/solution.md), [verification code](https://github.com/QingyunQian/OpenProblemHunter/blob/98bbd3901d6c1e664adadc21c9d47e5dfb7bcaac/problems/quantum-information/PC-091562-product-kernel-strong-monogamy/submission/verify.py). Sections 1–2 give the frame and discriminant argument and the kernel theorem. Section 4 gives the additional squared criterion.
- Wootters, [Entanglement of Formation of an Arbitrary State of Two Qubits](https://arxiv.org/pdf/quant-ph/9709029), Eqs. (7)–(10) and the optimal ensemble argument.
- CKW, Coffman, Kundu and Wootters, [Distributed Entanglement](https://arxiv.org/pdf/quant-ph/9907047), Eqs. (20)–(24).
- Regula et al. 2014, [Strong monogamy conjecture for multiqubit entanglement](https://arxiv.org/pdf/1405.3989), Eqs. (7)–(10) and Table I.
- ROA, Regula, Osterloh and Adesso, [Strong monogamy inequalities for four qubits](https://arxiv.org/pdf/1604.03419), Eqs. (6)–(15).
- Regula and Adesso, [Geometric approach to entanglement quantification with polynomial measures](https://bartoszregula.me/pdf/PhysRevA.94.022324.pdf), rank-two zero polytopes.
- Park, [Four-Qubit Monogamy and Four-Way Entanglement](https://arxiv.org/pdf/1801.07846), Eq. (1.12) and Sections III–V.
- Dong et al., [Maximum residual strong monogamy inequality for multiqubit entanglement](https://arxiv.org/pdf/2602.10668), Eqs. (9)–(12).
