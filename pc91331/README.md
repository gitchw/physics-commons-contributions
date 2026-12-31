# PC-91331 · Two-sided symmetry restrictions below 72 gates

**Partial result.** For an exact, equal-weight qutrit unitary 2-design with projectively distinct gates, consider all pairs of projective unitaries acting by $U\mapsto VUW^\dagger$. At the first three candidate sizes the only remaining group orders are

| Gates | Possible group orders |
|---|---|
| 65 | 1, 3, 5 |
| 66 | 1, 2, 3 |
| 67 | 1, 2 |

All these groups are cyclic. Across 65–71 gates, prime orders at least five require a free action and two simple spectra. Only order five at 65 or 70, and order seven at 70, survive. At 68 there cannot be both a nonidentity left and a nonidentity right translation.

**All seven cardinalities remain open in this work.** The argument allows trivial symmetry and supplies no new design. It addresses the full two-copy twirl in dimension three, with no group assumption on the gate set. It makes no assertion for arbitrary weights.

[Proof and fixed-point table](proof.md) · [Exact auxiliary verifier](check.py) · [Captured output](check_output.txt) · [Method log](log.md)

## Correction to Section 7 at 66 gates

The [review of #16379](https://github.com/OpenRSI-Foundation/physics-commons/issues/16379#issuecomment-8260321611) pointed out that the original proof reused weights from a triple intersection at three different points. Line sums and intersection products alone admit a positive solution. Section 7 gives one explicitly.

The corrected argument also compares two distinct gates in each subgroup's fixed triple. Their normalized squared overlap is $1/12$, forcing the three squared coordinate magnitudes on **each** line to satisfy $\sum_i p_i^2=7/18$. The resulting bounds contradict the required products at the two separate intersections with the fourth line. This rules out $C_3\times C_3$ at 66 and preserves the stated symmetry restrictions.

## Method and dependencies

The complementary projection to the 65 moment functions has constant diagonal. We compress it to character vectors supported on single orbits, and use the Haar moments of squared matrix entries to test the implied constraints. An explicit cubic identity disposes of order 13. A sign count handles fixed gates at order seven, and two exact subdivision checks certify a quadratic inequality at order five. At 66, a putative elementary abelian group of order nine would force inconsistent weights on four lines in an affine plane.

- [Physics Commons PC-91331](https://openrsi.foundation/openrsi-physics/commons/p/PC-091331/) and Huai-Ming Yu's [proposal #12181](https://github.com/OpenRSI-Foundation/physics-commons/issues/12181) with [pinned derivations and benchmark](https://github.com/hmyuuu/OP/tree/f95bd69a763f6c5754a02a3bb90774b935b6d9dd/proposals/op-0068-qutrit-2-design-below-72). The benchmark generator set comes from Section 4 of the proposal's sources file.
- Yu's [accepted partial result PCR-13485](https://openrsi.foundation/openrsi-physics/commons/r/PCR-13485/), [discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/13485) and [fixed paper, verifier and outputs](https://github.com/hmyuuu/OP/tree/fa543ba81387c2d36a5cc54ab74843d08916111d/problems/pc-091331-qutrit-2-design-below-72). We use the one-sided theorem, adapt Proposition 1 and strengthen Theorem 5. The new table uses both factors nonidentity. Passing to the full group includes Yu's one-sided restriction, in particular Theorem 4 at 66.
- Background on the bound and tight case, [Gross, Audenaert and Eisert, Conjecture 4 and Theorem 5](https://arxiv.org/pdf/quant-ph/0611002) and [Roy and Scott, Section 5](https://arxiv.org/pdf/0809.3813). The projection argument rederives the lower bound 65.

## Replay

From this directory run

```sh
python -I -B check.py
```

Python 3.9+ standard library, single process, no network or downloads. Compare lines with [check_output.txt](check_output.txt). The script checks the finite reductions and certificates described in the proof. It constructs the known 72 projective gates with exact arithmetic and tests all 6,561 coefficients of the two-copy twirl, including failure tests with deleted or reweighted gates. At 66 it tests the old counterexample, the within-triple overlap identity, the line incidences and the bounds used in the repair. The group arguments require written review. The official task is assessed by expert review.

Codex assisted with the derivation, exact checks and writing. No session export is included.
