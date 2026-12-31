# PC-8766 · Flat faces and consecutive high edges

[Physics Commons PC-8766](https://openrsi.foundation/openrsi-physics/commons/p/PC-008766/) asks which iid passage laws give straight sides on the square lattice.

The [proof](proof.md) gives two results with different dependencies.

1. **A path criterion.** Fix a threshold strictly above the minimum with positive upper tail, and fix a run length. On compact sets of directions off diamond contact, every simple path of displacement length $n$ costing at most the time constant plus $\varepsilon n$ has linearly many disjoint runs of that length above or at the threshold, except with probability at most $C e^{-cn}$. Constants may depend on the threshold, length, law and direction set. This includes the critical and supercritical laws off contact. In a contact direction the number of high edges is sublinear for asymptotically optimal paths. The result holds for finite edge times without an upper-tail moment. Read §§2–3 and §6.1 for this result alone.
2. **Proposed classification using Armstrong and Bou-Rabee's intermediate estimates.** The one-edge instance suffices for their two-row price comparison on the bounded range where a saving is needed. The original crossing rules then give strict convexity below the oriented threshold for a positive minimum, including bottom mass from one half up to that threshold with heavy tails. The only proposed facets are the known oriented segments above the threshold. The proof for the usual almost sure shape uses the original law throughout §§4–5. Section 6.3 treats the deterministic ball when even the minimum of four independent weights has infinite mean.

The central new step uses a finite minimum with a toll per run. A cheap interior surrounded by a shell of high edges lowers the objective while forcing every new minimizer to traverse a run. Spatially separated boxes and a choice of radius control the cost when the old path returns to the same box. This yields an expected toll of linear size at a fixed large cap, followed by a one-sided product bound.

## Prior work and review

[PC-8768 issue 10442](https://github.com/OpenRSI-Foundation/physics-commons/issues/10442) already proposes exclusion at and above the oriented threshold. Its last maintainer comment records conditional acceptance. The component bypass, endpoint argument, shortcut observation and finite-cap iteration are credited in the proof. The new argument also treats the remaining subcritical heavy-tailed regime. It obtains runs on competing paths before using the [AB manuscript](https://github.com/nitromannitol/FPP-Geodesics/blob/9e730be7ed4d18f8fbc5b5d78447c65f77e258cd/papers/simplified/Combined/paper.tex#L1961-L3499). Its single-edge antecedents include [Auffinger and Damron, §4](https://arxiv.org/pdf/1105.4172) and the [fluctuations manuscript](https://raw.githubusercontent.com/scottnarmstrong/FPP-fluctuations/main/research/archive/20261213T145302Z/planar.tex). [Jacquet, Theorem 1.5](https://arxiv.org/pdf/2310.04091) treats general patterns for exact geodesics under usefulness.

The classification depends on the cited mathematical estimates in the AB draft. Its use of those estimates outside the original statement merits independent expert review. No upstream Lean build or formal proof of this extension is claimed. No curvature modulus is inferred.

## Reproduction

Read the [method log](log.md) and check the proof against its pinned line references. For optional deterministic tests, use Python 3 from this directory.

```text
python -B check.py
```

Compare stdout with [check_output.txt](check_output.txt). The [script](check.py) checks finite examples of the product calculation, shell geometry, path replacement and price test. It uses the standard library. Physics Commons specifies expert review for this problem. The tests give no certification of the infinite-volume argument.
