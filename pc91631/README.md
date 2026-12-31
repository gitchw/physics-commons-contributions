# PC-91631 · A fixed collar for the triangular dimer gap

**Main result.** In a rectangular window, every pair of fillings with the same exterior that are not exact frozen templates can be joined by lozenge flips using at most 65,536 extra layers on each side. For aspect ratios up to three, the squared deviations among these fillings are bounded by a constant times the lozenge energy in the padded window. The estimate holds separately for each fixed exterior of the padded window. The window has shortest side at least 32 and longest side below one quarter of the shorter torus period, with that period at least $2^{23}$ and even total area.

**Impact on [PC-91631](https://openrsi.foundation/openrsi-physics/commons/p/PC-091631/).** Summing the estimate yields an area-order bound without the growing subpolynomial factor in earlier comparisons. A discrete localization then gives a uniform lower bound on every positive eigenvalue on tori of arbitrary aspect ratio. Each undirected lozenge flip is counted once. The [proof](proof.md) gives sufficient constants in terms of the mixing input. No sharper numerical value of the torus gap is claimed.

## Priority and method

[Denis Titov's #16104](https://github.com/OpenRSI-Foundation/physics-commons/issues/16104) already claims the full torus gap. The [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/649854423fc94fc7eefcefc51fa896d1958f079f/pc-91631/proof.md) compares active averages and closes a recurrence for sums over translates. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15881) cites Yuanda Xu, [arXiv:2612.02204v4](https://arxiv.org/abs/2612.02204v4).

Here a fixed repair budget propagates a common frozen template across the whole rectangle whenever a repair fails. A spare butterfly allows a reference path to avoid template vertices. Each step of that path is then realized by four-edge flips inside the collar. We apply a two-block estimate to Xu's template projections and average the positions of the padded overlaps. This yields the individual-window inequality without a branching flow or a terminal volume estimate.

## Reproduction

Read [proof.md](proof.md) for the analytic argument and [log.md](log.md) for dated checks. Expert review applies. The [supplementary script](check.py) uses Python 3.10 or later and only the standard library.

```sh
python -B check.py
```

Compare with [check_output.txt](check_output.txt). Tests enumerate the periodic templates, compute exact projection errors in small fibers, and check spare butterflies, marked translations and the collar geometry. Negative controls cover an ambiguous local pattern, a forced small filling, failure of a small-window split and insufficient padding for the stated containment test. These checks do not certify the asymptotic theorem.

OpenAI Codex assisted with research, proof development, checking and writing.
