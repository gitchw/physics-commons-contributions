# Work log

All times are UTC. These entries summarize sources, mathematical checks and reproducible tests. The derivation is in [proof.md](proof.md).

## 2026-12-29

- **23:15:50** Started the PC-13455 check. Compared the founding card selected by numerical field no = 13455 to the official snapshot at 21b081842e942896f5f3a68501123a91d2b6aa58. The problem uses a set of total lengths including iterates and perimeter multiples. Curvature may vanish.
- **23:20:05** Checked the solutions mapping and searched all issue states under the padded and unpadded labels. A numerical search alone returned unrelated references. The [online card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013455/) specifies expert review.
- **23:25:16** Checked the pinned materials and comments of [#11207](https://github.com/OpenRSI-Foundation/physics-commons/issues/11207). Its ellipse-target reduction explicitly mentions maxima, their doubles and two-turn probes. Expanded the comparison to arbitrary positive-curvature tables. The fixed-period spectrum cannot be assumed finite for a smooth boundary. Checked the scalar critical-value covering argument in [Burguet](https://www.numdam.org/item/10.1016/j.crma.2011.01.019.pdf). Measure zero alone would not bound the number of separated values.
- **23:29:02** Compared the definitions and theorem scopes in [De Simoi–Kaloshin–Wei](https://arxiv.org/pdf/1606.00230v3), [Buhovsky–Kaloshin](https://arxiv.org/pdf/1801.00952v1), [Koval](https://arxiv.org/pdf/2111.12171v2), [Fierobe–Kaloshin–Sorrentino](https://arxiv.org/pdf/2511.20062v1) and [Fierobe](https://arxiv.org/pdf/2603.09439v1). Local ellipse recognition, deformations, and the values of a marked function do not by themselves settle this unmarked pairwise question. Checked [Ghomi's inradius estimate](https://ghomi.math.gatech.edu/Papers/billiards.pdf).
- **23:30:36** Derived (6)–(8) by splitting, deletion and replacing a block on a positive-curvature arc. A separate first-order error on each lap would be too large. Opposite changes of block size cancel the first-order term. Telescoping selects a linear number of usable indices without presupposing a sign at every index.
- **23:31:33** Checked the two-turn cuts at shifts $n$ and $n+1$. A vertex pinned by an inequality need not satisfy reflection. The two angle cases in (9) handle this. The gain exponent $15/4$ beats the trial cost exponent $4$. The second case in (10) needs only that the shortest neighboring arc tends to zero.
- **23:32:29** Derived (12) directly from stationarity and checked its use for nonreduced windings. Compared the $N^{-5}$ within-band bound, the $N^{-4}$ pair gap and the $N^{-3}$ between-band spacing. The remaining possible source of pairs is bounded-period critical values.
- **23:51:39** Assembled the proof including the support-kernel comparison. Checked passage to the zero-curvature endpoint by uniform convergence of parametrized curves. Directly dividing by curvature there would leave a gap.
- **23:53:21** Rechecked the [pinned tree](https://github.com/bochencs/pc10300-unmarked-length-spectrum-ellipse-determination/tree/265a62313edd0801969c8b278b55733c0d7e4786), its unified TeX source and its audit. The flat-point reduction is stated without the linked module. Gave the earlier statement and probe choice explicit credit. Checked the analytic refinement using [Colding–Minicozzi (0.2)](https://arxiv.org/pdf/1402.5087v3#page=2).
- **23:54:49** Ran the command below with Python 3.13.9. The rational tests exercise both coincident cuts and strict diagonal gains. An incorrect link count, a loss under swapping or a wrong comparison polygon would fail the test. The one-vertex transfer control found 328, 116 and 18 paths respectively where shift $n+1$ has only positive differences. This rules out relying on that transfer to force a cut. A repeated traversal appears as one total length, regardless of how many representations it has.
- **23:56:43** Rechecked recent issues from the official snapshot onward and compared the uniform bound in [Binyamini–Novikov, Theorem 1](https://arxiv.org/pdf/2009.02082v1) with the use of the algebraic lemma. The bound must be independent of the Taylor polynomial coefficients.
- **23:56:58** Checked the Fourier multiplier form of (13) and strengthened the written discussion of endpoint convergence, cyclic ordering and the exclusion of a doubled traversal in the imbalanced sector.

## Replay

~~~text
python -B -I check.py
~~~

[Recorded standard output](check_output.txt) includes the branch counts, the displacement powers and the 273 multiplier checks. The test rejects weights exchanged between the identity and convolution. It also verifies that a displacement exponent of $1/2$ would lose strict gain and that $1/4$ would lose the uniform relative-error estimate. The continuum proof and its hypotheses require mathematical review.

The work used OpenAI GPT-6.3 Astra (xhigh) in Codex, PowerShell, Python's standard library, web search, GitHub CLI for read-only retrieval, pdftotext and Git. The tests use no external data.
