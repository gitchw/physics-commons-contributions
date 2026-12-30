# PC-91368 · At least 21 rays in complex dimension five

For the [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091368/), the lower bound rises from 19 to **21**, using the ten-event results of Xu–Chen–Gühne and Bu–Wu–Xu. The known upper bound is 29. Any 21-ray Kochen–Specker set must have maximum orthogonality degree **nine**. At every degree-nine ray, an uncolorable subfamily of the inherited measurements must use all eleven remaining rays. Existence at 21 is open in this work.

The full graph includes pairs outside complete bases. We take a minimal family of indispensable bases while keeping every pair constraint. The proof classifies how these bases can intersect at maximum degree eight, handles 19 rays by hand, and reduces the remaining small-degree cases to matrices on at most ten bases. A separate span argument excludes higher degrees through order 20 and degree ten at order 21.

## Review and replay

1. Read [proof.md](proof.md) for the mathematical argument, coverage of the finite check, exact scope and references.
2. Run the following in this directory with Python 3.10 or later. The script uses only the standard library. No network, packages, data downloads or solver are needed.

```sh
python -B -I check.py
```

3. Compare stdout with [check_output.txt](check_output.txt). The script stops on any unresolved case. The counts include repeated isomorphism types. A separate control verifies both published 29-ray examples and all their one-ray deletions. The development record is in [log.md](log.md).

This is an author-supplied verifier for expert review. It derives the span tests from the faithful entries of Table A1 by solving for all ordered Gram entries. It relies on the prior ten-event lower bound and the **completeness** of the faithful classification. Those earlier searches are outside this replay.

## Relation to earlier work

- [Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13430) records the interval 19 to 29 and the degree-seven condition at 19. The proposal defines the pair and basis constraints used here.
- [Xu, Chen and Gühne](https://arxiv.org/pdf/2001.07656) give the state-specific reduction and ten-event minimum. [Bu, Wu and Xu](https://arxiv.org/pdf/2612.27917v1) classify the ten-event cases and exclude 18 in dimension five. Their Appendix D supplies the starting completion argument. We use a further two-ray context, prove a structural reduction at degree at most eight and exclude the remaining orders through 20.
- [Cabello, Estebaranz and García-Alcaine](https://arxiv.org/pdf/quant-ph/0504217) and [Pavičić and Waegell](https://arxiv.org/pdf/2305.08267) supply the benchmark coordinates. The [finite-pool registry, row A9](https://github.com/0thernes/kochen-specker-extremal-lab/blob/adba78c4b1e95ff1a5f473897c15aee2236932d8/results/RESULTS.md) reports 29 in the integer pool with entries from zero and plus or minus one. No finite-pool assumption is used here.
