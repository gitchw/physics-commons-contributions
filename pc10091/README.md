# PC-10091 partial solution

## Result

For every smooth embedded sphere of revolution in \(\mathbb R^3\) with its intrinsic metric and with no Morse-index-zero closed geodesic,
\[
W_d/\sqrt{\operatorname{Area}}\leq \sqrt{\pi}/2.
\]
Equality holds only for the round sphere up to scale.

The statement is proved in [submission/proof.md](submission/proof.md). It combines the sharp systolic inequality for spheres of revolution of Abbondandolo--Bramham--Hryniewicz--Salomão with Montezuma--Ribeiro's sweepout bound \(W_d\leq L(\beta)/2\), then uses the Zoll rigidity theorem of Ambrozio--Miranda--Montezuma.

## Relation to PC-10091

This is a partial result for the rotationally symmetric embedded-surface subclass. It leaves open whether the same constant holds for arbitrary smooth two-spheres without stable closed geodesics.

The proof uses the stability convention in the cited distance-width paper, where stable means Morse index zero. The exact source papers are preprints, and PC-10091 has no official checker.

## Reproduction

No numerical computation is used. Read the proof directly with PowerShell.

    Get-Content -Raw submission/proof.md

The source links and the work log are included in this directory. `check_output.txt` records that no checker applies.

## Sources

- Montezuma--Ribeiro, arXiv:2611.05315, https://arxiv.org/abs/2611.05315
- Abbondandolo--Bramham--Hryniewicz--Salomão, arXiv:1808.06995, https://arxiv.org/abs/1808.06995
- Montezuma--Ribeiro, arXiv:2503.12477, https://arxiv.org/abs/2503.12477
- Ambrozio--Miranda--Montezuma, arXiv:2607.12979, https://arxiv.org/abs/2607.12979

## Attribution

The result is an independent combination of the cited statements. It does not reuse the separate three-arc estimate submitted for adjacent PC-10092.
