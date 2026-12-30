# PC-10091 partial solution

## Result

For every smooth embedded sphere of revolution in \(\mathbb R^3\) with its intrinsic metric and with no Morse-index-zero closed geodesic,
\[
W_d/\sqrt{\operatorname{Area}}\leq \sqrt{\pi}/2.
\]
Equality holds only for the round sphere up to scale.

The [proof](submission/proof.md) uses the short orbit selected in §5 of the ABHS proof. Its simplicity follows from the first-return and winding formulas, with the equator and meridian handled separately. In the non-Zoll case this permits the two-sided construction in Montezuma–Ribeiro's Lemma 2.6. In the Zoll case the common prime length and AMM Theorem E give the bound and rigidity.

## Relation to PC-10091

This is a partial result for the rotationally symmetric embedded-surface subclass. It leaves open whether the same constant holds for arbitrary smooth two-spheres without stable closed geodesics.

The proof uses the stability convention in the cited distance-width paper, where stable means Morse index zero. PC-10091 has no official checker.

## Reproduction

No numerical computation is used. Read the proof directly with PowerShell.

    Get-Content -Raw submission/proof.md

The source links and the work log are included in this directory. `check_output.txt` records that no checker applies.

## Sources

- [Abbondandolo, Bramham, Hryniewicz and Salomão, *Sharp systolic inequalities for Riemannian and Finsler spheres of revolution*](https://arxiv.org/abs/1808.06995v1), Theorem 1, §§1–5.
- [Montezuma and Ribeiro, stability convention](https://arxiv.org/pdf/2503.12477v2#page=5).
- Montezuma and Ribeiro, [Lemma 2.6](https://arxiv.org/pdf/2611.05315v1#page=6) and [equation (3.1), p. 13](https://arxiv.org/pdf/2611.05315v1#page=13).
- [Ambrozio, Miranda and Montezuma, Theorem E](https://arxiv.org/pdf/2607.12979v2#page=6).

## Attribution

Thanks to [u9lyfish](https://github.com/OpenRSI-Foundation/physics-commons/issues/14126#issuecomment-8199685383) for the citation corrections and the question about simplicity. The reviewer's broader result is separate. This proof keeps the hypotheses of the [original contribution](https://github.com/gitchw/physics-commons-contributions/blob/2d3fb4010f8a36792afbb0d70b7777a20022971d/pc10091/submission/proof.md) and does not use the three-arc estimate for PC-10092.
