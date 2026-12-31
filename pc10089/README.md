# PC-10089 · Which infrared limits select the same sine–Gordon vacuum?

**Partial result for [Physics Commons PC-10089](https://openrsi.foundation/openrsi-physics/commons/p/PC-010089/).** For the Bauerschmidt–Webb plane heat cutoff with activity λ = 2z > 0 on a disk of radius L and β² = 4π, the volume-first law followed by mass removal equals the vanishing-average lift of the mass-first gradient law. This answers the identification question immediately after BW (1.46).

Remove the UV cutoff first. For m tending to zero and L tending to infinity, the proof gives the following distinctions.

| Object at β² = 4π | Condition | Conclusion |
| --- | --- | --- |
| Zero-integral smears, equivalently the joint gradient law | Every joint infrared path | Same limit and all smeared moments |
| Full field | liminf mL > 0 | Necessary and sufficient for tightness |
| Full field | mL → ∞ | Necessary and sufficient for convergence to the selected BW vacuum, with convergence of all smeared moments |
| Full field | mL → c in (0,∞) | Tight, cannot converge to that vacuum. The residual constant law is left open. |

A half-period translation gives the negative-activity statement when the reference center is translated along with the selected vacuum. For the raw centered heat model at **either sign and 0 < β² < 8π**, (13) gives interval escape for a nonneutral smear when mL → 0. This includes β² = 6π. At that point the existing quotient construction belongs to Qian [Q]. We do not construct a volume-first full field away from 4π or identify different UV regularizations.

## Proof map

Sections 2–5 of [proof.md](proof.md) compare logarithms of expectations of many separated cosine probes. An estimate on the effective potential cancels the opposite-charge singularity in the comparison of masses. A uniform angle and Gaussian penalties on sparse grid differences remove the constant-mode cost per unit area. Connected free Dirac cycles control the product of probes with a bound linear in their number. Section 6 recovers the full field and supplies correlation formulas. Sections 7–8 use capacity, interior Dirac resolvent estimates and dyadic averages to distinguish the joint paths.

## Reproduction and limits of verification

From this directory run

```sh
python -B -I -W error -X utf8 verify.py
```

Compare stdout with [check_output.txt](check_output.txt). Python 3.13.9 was used, with the standard library only. The finite checks cover Fourier sums, a determinant bound, cycle signs and counting, a covariance expansion, endpoint powers, neutral tests, the small-shift alternative and dyadic estimates. Lines marked NEG exercise failed alternatives. The Gaussian Fourier examples use a truncated exponential series. The angle-envelope example tests only the deterministic inequality. The [methods record](log.md) gives the audit trail. The official problem requires expert review. The script cannot establish the continuum claims.

## Sources and precise dependence

- **[BW]** R. Bauerschmidt and C. Webb, [The Coleman correspondence at the free fermion point](https://arxiv.org/pdf/2010.07096), arXiv:2010.07096v3 (20 August 2025), JEMS 26 (2024), 3137–3241. We use the corrected current signs. Sections 1–4 and 6 supply the two limiting constructions, covariance and gradient cumulants, monotonicity, finite-scale kernel estimates and the disk resolvent. The proof gives the additional comparison between the constructions and a joint-path criterion.
- **[BMW]** R. Bauerschmidt, S. Mason and C. Webb, [Twisted Dirac operators and fractional correlations of the massless sine-Gordon model at the free fermion point](https://arxiv.org/pdf/2508.14806), Theorem 1.12 and §2. This establishes mixing and uniqueness under its hypotheses for the lift specified by the mass-first neutral limit. The missing comparison here is that the reverse order has that same neutral marginal.
- **[Q]** Y. Qian, [Physics Commons issue 4233 for PC-11363](https://github.com/OpenRSI-Foundation/physics-commons/issues/4233), [pinned solution](https://raw.githubusercontent.com/H-Freax/physics-commons-submissions/a3c11128440735366c32a40c3dab211ce12f81a0/PC-11363/submission/solution.md), Theorems 2, 3 and 6. The accepted, AI-checked result treats the quotient including 6π. Section 7 adapts the capacity argument for sign conversion to a full-period translation and a bound on intervals uniform in the growing radius.
- M. Li, [Debye screening in the plane](https://raw.githubusercontent.com/mengkunli-byte/debye-screening/1a03698b129f2a28072665dc4b432a73b439ea8f/Debye.pdf), Theorem 1.2 and Proposition B.1, treats β² < 4π. [A mass gap for the planar sine-Gordon field for 0 < β² < 8π](https://zenodo.org/records/25533303), Theorem 1 and scope on pp. 2–3, selects zero exterior data. Neither preprint is assumed in the proof.
- The other sources listed on the problem page give related finite-volume constructions. See B. Bonnefont, H. Rajamäki and V. Vargas [Remark 2.2 and Theorem 2.3](https://arxiv.org/pdf/2610.32927), S. Vihko [logarithmic model](https://arxiv.org/pdf/2606.06657) and S.-J. Meyer [FBSDE construction](https://arxiv.org/pdf/2607.20632). These are context for the UV and infrared distinction. No priority claim is made for finite-volume existence.

The work was developed with AI assistance in Codex. The mathematical argument is offered for review.
