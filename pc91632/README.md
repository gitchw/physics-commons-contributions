# PC-91632 · From Hill's vortex to thin Euler rings

**Proposed answer — yes.** At translation speed 2 and relative vorticity 15, every positive-flux centered solution has a single contractible meridional section compactly contained in the open half-plane. The centered solution space is locally path connected in flux and energy. Together with the known continuum and endpoint results, this gives a continuous path from Hill's vortex to the unique ring at any sufficiently large prescribed flux.

The path may turn in flux. Intermediate uniqueness and the existence of a continuous selection parametrized by flux remain open.

## How to check the claim

Read [the proof](proof.md). Sections 2–4 address the intermediate-flux obstruction. A missing equatorial radius separates spherical belts as well as cylindrical slices. Dilation on the two parts forces a lower bound for the mean excess on the outer part. A weighted Dirichlet estimate gives a strictly smaller upper bound. Section 5 proves boundary regularity. Section 6 reduces a local boundary equation to a finite-dimensional analytic zero set and verifies strict axial monotonicity. Section 7 centers the known continuum and obtains a path in the ambient solution space.

The problem is graded by expert review. For a supplemental exact arithmetic check, run from this directory with standard Python 3.

```sh
python -B check.py
```

Compare with [the recorded output](check_output.txt). The [script](check.py) tests sample differential identities, checks the rational constants and runs seven negative tests. The PDE arguments and the topology require review of the written proof. See [the methods log](log.md) for the scope of the checks.

## Sources

- [Physics Commons PC-91632](https://openrsi.foundation/openrsi-physics/commons/p/PC-091632/) and [proposal #15754](https://github.com/OpenRSI-Foundation/physics-commons/issues/15754), including the revision identifying the intermediate-flux gap.
- [G. Qin and W. Zhan, *Global continuation of Norbury vortex rings*](https://arxiv.org/html/2611.39903v1), especially Theorems 1.1–1.2, Lemma 2.6, Corollaries 2.7–2.8 and (2.20). The proof uses their account of the Amick–Turner continuum.
- [S. Łojasiewicz, *Triangulation of semi-analytic sets*](https://www.numdam.org/article/ASNSP_1964_3_18_4_449_0.pdf), §3, Theorem 2.
- [R.-O. Radu and N. Stevenson, *Smooth and swirling steady vortex rings near the Hill–Norbury family*](https://arxiv.org/html/2609.22513v1), §1.3, for the historical interpolation question.
