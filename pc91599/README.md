# PC-91599 · The largest force coefficient is 3/2

**No admissible release reaches 5/2.** For each fixed viscosity and smooth, strictly positive initial spectrum in [PC-91599](https://openrsi.foundation/openrsi-physics/commons/p/PC-091599/), the normalized force correction tends to either $1/2$ or $3/2$.

Let $y=e^{\mu t}u(1,t)/g(1)$. The new bound, conditional only on $y$ being square integrable, is

$$
 \int_0^\infty (y')^2\,dt
 > \frac{67}{200}\,\mu^2\int_0^\infty y^2\,dt.
$$

A double zero of the slow amplitude would require the ratio to be below $1/3$. To prove the bound, pair the center with each mode in a product that cancels the common pressure. Its energy gives an upper bound on a weighted spectral mean. The displacement identity for the same pressure supplies a strictly larger lower bound if the derivative ratio is too small.

The [proof](proof.md) gives the new estimate in Sections 2–4, checks the simple-zero criterion in Section 5 and derives the force limit in Section 6. Sharpness follows from the existing exceptional-release construction. The proof does not specify numerical release data or a time by which the asymptote can be observed.

## Reproduce the arithmetic

Run from this directory with Python 3.9 or later, standard library only.

```sh
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The script checks polynomial identities, signs, exact rational bounds and seven negative controls. See the [methods log](log.md) for scope and verification details. The problem is judged by expert review. The script does not certify the analytical limits.

## Sources and credit

- [Physics Commons PC-91599](https://openrsi.foundation/openrsi-physics/commons/p/PC-091599/) and [proposal #15800](https://github.com/OpenRSI-Foundation/physics-commons/issues/15800) specify the constrained continuum problem.
- Xinglang Zhang and Zhiqing Cui, [fixed partial theorem](https://github.com/DelicateNorman/wrinkle-force-relaxation/blob/f67f0819b206e51445d470ae75cdf0c5847b9f56/proof.md). They derived the half-integer law, the double-cancellation test and existence of an order of at least one. The present estimate makes every cancellation simple.
- D. J. Netherwood et al., [Evolving wrinkles](https://arxiv.org/html/2510.26529v1), HTML equations (32)–(33), for the inertial model. A. Draux et al., [Universal wrinkling dynamics of a sheet on viscous liquid](https://arxiv.org/html/2601.11682v1), equations (13)–(14), for comparison with a Stokes-flow model.

OpenAI Codex (GPT-6.3 Astra, xhigh) assisted with research, derivation, checks and writing.
