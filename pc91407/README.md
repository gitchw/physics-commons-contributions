# PC-91407 | How fast must a small Stokes wave grow?

For every fixed wavenumber $\kappa>0$ in unit depth and gravity, a sufficiently small primary Stokes wave with first cosine amplitude $a$ has a planar mode with **nonzero Floquet exponent** and

$$
\operatorname{Re}\lambda\ \ge\ 0.04849\,\kappa^2 a^2 .
$$

The [proof](proof.md) gives the leading spectral supremum over all planar bands. After division by $\kappa^2a^2$ and passage to the small-amplitude limit at each fixed $\kappa$, its minimum lies in $(0.04849597716042,0.04849597716045)$. It is attained at a unique wavenumber in $(1.43080616746633,1.43080616746634)$. There the long-wave pair and the order-two collision give equal leading growth. The smallness threshold depends on the wavenumber.

## What to check

1. Sections 2–3 convert units and compute the two attainable coefficients. Section 4 eliminates the intermediate frequency. Section 5 proves the lower bound using a shallow-water polynomial estimate, a finite interval certificate and a large-depth inequality.
2. Section 6 is needed for optimality. It combines a uniform Fourier reduction in a growing frequency range with the high-frequency theorem of Rodrigues, Sun and Yang. Estimates at individual fixed collisions alone do not justify taking the spectral supremum.
3. From this directory run `python -B -I verify.py` with Python 3.9 or newer. Only the standard library is required. Compare the output with [check_output.txt](check_output.txt). The [verifier](verify.py) checks scalar identities and inequalities and exercises seven negative controls. The spectral arguments require expert review. The [work log](log.md) records the public methods and checks.

## Background and attribution

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091407/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13671)

The local results of [BMV](https://arxiv.org/abs/2204.00809v2) and [BCMV](https://arxiv.org/abs/2405.05854v3), combined with previously reported nonvanishing certificates by [Anonymous](https://zenodo.org/records/25593144) or [Yang](https://zenodo.org/records/25716913), already give pointwise coverage. [Deconinck and Oliveras](https://depts.washington.edu/bdecon/papers/pdfs/gravity_wave_instability.pdf) observed the change of dominance numerically. Our additional result is the sharp normalized asymptotic bound. We use [RSY](https://arxiv.org/abs/2612.24996v1) for the far spectral tail. See §1 of the proof for the detailed comparisons, including [Yang's revised companion files](https://zenodo.org/records/25718250).

This is AI-assisted work using OpenAI Codex. No third-party code or certificate is included.
