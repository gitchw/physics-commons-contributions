# PC-12957 · Bounded nonuniqueness for unforced inviscid generalized SQG on the plane

**Partial result for [Physics Commons PC-12957](https://openrsi.foundation/openrsi-physics/commons/p/PC-012957/).** For each $0<\alpha<1$ we construct one continuous, compactly supported, nonnegative radial datum on $\mathbb R^2$ with a stationary solution and uncountably many moving solutions. Every pair differs on every initial interval. All solutions have uniformly bounded $L^1$, $L^\infty$ and $\dot H^{(\alpha-2)/2}$ norms and conserve the Hamiltonian. The proof gives $\|\theta(t)-\theta_0\|_\infty\le\exp(-\exp(\kappa/t))$ for some $\kappa>0$ and all sufficiently small positive times.

| Question | What the construction gives |
|---|---|
| Which parameters? | $s=0$ and every $1\le p\le\infty$ simultaneously for each fixed $0<\alpha<1$. For finite $p$ we obtain the Bochner bound. At $p=\infty$ we use the spacetime essential bound with weak-star measurable spatial slices. |
| Which equation? | Unforced and inviscid, with the sign in the question. The flux is locally integrable and the common initial trace is strong in all these norms. |
| How regular is the datum? | It lies in every $W^{s,p}$ strictly below $\alpha+2/p$. This estimate also applies to the stationary member. |
| What remains open here? | The moving solutions have no asserted positive-order Sobolev bound. Strong Bochner measurability into $L^\infty$ remains unproved. We make no new claim at $\alpha=1$ and exclude $\alpha=0$ as in the problem. |

## Reading the proof

The [proof](proof.md) uses a sequence of concentric radial profiles at decreasing radii. Perturbing only the smallest retained profile excites a fourth angular harmonic. A nearly resonant time integral transmits this perturbation to the next larger radius. The cutoff disappears in the initial data while a nonzero fourth-mode test survives at each fixed scale.

- **Sections 2–4** give the spectral inequalities for the whole interval of exponents and pass from two thin layers to a smooth unstable profile. In particular the finite diagonal kernel leads to two additional real spectral subspaces.
- **Sections 5–8** keep the transported inner scalars in a disk of controlled radius by local integrability of the velocity kernel. The leading signal has size proportional to the radius ratio to the power $6+\alpha$. The comparison of errors with that signal at unequal spacings is the main nonlinear step.
- **Section 9** takes the weak limit, verifies the Hamiltonian space including its low frequencies, proves the initial trace estimate and separates the solutions at times decreasing to zero.

## Checking the arithmetic

Run from this directory with Python 3.13 or another recent Python 3. Only the standard library is used.

```sh
python -B verify.py
python -B crosscheck.py
```

[verify.py](verify.py) uses directed integer bounds for the series on 32 entire parameter intervals and exercises three rejection cases. [crosscheck.py](crosscheck.py) uses a separate gamma-product identity on 48 intervals. See [recorded output](check_output.txt) and the [method log](log.md). Both programs test the inequalities in (2). Physics Commons specifies expert review. The scripts cannot certify the nonlinear induction or the PDE limit.

## Prior work and scope

- [PC-3527](https://openrsi.foundation/openrsi-physics/commons/p/PC-003527/) and [#14759](https://github.com/OpenRSI-Foundation/physics-commons/issues/14759), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/b42a452aad48b2408702892714275ab665119734/pc3527/proof.md). This pending submission already claims bounded solutions on the plane for classical SQG. Its uniform integrability and Hamiltonian bounds cover order zero there. We use the variable gaps and separation at each scale.
- [Bo Chen, #3028](https://github.com/OpenRSI-Foundation/physics-commons/issues/3028), [fixed proof](https://github.com/bochencs/pc12959-sqg-bounded-weak-nonuniqueness/blob/c2e061e9ce2ad724f82cf098733964d404e8fecf/PROOF.md), [review record](https://openrsi.foundation/openrsi-physics/data/records/r/PCR-3028.json). This is the classical torus precedent for the two transitions, fourth mode and moment transfer. Its public record leaves the nonlinear estimates unchecked. Here the plane proof uses the actual regularized labels and a support estimate unavailable by this argument at $\alpha=1$.
- [Castro, Faraco, Mengual and Solera](https://arxiv.org/abs/2502.10274), [published version, Conjecture (1.4) and Theorem 1.1](https://doi.org/10.1007/s00205-026-02252-x). Their nonuniqueness result throughout the supercritical Sobolev range uses forcing. [Hou, Qin, Song and Zhang](https://arxiv.org/abs/2610.40552) give a related vortex construction for Euler.
- [Bruè, Jin and Nguyen](https://arxiv.org/abs/2608.16641) and [Dai](https://arxiv.org/abs/2612.34843) give classical periodic constructions. [Constantin, Ignatova and Nguyen](https://arxiv.org/abs/2607.24500) give conservative existence including on the plane. These results have different domains, exponents or conclusions.

OpenAI Codex assisted with the analysis, writing and verification. This is a proposed proof for expert review.
