# PC-91624 · Analyticity of the axial mass after saturation

**Claim for expert review.** The answer to [PC-91624](https://openrsi.foundation/openrsi-physics/commons/p/PC-091624/) is yes. In the free three-state model on $\mathbb Z^2$ with all pair couplings $J_{xy}=e^{-4r-2\sqrt r}$, $r=\|x-y\|_2$, the inverse correlation length in direction $e_1$ is real analytic throughout $(\beta_{\rm sat},\beta_c)$. The proof makes no claim for either endpoint or for arbitrary directions.

[Read the proof](proof.md) or see the [methods log](log.md). The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15883) gives a point strictly inside the interval.

## Proof guide

1. Section 2 treats the entire open component. It records long edges separately and bounds the weight of marked graphs with no separating cone vertex. The axial symmetry bound and the strict inequality $m<4$ give the exponential margin in (6).
2. Section 3 separates a box from its exterior by listing all components meeting both sides. The centered identity (11) gives a common zero-free disk for free induced graphs and exponential locality of site deletion costs.
3. Sections 4–5 combine the estimates. The positive eigenvalue crosses 1 at the convergence threshold of the axial Laplace transform. Each step advances at least one column, so the crossing is simple.

The main real-probability inputs are [Aoun, Ott and Velenik, Theorem 3.1, Corollary 3.2 and Lemma 5.2](https://d-nb.info/1282613685/34). The construction draws on [finite-range cluster decompositions](https://arxiv.org/pdf/math/0610100) and the [transfer-operator approach](https://homeweb.unifr.ch/GassmaLo/Pub/analyticity_correlation_length_FK_Potts.pdf). The proof identifies the long-range estimates separately. It uses no passage from analyticity of finite-range masses to analyticity of their limit.

## Reproduce the finite checks

Run from this folder with Python 3.10 or newer and the standard library.

```sh
python -B check.py
```

Compare with [the recorded output](check_output.txt). The script enumerates free FK configurations and independently sums Potts spins. It checks (2), (8), (9) and (13) with exact integer edge weights and with complex weights from the stated coupling. It also checks cuts against connected splittings, including negative controls for overcounting the component factor, ignoring closed cross edges and allowing bypass jumps.

These are small finite tests of the algebra and graph operations. The official page specifies expert review. There is no official checking program. The convergence estimates, infinite-volume statements and spectral argument require review of the written proof.
