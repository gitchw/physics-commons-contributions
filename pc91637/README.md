# PC-91637 · Exact correlated return preserves the Schmidt group obstruction

**Answer: no.** For local operations and shared randomness without communication, a finite catalyst returned with its entire bipartite marginal fixed cannot bypass the group condition. The catalyst can be mixed, remain correlated with the target and grow in dimension as the required error decreases.

For a probability vector x, let m_x(t) be the sum of x_i exp(it ln x_i) over its positive entries. For each real t with |m_p(t)| = 1 the target trace distance from ψ_q is at least

```text
(1 − |m_q(t)|)² / [4(1+t²)].
```

If G(q) is not contained in G(p), a separating t makes the bound positive. For the Bell pair and q = (2/3,1/3) it gives about 0.00515781 at π/ln 2.

## What is new

[The proof](proof.md) shows how to transfer a pure-input phase bound to exact correlated return. Repeated use identifies a finite algebra of memory observables. A conserved unitary in this algebra allows dephasing without affecting the output. The remaining correlations can be replaced at initialization while preserving the limiting target. This reduces the bound to pure inputs with a common Schmidt phase.

[Ao, Philip and Streltsov](https://arxiv.org/pdf/2612.36987) established the ordinary marginal obstruction and catalytic sufficiency under the entropy and group conditions. Their Corollary 2 and the result here give a criterion throughout the entropy range in the [official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091637/). Their [general catalytic equivalence theorem](https://arxiv.org/pdf/2611.06573) requires additional classical processing for its converse. The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15991) specifies the return and communication conditions.

## Reproduce the checks

Run from this directory with Python and NumPy. The tested versions were Python 3.13.9 and NumPy 2.3.5. No network access or input files are needed.

```sh
python -B check.py
```

Compare stdout with [check_output.txt](check_output.txt). The script uses fixed random seeds and single-threaded numerical libraries. It checks the transpose in the fresh-state pairing, the correlation update against direct density-matrix evolution, the local equality space, a zero-moment spectral example, a correlated memory and the error witnesses. Negative controls include a wrong transpose convention, independent branch choices, a perturbed spectrum and a one-bit protocol outside the model.

The problem uses expert review. These floating-point tests exercise examples and can flag implementation or formula errors. The general result rests on the written argument. See [log.md](log.md) for the dated method and verification record.
