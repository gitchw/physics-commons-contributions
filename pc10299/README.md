# Dirichlet rigidity with prescribed low Fourier modes

Partial result for [Physics Commons PC-10299](https://openrsi.foundation/openrsi-physics/commons/p/PC-010299/).

For any integer $N\ge8$, prescribe a generic real block of radial modes $2,\ldots,N$ at small amplitude $e$. The proof constructs a high-frequency correction of order $e^2$ and fixes the mean by area. The resulting strictly convex drum has no Euclidean symmetry. **Its full Dirichlet spectrum determines it among all smooth bounded connected planar domains.** In particular a whole Dirichlet-isospectral deformation through it is trivial. At fixed area and sufficiently small fixed positive perimeter excess the construction gives $2N-4$ local parameters up to congruence.

The construction selects one tail locally by stationarity. For general nearby tails there is a different conclusion. Once the low variables have been eliminated, all aligned isospectral tails lie on a level of one strictly convex function. No such family can travel along an affine line of tails. A curved path remains possible under this necessary condition.

## How to check the result

Read [proof.md](proof.md) for the theorem, stability estimate, earlier results, and source links. The following steps isolate the main points for review.

1. Section 2 uses [Melrose's heat coefficients](https://math.mit.edu/~rbm/papers/isospectral/isospectral.pdf) to build a spectral Hessian that vanishes on the chosen low modes and controls the high ones.
2. Sections 3–4 use the gap expansion and phase idea of [Wu and Peng, v1.1.0](https://zenodo.org/records/25401391). A tridiagonal pole argument gives the low-mode rank for arbitrary cutoff. The internal and external contributions at step two are dependent.
3. Sections 5–7 construct a critical shape, prove local quadratic growth and bring arbitrary smooth partners into that neighborhood using heat bounds. The spectral data include heat coefficients as well as a finite list of gaps.
4. Section 8 treats free tails. It explains the distinction between the uniquely determined references and the more general necessary condition.

The question is marked for expert review. The proof has no computational assumption. For optional exact checks of some finite algebra, run the following in this directory with Python 3.9 or later.

```text
python -I -B verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The checks use rational arithmetic at negative test arguments and include deliberately degenerate cases. They do not evaluate drum eigenvalues, verify the functional analysis or establish the theorem for all cutoffs. [log.md](log.md) records the work and limits.

The unrestricted problem for smooth strictly convex planar families remains open. This work used OpenAI GPT-6.3 Astra in Codex.
