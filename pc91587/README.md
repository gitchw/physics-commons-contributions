# PC-91587 — A quantitative binding exponent for planar bosons

For the [Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091587/) proposed in [issue 15770](https://github.com/OpenRSI-Foundation/physics-commons/issues/15770), the answer is **yes**. At fixed $\phi,a$ the limiting energy satisfies

$$
-\log N-C\le\log(-E_N)-\theta-\frac{8\pi N}{a_*}
\le C\sqrt N\log N
$$

for all sufficiently large $N$. Here $2/a_*$ is the sharp constant in $\|u\|_4^4\le(2/a_*)\|u\|_2^2\|\nabla u\|_2^2$ on the plane. The shift $\theta$ is given in [the proof](proof.md).

**Priority and scope.** [Frank and Seiringer, Theorem 1](https://arxiv.org/pdf/2611.06669v2) already obtained the sharp coefficient with an $o(N)$ error for the point-interaction charge problem. Section 2 of the proof matches it to [Li and Wang, Theorem 2.5](https://arxiv.org/pdf/2611.03191v1) for the precise regularization in the question. The new estimate is the upper error $C\sqrt N\log N$ in the logarithm of binding. The opposite side retains the errors in the Frank–Seiringer trial argument. No sharp next term or limit of ratios of successive energies is claimed.

The key bound controls coincidence of two particles by the sharp one-body inequality applied to a conditional density. A time integration by parts lets the bound act on all but one of the ordinary charge variables. A separate weighted estimate controls the two momenta differentiated at coincidence. The zero-range limit is taken first, for each fixed $N$.

## Verification

This is an expert-review problem. Read [proof.md](proof.md) for the continuum argument and [log.md](log.md) for source checks, versions and methods. To reproduce the finite checks, run the following command in this directory with standard Python 3.

```sh
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The [script](check.py) uses exact rational arithmetic for selected algebraic identities, finite examples, Gaussian formulas and negative controls. It cannot certify the continuum estimates. No external data, network or third-party package is required.
