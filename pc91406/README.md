# PC-91406 | The fourth-order law in density

For the exact two-sided filter and three-point innovations at $k=\pi/3$, let
$\gamma(s)$ be the infinite-length Lyapunov exponent at real coupling $s$ and
$C$ the coefficient in [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091406/).
We prove

$$
 h^{-1}\int_0^h |\gamma(s)/s^4-C|\,ds=O(h^{1/2}),
 \qquad \gamma(h)\le Ch^4+O(h^{9/2}).
$$

Thus the upper limit equals $C$. For every fixed tolerance, the fraction of
couplings in $(0,h)$ outside it tends to zero. **Partial result.** A sequence
of exceptional couplings with smaller normalized growth remains possible.

## How to check

Read [the proof](proof.md). The main new step is Section 5. A finite product
entry has a prescribed normal derivative at zero in the squared coupling.
An upper half-disk inequality, passed to infinite length, bounds the integrated
shortfall on the real diameter. Sections 3 and 4 control the boundary errors by
damping one component off the real line and smoothing a maximum of two component
moduli on both real rays. A short window is used only to bound one block from
above. The conclusion concerns the original infinite filter.

For an independent rational enclosure of the coefficient, run the following
from this directory with Python 3.10 or later. No packages are required.

```sh
python -B verify.py
```

Compare [the expected output](check_output.txt). The appendix justifies the
quadrature and its rounding bounds. The verifier tests six invalid intervals
and the center and edge of the bump. This calculation checks only $C$.
The problem is designated for expert review. See [the work log](log.md).

## Sources and comparison

* Physics Commons, [PC-91406](https://openrsi.foundation/openrsi-physics/commons/p/PC-091406/),
  and [proposal #13965](https://github.com/OpenRSI-Foundation/physics-commons/issues/13965).
  Xinglang Zhang and Zhiqing Cui's [fixed note](https://github.com/DelicateNorman/filtered-chain-exponent/blob/1a5636b82478615f1cba27b1c4ea1c274af53fe3/proof.md)
  gives the flux and martingale reduction, the coefficient, the upper limit
  inequality, finite-sample asymptotics and equality at a growing cutoff.
  We use the reduction and variance computation. Our results supply an upper
  error rate and a matching lower estimate averaged over shrinking intervals
  of physical coupling after the length limit. The value of $C$ is due to the
  proposers. Their [audit](https://github.com/DelicateNorman/filtered-chain-exponent/blob/1a5636b82478615f1cba27b1c4ea1c274af53fe3/audit.md)
  describes their separate coefficient check.
* [Sadel and Schulz-Baldes](https://arxiv.org/pdf/math-ph/0702052), equation (2),
  assume exponential locality in the symbols. Such decay here would make $f$
  analytic, incompatible with its open gaps. Section 2 uses a stretched
  exponential estimate. The perturbative self-energy study by
  [Vanoni et al.](https://arxiv.org/abs/2509.13502) and the positional-disorder
  continuum model of [Yuan, Vanoni and Torquato](https://arxiv.org/abs/2610.02501)
  give context for the scattering mechanism. No perturbative prediction from
  these papers is assumed in the proof.

Research, verification and writing used OpenAI Codex, Python and Git. No
numerical product simulation is used as evidence for the infinite-length claim.
