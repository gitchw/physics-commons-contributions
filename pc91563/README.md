# PC-91563 · One Love-wave branch with two unknown substrates

**Partial result.** Set $D=\log(1/\delta)$ and $L=(\log D)/D$. The data are only the two fundamental curves on $1\le\kappa\le2$, within $\delta$ in sup norm. [The proof](proof.md) gives two results for the [original problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091563/).

- For every admissible pair in a sufficiently small ball, the squared energies of the two speed perturbations agree to relative error $O(D^{-2})$ plus an absolute error $O(\delta^\gamma)$. At zero decay this energy is the squared $L^2$ norm of $s(x)^{-1}\int_x^1 W(t)s(t)^2\,dt$. Theorem 1 gives a stronger family of inequalities over $0\le\kappa\le2$. An energy gap above the stated threshold forces both speed perturbations to be power small and gives the sharp order $L$ for the joint error. The upper rate also holds if one speed perturbation vanishes, with both impedance profiles unknown.
- There are smooth model pairs with **both** coefficient differences of order $L$, orthogonal in $L^2$, while their full transfer matrices differ by at most $\delta$ on a prescribed bounded parameter set. Thus every unit linear combination of the two differences has size at least $c_\eta L$ for the same pair. One can also vary only the speed parameter $W$ with both $Q$ zero. The simultaneous lower bound has two separate versions. A common positive plateau permits nonnegative $W_A,W_B$. In the version near any prescribed strict interior reference, both models move toward the reference and their $W$ profiles change sign on the insertion interval. We make no speed lower-bound claim with one model fixed at that reference.

The general upper bound for nearly equal energies remains unresolved. The previous general upper rate is $D^{-1/2}$ and the previous lower rate for the sum is $L$. Neither rate for the unrestricted sum is claimed as an improvement.

## Method and attribution

[Zhang and Cui, proposal #15718](https://github.com/OpenRSI-Foundation/physics-commons/issues/15718) and their [fixed proof](https://github.com/DelicateNorman/love-wave-two-profile-stability/blob/1dfaba4d5052cb1f1632daf720f9b3401dbedb8f/proof.md) supply continuation and the known-speed estimate. [Yohtaro Soga, #15919](https://github.com/OpenRSI-Foundation/physics-commons/issues/15919), [PCR-15919](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15919/) and [fixed proof](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91563/proof.md) supply the boundary norm method, the free-reference result and the prior fixed-reference obstruction. Both earlier lower constructions have identical $W$ in the two models.

Here division of the Wronskian by $(2\kappa)^3$ gives a dual $H^3$ bound. Interpolation at a fixed finite number of continued roots then controls the positive quadratic energy in the impedance expansion. For the lower construction, the ordered-integral parity argument comes from dynamical decoupling, specifically [Wen Yang and Ren-Bao Liu](https://arxiv.org/pdf/0807.4058) and [Götz S. Uhrig and Daniel A. Lidar](https://arxiv.org/pdf/1002.1484). A smooth oscillation with a depth envelope drives both $s'/s$ and $W$. The first-order transfer system keeps the dependence on its sign affine. Sections 2–6 give the arguments and identify the changes to those methods.

## Reproduction

Run from this folder with standard-library Python (tested on CPython 3.13.9).

```text
python -I -B check.py
```

Compare stdout with [check_output.txt](check_output.txt). No network or installed packages are needed. The [work record](log.md) documents the source checks and tests. The official assessment is expert review.

The exact tests cover polynomial continuation past the endpoint, interpolation on artificial nodes and odd ordered integrals for finite harmonics. Complex Taylor extraction and real quadrature use piecewise constant ODE fixtures outside the smooth class. A separate Runge–Kutta check uses a smooth flat oscillation on the insertion interval. Negative controls include a missing tail, a wrong energy sign, a low harmonic and removal of the square term in $Q$. These checks do not certify the analytic estimates, uniform constants or asymptotic rates.

OpenAI Codex assisted with research, derivations, implementation, checking and writing. The work record describes methods and results. No session export is included.
