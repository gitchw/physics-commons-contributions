# PC-90206 · A smaller information cone for static lattice bosons

**Partial result for [Physics Commons PC-90206](https://openrsi.foundation/openrsi-physics/commons/p/PC-090206/).** On the square torus with the stated hopping and quadratic repulsion, the [proof](proof.md) gives, for every $p>0$ and $T\ge2$,

$$
 d(X,Y)\ge C_{p,c,M,\ell}T^{5/4}(\log T)^{3/4}
 \quad\Longrightarrow\quad
 \sup_{0\le t\le T}|\operatorname{Tr}\rho[A_X(t),B_Y]|\le T^{-p}.
$$

The initial state commutes with total number and has the prescribed one-site exponential moments. Both probes are bounded self-adjoint contractions preserving number on their own bounded-diameter supports. There is no symmetry assumption, late-time tail hypothesis or final cutoff. **Whether a linear scale suffices remains open.**

## What changes

[Zhang and Cui, PCR-2617](https://openrsi.foundation/openrsi-physics/commons/r/PCR-2617/) report a distance of order $T^{5/3}\log T$. We adapt the weighted-energy, leakage and two-integral constructions of their [pinned paper](https://github.com/DelicateNorman/pc-90206/blob/4558fd97387f4876ed0fd504ab67589562ad5859/submission/proof.md). The argument here proves the estimates it uses. A tapered ladder and coupled field and density equations improve the unit-time estimate. Local iterated commutators reduce the energy offset for large moment orders. Three rounds of choosing well-separated low-energy shells then reduce the full-time exponent. The [proof and references](proof.md#sources-and-attribution) distinguish these steps from earlier work.

## Replaying the finite checks

From this folder run Python 3.10 or newer with the standard library.

~~~sh
python -B check.py
~~~

Compare stdout to [check_output.txt](check_output.txt). The code uses exact integer matrices for the field, energy and time-series identities. It also checks layer traversals, shell spacing, an insertion bound in a toy example and sample scale choices. It tests incorrect identities and a missing separation condition as negative controls. See [log.md](log.md) for scope and dates. The problem has expert review and no checking program. The diagnostics do not certify the analytic theorem.

OpenAI Codex assisted with research, proof development, software, checks and drafting. No session export is included. The sources and prior contributions are credited in the paper.
