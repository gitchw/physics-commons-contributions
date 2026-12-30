# PC-91402 · When does scalar null memory require two time functions?

For each integer **$21\le J\le25$**, a single fixed real angular pattern costs **more than $10^{-11}$ extra** in the normalization of [Physics Commons PC-91402](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91402). The comparison is between minima with exactly the prescribed energy and recoil.

For any $J\ge1$, write $k$ for the number of distinct real zeros of the optimal two-function density on the whole real line and $m$ for the number in $(0,1)$. Equality of the minima requires $J-k\le2m+4$. This necessary condition follows from orthogonality of the first variation and a count of crossings on the northern half of the sky.

For the five new cutoffs, $k$ is respectively $13,14,14,15,15$ and **$m=1$** throughout. Every real zero is double. At the unique northern zero both real angular amplitudes must vanish, so the optimal radiation derivative vanishes there for almost every retarded time. The [proof and table](proof.md) also locate the northern zeros, identify two cases with exterior contacts, and bound $E_2$. A separate interpolation test gives the quantitative lower bound on $E_1-E_2$.

### Scope and prior work

[Xinglang Zhang and Zhiqing Cui's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13959) and [pinned note](https://github.com/DelicateNorman/scalar-memory-pulses/blob/cf66b1a18d1e03291778faee506432c599fac7ca/proof.tex) establish equality for $J=1,2$ and strictness for $3\le J\le20$. We use their global polynomial cone, Legendre operator and contact kernel. Their [finite checker](https://github.com/DelicateNorman/scalar-memory-pulses/blob/cf66b1a18d1e03291778faee506432c599fac7ca/certify.py) certifies exact contact systems and complex roots. Our certificates allow inexact contact sites and use real polynomial inequalities throughout. The earlier cases are credited to them and are separate from this replay.

The general question for $J\ge26$ remains unresolved here. The necessary condition alone does not determine $k$ or $m$. The finite lower bound is specific to the five rows. No asymptotic gap is claimed.

The observable follows the scalar flux term of [Ma et al., Eqs. (39)–(42)](https://arxiv.org/html/2409.06141v2), with the ordinary and null pieces distinguished as in [Flanagan and Nichols, Sec. IV C](https://arxiv.org/pdf/1510.03386v5). This is a prescribed-radiation problem. It excludes tensor flux, ordinary memory and constraints from particular interior sources.

### Reproduce

Run from this directory with Python 3.10 or later. Tested with Python 3.13. The verifier uses only the standard library.

~~~sh
python -B -I verify.py
python -B -I crosscheck.py
~~~

[Integer witnesses](witnesses.json) encode primal Legendre coefficients, dual evaluation sites and weights, and interpolation nodes. [The verifier](verify.py) checks each certificate from scratch, including global positivity, both moments, the energy bounds, all real zeros and eight negative tests. A [separate energy check](crosscheck.py) rebuilds the Legendre basis by recurrence, integrates the weighted double primitive from page 2 of the pinned note and evaluates the dual lower bound directly. Each final line gives the cutoff followed by the floors of the scaled lower and upper bounds. Compare the combined stdout with [check_output.txt](check_output.txt). The search is unnecessary for verification. [The log](log.md) describes how the witnesses were obtained.

OpenAI Codex assisted with the research, proof, software and writing. The mathematical claims are supported by the written arguments and exact replay.
