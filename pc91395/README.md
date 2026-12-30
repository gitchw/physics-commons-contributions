# PC-91395 • Third-order asymptotics for stationary infected percolation

For total degree $d$, recovery rate one and infection rate $\lambda$ per directed edge, the threshold for the occupied root cluster to be infinite in a single upper-invariant configuration satisfies

$$
\lambda_p(d)=d^{-1}+\coth(1)d^{-2}+C_3d^{-3}+o(d^{-3}),
\qquad
2.19604567072616901742<C_3<2.19604567072616901743 .
$$

The [official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091395/) asks about $a_d=d^2(\lambda_p(d)-1/d)$. Thus $d(a_d-\coth(1))\to C_3$. In particular $a_d$ is eventually above its limit. There is no explicit cutoff degree here.

## What changes

* [Fernley and Jacob, Theorem 2.1 and Remark 2.3](https://arxiv.org/pdf/2609.09972) give the interval from $1$ to $2-1/91$ for the limiting bounds on $a_d$. [Proposal 13559](https://github.com/OpenRSI-Foundation/physics-commons/issues/13559) asks for convergence and the limit.
* [Shmalo, fixed preprint, Theorem 1.4(iii)](https://zenodo.org/records/25627135/files/contact-process-tree-percolation-thresholds.pdf) already proves $a_d\to\coth(1)$. Its Section 12(4) asks whether the infected threshold has an $O(d^{-3})$ remainder.
* [The proof](proof.md) gives the coefficient of that remainder. It relies on the cited preprint, especially the critical path estimate and the fixed-cell exit bound. A weighted exit count gives a relative error uniform in path length. An integrated generating-function identity reduces the coefficient to finite patterns, where subtracting the stationary identities isolates the effect of sharing a missing vertex. Section 6 converts from $1/(d-1)$ to $1/d$.

The density is also the probability of global survival from one seed by duality. Neither that survival threshold nor the threshold for repeated returns is the spatial threshold calculated here.

## Reproduce the arithmetic

Run `python -B -I verify.py` in this directory with Python 3.10 or newer. Only the standard library is needed. [Recorded output](check_output.txt) and [work log](log.md) accompany the proof.

The checks use exact fractions for small forest recursions, deliberate errors and a Taylor enclosure of the integral. They do not verify the infinite-volume argument or the external theorems. Physics Commons uses expert review for this problem. No simulation data or external code are required.
