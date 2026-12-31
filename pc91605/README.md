# PC-91605 · Adaptive single-copy spectrum estimation

**The proposed lower bound fails.** For all sufficiently large $d$, the construction in [proof.md](proof.md) uses

$$
 O\!\left(\frac{d^3}{(\log d)^4(\log\log d)^{1/4}}\right)
$$

copies in the worst case. It returns a nonincreasing probability vector within total variation $1/20$ of the spectrum with probability at least $0.99$, uniformly over all density operators. It allows an unknown eigenbasis, uses one fresh copy per measurement and retains only classical data. The improvement tends to infinity very slowly. The result is asymptotic and leaves the optimal rate open.

## How the saving arises

A preliminary batch separates large eigenvalues. On the residual, successive batches estimate matrices in decreasing dimensions. Given a noisy estimate $H$, the next single-copy effects use a random matrix whose column covariance is proportional to $(I+bH)^{-1}$ for a known scale $b$. The protocol counts every outcome, including the unused outcome of each measurement.

Each step back through these compressions adds a shift to a resolvent argument in units of the local noise. These shifts accumulate while the squared norms of the matrices defining the measurements remain bounded. One terminal batch supplies a whole interval of resolvent values. Polynomial interpolation and smoothing on the circle turn this short interval into a bound on sorted spectral error. The final finite search may take extremely large classical time.

## Review and reproduction

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091605/) is judged by expert review. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15769) specifies the fixed precision and confidence. The proof is self-contained. Its key checks are the count variances in Section 2, the two resolvent identities in Section 3, the measurement norm bound in Section 4, the window calculation in Section 5 and inversion in Section 6.

From this directory, with Python and NumPy available, run

```text
python -B check.py
```

The [script](check.py) and [recorded output](check_output.txt) cover pair phases, the scalar equations, a two-stage split-Poisson experiment and a small interpolation example. They include incorrect phase, compression ratio and sign controls. The experiment uses illustrative parameters, a fixed basis and uncapped count laws. It does not simulate the coarse split or the full asymptotic inverse search. The numbers can vary with the numerical libraries. See [log.md](log.md) for the parameters and method record.

## Relation to prior work

- [Bakshi, Singh and Tan, arXiv:2609.30171v1](https://arxiv.org/abs/2609.30171) give the $O(d^3/(\log d)^4)$ fixed-accuracy upper bound in Theorem 1.3 and conjecture adaptive optimality in Remark 1.4. The new rate has a factor $(\log\log d)^{1/4}$ in the denominator beyond that bound.
- [Liu, arXiv:2609.37781v3](https://arxiv.org/abs/2609.37781) uses adaptive filtering for fixed-order additive moment estimation and studies fixed-rank spectra. See Theorem 1 and Section 2.1. Here the rank may grow to $d$ and the number of recovered moments diverges. The protocol uses a data-dependent covariance and transports a resolvent interval across dimensions.
- [Fanizza, O’Donnell and Wadhwa, arXiv:2607.29680v2](https://arxiv.org/abs/2607.29680), Theorem 1.2, and [Wang, arXiv:2608.02600v4](https://arxiv.org/abs/2608.02600), Theorem 5.15, give lower bounds allowing joint measurements. Wang's theorem is for sufficiently small error. No inference about its unspecified threshold at $1/20$ is needed here.
