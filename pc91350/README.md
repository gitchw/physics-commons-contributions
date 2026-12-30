# PC-91350 · How far apart can the two lattice thresholds be?

For the nearest-neighbour contact process on $\mathbb Z^d$, with unit emptying rate, rate $\lambda$ per directed edge and $D=2d$, the [proof](proof.md) gives

$$
 \lambda_1=D^{-1}+D^{-2}+O(D^{-5/2}),\qquad
 0\le\lambda_p-\lambda_1\le\frac{\mathrm e}{D^2}+O(D^{-5/2}).
$$

This bounds any possible gap in the original model. **Whether the gap is positive remains open.** There is no claimed value of the second coefficient of $\lambda_p$, numerical onset dimension or conclusion from these asymptotics in dimension two.

The proof estimates extinction from arbitrary finite sets by correcting random walk capacity for pairs of neighbours. On a coordinate plane with $k/d=\alpha$ bounded away from zero and one, it determines the leading product density dominated by the upper invariant law at $D\lambda=1+b/D$ for fixed $b>1$. Relative to the one-site density, the limiting factor for convergent fractions $\alpha\to a$ is $-(1-a)\log(1-a)/a$. Optimizing the comparison with ordinary site percolation yields $\mathrm e$. Proposition 3 gives a separate finite-dimensional inequality for every $d\ge5$.

## Scope and sources

- [Physics Commons PC-91350](https://openrsi.foundation/openrsi-physics/commons/p/PC-091350/) and [Xiaotian Li's proposal #13177](https://github.com/OpenRSI-Foundation/physics-commons/issues/13177) specify the thresholds and the open-square check. Both the arrows and the spatial connections here use the original nearest neighbours.
- [Liggett and Steif](https://arxiv.org/pdf/math/0504530), Section 3 example (a) and Section 4, give the dimension-independent sufficient rate 6.25 and the product-domination criterion. We use the criterion on a restricted law and derive a quantitative estimate in a shrinking window near survival. [Liggett](https://arxiv.org/pdf/math/0507392), Theorem 1.8(a), supplies downward FKG.
- [Xue, Theorem 2.1](https://arxiv.org/pdf/1802.02394) gives an upper bound $(2G_d-1)/D$ on survival criticality, which expands to $D^{-1}+2D^{-2}+O(D^{-3})$. Theorem 1 here reduces the coefficient in that bound to one with a matching lower estimate. [Xue's mean-field limit](https://arxiv.org/pdf/1701.00617), Theorem 1.1, takes the total rate fixed. Theorem 2 here resolves density and plane domination at total rate $1+b/D$.
- [Heydenreich and Matzke](https://arxiv.org/pdf/1912.04584), Theorem 1.1, give the independent site threshold expansion. We use only its first term with an error bound.
- [Van den Berg](https://arxiv.org/pdf/0907.2843), Theorem 1.1, gives planar subcritical cluster tails. Shmalo's [listed version](https://zenodo.org/records/24944213) and [updated version](https://zenodo.org/records/24974165) give the planar lower bound $\lambda_p>0.444$. Our bound concerns the opposite direction in high dimension.
- [Ráth and Valesin](https://real.mtak.hu/154068/1/1912.09825.pdf), Theorem 1.2 and Corollary 1.3, vary the interaction range with fixed dimension. [Fernley and Jacob](https://arxiv.org/pdf/2609.09972), Theorem 2.1, separate the thresholds on regular trees. [Shmalo's later tree preprint](https://zenodo.org/records/25627135) and [the separate tree submission #14629](https://github.com/OpenRSI-Foundation/physics-commons/issues/14629) concern tree asymptotics. The lattice proof uses none of their tree coefficients.

## Reproduction

The mathematical results are analytic. Review Sections 2–5 of [proof.md](proof.md) for the uniform finite-set estimate, Sections 6–7 for the two directions of the plane comparison and Section 8 for the threshold implication.

Run the supplementary checks from this directory with Python 3 and no third-party packages.

```text
python -B verify.py
```

[Expected output](check_output.txt) includes exact fractions for proposal #13177's 24-mark check. The density checks cover 33 rational cases of (4). At $D=4$, $t=2$, the algebraic premise allows $\rho=2/5$ at equality. Dropping the final $-1$ in the denominator would give $1/3$. This tests the implication alone, without asserting that these moments occur in the stationary law.

The walk checks solve simple walk killed on leaving a five-by-five square, by inverting the rational walk matrix and its Green submatrices. Six sets with a one-step margin test the local identities and inequalities behind (6), (7) and (11)–(14), using the actual finite Green bounds. Killing is only a finite test of the algebra. Four deliberately false checks must be rejected. This does not certify infinite-volume estimates or asymptotics.

[Work log](log.md) records methods, limitations and AI assistance.
