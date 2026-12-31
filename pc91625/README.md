# PC-91625 | The sharp cost of imposing particle number

For fixed positive inverse temperature and the full class of Hamiltonians in [PC-91625](https://openrsi.foundation/openrsi-physics/commons/p/PC-091625/), the [proof](proof.md) gives

$$
-C_\beta\sqrt N\ \le\ F_N-F_N^{\mathrm G}\ \le\ \frac{\log N}{2\beta}+C_\beta .
$$

In particular the absolute error per particle vanishes. **The new bound is the right-hand inequality.** Its leading coefficient cannot be decreased, already for zero Hamiltonian. The left-hand estimate need not be sharp. Constants are uniform in the number and choice of pair directions for the stated bounds on filling, word length, coefficient sum and one-body norm.

## What changes relative to the earlier solution

[Shen #16045](https://github.com/OpenRSI-Foundation/physics-commons/issues/16045) gives the two-sided square-root bound and uses sector transport to return to fixed number. Section 5 instead proves that direct projection of any Gaussian of mean $N$ and entropy at least $aM$ for fixed $a>0$ changes the total energy by at most a constant and loses at most $\tfrac12\log N+O(1)$ entropy. The estimate includes mixed states with anomalous correlations or some pure modes.

The argument shows that a Gaussian minimizer has extensive entropy. That entropy controls the number characteristic function away from zero, including at the parity angle. A centered Fourier integral then estimates energy and the expectation of the logarithm of the density on its support. The direct projection result follows from these estimates and the projection entropy inequality of Tanabe and Nakada.

Sections 2–4 supply the other direction by iterating binary measurements. As in Shen's binary note the measured quantity is a fluctuating pair quadrature. Here the entropy cost is proportional to the variance and the squared norm of the vector of all pair means controls the cumulative squared variances. The resulting ensemble works simultaneously for every ordered word of bounded length. No rank bound, translation symmetry or commutativity is used.

## Reproduction

Expert review is required. The analytic argument stands on its own. The [methods log](log.md) gives the chronology and [check.py](check.py) provides small floating-point regressions. With Python 3.10 or later and NumPy available, run in this directory

```sh
python -B check.py
```

[Recorded output](check_output.txt) uses Python 3.13.9 and NumPy 2.3.5. The tests include adaptive measurements, matching Gaussian covariances, counting Pfaffians, a derivative by minors, number projection of full-rank and singular paired states, and zero-energy gaps. Negative controls include a vanishing target probability, reversing the Schur complement sign and using a squared-variance entropy bound. Printed quantities are illustrative. Eigenvector choices in degenerate subspaces can vary by platform. The script neither optimizes the general variational problem nor certifies asymptotics.

### The paired scaling check

For $K=N$ blocks of two modes each, start with independent occupations $p=0.18$ and rotate the vacuum and filled state of each block by $\pi/4$ using a pair generator. Each block contributes a deviation $-1,0,1$ from its mean one, with probabilities $b,1-2b,b$ and $b=(p^2+(1-p)^2)/2$. Its anomalous amplitude has magnitude $\alpha=(1-2p)/2$. Use convolution to compute $P_k(j)$, the probability of total deviation $j$ in $k$ blocks. The printed probability ratio is $P_K(0)\sqrt{4\pi K b}$.

For the uniform pair over blocks the observable $N b(g)^\dagger b(g)$ is $K^{-1}\sum_{ij}B_i^\dagger B_j$ with $B_i$ annihilating the pair in block $i$. Its initial expectation is $b+(K-1)\alpha^2$. Diagonal terms select a filled block and off-diagonal terms exchange a filled and an empty block. Thus the projected expectation is

$$
\frac{bP_{K-1}(1)+(K-1)\alpha^2P_{K-2}(0)}{P_K(0)} .
$$

The logarithm shift in (21) before division by $M$ is the derivative of $\log P_K(0)$ under normalized powers. Differentiate one block and multiply by $K$, with $\dot b=(2p-1)p(1-p)\log(p/(1-p))$. This example tests the projection lemma and makes no assumption of variational optimality.

## Sources and priority

- [Physics Commons PC-91625](https://openrsi.foundation/openrsi-physics/commons/p/PC-091625/) and [Xiaotian Li's proposal #15884](https://github.com/OpenRSI-Foundation/physics-commons/issues/15884) give the scaling, constraints and zero-Hamiltonian example.
- [Yaolong Shen, #16045](https://github.com/OpenRSI-Foundation/physics-commons/issues/16045), [fixed revision](https://github.com/Brandon3555-ops/pc91625-fermion-pairs/tree/0814321e457340219f84cffe7f0bb9b75b87afcc), especially the main proof and binary note, gives the earlier square-root comparison.
- [Robin Reuvers, A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877), Corollary 3 and Section II.7, item 2, separates the ground-state result from the thermal question.
- [K. Tanabe and H. Nakada, Quantum number projection at finite temperature via thermofield dynamics](https://arxiv.org/pdf/nucl-th/0410054#page=21), Section IV, gives the entropy comparison for a projected state.
- [I. Klich, A note on the Full Counting Statistics of paired fermions](https://arxiv.org/pdf/1403.7824) discusses determinant and Pfaffian methods with pairing. [P. Fanto, Y. Alhassid and G. F. Bertsch](https://arxiv.org/abs/1610.08954) discuss finite-temperature number projection.
- For scope, [Negari et al.](https://arxiv.org/pdf/2610.01860) treat a product approximation for quadratic Hamiltonians on high-degree graphs. [De Roeck et al.](https://arxiv.org/pdf/0808.0293) treat polynomials in lattice averages. [Bru and de Siqueira Pedra](https://arxiv.org/abs/1902.08047) and [Bru et al.](https://arxiv.org/abs/2103.00901) address long-range lattice systems.

The analytic derivation, source checks, code and exposition used OpenAI Codex. This is a proposed mathematical result awaiting review.
