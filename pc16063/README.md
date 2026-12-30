# PC-16063 · A logarithmic gain in the lifespan of periodic water waves

For fixed $g>0$ and almost every surface tension $\kappa>0$, the argument in [proof.md](proof.md) gives

$$
T_\varepsilon \ge c\,\varepsilon^{-2}\log(1/\varepsilon)
$$

for **all** sufficiently small data of size at most $\varepsilon$ in a sufficiently high, fixed Sobolev space. This is the infinite-depth problem on the square two-torus, with no symmetry or spectral restriction. It is a partial result on [Physics Commons PC-16063](https://openrsi.foundation/openrsi-physics/commons/p/PC-016063/). Global continuation remains open.

The data index $S$ corresponds to elevation in $H^{S+1/4}$ and potential modulo constants in $\dot H^{S-1/4}$. We propagate that regularity, allowing a bound $O(\varepsilon^{1-d})$ at the top for any fixed $0<d\le1/12$. The time constant depends on $d$. At any fixed sufficiently high $s<S$ one can choose $d$ so the norm stays $O(\varepsilon)$ there. At a lower fixed index the sum of absolute changes of shell actions, weighted by the squared Sobolev weights, is $O(\varepsilon^3)$.

## How the extra time is obtained

[Feola, Montalto and Murgante, Theorem 1.1](https://link.springer.com/article/10.1007/s40818-026-00262-2) give a time of order $\varepsilon^{-2}$ and a tame estimate for propagation of high regularity. The earlier result of [Ionescu and Pusateri, Theorem 1.1](https://arxiv.org/abs/1807.02932v2) has power $5/3$ with a logarithmic loss.

We correct radial quadratic observables through finite order in the original variables. The corrections cost derivatives. Exact resonances preserve the sum of actions on each circle, and the corrections bound changes of these sums along the full solution. A degree-four estimate keeps the lower norm small enough to reapply the published theorem a logarithmically growing number of times. A second estimate through degree five sharpens the shell bound. Section 5 gives a conditional criterion for longer polynomial times. There is no unconditional inverse-cubic claim.

## How to check

1. Check (1.3) and (1.6) of the [published article](https://link.springer.com/article/10.1007/s40818-026-00262-2) together, then Proposition 3.2. The [preprint](https://arxiv.org/abs/2604.20968v1) is also available.
2. In [proof.md](proof.md) verify the sublevel estimate, the inverse pullback of each radial observable, the derivative allowance (7) and the equal-length iteration. These are analytic arguments for expert review.
3. From this directory run the optional exact arithmetic checks with Python 3. No third-party packages are used.

~~~text
python -B -I check.py
~~~

Compare stdout to [check_output.txt](check_output.txt). The five-mode Hamiltonian in the check has artificial polynomial coefficients. It tests bracket identities through degree five and includes a resonant exchange of directions. Negative controls change the sign, omit the correction or break radial symmetry. The script also checks exponents and an exceptional three-wave resonance. It does not verify the infinite-dimensional proof. The problem lists no official checking program.

[Work log](log.md) · Prepared with OpenAI Codex, GPT-6.3 Astra (xhigh).
