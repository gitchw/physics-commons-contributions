# PC-11423 | The optimal uniform exponent for Sinai collision MMEs

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011423/) · [Proof](proof.md) · [Methods and checks](log.md) · [Finite test output](check_output.txt)

[Lima and Matheus, Theorem A](https://arxiv.org/pdf/2612.37343v1) already prove exponential mixing for the maximal-entropy collision measure of every finite-horizon Sinai table. The question here is how fast the uniform bound in PC-11423 can decay.

For the same table and measure $\mu_0$, let $R_n(a)$ be the largest absolute lag-$n$ covariance over two observables in the unit ball of $C^a(M)$, taking a supremum. Write $h=h_*$ and let $P(t)$ be the geometric pressure for $-t\log J^uT$. We obtain a table constant $b>0$ such that, for $0<a\le1$,

$$
\min\{b,h-P(a)\}\le
\liminf_n -n^{-1}\log R_n(a)
\le \limsup_n -n^{-1}\log R_n(a)
\le h-P(a).
$$

The proof gives $P(0+)=h$ without sparse recurrence. Thus **for all sufficiently small positive Hölder exponents the optimal uniform exponential rate is exactly $h-P(a)$** in the logarithmic sense. The infimum of admissible decay factors is $\exp(P(a)-h)$. Its attainment is left open. The slope of the optimal exponent at zero equals $\int\log J^uT\,d\mu_0$, allowing infinity.

## Method

- Count long return blocks and exclude the strings that force forbidden words or grazing at their center. This gives high-entropy measures with finite unstable exponent.
- Weight both sides of a symbolic coupling by their expansion. A triangular sum of conditional expectations retains the pressure exponent.
- Select buffered words with the positive-parameter equilibrium state and bound their mass under $\mu_0$. A metric neighborhood of their union gives a Hölder test with one fixed Lipschitz observable. The appendix supplies an alternative cylinder argument near zero.

The constants are existential. The matching statement concerns a supremum over observables at each lag. It leaves the exact optimum for larger regularity unresolved. The geometric equilibrium states are auxiliary, and all covariances use the collision MME.

## Verification

This is an expert-review problem. Read [the argument](proof.md), particularly Sections 3, 5 and 7–8. The proof uses the coding and curve counts of [Climenhaga and Day](https://arxiv.org/pdf/2604.25881), the forbidden-word bound and exchange of [Lima and Matheus](https://arxiv.org/pdf/2612.37343v1), and the positive-parameter theory of [Baladi and Demers](https://arxiv.org/pdf/2009.10936). The earlier conditional rate is in [Demers and Korepanov](https://arxiv.org/pdf/2204.04684).

From this directory, using Python 3.10 or newer with only the standard library, run

```text
python -B -X utf8 check.py
```

Compare stdout with [check_output.txt](check_output.txt). [The script](check.py) checks exact rational derivative identities, finite block counts, summation indices and a finite exchange with signed weights. It includes three negative controls. These checks do not verify the infinite-time proof, compute a table-specific rate or replace expert review.
