# PC-10229 • Fixed-domain approximation with resonances

**Partial result.** Fix a closed complex polydisk $D$. We prove jet-preserving density for a family with $n$ planar configuration rotations and $s$ additional oscillator pairs, in $d=2n+s$ degrees of freedom. Its regular energy levels are described by

$$
 \Omega(r,A,E)\cdot J+U(q,A,E)=0.
$$

Here $J$ are planar angular momenta, $r$ squared configuration radii and $A$ oscillator actions. [Theorem 1 and its domain assumptions](proof.md#1-the-class-and-the-results) give approximation in the uniform norm on **all** of $D$, with arbitrary prescribed finite Taylor agreement. The commuting first integrals of the approximants also extend holomorphically near $D$. Independence is generic. This includes exact resonances and mixed signature.

A four-degree-of-freedom test case has $b=c(x_1+x_2)$, $c>0$, $\beta=\sup_D|b|<1$. For $\alpha>0$,

$$
 H=(1-b)(J_1+(\alpha+r_1)J_2),\qquad
 K_N=\frac{H}{1-b^{N+1}}.
$$

The quintic $H$ is locally analytically nonintegrable. Each $K_N$ for $N\ge1$ has an explicit complete commuting family, agrees through degree $N+2$, and has error at most $\|H\|_D\beta^{N+1}/(1-\beta^{N+1})$. The full linear spectrum has repeated eigenvalues even for irrational $\alpha$.

## How to check

1. [Proof, Sections 1–3](proof.md) give the density result. Truncate in the original configuration coordinates and clear the finite set of divisors by conserved factors. Identically vanishing divisors give additional invariant monomials.
2. [Section 4](proof.md#4-proof-of-theorem-2) gives a necessary convergence condition, also sufficient when the supported base-resonant weights span at most one direction. Sections 5–6 prove the example and a dense but meagre result for an infinite-dimensional family of potentials.
3. For optional exact finite checks, run the following from the directory containing this file with Python 3. No packages are required.

~~~sh
python -B verify.py
~~~

Compare with [check_output.txt](check_output.txt). The checks evaluate brackets and ranks with rational arithmetic at two points of the complexified phase space, test the pole calculation for small orders, and include negative controls. They are independent of the argument for convergence or divergence. Physics Commons assigns expert review and supplies no checker for this problem. The [work log](log.md) records the scope of the checks.

## Scope and sources

The class already has conserved squared radii and oscillator actions. The nontrivial examples start in four degrees of freedom. The general [Physics Commons problem PC-10229](https://openrsi.foundation/openrsi-physics/commons/p/PC-010229/) remains outside the result.

- [Fayad, Paradela, Saprykina and M.-Seara, arXiv:2609.03722v1](https://arxiv.org/html/2609.03722v1), Sections 1–2, explain the density question and the role of the error domain.
- [Krikorian, Fields Institute, 18 September 2026](https://www1.fields.utoronto.ca/talks/approximation-real-analytic-Hamiltonians-locally-integrable-ones), announces approximation at a Diophantine, Kolmogorov-nondegenerate elliptic point. Our proof uses no announced theorem.
- [Sergyeyev and Błaszak, arXiv:0706.1473v4](https://arxiv.org/pdf/0706.1473v4), Proposition 1, provides the background on the generalized Stäckel transform. The needed bracket and rank identities are proved directly.
- [Zung, Annals of Mathematics 161 (2005), 141–156](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n1-p04.pdf), Theorem 1.1, is used for the necessary condition and the resulting nonintegrability statements.

Prepared with OpenAI Codex, GPT-6.3 Astra (xhigh).
