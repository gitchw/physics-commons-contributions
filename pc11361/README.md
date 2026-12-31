# PC-11361 · Reciprocal periods and nondegeneracy

**Partial result for dynamically convex finite Reeb flows.** On the standard contact sphere of dimension $2n-1$, let $r$ be the rational rank of the reciprocal periods of primes having at least one iterate with nonzero rational local symplectic homology. We prove that at least $r$ primes are irrationally elliptic and nondegenerate at every iteration. A convex hull of period data identifies the individual primes and can certify more than $r$.

Three consequences address the [original question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011361/).

- With exactly $n$ primes and rationally independent reciprocal periods, all closed orbits are nondegenerate and their Conley–Zehnder indices have parity $n-1$. The same holds if all normalized columns are vertices. This also applies to finite contact quotients of the standard sphere in the problem class, with dynamical convexity tested on contractible orbits and the conclusion in every free homotopy class.
- For $r=n\ge3$ on the sphere there are exactly $n$ primes with a rationally visible iterate. Any extra prime must be degenerate on its first traversal and invisible on every iterate. In particular, first-traversal nondegeneracy and full rank suffice without an orbit count hypothesis.
- For a nondegenerate flow on the sphere, one alternating prime requires $n\ge2r$, and two or more require $n\ge3r-5$. Together with the known count bound this gives common parity if $2r>n+1$.

The [proof](proof.md) first orders simultaneous returns in opposite directions and applies a local homology endpoint theorem. Signed integer weights encode which iterates are visible. Frequency matching, projection and a Smith inequality then constrain additional primes. A separate argument bounds alternation. The theorem does not rule out primes invisible at every iteration in the general degenerate case, or settle arbitrary prequantizations.

## Checking the result

Read §§1–4 for the argument allowing degeneracy, §5 for the alternating count and §6 for the covering argument. The main inputs are [Çineli–Ginzburg–Gürel on multiplicity](https://arxiv.org/html/2410.13093v4), [Li–Liu–Wang on extremal degrees](https://arxiv.org/html/2510.06597v1), [Çineli–Ginzburg–Gürel on frequency matching](https://arxiv.org/html/2611.17542v1) and [Cristofaro-Gardiner–Mazzucchelli, Appendix A](https://arxiv.org/pdf/1901.10617). The [methods log](log.md) records the comparison with prior results.

The official review method is expert assessment. For the supplementary finite arithmetic checks run this command from the directory containing this file, with Python 3.8 or later and no third-party packages.

~~~text
python -B -S verify.py
~~~

Compare with [check_output.txt](check_output.txt). The [script](verify.py) checks a rank-three ellipsoid with four different extremal orbits, divisor expansions, signed-coordinate identities and the formal one-alternating examples. It includes negative controls. It neither verifies Floer theory nor constructs a flow with alternating primes.
