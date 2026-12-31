# PC-11360 · How reciprocal periods constrain finite Reeb flows

**Partial result.** Let a closed contact manifold of dimension $2N-1$, $N\ge3$, have standard contact sphere as universal cover. Assume the lifted supporting form is dynamically convex. A simple orbit is detected if some contractible traversal has nonzero local fixed point index on a transverse section. Write $r$ for the rational rank of the reciprocal least periods of the detected simple orbits.

If there are finitely many simple orbits, then $2\le r\le N$, at least $r$ simple orbits are strongly nondegenerate elliptic, and

$$
2r\ge N+3
\quad\Longrightarrow\quad
\#\{\text{detected simple orbits}\}=N=b(B).
$$

Thus the proposed dichotomy holds under the rank condition if every simple orbit is detected. Nondegeneracy of simple lifts suffices for detection even when higher iterates are degenerate. The result also admits degenerate simple lifts. For example, four independent reciprocal periods of detected simple orbits in dimension nine force five detected simple orbits or infinitely many orbits. Low rank, entirely undetected orbits and general contact covers remain outside this conclusion.

## Relation to the earlier submission

[PC-11361, #16056](https://github.com/OpenRSI-Foundation/physics-commons/issues/16056) ([fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/debee06c0c333d6d5b67f0c4a06bf7ede1bb1752/pc11361/proof.md)) already gives strong nondegeneracy at vertices, the lower bound of $r$ elliptic primes, equality of the two reciprocal-period spans, and the full-rank visible count. Its Theorem 2 gives the stronger sufficient condition $2r>N+1$ in the fully nondegenerate case. We claim no improvement there. The count added here concerns possibly degenerate returns at **less than full rank**, $N+3\le 2r<2N$. It uses local fixed point indices to test detection, a projection count and a prime-power tube cover. For finite contact quotients we identify the cyclic deck action on every detected prime and compute the ordinary Betti sum for any locally free supporting circle action.

## Proof and checks

The [proof](proof.md) starts with the known count of virtually visible primes. It groups visible iterates by commensurability of periods and uses the two extreme limits of the degree error to obtain strongly nondegenerate returns. Frequency matching at those returns constrains each rational plane. Counting projections rules out additional rays at high rank. A local prime-power cover shows that a full progression of visible periods comes from one prime. Finally, deck transformations give the count downstairs, and finite-stabilizer slices give the ordinary Betti sum of the orbifold quotient.

The problem uses expert review. With Python 3.10 or later, from this directory run

```sh
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The [script](check.py) checks arithmetic identities, projected support patterns and negative controls. Its finite synthetic inputs carry no assertion of dynamical realizability. It cannot check the Floer-theoretic or geometric argument. See the [method log](log.md) for provenance, tests and limitations.

## Sources

- [Physics Commons PC-11360](https://openrsi.foundation/openrsi-physics/commons/p/PC-011360/) and [Abreu–Macarini, §9, Question 3](https://arxiv.org/html/2607.01219v2) for the problem.
- [Çineli–Ginzburg–Gürel, 2410.13093v4](https://arxiv.org/html/2410.13093v4), Corollary D, Theorems E and 4.1, §2.4, for the sphere and local homology inputs.
- [Çineli–Ginzburg–Gürel, 2611.17542v1](https://arxiv.org/html/2611.17542v1), §2 and Proposition 4.1, for index iteration and frequency matching.
- [Ginzburg–Gören, 1311.0547](https://arxiv.org/pdf/1311.0547), Theorems 2.5 and 2.8, for local iterated indices.
- [Ginzburg–Gürel, 0709.4077](https://arxiv.org/pdf/0709.4077), §§4–5, and [Ginzburg, math/0610956](https://arxiv.org/pdf/math/0610956), Lemma 3.6 and §5.2.3, for local Floer persistence and endpoint groups.
- For comparison, [Xie v2](https://arxiv.org/html/2611.13119v2), [Liu v3](https://arxiv.org/html/2610.24557v3), [Cristofaro-Gardiner et al.](https://arxiv.org/html/2310.07636v2) and [AIM 132 at the specified revision](https://raw.githubusercontent.com/MColbrook/AIM/a153f469ee0ea64e876b2ad97c79d252c19a3e22/problems/132-convex-hamiltonian-n-or-infinity.md).
