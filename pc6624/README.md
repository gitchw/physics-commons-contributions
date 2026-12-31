# Saddle density from one-sided quasi-contraction

Partial result for [Physics Commons PC-6624](https://openrsi.foundation/openrsi-physics/commons/p/PC-006624/). Throughout, J is the intersection of the two bounded-orbit boundaries. J* is the closure of saddle periodic points.

**Result.** For any compact coefficient family of complex Hénon compositions of fixed multidegree and degree product d, with all factors invertible and degrees preserved, there is a common β strictly between 1/d² and 1. Either of the following gives J = J*.

- Quasi-contraction and |det Df| ≤ β.
- Quasi-hyperbolicity and |μₛ(p)| ≤ βⁿ for every saddle of least period n, where μₛ is the stable return multiplier.

In particular 1/d² itself works in both tests. There is a neighborhood of every map with |det Df| = 1/d² where **every quasi-contracting member** has equality. The second test also applies to conservative maps. Neither test requires a dominated splitting. The width of the enlargement is nonconstructive. We do not give a specific new tangency parameter or settle the unrestricted conjecture.

The [proof](proof.md) treats degenerating stable charts by passing to a minimal invariant set. An energy identity forces a radial lower bound on the growth of the squared escape function. The only equality profile has a smooth slit, excluded by transversal rigidity. Normalizing by an angular square mean makes this improvement uniform on compact coefficient families. A triangular derivative estimate rules out a bridge in the first case. Closing a near return would produce a saddle violating the second test.

## What is established in the literature

- [Smillie, notes by Buzzard, following Theorem 14.2](https://arxiv.org/pdf/math/9602211) asks about equality in general. [Dujardin, Main Theorem](https://arxiv.org/pdf/1806.10917) proves it for uniform hyperbolicity on J*, including the conservative case.
- [Guerini–Peters, v2](https://arxiv.org/pdf/1706.00220v2) give the unbridged criterion in Theorem 5.1. Theorem 4.3 and Corollaries 5.8–5.9 use the strict substantial-dissipation bound. Their introduction also discusses quasi-contraction. See [proof §1](proof.md#1-result) for the precise comparison. The new margin and the periodic multiplier criterion are separate from that discussion.
- [Radu–Tanase, Corollary 12.9.1](https://arxiv.org/pdf/1411.3824) treats their small-Jacobian semi-parabolic family. [Lyubich–Peters, Theorem 1.1](https://arxiv.org/pdf/1712.05823) assumes substantial dissipation and domination on J.
- The [2024 problem list, §6.2, Question 21](https://armj.math.stonybrook.edu/html-articles/Files-2015-2024/23-70/index.html) asks for all quasi-hyperbolic maps. [Boyd–Wolf, Theorem 1.1](https://arxiv.org/pdf/2608.01517) addresses computability. We do not infer density of saddle points from computability.
- Additional proof inputs are [Bedford–Guerini–Smillie](https://arxiv.org/pdf/1601.06268v2), [Berger–Dujardin](https://arxiv.org/pdf/1409.4449v1) and [Cantat–Dujardin](https://arxiv.org/pdf/2411.10339v1). The statements used are specified in [proof §2](proof.md#2-inputs-and-notation-for-charts).

## Reproduce the auxiliary checks

Use Python 3.10 or later with the standard library. Run in this directory.

    python -B -I -S check.py

Compare the output with [check_output.txt](check_output.txt), allowing for platform line endings. Read [log.md](log.md) for scope and checks. The script evaluates harmonic-sector profiles, rational derivative products, synthetic multiplier data, two fixed saddles of one conservative map, and closing estimates. The test constants are illustrative and do not estimate β for a Hénon family. Lines labeled NEGATIVE demonstrate failure of proposed shortcuts. The problem requires expert review. No finite check proves the theorem or certifies an all-period hypothesis.

Prepared with AI assistance in Codex. Public mathematical sources are linked above.
