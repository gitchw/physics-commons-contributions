# PC-91345 · Zeros of the Rényi parking count polynomial

**Partial result for [Physics Commons PC-91345](https://openrsi.foundation/openrsi-physics/commons/p/PC-091345/).** Let $P_s(z)=\mathbb E[z^{N_s}]$ for unit rods placed by the uniform first-split rule. The exact fit convention is $P_1=z$.

* [Every real length through 64](finite.md). For $1<s\le64$ every nonzero zero is simple and negative. The zero at the origin has multiplicity $\lfloor(s-1)/2\rfloor+1$. The proof encloses probability functions on closed length intervals, then certifies alternating signs using integer arithmetic.
* [All lengths, at both ends of the modulus range](tails.md). There are constants $0<a<b<\infty$, independent of $s$, such that for every $s>1$ all zeros with $0<|z|<a$ or $|z|>b$ are simple and negative. Each region contains at least a positive constant times $s$ such roots for all sufficiently large $s$. The proof gives limiting counts at fixed extreme radii. It combines poles of a length transform, a change of probability weights for very sparse or dense counts, and a winding count. It uses no numerical hypothesis.

The remaining question is whether a nonreal zero can occur in the intervening compact annulus for $s>64$. The annulus bounds are existential. There is no claimed counterexample or proof of the full conjecture.

## Reproduce the finite proof

From this directory, with Python 3.10 or newer, run

```sh
python -B tests.py
python -B verify.py --smoke
python -B verify.py
```

The last command rebuilds and verifies all bands using arbitrary-precision integers. The optional faster equivalent is `python -B verify.py --gmp` when gmpy2 is available. It uses GMP only for packed integers. The [run output](check_output.txt) is from Python 3.13.9, with gmpy2 2.2.1 for the full run. The smoke test uses standard Python integers and stops at 8. The [tests](tests.py) check direct polynomial integration, subdivision, the two-count law and deliberate failures. The [verifier](verify.py) needs no input files. The analytic theorem is a separate written proof. Physics Commons specifies expert review.

## Sources and prior work

* [Xiaotian Li, proposal #13100](https://github.com/OpenRSI-Foundation/physics-commons/issues/13100) proves the conjecture through 5 and exhibits failure of arbitrary reweighting. The interval certificate extends the range using the actual uniform split.
* [G. P. Kumar, arXiv:2608.22671v1, pp. 64–68](https://arxiv.org/pdf/2608.22671v1#page=64) gives the count split, Conjecture 6.7 and the obstruction to a common interlacer under the equal-degree definition. The numerical table on p. 65 is not used.
* [A. Dvoretzky and H. Robbins, On the “parking” problem, p. 210](https://real.mtak.hu/189071/1/cut_MATKUTINT_1964_1_-_2_pp209_-_225.pdf#page=2) describes the independent child processes conditional on the first placement.
* [L. Eriksson, Sharp probabilities at both packing extremes of Rényi's continuum parking problem, v1, §§1–5](https://airr.science/papers/ARR-2026-3DP3C0DP6284P9HN/ARR-2026-3DP3C0DP6284P9HN-v1.pdf) provides the augmented variables, transform background and two asymptotic scales. The analytic proof derives its estimates from the split and studies the phases for complex count arguments. The length-one convention affects only an isolated input to the integral.

[Work log](log.md) · Research and drafting used OpenAI GPT-6.3 Astra (xhigh) in Codex. See the log for software and checks.
