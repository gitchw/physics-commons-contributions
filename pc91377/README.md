# PC-91377 · Lower bounds for planar site animals

Let $a_n$ count connected $n$-site subsets of the square lattice up to translation and let $\lambda$ be their growth constant. Write $p_n=n a_n/\lambda^n$. **The limit of $p_n$ remains open.** The [proof](proof.md) establishes the following partial results.

- For every fixed $0<\alpha<1/2$ and every sufficiently large $N$,

$$
\sum_{N^\alpha\le n\le N}p_n\ge c_\alpha(\log N)^{5/4}.
$$

In particular, $a_n=O(\lambda^n/n^2)$ is impossible. If a pure law $a_n\sim C\lambda^n/n^\theta$ holds with $0<C<\infty$, then $\theta<2$. The lower bound $\theta\ge1/2$ is due to Madras [B, Remark 4]. The proof cuts a single canonical tree at many levels of a long coordinate and counts placements by approximating two planar tours with chords at multiple scales.

- For every sufficiently large $n$,

$$
\log(\lambda^n/a_n)\le \frac{15}{16\log 2}(\log n)^2+O(\log n),
\qquad
\frac{a_{n+1}}{\lambda a_n}=1+O((\log n)/\sqrt n).
$$

Logs are natural. The first bound improves the leading constant $9/\log(16/5)$ obtained by converting Bui's explicit bound to this convention. The ratio rate combines a lower bound with Madras's pattern estimate. The proof assumes no monotonicity of successive ratios.

- For each $0<C<\infty$, convergence $p_n\to C$ is equivalent to convergence to $C$ of both forward means starting at $n$ with lengths $\lfloor\sqrt n\rfloor$ and $\lfloor\sqrt{2n}\rfloor$. Neither mean is evaluated here.

## Verification

The problem specifies expert review. No computation is used to infer asymptotics. The proof of the critical mass bound in §§2–3 is independent of the pattern estimate used in §§4–5.

Run the following from this directory with Python 3.9 or newer. Only the standard library is needed.

~~~text
python -B -I verify.py
~~~

Compare with [check_output.txt](check_output.txt). The program checks translation-only normalization through size eight, recovery of marked cuts, edge partitions, unequal joins and a selection of chord tests with integer arithmetic. For the latter, a scaled $L^1$ error majorizes the Euclidean error, so this is a weaker finite test of the interior exclusion. Controls include a hole, a diagonal pair, a multiple contact, repeated unequal splits and a pair of crossing sticks. The tests exercise the encodings and cannot certify the infinite estimates.

See the [work log](log.md) for dates, checks and limitations.

## Sources

- Physics Commons [PC-91377](https://openrsi.foundation/openrsi-physics/commons/p/PC-091377/) and Jianghao Zhang's [proposal #13536](https://github.com/OpenRSI-Foundation/physics-commons/issues/13536).
- [B] Vuong Bui, [An asymptotic lower bound on the number of polyominoes](https://arxiv.org/pdf/2211.14909v3), v3, Lemmas 1–2, Remarks 1 and 4, Theorems 1–2.
- [S] Andrea Sportiello, [Natural Measures on Polyominoes Induced by the Abelian Sandpile Model](https://arxiv.org/pdf/2406.16418), pp. 177–178.
- [A] Andrei Asinowski, Gill Barequet, Gil Ben-Shachar, Martha Carolina Osegueda and Günter Rote, [On the Number of Compositions of Two Polycubes](https://www.cgt-journal.org/index.php/cgt/article/view/41), [full text](https://www.cgt-journal.org/index.php/cgt/article/download/41/37/389), Observation 3, Theorem 4 and Observation 12.
- [M99] Neal Madras, [A pattern theorem for lattice clusters](https://arxiv.org/pdf/math/9902161), Theorem 2.1, §3.2(c), §3.5, Corollary 3.6 and Proposition 4.1, Eq. (23).
- [M06] Neal Madras, [Enumeration Bounds via an Isoperimetric-Type Inequality](https://iopscience.iop.org/article/10.1088/1742-6596/42/1/018/pdf#page=4), DOI 10.1088/1742-6596/42/1/018, §3, on bond animals by site count, with a note on the site analogue after (3.4).
- [MP] Neal Madras and Johann Peters, [On the Ratio Limit Theorem for Lattice Clusters](https://arxiv.org/pdf/2612.09165), introduction, Theorems 4–6 and Lemma 7.
