# PC-1580 | Return widths and one-dimensional limits

**Partial result.** For every tower in the question, each physical phase of a compact aperiodic invariant set has diameter at least $e^{-o(R)}$ at period $R$. The corresponding closed return disk has width at least $|b|^R e^{-o(R)}$ in **every** direction. These conclusions use no straightening or bounded period ratios.

A second estimate controls what survives after normalization. In orthonormal coordinates let $T=f^R=(P,q)$. On a single inverse branch of $(q,y)$ use the same affine rescaling on both coordinates. Suppose the physical box lies in the disk, contains the entire selected invariant phase, and returns into itself. For the normalized return $(r(s,t),s)$ on a fixed rectangle,

$$
\int |r_t|\,ds\,dt \le |b|^R e^{o(R)}.
$$

Consequently every $C^1$ limit on that rectangle is $(g(s),s)$ with zero entropy and **exactly** the least periods $1,2,4,8,\ldots$. This also rules out collapse to a finite-period interval map with neutral cycles.

[The proof](proof.md) gives a sufficient test for obtaining a convergent sequence. It uses a bound on the inverse branch derivative, trapping along one horizontal slice, and a scalar distortion bound there. Under the test every sufficiently deep selected return is Hénon-like on a common turning region, and some subsequence converges in $C^1$ to a map with a quadratic turn. Section 6 distinguishes testing the original disks from testing smaller boxes. Section 7 constructs the centered chart and its equivalent companion representative.

**Open part.** We have not constructed the requisite branches or established the test for all PC-1580 parameters. The integral estimate by itself allows concentration of derivatives. There is no claim of a unique renormalization limit or a verified new parameter family.

## How to check

Read Sections 2–3.1 for the matrix estimate and the physical widths. The thin-strip argument uses recurrence for the squared return, followed by interpolation on an entire projected interval. Sections 4–5 prove the period obstruction and integral bound. Sections 6–7 give the conditional convergence proof and comparisons.

The problem uses expert review. The optional [finite checks](check.py) use the Python standard library. Run from this directory with

```text
python -B -I check.py
```

Compare with [the recorded output](check_output.txt). Tests cover constants, determinant identities, inverse differentiation, interpolation and six negative cases. They do not certify a parameter, a tower or the limiting arguments. The [methods log](log.md) records the source checks and test environment.

## Sources

- [Physics Commons, PC-1580](https://openrsi.foundation/openrsi-physics/commons/p/PC-001580/) and [the original Question 8](https://armj.math.stonybrook.edu/html-articles/Files-2015-2024/23-70/index.html).
- [Crovisier, Pujals and Tresser](https://arxiv.org/pdf/2005.14278), Theorem B, Question 12 and the proof of Proposition 23. [Katok](https://www.numdam.org/item/PMIHES_1980__51__137_0.pdf), proof of Theorem 4.2 and Corollary 4.1.
- [Li and Ye](https://doi.org/10.1017/S0004972700032809), Theorem A. [Misiurewicz and Zgliczyński](https://ww2.ii.uj.edu.pl/~zgliczyn/papers/entropia/entr.pdf), Section 3. [Ruette](https://arxiv.org/pdf/1906.03649), Section 1.
- [Catsigeras, Gambaudo and Moreira](https://webiie.fing.edu.uy/sites/default/files/biblio/28914/catgammor1994preprint.pdf), Section II. [De Carvalho, Lyubich and Martens](https://arxiv.org/pdf/math/0508477), Section 4.
- Crovisier, Lyubich, Pujals and Yang on [unicritical dynamics](https://arxiv.org/pdf/2401.13559) and [a priori bounds](https://arxiv.org/pdf/2411.13624). [Yang](https://arxiv.org/pdf/2411.08317), Sections 2 and 3.
