# PC-14429 · Fluctuations of a fixed-degree adjacency determinant

**Partial result for [Physics Commons PC-14429](https://openrsi.foundation/openrsi-physics/commons/p/PC-014429/).** Let $D$ be the adjacency determinant of a uniform simple undirected $d$-regular graph on $n$ labeled vertices, with $d\ge3$ fixed and $nd$ even. Write $L=\log|D|$ on nonsingular samples. The [proof](proof.md) gives

$$
\liminf_{n\to\infty}\frac{\operatorname{Var}(L\mid D\ne0)}{\log\log n}\ge\frac1{1000}.
$$

This spread occurs in probability as well. With $s\sim\sqrt{(\log\log n)/1000}$ as defined in Section 1, for any fixed $h>0$,

$$
\sup_x\mathbb P\{x\le L\le x+h\mid D\ne0\}
\le (1/\sqrt{2\pi}+o(1))\,h/s.
$$

In particular every interval of length $o(\sqrt{\log\log n})$ has vanishing probability uniformly in its location. The sign becomes fair and independent of the limiting uniform fractional part of $\log_b|D|$ for any fixed $b>1$. The signed local probability formula in Section 1 also covers shrinking intervals and bounds the largest nonzero atom.

## What the proof uses

A switch of two edges acts by unitary congruence on a transform of a sampled block of $A^{-1}$ and preserves a complex bordered determinant. Real orthogonal invariance to sufficient accuracy then permits averaging over a special unitary group. The phase constraint keeps track of the sign. In the inverse comparison, the columns at $|n\lambda|<1$ are matched by a congruence, avoiding any uniform bound on $1/|\lambda|$.

Sections 3–4 give the growing-tuple estimate needed for the explicit rate. Section 8 provides a second derivation of the qualitative conclusions from fixed-tuple results. The local formula averages over a random location whose distribution remains undetermined. The variance lower bound and concentration estimates concern $D$ itself. The exact fluctuation scale and the law after deterministic centering are unresolved here.

## Verification

The problem has expert review. Run the following from this directory using standard-library Python.

~~~sh
python -B -I check.py
~~~

Compare with [check_output.txt](check_output.txt). The code recomputes three graph switches over exact quadratic fields, exercises five negative controls, and checks 120 pivot moment identities. These finite checks do not verify the probabilistic proof. See the [methods log](log.md) for the scope of the checks.

## Sources

* [Vu, Recent progress in combinatorial random matrix theory](https://arxiv.org/abs/2005.02797v1) poses the determinant problem.
* [Huang, McKenzie and Yau, Ramanujan Property and Edge Universality of Random Regular Graphs](https://arxiv.org/abs/2412.20263v2) supplies rigidity for the coarse-scale discussion.
* [He, Huang and Wang, Bulk universality of random regular graphs](https://arxiv.org/abs/2610.08127v2) supplies the spectral, star, profile-counting and entropy inputs and the two-edge switching framework. See Sections 1 and 3–5 of the proof for precise dependencies.
* [Lee, Mesoscopic eigenvalue statistics for random regular graphs](https://arxiv.org/abs/2611.09215v1) gives the smooth-test comparison.
* [Lei, Singularity of random regular graphs](https://arxiv.org/abs/2612.20674v1) bounds exact singularity.

The proof and checks were developed with OpenAI Codex. The result requires mathematical review.
