# PC-14990 · Escaping points for doubly parabolic Baker domains

[Physics Commons PC-14990](https://openrsi.foundation/openrsi-physics/commons/p/PC-014990/) asks for a finite boundary point escaping under every iterate of the original map in the sense that $|f^n(z)|\to\infty$.

**Partial result.** Let the return map $F=f^p$ on the periodic Baker domain have zero limiting hyperbolic step. If $F$ commutes with a nonzero translation and its finite singular values form finitely many classes modulo that translation, the boundary contains **uncountably many pairwise disjoint unbounded connected sets of finite escaping points**, all inaccessible from the domain. The degree can be finite or infinite.

This applies to the lifts of immediate parabolic basins at zero for $w\mapsto w\exp(-P(w))$, with $P$ any nonconstant polynomial vanishing at zero. The lifted map is $z\mapsto z+P(e^{-z})$. Taking $P(w)=c w(1-w)^2$ for $c>0$ gives a boundary containing a finite postsingular parabolic fixed point.

[Read the proof](proof.md) · [Work log](log.md)

## How to check the result

1. In Section 2 check the two inverse branches on a single region bounded by a curve in the domain with both ends going to infinity. Disjoint images and a finite-area metric give a finite limit for almost every binary sequence. The probability is on codes. It makes no harmonic-measure assertion.
2. Each nested intersection contains that limit and infinity. Every other finite point in it escapes, since a bounded subsequence of its orbit would force equality with the limit. Boundary bumping gives an unbounded connected set of such points. The bounded-gap argument covers the complete orbit under $f$.
3. Sections 3 and 4 give separate sufficient conditions **without translation symmetry**. In finite degree $d$, a failure of existence would require at least $d^{m-1-r}$ singular values of $F^m$ in every bounded-interval sector of level $r$, for every $m\ge r+1$. In infinite degree, a strip avoiding the singular values in domain coordinates supplies infinitely many disjoint candidate regions for $F^3$. One such region free of its singular values suffices.
4. Section 5 proves that the symmetry assumptions supply the required regions. Section 6 checks the lifts and the explicit failure of strong postsingular separation.

The proof is analytic. No numerical data, custom software or checker is needed. No density, dynamic rays, classification of all accessible points, or solution for unrestricted Baker domains is claimed.

## Sources and comparison

* **[RS]** Rippon and Stallard, [Boundaries of univalent Baker domains](https://arxiv.org/pdf/1411.6999), introduction and Theorem 1.1. They ask the existence question and treat univalent domains. Zero step excludes a univalent automorphism.
* **[BR]** Bergweiler and Rempe, [The Escaping Set in Transcendental Dynamics](https://link.springer.com/article/10.1365/s13291-025-00300-1), Question 6.40 and Theorem 6.27. The proof uses the latter result of Bargmann on density of accesses to infinity. See also Jové's [doctoral thesis](https://diposit.ub.edu/server/api/core/bitstreams/b220aea3-0a98-49ba-971f-c7d73a85785f/content), introduction, p. 3, for the open question.
* **[BFJK]** Barański, Fagella, Jarque and Karpińska, [Escaping points in the boundaries of Baker domains](https://arxiv.org/abs/1511.02897v1), Theorems A and B and Section 2. Their finite-degree zero-step result gives harmonic measure zero for escape. The present construction finds exceptional points.
* **[JF]** Jové and Fagella, [Boundary dynamics in unbounded Fatou components](https://arxiv.org/abs/2307.11384v2), Sections 3–5 and Theorem D. Their density theorem requires recurrence and strong postsingular separation. We use the conformal boundary theory, with two inverse branches on one region for a single iterate. The example in Section 6 violates separation.
* **[FH]** Fagella and Henriksen, [Deformation of entire functions with Baker domains](https://diposit.ub.edu/server/api/core/bitstreams/076be813-e4c0-4444-9761-f952fcdf9722/content), Examples 3 and 4. The lifting construction and finite-degree models predate this result.
* Fagella and Jové, [A model for boundary dynamics of Baker domains](https://link.springer.com/article/10.1007/s00209-023-03245-2), Theorems A and C. They obtain much finer ray and accessibility information in the degree-two exponential model. The present theorem treats a larger family with weaker geometric conclusions.
* **[JP]** Jové and Pawelec, [Distributional limit theorems for the boundary dynamics of Baker domains](https://arxiv.org/abs/2605.05184v2), Sections 3 and 5, especially Section 5.4. Their regions between accesses and their examples of expanding lifts are relevant here. Our argument permits arbitrary polynomial coefficients subject to $P(0)=0$ and nonconstancy, without an expansion hypothesis along the entire boundary.
* Jové, [Periodic boundary points for simply connected Fatou components of transcendental maps](https://link.springer.com/article/10.1007/s00208-025-03170-1), Theorem A, concerns periodic points. These do not give escaping orbits. Her [Boundaries of hyperbolic and simply parabolic Baker domains](https://doi.org/10.1017/etds.2026.10394), including Example 4.6, studies positive-step types.
* The adjacent [PC-14991 submission #9463](https://github.com/OpenRSI-Foundation/physics-commons/issues/9463) by Denis Titov, [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/81b537a0d8cc7ffd0e0b623ac6f331061d323a8f/pc-14991-baker-boundary/proof.md), addresses positive step via boundary convergence and area estimates. Its theorem is not used here. The area estimate in Section 2 uses disjoint inverse images and a logarithmic metric for a different probability space.
