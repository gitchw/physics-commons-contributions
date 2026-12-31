# PC-8607 | Linear growth of the compact TT index on finite covers

**Partial result.** Fix a connected, smooth, complete, oriented, noncompact, nonflat Ricci-flat four-manifold without boundary with finite curvature energy and infinite fundamental group. On every connected degree $n$ Riemannian cover $Y$, the index of the question's quadratic form on smooth compactly supported transverse-traceless tensors satisfies

$$
a n-C \le i_c(Y) \le A_1 n
$$

for positive $a,A_1$ and finite $C$ depending on the base. The result also applies under quadratic curvature decay. In particular all sufficiently large covers are unstable, including those of Ozuch's periodic hexagonal example. Infinite-sheeted covers have infinite compact TT index, though their ends may fall outside PC-8607.

The [proof](proof.md) combines the Kasner end theorem of Li and Zhang with a slowly varying perturbation on a cyclic cover. A boundary term gives the negative sign. A separate scalar equation controls the part lost when passing to the stability form. A fourth-order TT operator then produces compactly supported perturbations that can be placed on disjoint regions of other covers. A Fourier estimate gives the matching upper bound.

The compact TT directions have finite quadratic form under any of the usual decay conventions. The result excludes a family of possible counterexamples to local hyperkähler rigidity. It leaves the original base metric, small covers and the general implication open. Local parallel triples need no choice of global spin structure.

## Reproduction

Read Sections 2–6 of the proof for the lower bound and Section 7 for the upper bound. From this directory run

```sh
python -B verify.py
```

Compare with [check_output.txt](check_output.txt). The [local verifier](verify.py) uses only Python's standard library. It reconstructs the coordinate connection and curvature from metric derivatives, checks the normalized mode identity and flux with rational polynomials, checks the full constant-mode sum of squares, and tests five sign or omission errors. The choice $r=A_0=1$ in the check uses the scaling factors extracted in the proof. The calculation does not test analytic estimates, classify ends, or run an official checker. PC-8607 has expert review only.

See the [methods log](log.md) for versions, searches and the scope of verification.

## Source guide

- [Physics Commons, PC-8607](https://openrsi.foundation/openrsi-physics/commons/p/PC-008607/) gives the question and the expert-review standard.
- **LZ**. Mingyang Li and Ruobing Zhang, [On the structure and asymptotic geometry of gravitational instantons](https://arxiv.org/html/2612.10407v3), v3, 30 December 2026. See §1.1, Theorem 1.2, §5.1.1, Theorem 10.1, Corollary 10.2 including (10.5), and (A.5). The end and group reductions rely on this preprint.
- **Hex**. Tristan Ozuch, [Positive Einstein metrics on infinitely many four-manifolds](https://arxiv.org/html/2610.08052v1), Theorem 7.5, Lemma 7.9 and §7.2.3. Source of the hexagonal example and the periodic geometry.
- **O**. Tristan Ozuch, [Stability of gravitational instantons with a bounded Killing vector field](https://arxiv.org/html/2608.31008v1), Question 1.1, (1)–(2), Theorems 1.2 and 1.10, Proposition 2.1 and §5.2. Source of the question, sign convention and comparison with bounded-field ALF and static cases.
- **TT**. Erwann Delay, [Une machine à tenseurs TT sur les variétés d’Einstein](https://comptes-rendus.academie-sciences.fr/mathematique/articles/10.5802/crmath.404/) and [Natural potentials for TT tensors, divergence-free symmetric tensors and linearised relativistic initial data](https://arxiv.org/abs/2611.09303). Background on the differential operator for producing TT tensors. Its Ricci-flat normalization is verified directly in the proof.
- **Del**. Erwann Delay, [Compactly supported instability of Riemannian Schwarzschild–Tangherlini metrics](https://arxiv.org/pdf/2610.13507), §8. Precedent for cutting off a potential before applying the TT operator.
- **LS**. Mingyang Li and Song Sun, [Geometry of gravitational instantons](https://arxiv.org/html/2606.10443v1), §§6 and 7.6. Survey and stability context.
- **AL**. Bernardo Araneda and James Lucietti, [All toric Hermitian ALE gravitational instantons](https://arxiv.org/html/2510.09291v2), Theorem 1.2. Comparison with the toric Hermitian ALE case.
- **ADN**. Lars Andersson, Mattias Dahl and Gustav Nilsson, [On the toric Bando–Kasue–Nakajima conjecture](https://arxiv.org/html/2611.21430v1), Theorems A and 5.4. Comparison with toric ALE metrics with a restricted group at infinity.

The cited classification and construction results are used as published preprint statements. The novelty claim concerns the cover instability and index estimates. The searches do not establish exhaustive priority.
