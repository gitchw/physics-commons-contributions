# PC-2423 · A generic obstruction to one source of historic behavior

[Physics Commons problem PC-2423](https://openrsi.foundation/openrsi-physics/commons/p/PC-002423/) asks about convergence of empirical measures at almost every initial point, for generic smooth diffeomorphisms and at almost every parameter of generic smooth embeddings.

**Partial result on closed surfaces.** For a residual subset of the full smooth diffeomorphism space, no positive iterate admits the folded itineraries specified by (1) of [the proof](proof.md) in any of the indicated marked models. For every compact smooth parameter manifold, a residual set of smooth embeddings avoids these maps at almost every parameter. Each local closed exceptional set has a Hausdorff dimension bound strictly below the parameter dimension for generic families of positive dimension. In a given Berger–Biebler five-parameter geometric model the parameters producing these chains have local Hausdorff dimension at most $4+d$ with $d<1$ in the parameter interior.

The chains include the sufficient criterion of Berger–Biebler, Theorem 1.32, in the moderately dissipative embedded models used in their parameter selection. Their examples have divergent empirical measures on open sets of initial conditions. The new estimate explains how the selected parameters can be dense while the mechanism is negligible in both senses of genericity. It gives **no estimate for historic behavior outside this mechanism**. In particular, the full almost-everywhere convergence questions remain unresolved here.

## How to check the result

For the direct five-parameter argument, read Sections 1, 2, 6 and 8 of [proof.md](proof.md). For arbitrary markings, Sections 3–5 construct common tests and show that the error in a test for adjacent words is bounded by a constant times the next width times the threshold at its last crossing. Section 6 sums over all words, and Section 7 passes to embeddings without interchanging category and volume.

The project specifies expert review. Run the optional checks from this directory with Python 3 using only the standard library.

```text
python -B -I -S verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The tests check finite instances and failure modes of the scale, cone, contact, counting and finite-graph arguments. They do not check dynamics on an infinite time interval or certify the proof. See [log.md](log.md) for the dated checks.

## Sources and comparison

- P. Berger, [Wild dynamics on manifolds](https://arxiv.org/pdf/2510.12929), Problem 3.2 and Theorem 3.10. The distinction between density of examples and typicality is essential.
- P. Berger and S. Biebler, [Emergence of wandering stable components](https://arxiv.org/pdf/2001.08649v2), especially Theorem B, Definitions 1.18–1.23, Theorems 1.32 and 1.44, Definition 1.45 and Section 4. Their construction supplies the geometric input. The proof here supplies the exclusion and dimension estimates.
- A. Talebi, [Non-statistical behavior via statistical instability](https://www.cambridge.org/core/journals/ergodic-theory-and-dynamical-systems/article/abs/nonstatistical-behavior-via-statistical-instability-nonstatistical-anosovkatok-diffeomorphisms/102E1000D55656F465251E64C44D555B), publisher abstract. The annulus genericity statement concerns the Anosov–Katok space.
- O. Costa and M. Poletti, [Emergence of partially hyperbolic skew-products with circle fibers](https://arxiv.org/abs/2610.20946). The convergence result concerns a skew-product class.
- S. Kiriki and T. Soma, [Takens' last problem and existence of non-trivial wandering domains](https://arxiv.org/pdf/1503.06258), Theorem A, and P. G. Barrientos, [Historic wandering domains near cycles](https://arxiv.org/pdf/2103.11964). Their density statements do not supply the two quantifiers of PC-2423.
- S. Kiriki, Y. Nakano and T. Soma, [Pluripotency of wandering dynamics](https://arxiv.org/pdf/2404.00337), and T. Soma and S. Tomizawa, [C¹-robust strong pluripotency for blender-horseshoes](https://arxiv.org/pdf/2608.22784), Definition 2.1. In the latter definition the realization is allowed to occur at a nearby map.

The first two papers provide the problem context and mathematical input. The other papers delimit related results. Codex assisted with research, proof development, writing and testing. This is a candidate for expert review.
