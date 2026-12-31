# When a class in π₂ survives a change of filling

**Partial result for [Physics Commons PC-9469](https://openrsi.foundation/openrsi-physics/commons/p/PC-009469/).**

Let Q be a closed connected oriented spin n-manifold, n ≥ 4, with virtually abelian fundamental group and π₂(Q) ≠ 0. Its unit cotangent bundle Y = S⁎Q is ADC. The canonical filling is 1-uniruled. **Every topologically simple exact filling W of Y for which π₂(Y) → π₂(W) is nonzero is also 1-uniruled.** This includes every Weinstein filling. A counterexample in this family would have to kill every boundary sphere class.

For arbitrary fundamental groups the same conclusion for W holds if the image admits a nontrivial complex character with finite orbit under π₁(Y). In both cases π₁(Y) → π₁(W) is an isomorphism.

The proof compares a finite cover of the cotangent filling with one component over the boundary in the universal cover of W. The character on the target cover need not descend. The connecting map detects a point with a single finite action bound for the chosen filling, before selecting the convex compatible almost complex structure or the point. The resulting proper curve has genus zero and zero rational first homology.

[Proof §§5–6](proof.md) construct examples in every base dimension n ≥ 6 with π₁(Q) = ℤⁿ and π₂(Q) = ℤ². No nontrivial admissible line system exists on the original cotangent filling, and the ordinary semidilation criterion fails even on every connected finite cover. The argument does not require a computation of rational SFT planarity. It leaves the general question open.

## Review and reproduction

- [proof.md](proof.md) contains the mathematical argument. The main points for expert review are the lifted exterior comparison in §2, the uniform cutoff in §3 and the coefficient connecting maps in §6.
- [log.md](log.md) records the source review, method and checks in UTC.
- [verify.py](verify.py) is an auxiliary standard-library check. Run `python -B verify.py` from this directory and compare stdout with [check_output.txt](check_output.txt).

The script checks the integer action matrix, finite quotient characters, failure of an invariant extension, a finite model for pullback over one boundary component, the signed bar cycle of the six-torus and the direction of the grading shift. It includes negative controls. It does not compute a Floer group or certify the geometric argument. PC-9469 has expert review and no official checker.

## References

Labels follow [proof.md](proof.md). Numbering is from the linked preprints except for the published Moreno–Zhou article and the two online records.

- **Z1** · [Zhengyi Zhou, *Symplectic fillings of asymptotically dynamically convex manifolds I*](https://arxiv.org/abs/1907.09510). Question 5.14, §§2–3 and the proof of Theorem 5.4.
- **Z2** · [Zhengyi Zhou, *Symplectic fillings of asymptotically dynamically convex manifolds II – k-dilations*](https://arxiv.org/abs/1910.06132). Corollary C, §§2–3, Theorem 3.27, Remark 3.28 and Proposition 5.1.
- **MZ** · [Agustin Moreno and Zhengyi Zhou, *A landscape of contact manifolds via rational SFT*](https://msp.org/gt/2025/29-7/gt-v29-n7-p02-s.pdf). Geometry & Topology 29 (2025), Theorems 4.6 and 5.13, Proposition 5.12.
- **Mc** · [Mark McLean, *On the symplectic invariance of log Kodaira dimension*](https://arxiv.org/abs/1211.2034). Definition 2.1 and Theorem 2.2 in the linked preprint.
- **AFO** · [Peter Albers, Urs Frauenfelder and Alexandru Oancea, *Local systems on the free loop space and finiteness of the Hofer–Zehnder capacity*](https://arxiv.org/abs/1509.02455). Propositions 3 and 6, Theorems 2–4 and Corollary 2.
- **Ab** · [Mohammed Abouzaid, *Symplectic cohomology and Viterbo’s theorem*](https://arxiv.org/abs/1312.3354). Remark 4.1.2 and Corollary 6.1.2.
- **R** · [Alexander F. Ritter, *Topological quantum field theory structure on symplectic cohomology*](https://arxiv.org/abs/1003.1781). Corollary 8.2 and Remark 14.1, with the characteristic convention on p. 46.
- **AS** · [Alberto Abbondandolo and Matthias Schwarz, *Corrigendum to On the Floer homology of cotangent bundles*](https://arxiv.org/abs/1309.0148). §§2–3, spin signs and Theorem 3.1.
- **Sh** · [Shahnaz Shamim Shahul, *Exact fillings using universal covers in Floer theory*](https://arxiv.org/abs/2610.10078). Theorems 1.10–1.11 and §4.4.
- **Stacks** · [The Stacks Project, *Jacobson rings*](https://stacks.math.columbia.edu/tag/00FZ). §10.35, especially Proposition 10.35.19.
- **Neighbor** · [Physics Commons PC-9468, submission 15206, pinned README](https://github.com/TianyuCodings/physics-commons-solutions/blob/3e5d28fcea27a03c98b84579011380c0837f5178/PC-009468/README.md). Theorem C1, comparison only.

## Disclosure

An OpenAI Codex agent developed the argument, searched the literature, prepared these files and ran the auxiliary checks. The proof has not received independent expert verification.
