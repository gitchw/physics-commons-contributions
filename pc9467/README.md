# PC-9467 · Exact symplectomorphisms between flexible fillings

**Partial result.** Let Y be a closed connected cooriented contact manifold of dimension 2n−1 ≥ 5 admitting a subcritical Stein filling. Any two flexible Weinstein fillings of Y have exact symplectomorphic completions. The map Φ satisfies Φ<sup>∗</sup>Λ₁ − Λ₀ = dH for a global function on the completed source. There is no restriction on the fundamental group or first Chern class. Two examples in [the proof](proof.md) show why allowing index n−1 matters.

For **every exact filling** of this Y, the map from the boundary on fundamental groups is surjective with perfect kernel. When it is injective we also obtain a smooth comparison of completions carrying a homotopy of nondegenerate forms. The proof of the exact symplectomorphism uses flexibility. [The full problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009467/) allows more general fillings and boundaries.

## Method and sources

We apply [BGZ's degree-one construction](https://arxiv.org/abs/1607.03310) to [local coefficient systems](https://nyjm.albany.edu/m/2025/6v.pdf) on the compact target. This gives the boundary isomorphism up to degree n−1, including the endpoint for a competitor with critical handles. Translation in a [split model](https://arxiv.org/abs/math/0204351) controls the two-form on a copy of the reference domain. A [smooth inverse h-cobordism](https://arxiv.org/abs/1212.5618) permits passage to completions without requiring vanishing Whitehead group. The [flexible Weinstein manifold theorems](https://arxiv.org/abs/1305.1635) then supply the exact map. See [§6 of the proof](proof.md#6-comparison-with-earlier-work) for comparisons and [log.md](log.md) for the method record.

## Reproduction

This is an expert-review problem. Read [proof.md](proof.md) for the argument. Run the auxiliary checks from this directory with Python 3.8 or later and its standard library.

```console
python -B -I -S verify.py
```

Compare stdout with [check_output.txt](check_output.txt), allowing for line endings. The script checks arithmetic in the cyclic group ring, degree ranges, and elementary pullback and period calculations. Its negative controls illustrate three distinct risks.

- The two-term complex over ℤ[C₅] with differential 2−t becomes acyclic after augmentation, yet its regular matrix has determinant 31. Ordinary coefficients can miss an obstruction.
- The injective integral differential given by multiplication by two has a transpose with nontrivial cokernel. Vanishing top homology alone does not imply the needed cohomology vanishing.
- On the cotangent cylinder with base ℝ/ℤ, unit translation of momentum preserves the symplectic form but changes the primitive by a one-form of period one. The primitive conclusion in CE Proposition 4.4 matters.

These controls are not counterexamples to the conjecture. No finite test here certifies a geometric theorem.
