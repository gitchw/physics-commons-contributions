# When is a Diophantine torus conjugacy smooth?

**[PC-15841](https://openrsi.foundation/openrsi-physics/commons/p/PC-015841/) · Partial result · Expert review**

Let d ≥ 2 and let a homeomorphism h conjugate a smooth diffeomorphism f of ℝᵈ/ℤᵈ to translation by α. Assume dist(k · α, ℤ) ≥ γ |k|^(−t) for every nonzero integral k, for some γ,t > 0.

**The proposed theorem makes the following conditions equivalent.**

- The given h is a smooth diffeomorphism.
- It is quasiconformal, with any finite bound. In particular a bi-Lipschitz or C¹ diffeomorphic conjugacy suffices.
- At one point y the ratio of largest to smallest singular value of Dfⁿ(y) is bounded uniformly over all n ≥ 1.
- On a nonmeagre set of centers the limsup, as the radius goes to zero, of the largest to smallest image radius under h is finite. The bound may depend on the center. The same criterion works with h⁻¹.

The original f can be far from any translation. The missing case is an arbitrary topological conjugacy. A counterexample would have unbounded derivative distortion along every forward orbit and infinite upper linear dilatation on a residual set for both coordinate maps. Nonmeagre refers to Baire category.

## How to read the proof

[Sections 2–5](proof.md#2-coordinates-and-smoothing) give an affine approximation criterion and the direct C¹ case. Approximate h⁻¹ on small balls by invertible affine maps, measuring the error after undoing the linear part. Successive changes of coordinates smooth the remaining conjugacy. Equations (7) and (12) control the geometry and the error at the next scale. Only then does (14) use the Diophantine inequality to make the smooth corrections summable.

[Sections 6–7](proof.md#6-one-orbit-and-quasiconformality) derive the criterion from weaker assumptions. The derivative test uses averages of lifts and the degree formula. The quasiconformal case uses a continuous invariant conformal structure and compactness of normalized rescalings. [Section 8](proof.md#8-checks-on-the-scope) gives boundary examples, compares existing results and lists the references, including the global questions of [Fayad and Krikorian](https://webusers.imj-prg.fr/~bassam.fayad/ICM_FayadKrikorian-cor.pdf) and [Gogolev](https://mathoverflow.net/questions/58546/rigidity-of-diophantine-torus-translations).

## Reproduction

In this directory run the following with Python 3.13 and its standard library. No network access or installation is needed.

```text
python -I -B -S check.py
```

Compare the output with [check_output.txt](check_output.txt), allowing platform line endings. Each REJECT line identifies a deliberately false assertion. Tests use rational arithmetic for a finite-order kernel, local polynomial compositions, highly anisotropic coordinate changes and boundary examples. For smooth torus iterates with variable Jacobian, centered differences are compared with analytic endpoint derivatives. The script reports finite checks only. The problem has no official checking program. The proof, including its limiting arguments, requires expert review.

See [log.md](log.md) for the dated methods and verification record. The work was AI-assisted. No session export is included.
