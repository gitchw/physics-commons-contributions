# PC-91593 · Quantum state redistribution with feedback

**Partial result for [Physics Commons PC-91593](https://openrsi.foundation/openrsi-physics/commons/p/PC-091593/).** For a class allowing entanglement across the reference and Bob's final system, free feedback and preshared entanglement attain the non-signalling strong-converse exponent at every rate. The general case remains open.

## What is proved

For each block let m be the worst-case forward bit budget and M = 2^m. With squared fidelity against the pure target after averaging all branches,

```text
f_NS / (4 − 2/M) ≤ f_EA ≤ f_NS .
```

The class requires a common direct sum on R. Initially RB is a mixture of normalized identities on reference sectors tensored with basis labels at Bob. Finally R(BC) is a mixture of orthogonal normalized projectors within reference and output sectors. Each normalized projector has both sector marginals maximally mixed. The weights, sector dimensions and ranks may vary. [Proof, Sections 1–5](proof.md) gives the precise conditions, including compatibility of the two marginals.

The converse tests a compressed Choi inequality and bounds coherent interference by a scalar allocation. For achievability Bob prepares quantum ports controlled by his input. Alice uses a weighted square-root measurement and sends one classical port index. Backward teleportation lets her erase the old label coherently. Applying the comparison once to the block with m = floor(nr) costs at most 2/n in normalized negative log fidelity.

- [Section 6](proof.md#6-evaluation-by-types) gives a single-letter minimization over four finite labels.
- [Section 7](proof.md#7-strict-feedback-advantage-below-threshold) treats the erased-letter example of Singh and Wilde and a quantum version with ranks three and one. In the latter the common exponent is the minimum over 0 ≤ v ≤ 1 of `D_bin(v || 4/5) + max(0, log₂(4/3) + v log₂(375) − r)`. Removing feedback strictly worsens the exponent throughout `0 ≤ r < log₂(4/3) + (4/5) log₂(375)`. This comparison uses a third, forward-only model.

## Prior results

[George, Berta and Tomamichel](https://arxiv.org/abs/2612.34883) give the general NS exponent, a forward-message converse and EA comparisons for splitting and merging. [Singh and Wilde](https://hexagonmath.org/2612.04963v1) treat one-way redistribution. [Soga, issue #16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266) already gives a stronger constant on the product-diagonal subclass and a second-order law in a subcase. The entangled example in Section 7.2 is outside those product-diagonal hypotheses. See [references and fixed prior materials](proof.md#8-scope-and-references) for details, including the background on port-based teleportation.

## Reproduce the finite checks

From this directory, with Python and NumPy available, run

```sh
python -B check.py
```

Compared with [check_output.txt](check_output.txt) using Python 3.13.9 and NumPy 2.3.5. The script sets common numerical thread limits before importing NumPy and needs no network or data files. It exercises scalar bounds, complex matrix contractions, explicit small port instruments, exact type counts, prefix divergences, weighted one-way matrices and both rate formulas. Negative controls include a biased prefix, incorrect conjugation, dephasing, and an omitted rank factor. The separate splitting-map Choi checks are auxiliary diagnostics. The final lower bound uses the explicit port instrument.

This is an expert-review problem. The [written proof](proof.md) is the submission. The diagnostics do not certify the theorem or optimize over all adaptive protocols. See the [dated work log](log.md) for software, coverage, changes and AI assistance.
