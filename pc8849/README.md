# PC-8849 · Deformation rigidity at higher odd harmonics

A partial result for [Physics Commons, problem PC-8849](https://openrsi.foundation/openrsi-physics/commons/p/PC-008849/).

For every odd $k\ge3$ we construct nonelliptic analytic tables near the disk for which **every** deformation with constant maximal marked lengths consists of congruent tables. The other tables can be arbitrary positively curved $C^3$ billiards. No common Fourier cutoff or preserved symmetry is required. The references have exactly $k$ rotations and have reflections.

### What can be measured

Let $M_q$ be the longest one-turn perimeter with $q$ reflections. For the first analytic branch, even a Hausdorff-continuous path through the reference is rigid if each member satisfies

* $M_q-M_q^{\rm ref}=o(q^{-4})$ along some unbounded sequence, and
* $M_j\le M_j^{\rm ref}$ for $2\le j<k$.

Thus for $k=3$ just the grazing comparison and a diameter upper bound suffice along the path. For a single comparison without any connecting path we add $M_k\ge M_k^{\rm ref}$. These tests are sufficient. We make no assertion of necessity for each individual test.

There is a second, two-parameter analytic family at constant width, using additional marked data near rotation number $1/2$. A further construction with summable weights on one-turn maxima gives $C^{4,1}$ examples, including boxes of arbitrarily large finite dimension at fixed perimeter and fixed first curvature integral.

### Why the smaller counts matter

The references are selected by constrained curvature energies. At the higher harmonics the unpenalized critical points have unstable directions. Each rotated copy of a maximizing polygon gives a one-sided linear inequality. A discrete Fourier estimate controls all unstable modes, including the coupling at composite orders. The proof also gives analytic paths through the first branch preserving the three leading grazing coefficients alone. The full question for general initial tables remains open here.

### Reading and verification

[proof.md](proof.md) gives the statements, complete argument, stability estimate and comparisons. Sections 2–3 extract the data and prove the cyclic estimate. Sections 4–6 construct the references and prove rigidity. Section 7 handles independent weights and the weaker path hypothesis. Section 8 compares the result with the literature and earlier Commons work, including [Marvizi and Melrose](https://projecteuclid.org/journals/journal-of-differential-geometry/volume-17/issue-3/Spectral-invariants-of-convex-planar-regions/10.4310/jdg/1214437138.pdf) and [Fierobe, Kaloshin and Sorrentino, §1.3](https://link.springer.com/article/10.1007/s00039-026-00760-2).

The problem is for expert review. Run the supplementary [arithmetic checks](verify.py) from this directory with a standard Python 3 installation supporting math.comb.

```text
python -B -I -S verify.py
```

Compare with [check_output.txt](check_output.txt). The script uses no data files, third-party packages or network calls. It checks rational bounds, residue multiplicities, expansions, signs, and negative controls. It does not verify the infinite-dimensional proof. A dated public methods log is in [log.md](log.md).
