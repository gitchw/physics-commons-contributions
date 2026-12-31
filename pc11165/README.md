# Arbitrarily delayed perfect Bell activation with one qubit per party

**[PC-11165](https://openrsi.foundation/openrsi-physics/commons/p/PC-011165/) · Partial result**

For every $m\ge3$ and every integer $N\ge1$, we construct an $m$-qubit bound entangled state with both properties below.

- All experiments on up to $N$ copies are Bell local, even for arbitrary collective local POVMs.
- Some finite larger power wins a finite game with probability one, above the classical value. The parties use only copies of the state. They never communicate, filter, or discard a trial.

The state depends on $N$. It is PPT across every bipartition, separable across each single-party cut, and has full-rank proper marginals. For three parties every bipartition is separable. There are also full-dimensional balls of strictly PPT states with the delay and eventual strict violation. **The universal question for arbitrary bound entangled inputs remains open here.**

## How the two bounds fit together

Start from the complement of an unextendible product basis (UPB). An invertible change of local coordinates defines a family of source states. The product vectors in the kernel persist throughout the family. They give an all-party collision game by extending Huff's bipartite construction. To prove locality for the early copies we use different separable decompositions for different cuts, a countable positive expansion of the Born function and a setting-dependent correction that normalizes each local response without changing the joint probabilities.

Two distinct instances illustrate the scale of the bounds.

- For the original three-qubit Shifts state, $t=1$, **6,920 copies suffice for perfect play**. No lower bound beyond one is asserted at this parameter.
- For $t=2^{-263}$ in equation (1), one copy is local for all POVMs. The sufficient game size $k$ in Section 1 satisfies $2^{2110}\le k<2^{2111}$. This is a theoretical bound on the sufficient copy count. It gives no estimate of the optimal count beyond the proved inequalities.

## Reproduction

Read [the proof](proof.md), especially Sections 4–5 for the local model and Section 7 for general party counts. From this directory run the standard-library checks with Python 3.13.

```sh
python -B verify.py
```

Compare with [check_output.txt](check_output.txt). Six intentional negative controls print `REJECT`. The script checks exact finite identities, sample UPBs and a finite model on a grid. The grid uses its own test parameters. The verifier does not enumerate the large game or prove the continuum estimates. The official card uses expert review. See the [methods log](log.md) for scope and timing.

## Sources and comparison

The earlier bipartite results include ordinary Bell violations by particular PPT states and eventual activation for several classes. Related network, broadcast and conditional experiments have different resources or comparison models. The comparison most relevant here is with a multipartite construction using entangled tree edges in #13891. For the three-qubit family above even a cut separating any two players remains separable under tensor powers, so no pair can be made to violate a Bell inequality by conditioning on spectators. Section 8 of the proof gives details.

- [Physics Commons PC-11165](https://openrsi.foundation/openrsi-physics/commons/p/PC-011165/) and [Tendick, Kampermann and Bruß](https://arxiv.org/pdf/1904.07899) for the problem and the distinction from heralded filtering.
- [Bennett et al., Eqs. (5)–(6)](https://arxiv.org/pdf/quant-ph/9808030) for Shifts, the complementary state and cut separability. [Johnston on qubit UPB size](https://www.njohnston.ca/wp-content/uploads/2013/02/qubit_upb.pdf) and [structure, especially Section 3.1](https://www.njohnston.ca/wp-content/uploads/2014/01/qubit_upb_structure.pdf) for graph constructions and the four-qubit pattern.
- [Huff, Theorem 15 and Corollary 16](https://hexagonmath.org/pdf/2612.02235v1) and [Kuprel, Theorems A and B and Section 9.4](https://github.com/Kuprel/oqm-n12/blob/ee77490c0a9a9b4aed3fb3ea122fc3dbaec55ff0/N12.tex) for the bipartite game, balancing, realignment and delayed activation. See also the [N12 catalogue](https://openquantumproblems.com/p/N12) and [discussion](https://github.com/jpbruneton/open_quantum_problems/issues/189).
- [Vértesi and Brunner](https://arxiv.org/pdf/1405.4502), [Pál and Vértesi](https://arxiv.org/pdf/1704.08600), [Yu and Oh](https://arxiv.org/pdf/1509.08991) and [Singh and Banik](https://arxiv.org/pdf/2610.19905) for single-copy examples and filtering orbits.
- [Bowles et al.](https://arxiv.org/abs/1801.10444), [Sekatski and Pauwels](https://arxiv.org/abs/2512.15656) and [Miethlinger et al.](https://arxiv.org/abs/2603.17783) for network certification, broadcasting and genuine multipartite nonlocality. [Barizien et al.](https://arxiv.org/abs/2612.24527) and [Zhang, Wang and Chen](https://arxiv.org/abs/2612.26335) for distillable bipartite states.
- Related fixed Commons materials for [#13891](https://github.com/hmyuuu/OP/blob/fd0d6cdf0e8e81df36984468a7bc754d8514eb65/problems/pc-003114-inverse-peres-ppt-many-copies-filtering/proof.md), [#13747](https://github.com/hmyuuu/OP/blob/ea0f6f9bf2d78f4faed5422eda414fadd9f11931/problems/pc-011624-bell-local-entangled-states-sequential/proof.md), [#3293](https://github.com/DelicateNorman/pc-8340-preselection/blob/7c1fde56ef88fc5716faf7404c39fac6e5887b44/submission/proof.md), [#4058](https://github.com/H-Freax/physics-commons-submissions/blob/a3c11128440735366c32a40c3dab211ce12f81a0/PC-3111/submission/solution.md) and [#15989](https://github.com/gitchw/physics-commons-contributions/blob/a0a107dcbba0e5e2c643b562c571f3c066456959/pc8562/proof.md).
