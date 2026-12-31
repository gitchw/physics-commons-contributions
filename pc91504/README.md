# PC-91504 · A joint bound on last exits

**Partial result.** In the circuit normalization of [PC-91504](https://openrsi.foundation/openrsi-physics/commons/p/PC-091504/), the limiting convex body has centered inradius **strictly greater than 1.88**. We also bound its support at regular points by an explicit function of the normal. The argument allows both circular and noncircular shapes.

The [proof](proof.md) counts how many independent uniform initial fields can lead to a prescribed pattern of last exits. One edge marked on each initial cycle and a small number of discovery times suffice to remove the ambiguity. The upper cost is below 0.946 bits per vertex for typical inputs, up to a vanishing boundary cost. Conversely, mutual last exits are forbidden. Counting under a tilted product distribution bounds the joint mean of the two rotor-potential coordinates.

## Context

- [Proposal #14682](https://github.com/OpenRSI-Foundation/physics-commons/issues/14682) gives the support-function criterion. [Bou-Rabee and Peres](https://arxiv.org/html/2608.23545v1) supply the circuit and passage theorems.
- [Kuang, #16090](https://github.com/OpenRSI-Foundation/physics-commons/issues/16090) proved a coordinate bound by excluding a rare pattern. We use the [fixed work](https://github.com/fykuang02/open-problem/tree/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91504) for the signed cut technique, frozen potential and passage to the continuum. The new counting argument handles typical cyclic input and gives a joint bound. Section 1 of the proof exhibits the limitation of the previous inequality.
- The [later discussion of roundness](https://arxiv.org/html/2610.10162v2), [Kapri and Dhar's simulations](https://arxiv.org/abs/0906.5506), [review](https://arxiv.org/abs/2611.32743) and [rotor-23 documentation](https://raw.githubusercontent.com/nitromannitol/rotor-23/main/README.md) are background. The biased recurrence question [#13194](https://github.com/OpenRSI-Foundation/physics-commons/issues/13194) and [#16095](https://github.com/OpenRSI-Foundation/physics-commons/issues/16095) address a different law and observable.

## Reproduction

In this directory, using Python 3.13 with the standard library only, run

```sh
python -B check.py
```

Compare standard output with [check_output.txt](check_output.txt). The [script](check.py) uses exact rational bounds for the constants. The finite graph and balance tests include counterexamples to tempting shortcuts. They provide local tests of the method. The proof of the asymptotic statement is mathematical and requires expert review. The problem has no official checker.

[Method log](log.md) · OpenAI Codex assisted with research, proof development, drafting and tests.
