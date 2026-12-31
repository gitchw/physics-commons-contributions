# PC-91642 · Algebraic rotating vortex patches

**Partial result.** A smooth rotating patch in [Physics Commons PC-91642](https://openrsi.foundation/openrsi-physics/commons/p/PC-091642/) is an ellipse, with the disk allowed, if the degree-n projection z = x + iy on the normalized complex boundary curve has monodromy transitive on ordered min(4,n)-tuples of distinct sheets. Full symmetric monodromy suffices. The genus is arbitrary.

This excludes rotating ovals on an explicit nonempty Zariski open set of equations in each degree greater than two. For example, the oval x⁴ + y⁴ + x/4 = 1, translated to its centroid, has genus-three complexification and cannot rotate. The general conjecture for lower-symmetry covers remains open in this work.

[Read the proof](proof.md). Section 3 requires only double transitivity when the lifted oval does not separate the surface. For a separating oval, §4 treats the two extreme sheet counts with no group assumption. Sections 5–6 average the two coupled analytic continuations of the patch equation. A variance comparison restricts the poles, then a third moment rules out the last equal-modulus case. Section 7 gives the coefficient test and example.

## Reproduction

In this directory, using Python 3.9 or newer with only its standard library, run

    python -B -I -S check.py

Compare standard output with [check_output.txt](check_output.txt). The script checks the speed normalization, finite instances of the moment and pole inequalities, and the quartic discriminant modulo 101. It includes incorrect speeds, weaker permutation actions and a degenerate discriminant as controls. The second and third moment controls test the method's hypotheses. They do not exhibit rotating domains.

Physics Commons specifies expert review. The program does not verify the analytic continuation or the theorem. See [the dated methods log](log.md) for the scope of the checks and prior-work search. The work was developed with OpenAI Codex. No independent external review is claimed.

## Background and distinction from prior work

* [Original proposal #15978](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978) by Xiaotian Li, including the normalization and full-boundary requirement.
* [T. Hmidi, §§4.3–4.4](https://arxiv.org/html/2609.07895v1) gives the finite Laurent rigidity result and poses algebraic rigidity. The monodromy criterion here covers positive-genus curves, where no rational boundary parametrization exists.
* [J. Gómez-Serrano, J. Park, J. Shi and Y. Yao, Theorem 2.2](https://arxiv.org/html/1908.01722) supplies the angular-velocity reduction for simply connected patches.
* [F. Pakovich, N. Roytvarf and Y. Yomdin](https://arxiv.org/abs/math/0312353) give background on monodromy of algebraic Cauchy integrals. The required jump argument is given directly in §3.
* [J. Lebl, §6.7](https://math.libretexts.org/Bookshelves/Analysis/Tasty_Bits_of_Several_Complex_Variables_%28Lebl%29/06%3A_Complex_Analytic_Varieties/6.07%3A_Irreducibility_Local_Parametrization_and_Puiseux_Theorem) covers local analytic parametrization.
