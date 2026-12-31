# PC-91577 · Uniqueness of the maximizing Sadovskii patch

**Claim.** At fixed positive impulse and unit vorticity, all energy-maximizing patches agree up to horizontal translation and null sets. The [proof](proof.md) is computer-assisted. It uses no area constraint. It does not classify nonmaximizing traveling pairs.

**Main idea.** At two radial contacts, the speed of the intervening patch cancels. The resulting integrals cover an entire shell. A lower bound for this shell contradicts distinct shapes once both are localized. To get the localization from maximality, the proof bounds the potential lost when deleting a prescribed impulse from a test polygon. The horizontal interval structure of the retained sections matters in this step.

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091577/) · [Proposal and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15745) · [Method log](log.md)

## Reproduce the finite estimates

The problem is under expert review. There is no official checking program. The supplied [C++11 verifier](check.cpp) uses [integer polygon coordinates](poly.h) and the standard library. It verifies the finite estimates in Sections 5–8. The analytical argument also needs review.

Use a compiler with binary round-to-nearest arithmetic and at least 64 significand bits for `long double` (for example GCC on x86-64 with extended precision). Keep floating-point contraction and fast math disabled. From this directory, using a writable scratch location for the executable, run

```sh
g++ -std=c++11 -O3 -ffp-contract=off -fno-fast-math -Wall -Wextra -pedantic check.cpp -o check
./check
./check --negative
```

The normal run must exit 0. The negative control imposes an upper bound of 0.15 at the top of the polygon and must exit 1 with `FAIL false upper barrier 0.15`. See [the recorded output](check_output.txt). The compiler used for that run was GCC 4.9.2 (TDM64). No network, numerical library, precomputed potential or third-party verification program is required.

## Sources and scope

* [Choi, Jeong and Sim, arXiv:2406.11379v3](https://arxiv.org/abs/2406.11379) provide the earlier touching-pair construction and context for the conjectures.
* [Abe, Choi, Jeong, Sim and Woo, arXiv:2507.00910v3](https://arxiv.org/abs/2507.00910) establish the variational framework. See Theorem 6.1 and Remarks 1.4–1.5.
* [Qin, Sim and Woo, arXiv:2612.16260v2](https://arxiv.org/abs/2612.16260) give the centered geometry, orthogonal contact and convexity. See Theorems 1.1, 1.3, 1.5 and Section 1.5.
* [Huang and Tong, arXiv:2612.16441v2](https://arxiv.org/abs/2612.16441) provide the lifting and duality context, especially Theorems 1.2, 1.5 and 1.6.
* [Del Pino, Musso and Wei, arXiv:2609.13362v2](https://arxiv.org/abs/2609.13362) prove nondegeneracy for exact profiles in a specified band. Their explicit reference function suggested the choice of polygon. The finite estimates are verified here directly for that polygon. No inclusion of maximizers in the paper's band is assumed.
