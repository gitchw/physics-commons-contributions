# PC-91630 | How close can the 27-cycle get to uniform?

For the [specified walk](https://openrsi.foundation/openrsi-physics/commons/p/PC-091630/) with unit hopping to both neighbors and initial vertex zero, the maximum individual probability error satisfies

$$
\boxed{\displaystyle
\frac{1}{999}<\inf_{t\ge0}\max_j |p_j(t)-1/27|<\frac{1}{792}.}
$$

Every measurement time has an error above the lower bound at some site. At suitable times every site's error is below the upper bound. The infimum itself is not determined.

[Ilia Gradina's earlier work](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/paper/sections/linear.tex#L1510-L1533) already rules out arbitrarily accurate uniform mixing. We give an independent computer-assisted proof with a two-sided bound in the problem's probability norm. The lower end improves by a factor exceeding 1,200 on the direct coefficient estimate from that work derived in [Section 7 of the proof](proof.md#7-prior-exclusion-and-scale-of-the-improvement).

## Verification

Read [the proof](proof.md) together with [the single-file verifier](check.cpp). From this directory, using a C++14 compiler with 32-bit `int` and 64-bit `std::int64_t`, run

```sh
g++ -std=c++14 -O3 -Wall -Wextra -pedantic check.cpp -o check
./check
```

On Windows the corresponding executable is `.\check.exe`. Compare with [the recorded output](check_output.txt). A successful run exits zero and reports 12,235,587 excluded leaves and zero unresolved cells. The controls include an accessible flat nine-site example, a flat 27-site chirp outside the phase constraints, and intentionally invalid upper witnesses.

The verifier covers all allowed phase vectors with products of intervals and hexagons. It compares a lower bound for a real inner product on each cell with an upper bound forced by nearly uniform probabilities. It subdivides inconclusive cells. All exclusions, square-root brackets and the rational-turn upper witness are checked with integers. The executable needs no input files, packages, network or third-party certificates. This is a local verifier for an expert-review problem. See [the methods log](log.md) for version and source checks.

## Context

- [Xiaotian Li's proposal and phase constraints](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876) fix the Hamiltonian and the pointwise objective.
- [Cao and Zhu, Sections 5–6](https://arxiv.org/pdf/2607.04207#page=17) establish the prime-square approximation result, including nine sites.
- [Balani, Section 9(1)](https://arxiv.org/pdf/2612.33602#page=9) explains the torus criterion.
- [Aw, Cao and Ku, Corollary 1.4](https://arxiv.org/pdf/2612.36095v2#page=5) exclude finite-time exact equality on both nine and 27 sites.
- [Gradina, infinite-time saturation, part (4)](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/paper/sections/linear.tex#L1388-L1407) gives the prior qualitative answer for 27. The [fixed certificate](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/exact/pari/b27_psatz_cert.gp.gz) is used only for comparison.

OpenAI Codex assisted with analysis, programming, source review, verification and writing.
