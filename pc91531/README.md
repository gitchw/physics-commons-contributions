# PC-91531 | From the regular polygon to an eight for 5, 7 and 9 bodies

For each of **5, 7 and 9** equal masses, a continuous collision-free path in the prescribed rotating frame joins the specified polygon to a regular planar eight with exactly one transverse crossing at the origin. Along these paths every separation exceeds 0.33 in the problem's units. The question for odd body counts from 11 onward remains open here.

The [proof](proof.md) encloses two parameterized families of zeros of the Newton equations in a weighted Fourier space. The first parameter is the squared vertical amplitude. The second is the squared ratio of two horizontal modes. At the switch the divided equations give the same physical orbit by local uniqueness. A reflection and scaling at the other end force both the exact frequency and planarity. The last step proves the crossing count and immersion directly.

| Bodies | Primary and secondary cells | Upper bound for the largest contraction factor in this run | Approximate switch frequency divided by the frame frequency |
|---|---|---|---|
| 5 | 17 + 64 | 0.224 | 1.175989 |
| 7 | 14 + 128 | 0.277 | 1.308335 |
| 9 | 13 + 160 | 0.524 | 1.384315 |

## Reproduce

Use Python 3.9+ and an x86-64 GCC toolchain with binary64 doubles, at least 64 significand bits in long double and round-to-nearest arithmetic. The recorded run used Python 3.13.9 and GCC 4.9.2. No package installs or input datasets are needed. Run these commands in this directory. The shell example uses POSIX syntax.

```sh
python -B constants.py
for n in 5 7 9
do
  g++ -std=c++11 -O2 -fno-fast-math -ffp-contract=off -DBODIES=$n check.cpp -o check$n || exit 1
  ./check$n || exit 1
done
```

Each executable must finish with a PASS for its body count. The printed bounds may change slightly with the numerical proposals. The verifier constructs all its own proposals and checks the inequalities afresh. The sampled raw force and center-of-mass residuals are extra diagnostics. The continuous enclosures cover the closed cells, including uncomputed Fourier tails. Physics Commons lists expert review for this problem. These are author-supplied checks.

For negative controls, run each command separately. Each must exit with status 1. The inputs corrupt the inverse-distance mean, the proposed polygon coordinate and an adjacent-cell matching value, in that order.

```sh
./check5 1
./check5 2
./check5 3
```

See [check_output.txt](check_output.txt), [log.md](log.md), [check.cpp](check.cpp) and [constants.py](constants.py).

## Context and sources

- [Problem PC-91531](https://openrsi.foundation/openrsi-physics/commons/p/PC-091531/) and [proposal #15305](https://github.com/OpenRSI-Foundation/physics-commons/issues/15305) specify the rotating frame, the required path and endpoint.
- [1] [Calleja, García-Azpeitia, Lessard and Mireles James, arXiv:2012.10759v1](https://arxiv.org/pdf/2012.10759v1), especially Conjecture 2 and Section 3. Their numerical branch switch provides the route tested here.
- [2] [Calleja et al., arXiv:2406.17564v3](https://arxiv.org/pdf/2406.17564v3), Theorem 1.1 and Conjectures 5.1–5.2. The three-body proof and its use of Fourier symmetries give context for the primary branch.
- [3] [Calleja, Chenciner, Féjoz and Hénot, arXiv:2612.39667v1](https://arxiv.org/pdf/2612.39667v1), especially pp. 2–4. Their three-body regularization of the symmetry-breaking point motivates the second chart.
- [Sakaguchi, arXiv:2612.12313v1](https://arxiv.org/pdf/2612.12313v1), Section 5, distinguishes variational existence from continuation. The related [PC-91082](https://openrsi.foundation/openrsi-physics/commons/p/PC-091082/) has results on [large-body asymptotics](https://github.com/fykuang02/open-problem/blob/a417e057060ea503d3fa66a6e9277c2ca0ac9e59/problems/PC-91082/README.md) and [equality of levels](https://github.com/yuema137/physics-commons-tasks/blob/1d71e0e3f3995c4ebf87a0ce040fa41d5fd57ce6/results/pc-091082-pass-levels/pass-levels.md). Neither is a premise of this proof. We do not identify the resulting eight with a minimizer.

OpenAI Codex assisted with the analysis, implementation, checks and writing. The [method log](log.md) describes how to reproduce the verification.
