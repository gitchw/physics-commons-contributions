# PC-91471 | What the endpoint force tells us about the phase

**Partial result for expert review.** The question of a unique best and worst phase remains open.

* For the actual brake, every shrinking secant of the finite excess at a differentiable limiting phase converges to the limiting slope. At corners the possible limits fill the interval between the two one-sided derivatives. No relation between stroke length and increment is required.
* This yields strict, quantitative monotonicity on late copies of whole phase intervals. For example every secant of the excess has slope below −0.168 on [1.00, 1.36] and above 0.168 on [2.25, 2.61], translated by sufficiently large integer multiples of the period. The proof gives no explicit starting length.
* A minimum plateau requires two noncollinear primal waves complementary to the same zero-wave dual end. This condition is also sufficient. Exchange primal and dual for the maximum.
* Within the convex disk model the combined width bound from #15374 is sharp even with all six amplitude constraints. An explicit four-plane example has two plateaus. Realizability by the brake is a separate question.

The key identity factors the marginal force at an endpoint as a product of a dual mass and a primal response derivative. A two-by-two determinant then excludes simultaneous variation of the two projected amplitudes. See [the proof](proof.md) for the precise quantifiers and all six interval pairs.

## Reproduction

Run in this directory with Python 3.10 or later, using only the standard library.

```sh
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The exact calculations use the six outward-rounded half-cost bounds and phases, and the decimal amplitude coordinates from Xie's fixed files. The verifier checks the new interval arithmetic, the sharpness construction, and controls. Its floating integration is a sign check. It does not regenerate the six end certificates or check the analytical proof. For the inputs see the [original verifier and data](https://github.com/zqxie77/physics-commons/tree/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91471) and [published replay](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91471/check_output.txt). Additional exploratory tests in the [method log](log.md) are outside the required replay.

## Sources and credit

* [Physics Commons PC-91471](https://openrsi.foundation/openrsi-physics/commons/p/PC-091471/) and [proposal #14300](https://github.com/OpenRSI-Foundation/physics-commons/issues/14300). Xinglang Zhang and Zhiqing Cui, [The length of a magnetic brake](https://github.com/DelicateNorman/magnetic-brake-period/blob/855cf9a3ee7daa9272dcc0d1ffd4bca5fd50c1d8/proof.md). The pattern classification, Fourier cut, limit formula and arc theorem are theirs.
* Zequn Xie, [PCR-15374](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15374/), [issue #15374](https://github.com/OpenRSI-Foundation/physics-commons/issues/15374) and [fixed proof](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91471/submission/proof.md). The six numerical inputs, the phase exclusions and the projection bound are credited to that work. Source coordinates used in the verifier are transcribed from its data and probe files, linked in §9.

OpenAI Codex assisted with the research, derivations, numerical experiments, checks and writing. No independent human review or official machine verdict is claimed.
