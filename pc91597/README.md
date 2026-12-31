# PC-91597 · No single asymptotic coefficient for hidden zonal shear

**The limit does not exist.** The normalized optimum has a positive finite upper limit. It converges to that value on one explicit sequence of absolute errors and has a strictly smaller upper limit on another. The proof keeps the original two channels, reference rotation, latitude support and Lipschitz bound.

## Result

Let $R$ denote the normalized quantity in [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091597/). Map the slit disk to an annulus of inner radius $\sigma$ and outer radius 1. Put $\rho=\sigma^\omega$ and $e_N=N^{-7}(\rho\sigma)^N$. For positive $d_0,K$ specified by harmonic measure in [the proof](proof.md), §§5 and 7,

$$
 \lim_{N\to\infty} R(d_0 e_N)=K=\limsup_{\delta\downarrow0}R(\delta),
 \qquad
 \limsup_{N\to\infty}R(d_0\sqrt{\rho\sigma}\, e_N)<K.
$$

The proof also gives $\liminf R\ge\rho K$. It does not compute the exact lower limit.

## How the separation arises

The second moment forces a double zero after rescaling the first-moment transform. The RMS size controls a weighted outer-circle norm. The real data on the slit impose a sharp constraint on the inner circle because the positive and negative frequencies occur in pairs. Equality in the resulting harmonic-measure bound would determine the modulus on both circles. At the second sequence this would force a half-integer winding number.

At the first sequence the winding is zero. The proof approximates the extremal by finite sums, reconstructs physical profiles, and solves three equations to cancel the entire second channel. An analytic perturbation gives enough room to meet the first-channel error at the prescribed noise levels. Compactness makes the exclusion of equality at the second sequence strict for the optimum.

## Verification

Read [proof.md](proof.md) for the argument and [log.md](log.md) for methods and checks. Run from this directory with Python 3.9 or newer, using only its standard library.

```sh
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The [script](check.py) uses rational arithmetic for pass/fail decisions. It checks the kernel normalization and inverse, leading coefficients, modulation, quadratic sign and phase identities, including six mutations. The finite norm illustration uses a polynomial test weight in the multiplication identity, solely to check constants. The proof handles the actual physical weight. These tests do not certify the analytic limits. Physics Commons specifies expert review.

## Sources and scope

- Xinglang Zhang and Zhiqing Cui, [proposal #15798](https://github.com/OpenRSI-Foundation/physics-commons/issues/15798), [fixed materials](https://github.com/DelicateNorman/zonal-wind-line-moments/tree/b1b98d8a3ba9beabb7c04da89ae4e32363193e31), [rate proof](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/proof.md) and [spectral estimates](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/spectral.md). Their matching orders and exact inverse are the starting point. The present result separates the normalized optima.
- R. R. Akopyan, [Analog of the Hadamard Theorem and Related Extremal Problems on the Class of Analytic Functions](https://www.mathnet.ru/eng/timm1764), 2020. The abstract describes the relevant weighted inequality and the doubly connected setting. Section 5 gives the argument used here, including the winding obstruction.
- Y. Grabovsky and N. Hovsepyan, [annulus and ellipse continuation](https://arxiv.org/abs/1812.07068) and [explicit continuation power laws](https://arxiv.org/abs/1907.13325). Background on continuation exponents.
- S. R. Kane, [The False Spin of an Exo-Venus](https://arxiv.org/abs/2608.06475). Physical motivation. The model here is the outgoing absorption line in PC-91597.
- Related proposals [#9574](https://github.com/OpenRSI-Foundation/physics-commons/issues/9574) and [#9196](https://github.com/OpenRSI-Foundation/physics-commons/issues/9196) concern different observables or unknowns.

OpenAI Codex assisted with research, derivation, verification and writing. This is a mathematical solution prepared for expert assessment.
