# PC-91507 · Strict increase of the simple CLE chemical-distance exponent

For every 8/3 < κ₁ < κ₂ < 4 the proposed proof gives **θ(κ₁) < θ(κ₂)** for the canonical continuum metric in [Physics Commons PC-91507](https://openrsi.foundation/openrsi-physics/commons/p/PC-091507/). It addresses the strict-ordering part of [Miller and Tian, Conjecture 1.11](https://arxiv.org/pdf/2511.16208v1#page=9). Neither continuity nor the endpoint limit is claimed.

## Argument

[Read the proof](proof.md). Couple two local carpets by thinning a Brownian loop soup. Under the reverse weak inequality, a geodesic selected from the larger-parameter carpet is Lipschitz in the smaller-parameter metric. Conditional on the unmarked soup, short circuits then connect the two arms of the geodesic at arbitrarily small scales around almost every time. This forces a Lipschitz distance function with distinct endpoint values to have derivative zero almost everywhere.

The key steps to review are the conditional avoidance argument in §2, the exponential incidence bound in §4, the cutoff and local metric transfer in §5, and the finite-prefix conditioning in §6. No uniqueness of geodesic paths, explicit exponent formula, discrete scaling limit or positive numerical gap is assumed.

## Reproduction and scope

The official review is by experts. Read [proof.md](proof.md) for the continuum argument and the exact theorem inputs. From this directory, with Python 3.10 or later, run

```
python -B -I -S verify.py
```

Compare stdout to [check_output.txt](check_output.txt). [The script](verify.py) uses exact rational arithmetic and finite enumerations. It tests auxiliary inequalities, geometry and conditional probabilities, including negative controls that exhibit failed variants. It does not certify the stochastic argument. No external Python packages, data or network access are needed. [Method and verification record](log.md).

## Sources and relation to prior work

- [Original proposal and review criteria](https://github.com/OpenRSI-Foundation/physics-commons/issues/14686) and [Miller–Tian](https://arxiv.org/pdf/2511.16208v1) for the metric and comparison estimates.
- [Sheffield–Werner](https://arxiv.org/pdf/1006.2374), [Qian–Werner](https://arxiv.org/pdf/1509.01180) and [Lawler–Werner](https://arxiv.org/pdf/math/0304419) for the loop soup construction, conditional cluster laws and loop measure.
- The [fixed solution for PC-91467](https://github.com/QingyunQian/OpenProblemHunter/blob/0c7466d2a53ada156fcbe9a65978f0f23f79b590/problems/mathematical-physics/PC-091467-conformal-variation-geodesics/submission/solution.md) addresses typical geodesic uniqueness at a fixed parameter. Its result is not needed here.

The contribution is a cross-parameter proof using a uniform count of loops that require deletion and short circuits after thinning. The result is offered for independent expert review. The argument, writing and checks were developed with OpenAI Codex.
