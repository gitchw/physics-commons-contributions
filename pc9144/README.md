# PC-9144 · A dimension-dependent resonance bound

**Partial result for [Physics Commons PC-9144](https://openrsi.foundation/openrsi-physics/commons/p/PC-009144/).** For a smooth infinite-area convex cocompact hyperbolic surface with limit-set dimension $1/3<\delta<3/5$, the [proof](proof.md) gives finiteness, for every $\epsilon>0$, in

$$
\Re s\ge\frac{1+5\delta}{8}+\epsilon,
\qquad s=\frac12-i\lambda.
$$

At $\delta=1/2$ this gives every essential gap below **$1/16$** measured from $\Re s=1/2$. One consequence is finiteness in the entire closed half-plane $\Re s\ge 11/24$ at that dimension. The question of finiteness throughout $\Re s>\delta/2$ remains open. The new limiting cutoff exceeds that target by $(1+\delta)/8$.

| Estimate | Gap measured from $1/2$ at half dimension |
| --- | --- |
| Classical half-pressure | $0$ |
| [Cohen–Dyatlov v2](https://arxiv.org/abs/2609.30261v2) | Every gap below $1/40$ |
| [Wu–Peng v1](https://hexagonmath.org/pdf/2612.10012v1) | Every gap below $1/24$ |
| This proof | Every gap below $1/16$ |
| PC-9144 asks for | The open half-plane at gap $1/4$ |

These are dimension-only comparisons. Section 7 of the proof discusses bounds using a Fourier decay exponent and surface-dependent constants.

## Method

Linearization at the square root of the semiclassical scale produces local Fourier transforms. Their fourth Schatten moments can be bounded by the product of two additive energies, one for reciprocal frequencies and one for the spatial measure. Each normalized Schottky cylinder is itself a weighted reciprocal image. Inverse words place its poles in a family with controlled multiplicity. Averaging both energies over arbitrary subsets of cylinders gives the factors needed for summing over the sizes of the two test functions.

The principal external inputs are [O’Regan–Wu–Yi, Theorem 4.4](https://arxiv.org/abs/2607.08461), [Bourgain–Dyatlov, §2](https://arxiv.org/abs/1704.02909), and [Dyatlov–Zahl, Theorem 3](https://arxiv.org/abs/1504.06589). The proof states how each is used. It derives the needed incidence consequence directly and does not require Wu–Peng's conclusions.

## Local checks

From this directory, run the following command with Python 3.10 or later.

~~~text
python -B -I check.py
~~~

Compare with [check_output.txt](check_output.txt). The [script](check.py) uses only the standard library. It checks exponent identities, a rational Schottky example, finite Fourier calculations and deliberate errors. These checks neither compute resonances nor certify the analytic proof. The official assessment is by expert review.

The [method log](log.md) gives the source versions, checks and scope of AI assistance.
