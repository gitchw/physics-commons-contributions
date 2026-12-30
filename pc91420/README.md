# PC-91420 · Twofold brightening by point lenses on analytic arcs

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091420/) · [Proof](proof.md) · [Work log](log.md) · [Arithmetic checks](check_output.txt)

Write $\epsilon_N=\sqrt{\log N/N}$ and let $D_N$ denote the infimum of
the lost area for total unsigned magnification at least two. This partial
result improves both constants in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14057).

| Quantity | Zhang and Cui, [fixed note](https://github.com/DelicateNorman/lens-brightening-area/blob/664c3287a329f00de233b25a2932702c42dbadaf/proof.md) | This work |
|---|---|---|
| Lower bound on $\sqrt N D_N$ | $e^{-3}\sqrt{2(1-\log 2)}$ | $c_*>0.1601$, exact expression in (1) |
| Upper bound on $\limsup D_N/\epsilon_N$ | $2\sqrt2\,\pi$ | $4\sqrt2$ |
| Configurations with a proved leading loss | Regular polygon at a prescribed radius | A fixed analytic arc with midpoint samples and analytic weights times the square root of the endpoint factors, at every scale comparable to the optimizing scale |

## An explicit sequence

For $N\ge2$ take $x_j=(2j-1)/N-1$ for $1\le j\le N$ and set
$$
 L^2=\frac{\pi\sqrt2}{\epsilon_N},\qquad
 a_j=Lx_j,\qquad
 m_j=\frac{\sqrt{1-x_j^2}}{\sum_{k=1}^N\sqrt{1-x_k^2}} .
$$
The full loss of this lens is $(4\sqrt2+o(1))\epsilon_N$.
The leading coefficient is $2/\pi$ times that of the specified polygon.
The proof bounds the combined flux of faint negative images at a fixed
source and handles the transition region by integrated flux. In the
fixed-profile class of (3), allowing any sequence of scales, no smaller
liminf coefficient is possible.

For general configurations let $M$ be the area of the negative-parity
region in the image plane and $\Delta$ the loss. We obtain
$N\Delta M\ge16 e^{-6}\log(1+\pi/M)$. A sequence with
$\Delta=o(\epsilon_N)$ would need $M/\epsilon_N\to\infty$ and
almost all of this area would have to map to twofold-brightened sources
with exactly one positive image. **The unrestricted logarithmic-factor
question remains open.**

## How to check

The original problem is reviewed by experts. Read [proof.md](proof.md)
for the analytic argument. With Python 3.10 or later, from this directory run

~~~sh
python -B -I check.py
~~~

Compare stdout to [check_output.txt](check_output.txt). Only the standard
library is needed. The auxiliary script uses rational arithmetic to check
bounds on the constants, grid identities and synthetic flux budgets, and
rejects five changed inputs. It does not estimate the area by numerical
sampling or verify the asymptotic proof.

## Sources and scope

* Zhang and Cui's note linked above supplies the benchmark, excess-area
  accounting, level sets, growing disks and the idea of separating faint
  images. We use a bound involving both parities, apply coarea beyond
  unit shear, and analyze a different finite lens family.
* [Martínez Alonso and Medina, equations (30)–(32)](https://arxiv.org/pdf/1803.03424)
  give the continuous semicircle model. The new estimates concern discrete
  sampling, the full threshold area and the optimal leading constant within (3).
* [Serfaty, §8.1](https://arxiv.org/pdf/1403.6860v4) describes disk growth.
  [Totik](https://www.math.bas.bg/mathmod/Proceedings_CTF/CTF-2019/files_CTF-2019/C-13-VT.pdf)
  gives background on exterior conformal maps. Section 6 includes the
  capacity comparison used here.
* Other background checked from the proposal includes
  [Agol, §§2 and 6](https://arxiv.org/pdf/astro-ph/0303457v1),
  [Mao, Petters and Witt, equation (1)](https://arxiv.org/pdf/astro-ph/9708111v1)
  and [Petters and Werner](https://arxiv.org/pdf/0912.0490v1).

The analytic derivation and accompanying materials were prepared with
OpenAI Codex (GPT-6 family).
