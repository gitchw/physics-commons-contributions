# PC-14359 · Exponential confinement inside a fixed multiple of the initial radius

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014359/) · [Proof](proof.md) · [Work log](log.md) · [Arithmetic checks](check_output.txt)

[Luciano Lilloy, #15294](https://github.com/OpenRSI-Foundation/physics-commons/issues/15294)
settled the listed planar question for all nine orbits. Its exponential
estimate allows an outer radius growing relative to the starting radius.
The remaining question addressed here is what happens if that ratio is
held fixed. All claims count iterations of $P^K$ and concern every
initial point in the ball.

**Result.** With the earlier computer-assisted inputs detailed in
[Section 8](proof.md#8-fixed-factor-exponential-bounds-including-indefinite-twist),
let $0<r\le10^{-10^{14}}$. On the figure-eight take $a=5500$ and on
each other orbit take $a=7$. Through $\lceil\exp(r^{-a})\rceil$
full returns the outer radius can be taken to be

$$
R=(1+10r^{1/20})r .
$$

Thus $2r$ works, and in fact every fixed enlargement above one works
for sufficiently small $r$. The onset is **extremely conservative**.
The exponential result uses Lilloy's quadratic and cubic data even
for the eight. The numerical onset also uses independent finite
divisor estimates, including a tighter published linear enclosure
for Hristov 9. With just the finite normal-form data of #15294,
the proof gives $a=2$ on all nine without a numerical onset.

## What changes

| Question | Lilloy, #15294 | Contribution here |
|---|---|---|
| Exponential time on all nine | $\exp(c r^{-2/3})$ inside $\max(2r,Cr^{1/3})$ | Relative allowance tending to zero, explicit exponents above |
| Twist geometry | Tests on directions needed for escape to the larger scale | Interval proof on the entire real projective line for all nine |
| Fixed-ratio polynomial bounds | Approximate scalar integral, practical tables and scaling laws | High finite divisor orders and a coefficient bound without computing the high jets |
| Practical radii and spatial motion | Explicit useful examples, including spatial nudges | No improvement claimed |

The key is to find one short passage of any putative escape away
from simultaneous independent resonances. The sizes of rational
neighborhoods are compared using their individual denominators.
Mixed angle and Cartesian coordinates include initial conditions on
either action axis. Approximate energy along a line then contradicts
the verified directional derivative bounds.

Section 7 separately gives $a=10$ at fixed enlargement for butterfly III
and bumblebee without a numerical threshold. Only these two matrices
are definite on the whole plane. Moth I and $m=31/16$ have a fixed
quadratic sign on the positive quadrant but negative determinant.

The [finite bound in Section 1](proof.md#1-statement-data-and-extent-of-certification)
requires no twist data. Its independent eight example gives at least
$10^{130000}$ full returns at $r=10^{-60},R=2r$. This example is
outside the explicit exponential range. It is a different outer-radius
regime from the exponential estimate of #15294.

## Reproduce

Use standard CPython 3.11 or later. Run in this directory.

```sh
python -B verify.py
```

This checks the arithmetic with the embedded inputs, including an
independent ODE certificate for the eight's orbit and linear spectrum.
To reproduce the additional source comparisons in
[check_output.txt](check_output.txt), supply these fixed files unchanged.

- [Base catalogue](https://zenodo.org/records/24593127/files/gcy-3body-orbits-v1.zip)
- [Dual KAM supplement](https://zenodo.org/records/24634224/files/gcy-p75-3body-dual-kam-v1.zip)
- [Full-period twist data](https://raw.githubusercontent.com/PythonSwapCoin/figure-eight-stability/819e316eec7e7185aafad97afed57c4b257641a6/paper/tab_twist.tex)

```sh
python -B verify.py gcy-3body-orbits-v1.zip gcy-p75-3body-dual-kam-v1.zip tab_twist.tex
```

The verifier checks all three digests and reads numerical records
without running external code. [eight.py](eight.py) verifies polynomial
defects, point residuals and the spectral test used with Section 4.
[verify.py](verify.py) handles the other orbit inputs and divisor tests.
[geometry.py](geometry.py) checks the directional cover and scale
inequalities. Across the run there are nine negative controls.
Earlier integrations underlying the cited inputs have not been
repeated. The analytic proof needs expert review. There is no
official machine checker.

## Sources and attribution

- Luciano Lilloy, [pinned materials](https://github.com/PythonSwapCoin/figure-eight-stability/tree/819e316eec7e7185aafad97afed57c4b257641a6).
  The [coefficient table](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/paper/tab_twist.tex)
  was converted to widened rational intervals. Data © 2026 Luciano Lilloy,
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), per the
  [source license](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/LICENSE).
  The periodic suspension, weight elimination and rank-one energy
  argument build on that work. The implementations here are original.
- Sonny's [catalogue](https://zenodo.org/records/24593127) and
  [supplement](https://zenodo.org/records/24634224) supply the identified
  prior inputs. The small table in the verifier widens the reported
  intervals and identifies the rows. Credit to Sonny, CC BY 4.0.
  The [GCY report](https://gocheckyourself.org/work/gcy-p75-3body-dual-kam-v1/)
  describes the limits of the available enclosures. The integration
  programs are absent from that supplement.
- [Kapela and Simó](https://arxiv.org/pdf/1105.3235) prove KAM stability.
  [Q. Qian's PC-14358 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/10783)
  and its [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/cd8d4c08a12dd2bfb97b69014e12de5756d3fc15/problems/PC-014358-figure-eight-kam-tori-volume/proof.md)
  use the one-sixth symmetry to bound invariant-torus volume. This work
  reuses the symmetry idea, verifies the start and map independently,
  and controls the exceptional set too. [Issue #13579](https://github.com/OpenRSI-Foundation/physics-commons/issues/13579)
  records the distinction between KAM and exponential stability.
  [Problem 32, #866](https://github.com/OpenRSI-Foundation/physics-commons/issues/866)
  concerns orbit existence.
- [Caracciolo and Locatelli](https://www.aimsciences.org/article/doi/10.3934/jcd.2020017)
  give rigorous normal-form estimates in other systems. [Gimeno and Peterson](https://arxiv.org/abs/2604.02466)
  consider halo orbits. [Bounemoura, Fayad and Niederman](https://arxiv.org/pdf/1509.00285)
  treat elliptic equilibria under further conditions. Our finite bound uses
  a scalar jet and a coefficient norm on the section map.
- For definite twists we use [Gelfreich and Vieiro, Theorem 5.1](https://arxiv.org/pdf/2411.02190).
  The proof supplies the finite-order scaling, a block estimate and mixed
  charts that include the action axes in the present application.
