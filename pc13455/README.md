# What unmarked billiard lengths reveal about curvature

Partial solution to [Physics Commons PC-13455](https://openrsi.foundation/openrsi-physics/commons/p/PC-013455/)

**曹皓玮 · 广州工商学院 · gitchw**

For a smooth strictly convex planar billiard, the unmarked length set determines whether the boundary has a zero of curvature. In particular, even one-sided inclusion of all reflected lengths of a table with a flat point in the augmented length spectrum of an everywhere positively curved table is impossible.

The [proof](proof.md) uses no orbit labels as input. Its three results are as follows.

- **A.** A flat point produces linearly many pairs of distinct lengths on each large scale $N$ just below twice the perimeter. The gaps within pairs are comparable to $N^{-4}$ and the upper endpoints are separated by at least a constant times $N^{-3}$. The test searches over all possible window endpoints. For positive curvature the long trajectories have bands too narrow and too far apart to explain the pairs, while bounded periods contribute too few separated values.
- **B.** Two positive-curvature tables with equal unmarked spectra have the same perimeter and the same integral of $\kappa^{2/3}$ in arclength. At each fixed winding number their sets of lengths at $q$ reflections agree for all but $O_\epsilon(N^\epsilon)$ integers $q\in[N,2N]$, for every $\epsilon>0$. With two analytic boundaries of positive curvature the agreement is eventual.
- **C.** In each class (3) of [Section 1](proof.md#1-results-and-conventions), the spectrum determines the table up to congruence. One fixes a smooth normalized curvature profile and allows unknown perimeter, amplitude and even repetition count. This includes the endpoint where curvature vanishes, and allows profiles without reflection symmetry.

The unrestricted congruence question remains open here. Throughout, a closed reflected trajectory may be traversed repeatedly. Its total length enters a set with no multiplicity. The conclusions apply with or without the perimeter multiples. No Laplace spectrum, direction-resolved chord data, or marked maximizing length function is supplied.

## What to verify

Read Sections 2–4 for the two-turn construction and the flat-vertex displacement, Sections 5–7 for the separation and recovery arguments, and Section 8 for the rigidity application. The only external estimates required are the quantitative critical-value bound in Section 5 and, for the analytic refinement, the analytic gradient inequality there. The shortest-length bound is also derived directly.

The proof is analytic. For exact finite regression tests run the following from the directory containing this file, using Python 3.10 or newer with only the standard library.

~~~text
python -B -I check.py
~~~

Compare the complete output to [check_output.txt](check_output.txt). The [script](check.py) enumerates two-lap configurations on a rational eight-point circle mesh. It checks the two shifted cuts against independently maximized one-turn polygons, including equality and strict-swap branches. It also checks displacement powers and the Fourier multipliers in (13). The negative controls test an insufficient transfer of one vertex, unsuitable displacement scales and reversed weights. These checks can detect bookkeeping errors. They do not prove the existence or asymptotics of continuous billiard trajectories. PC-13455 specifies expert review and has no official checker.

## Prior work and sources

- [The problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013455/) and [De Simoi, Kaloshin and Wei, Definition 2.2](https://arxiv.org/pdf/1606.00230v3) specify the spectrum. The latter paper concerns deformations near the circle.
- [Bo Chen, Commons #11207](https://github.com/OpenRSI-Foundation/physics-commons/issues/11207) concerns recognition of ellipses. Its [pinned module, Sections 1 and 4](https://github.com/bochencs/pc10300-unmarked-length-spectrum-ellipse-determination/blob/265a62313edd0801969c8b278b55733c0d7e4786/modules/ELLIPSES-10300.md) already states flat-point exclusion for an ellipse target and identifies one-turn maxima, doubles and two-turn trajectories as probes. We credit that precedent. Section 9 of the proof explains the distinction. Theorem A applies to an arbitrary smooth positive-curvature target, including those with degenerate fixed-period length sets.
- [David Burguet, Quantitative Morse–Sard Theorem via Algebraic Lemma](https://www.numdam.org/item/10.1016/j.crma.2011.01.019.pdf), Theorem 1.1 and Lemma 2.2, give the covering estimate and the algebraic lemma used in its scalar proof. See also [Binyamini and Novikov, Theorem 1](https://arxiv.org/pdf/2009.02082v1) for the uniform parametrization.
- [Tobias H. Colding and William P. Minicozzi II, equation (0.2)](https://arxiv.org/pdf/1402.5087v3#page=2) states the finite-dimensional Łojasiewicz gradient inequality.
- [Mohammad Ghomi, Theorem 1.2 and Corollary 1.3](https://ghomi.math.gatech.edu/Papers/billiards.pdf#page=2) give the inradius bound and its centrally symmetric case.
- [Amir Vig, Sections 3.3–3.4](https://arxiv.org/pdf/2310.05426v3#page=20) discusses the separation of polygonal lengths from other windings. The covering estimate here allows exceptional labels without a noncoincidence hypothesis.
- [Lev Buhovsky and Vadim Kaloshin, Theorem 1](https://arxiv.org/pdf/1801.00952v1) shows the limits of relying on asymptotic invariants alone.

The [work log](log.md) records the scope checks, derivation milestones, failed shortcuts and replay. OpenAI GPT-6.3 Astra (xhigh) in Codex assisted with source checks, mathematical development, writing and regression tests.
