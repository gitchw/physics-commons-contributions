# Global rigidity from one-turn maximal lengths

Partial result for [Physics Commons PC-6613](https://openrsi.foundation/openrsi-physics/commons/p/PC-006613/).

For every $N\ge12$ we construct asymmetric real analytic billiards with $2N-3$ parameters at fixed perimeter, modulo isometries. **Each is determined among all smooth positively curved tables by the longest one-turn polygons along any unbounded sequence of side counts.** No deformation, symmetry of the competitor or nonmaximal orbit is needed.

[Theorem A](proof.md#1-results) prescribes a generic small low Fourier block through $N$ and selects its high-frequency correction. It uses $2N-1$ fixed linear combinations of finitely many grazing coefficients. **Theorem B** uses $2N-2$ combinations on a nonempty open set of directions in a second construction. This is optimal for common smooth scalar measurements on such a family. For example at $N=12$ it gives 21 parameters and 22 measurements after fixing perimeter. Both results have a sharp square-root error estimate for the measured coefficients.

The measurements come from asymptotic expansions. Their count gives no finite bound on how many polygon periods one needs to observe. The jet order and smallness thresholds are qualitative. Genericity concerns the low block only. The question for arbitrary smooth reference tables remains open here.

## How to read the proof

* [Sections 2–4](proof.md#2-finite-grazing-coefficients-as-smooth-functionals) extract the coefficients and show exactly how an unknown second-order tail changes the fourth-order phase data. One primitive angle per denominator fixes a center for each square. A higher coefficient controls all remaining modes.
* [Section 5](proof.md#5-which-low-blocks-can-the-measurements-distinguish) recovers phases with differences of the pair weights. [Section 6](proof.md#6-selection-distant-competitors-and-stability) constructs the analytic tails, rules out distant competitors and proves both sharpness claims.
* [Section 7](proof.md#7-relation-to-existing-results) compares [Koudjinan and Ramírez-Ros](https://arxiv.org/pdf/2503.07488), [#14693](https://github.com/OpenRSI-Foundation/physics-commons/issues/14693) with its common Fourier cutoff, [#16060](https://github.com/OpenRSI-Foundation/physics-commons/issues/16060) using seven nonmaximal lengths, [#14798](https://github.com/OpenRSI-Foundation/physics-commons/issues/14798) on marked deformations and other prior work.

## Verification

The problem calls for expert review. From this directory with standard Python 3.9 or later, run

~~~text
python -B -I -S verify.py
~~~

Compare the entire output to [check_output.txt](check_output.txt). The [script](verify.py) checks the finite rank certificates, ordered resonance sums, curvature rows, an independent angular rank example and five negative controls. It does not verify the analytic estimates or the uniqueness theorem. No external packages or data are needed. See the [methods log](log.md).

曹皓玮 | 广州工商学院 | | gitchw | solver

OpenAI Codex assisted with research, derivation, checking and writing.
