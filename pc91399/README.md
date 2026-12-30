# PC-91399 · A five-block preparation and a sharp restricted threshold

For four isotropic qubit pairs across the joint Alice–Bob cut, the largest fidelity $F_*$ attainable at Schmidt number at most five satisfies

$$
 0.74736336186027887816530693817908914997 < f \le F_* \le 5^{1/4}/2 .
$$

Here $f$ is an algebraic fidelity enclosed within $10^{-38}$ in [proof.md](proof.md). **The unrestricted Bell endpoint remains open.** The gain over the stated 0.7473632 preparation is about $1.62\times10^{-7}$ in fidelity. The main structural result is an exact threshold for a family of preparations and its persistence under small unrestricted perturbations.

One seed has just five positive rank-one blocks of size two. Averaging conjugations and pair permutations gives the exact target. A matching inequality proves optimality among decompositions with three sites in paired local bases, allowing independent row and column bases and arbitrary complex blocks. At equality the seed is unique up to phase, local conjugations and permutations. The second variation on the full complex rank-five manifold is positive transverse to these symmetries and scaling. Thus even an open neighborhood of the class has the same threshold. The proof gives no explicit neighborhood radius.

## Reproduction

Run `python -I -B check.py` here with Python 3.10 or later. Only the standard library is needed. The program has no network or file dependencies. Compare with [check_output.txt](check_output.txt). This is an author-supplied verifier for the finite parts of the proof. [Physics Commons PC-91399](https://openrsi.foundation/openrsi-physics/commons/p/PC-091399/) uses expert review.

The verifier isolates the polynomial root, checks the 19 orbits of block ranks, evaluates all 256 Pauli words at the center, certifies the 16 Hessian blocks after removing symmetry directions and runs five rejection tests. The analytic reductions, equality argument and neighborhood conclusion are in the [proof](proof.md). See the [research log](log.md) for the exploratory steps.

## Context and attribution

* [Ximing Wang's proposal #13865](https://github.com/OpenRSI-Foundation/physics-commons/issues/13865) states the four-copy rank-five question and explains the rank-five projector condition at the Bell bound. The seed here works below that bound and has unequal positive eigenvalues.
* [Terhal and Horodecki, Lemma 1](https://arxiv.org/pdf/quant-ph/9911117) gives the joint Bell bound. [Yue and Chitambar](https://arxiv.org/pdf/1808.10516) discuss the zero-error cost interpretation. The finite proof here uses the elementary coefficient-matrix bound directly.
* [Wang's parent record](https://zenodo.org/records/25126037) and [manuscript source](https://github.com/vexpaer/justsomepaper/blob/62f1d3e1e870ddc3b12fd09d726397660f5806b5/papers/isotropic-zero-error-schmidt/isotropic-zero-error-schmidt.tex) give the broader finite-copy context. [The four-copy surface certificate](https://github.com/vexpaer/justsomepaper/tree/62f1d3e1e870ddc3b12fd09d726397660f5806b5/papers/isotropic-zero-error-schmidt/rank-five-four-copy-heterogeneous-surfaces) supplies the previous equal lower bound and also covers unequal fidelities. This work improves the equal point only.
* Wang's [odd-sector paper](https://github.com/vexpaer/justsomepaper/blob/807384d5a61c7b839c668397f153e63a03be9e77/papers/isotropic-zero-error-schmidt/odd-sector-projector-geometry/paper.tex) already uses Walsh matrices, block ranks and dual inequalities for restricted **projectors** at Bell saturation. The [one-site exclusion](https://github.com/vexpaer/justsomepaper/blob/807384d5a61c7b839c668397f153e63a03be9e77/papers/isotropic-zero-error-schmidt/even-spin-flip-single-classical-exclusion/paper.tex) and [branch bounds](https://github.com/vexpaer/justsomepaper/blob/807384d5a61c7b839c668397f153e63a03be9e77/papers/isotropic-zero-error-schmidt/branch-parity-projector-rigidity/paper.tex) cover other endpoint obstructions. The new dual uses the complex two-by-two determinant constraint for general seeds, finds matching primal and dual equality conditions below Bell saturation and controls perturbations in every rank-five tangent direction. The weight estimate over $F\ge0.7476$ has a different range and class from the earlier endpoint-only estimates.
* [Issue #12103](https://github.com/OpenRSI-Foundation/physics-commons/issues/12103) concerns six copies. [Y. Sultan Abylkairov's #12347](https://github.com/OpenRSI-Foundation/physics-commons/issues/12347) and [its proof](https://github.com/sultan11th/physics-commons-research/blob/fba62a7e4884c8b930919c933d942ce79ccce4cc/pc-91289/proof.md) concern rank three. Neither is used as a rank-five theorem.

Prepared with OpenAI Codex assistance. No platform checker or external review is claimed.
