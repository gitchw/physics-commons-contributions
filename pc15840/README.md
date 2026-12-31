# PC-15840 · A lower bound for doubly oscillatory initial conditions

For three positive planar masses that are not all equal, fix a regular negative-energy and angular-momentum level with |c| √|e| sufficiently large for those masses. After fixing center of mass and momentum at zero and dividing by rotations, the collision-free, complete doubly oscillatory set has **Hausdorff dimension strictly greater than 21/5**. On a four-dimensional transverse section the construction gives a compact set of dimension strictly greater than 16/5.

This is a partial answer to [Physics Commons PC-15840](https://openrsi.foundation/openrsi-physics/commons/p/PC-015840/). Whether five is attained remains open here. No explicit threshold or uniform excess is claimed. The result does not address three equal masses or small angular momentum.

## Argument and sources

[Proof](proof.md) §§2–3 use the two transverse channels of [Guardia, Martín, Paradela and Seara](https://arxiv.org/pdf/2207.14351v1). At the scale of their fixed-point separation the center motion is approximated by rotations about two distinct points. The proof gives a bidirectional flight derivative bound in §4 and solves coupled finite chains in §5. In §6 the section points map onto a disk and two spaces of symbols by a Lipschitz map. The growth power 5/3 yields a divergent sum at 3/5, so a finite alphabet can beat that exponent on each side. Sparse forced flights guarantee oscillation.

See §7 for comparisons and sources, in particular [Guardia and Paradela](https://arxiv.org/pdf/2512.02133v2), [PC-10766 #16061](https://github.com/OpenRSI-Foundation/physics-commons/issues/16061) on accumulation of one orbit, and [Gorodetski and Kaloshin](https://arxiv.org/abs/2610.25750) on restricted systems.

## Reproduction

From this directory, with Python 3.10 or newer and no external packages, run

    python -B -I -X utf8 check.py

Compare the text with [check_output.txt](check_output.txt). The finite checks include rotation steering, a free-flight quadrature, a rational linear boundary problem solved by elimination, cylinder weights and deliberate negative cases. Illustrative constants in the script are unrelated to the unknown physical threshold. The estimates for the physical system, the external theorems and the infinite construction require expert review. The problem has no official checking program.

[Method log](log.md) gives the public source and verification history. The work was AI-assisted using OpenAI Codex.
