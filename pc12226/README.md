# No common Euler return on explicit perforated disks and open families of surfaces with walls

Partial result for [Physics Commons PC-12226](https://openrsi.foundation/openrsi-physics/commons/p/PC-012226/). The [proof](proof.md) covers every Sobolev index $s>2$ in the question.

**One concrete domain has no nonconstant periodic Euler geodesic.** Take the unit disk with two circular holes centered at $(\pm1/2,0)$ of radius $1/1200$. The conclusion persists for small smooth perturbations of all three walls. It applies to arbitrary time-dependent classical solutions.

More generally, the proof gives quantitative conditions for any finite number of small holes near a diameter. For each orientable surface of negative Euler characteristic with boundary, it also constructs a flat metric and a $C^1$-open neighborhood of smooth metrics excluding returns. On a closed surface of genus at least two, the conclusion is conditional. For each fixed essential simple closed curve, some nonempty open set of metrics excludes returns preserving that curve throughout the motion.

## Why the wall matters

A common return fixes the pressure gauge via the action of each particle. On every wall the time integral of pressure in this gauge equals minus half the time integral of speed squared at the same point. The proof uses zero winding of boundary trajectories and allows nonzero circulation. This sign turns the boundary term in an integrated momentum identity into an obstruction. We construct fields with the required divergence, strain and normal signs.

The earlier result [4] constrains the topology or size of moving components on closed surfaces. Here there is a physical wall term even when the whole fluid moves. The wall identity and geometric constructions exclude all nonzero returns on the specified domains. General planar domains, arbitrary metrics and unrestricted closed-surface existence remain open in this work.

## How to check

Read [sections 2–3](proof.md) for the identity and criterion, section 4 for the perforated disks, and sections 5–7 for the flat examples, stability and cutting argument. PC-12226 is judged by expert review. There is no official checking program.

Run `python -B check.py` in this directory with Python 3 and compare with [check_output.txt](check_output.txt). The standard-library script checks exact rational bounds, independently computes the strain in Cartesian coordinates, and includes seven negative controls. For the formula check it clears a common denominator of degree at most twelve in the circle parameter. Thirteen arguments determine each polynomial, and four choices determine the affine dependence on the cutoff and its first two derivatives. Failed sufficient conditions give no evidence for existence. The script does not certify the PDE or the geometric proof.

[Methods and checks](log.md) records the source review and verification. OpenAI Codex assisted with the mathematics, writing and checks.

## References and comparison

1. B. Khesin, G. Misiołek and A. Shnirelman, [Geometric Hydrodynamics in Open Problems](https://www.math.toronto.edu/khesin/papers/Problems_in_GHD_ARMA.pdf), §5.3, Problem 10, p. 13 ([arXiv](https://arxiv.org/abs/2205.01143)). The original question includes planar domains with holes and surfaces with walls.
2. [AIM entry 146](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/146-closed-euler-geodesic.md) asks for existence on every **closed** higher-genus surface. The planar counterexamples do not answer that version.
3. T. D. Drivas and F. Torres de Lizaur, [Geodesics on group of measure preserving diffeomorphisms do not self-intersect](https://www.math.stonybrook.edu/~tdrivas/notes/non-intersecting-geodesic.pdf), Theorems 2–3, on recovery of periodicity from a repeated configuration.
4. Y. Ma, [A support obstruction to periodic Lagrangian Euler motion](https://github.com/yuema137/physics-commons-tasks/blob/09f466d7bbce9ba5a7a8d6900f5fbbf6cb703cfe/results/pc-090530-pc-90530/PC-90530.md), [Commons #13358](https://github.com/OpenRSI-Foundation/physics-commons/issues/13358) for PC-90530. Section 1 supplies the action gauge and the interior deformation argument used here.
5. Q. Qian, [Commons #3766](https://github.com/OpenRSI-Foundation/physics-commons/issues/3766) and [fixed proposal](https://github.com/QingyunQian/OpenProblemHunter/tree/1cb2b4563e7cbe4741dd966d02be50d526a84f46/proposals/closed-l2-geodesics-volume-preserving-diffeomorphisms-higher-genus). Its existential question concerns some closed surface. The steady circle-action obstruction is prior work. See also [Drivas–Elgindi](https://arxiv.org/abs/2203.17221), §3.3, and [Shimizu](https://arxiv.org/pdf/2309.13299), Theorem 2, on hydrodynamic Killing fields.
6. D. Chae, [Liouville type of theorems for the Euler and the Navier–Stokes equations](https://arxiv.org/abs/0809.0743). Related pressure-sign arguments in the whole space.
7. Additional comparisons include [Bauer–Maier](https://arxiv.org/pdf/2606.26843) on strong metrics, [Heslin–Preston](https://arxiv.org/pdf/2602.13929) on explicit nonstationary solutions, and [Drivas–Elgindi–Jeong](https://arxiv.org/pdf/2305.09582) on twisting in annular flows. We use no theorem from those papers.
