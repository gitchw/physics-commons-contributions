# A one-path derivative test for analytic disk rotations

**[PC-15842](https://openrsi.foundation/openrsi-physics/commons/p/PC-015842/) · partial result · expert review**

If a global analytic conjugacy fails, then for each sufficiently large time horizon $N$ there must be an inner invariant analytic circle on which **every** starting point exhibits at least $C_fN^\eta$ growth in some spatial derivative of some forward iterate by time $N$. The order is at most $r$. Both $r$ and $\eta>0$ are given in the [proof](proof.md) in terms of the Diophantine exponent.

Consequently it suffices to bound the full spatial derivatives through order $r$ on **one** path from the fixed point to the boundary by $o(N^\eta)$ along a subsequence of horizons, taking the maximum over the path and all times up to each horizon. The path can be a radius. This condition also follows from a global $C^r$ conjugacy. The conclusion gives one analytic coordinate map on the closed disk, including the centre and boundary.

We do not prove that the growth condition always holds. The differentiability order is large and the exponent small. For $\tau=1$ in the distance-to-integers convention, the proof uses $r=7200$. This is a theoretical criterion.

## Method

On the disks reached from the centre, an averaged metric and Gauss–Bonnet control the speed of the circle action. An analytic family with two adjustable translations provides quantitative estimates even when the twist vanishes. Matching the actual parametrized orbits forces both translations to vanish. This gives a polynomial bound for phase variation of spatial derivatives. Two forward samples based at the same point recover a derivative at another phase. If the action remains bounded, the limiting orbit supplies an analytic collar and the exponential map gives global coordinates.

## Review and reproduction

- Read [proof.md](proof.md) for the argument and [log.md](log.md) for the dated checks.
- Run `python -B verify.py` in this directory with Python 3.13. Compare standard output to [check_output.txt](check_output.txt).
- [verify.py](verify.py) uses only the standard library. It checks exponent margins, inverse derivative recurrences, frame identities and the rank, signs and means in two exact cyclic examples. Five negative controls must fail internally. The cyclic examples only test algebra. The script cannot certify analytic estimates or continuation. There is no official checking program.

## Sources and scope

- [Fayad and Krikorian, Some questions around quasi-periodic dynamics](https://webusers.imj-prg.fr/~bassam.fayad/ICM_FayadKrikorian-cor.pdf), Question 6, states both smooth and analytic problems. The surrounding discussion distinguishes perturbative and global results.
- [Avila, Fayad, Le Calvez, Xu and Zhang, On mixing diffeomorphisms of the disc](https://webusers.imj-prg.fr/~bassam.fayad/AFLXZ_revised.pdf), sections 1.1 and 1.3, supplies the centre result used here. The discussion after Theorem 3 concerns closeness to a rotation. Section 1.5 discusses derivative growth and rigidity of iterates.
- [Fayad and Krikorian, Herman’s last geometric theorem](https://doi.org/10.24033/asens.2093), [author text](https://webusers.imj-prg.fr/~bassam.fayad/herman_ann_ens_second_revision.pdf), Theorem 1 and Corollary 1, treats accumulation and local smooth rigidity.
- [Berger, Analytic pseudo-rotations II](https://arxiv.org/pdf/2402.15303), Theorem C, constructs a transitive example. The Diophantine centre result rules out transitivity under the present assumptions.
- [Bramham and Zhang, On pseudo-rotations of the annulus with generic rotation number](https://arxiv.org/pdf/2301.04486), section 1.2, discusses smooth approximation and the Avila–Krikorian announcement. No announced theorem is used as an input. See also [Low-dimensional topology and symplectic dynamics](https://arxiv.org/pdf/2510.07680), section 7, for the smooth question.
- [De la Llave, González, Jorba and Villanueva, KAM theory without action-angle variables](https://empslocal.ex.ac.uk/people/staff/mag208/publications/LlGJV-nl.pdf), section 4, explains the geometric triangularization used in the analytic calculation. The proof here includes its own mean equations, estimates and uniqueness argument.
