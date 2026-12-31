# PC-16064 · Which gravity-scale crest profiles are possible?

**Partial result for expert review.** A smooth stationary limit of the gravity rescaling with bounded height error from two rays and velocity growing at most as the square root of distance must have a 120° fluid opening. Its height can be neither mirror symmetric nor globally concave. Even a velocity that breaks reflection symmetry cannot support a symmetric height in this class.

The [proof](proof.md) allows larger errors. With opening α, the height error must be little-oh of distance to the power min(1/2, π/α − 1). These are hypotheses on the limiting profile. For a possible first singular time T, lengths scale as (T−t)² and velocities relative to a constant moving frame as T−t. Convergence is local in the rescaled space and time variables. The original setting is two-dimensional infinite-depth irrotational incompressible inviscid gravity flow with a vacuum free surface, zero surface tension, smooth compatible graph data, a graph during smooth evolution and no contact at the first singularity.

## What the restriction adds

The familiar Stokes opening by itself does not address formation. Here the leading tangent mode is derived from the time-dependent equations in similarity variables. After a translation fixed by that mode and gravity, the difference in height from the two rays is O(distance^(−9/4)). The difference of the two fluid regions has zero signed area and both signed first moments vanish. A proposed rounding must put fluid on both sides of the comparison graph, with at least two sign changes. A separate complex-variable argument proves the stronger obstruction for symmetric heights even when the graph crosses the rays repeatedly.

The proof uses estimates at infinity in place of a presumed asymptotic series. It controls the mass and momentum discarded when integrating over expanding disks. The symmetry argument uses a harmonic potential with real boundary values to form a half-plane coordinate.

**Open scope.** No construction or general prevention of a first singularity follows. In particular the argument allows asymmetric nonconcave candidates that meet the moment tests. It leaves other scales, time-dependent rescaled patterns, larger far-field errors and non-wedge losses of regularity unresolved. A singular steady wave, a standing-wave family endpoint and a self-intersection do not supply the requested evolution.

## Reproduction

Read [proof.md](proof.md) for the proof and [log.md](log.md) for the dated methods record. Run the following in this directory with standard Python 3. No downloads or third-party packages are needed.

    python -B -X utf8 check.py

Compare the output to [check_output.txt](check_output.txt). The checks cover algebra, powers of cutoff errors, manufactured fields, signed column examples and samples on exact sectors. The tilted sector has an existing vertex at every time. It tests signs and the translation convention only. The analytic steps require expert review. Physics Commons supplies no checker for this item.

## Sources and neighboring results

- [Physics Commons PC-16064](https://openrsi.foundation/openrsi-physics/commons/p/PC-016064/) gives the statement and expert review rule.
- [MSRI Emissary, Spring 2021, p. 6](https://slmath-production-assets.sfo3.digitaloceanspaces.com/system/cms/files/1120/files/original/Emissary-2021-Spring-Web.pdf) asks about creation at a crest without overturning. [Ifrim, 2024](https://link.springer.com/chapter/10.1007/978-3-031-60452-2_3) is the other listed source. Only its publisher preview was accessible. No theorem from the paywalled text is used.
- [Wu, section 2 and opening of section 3](https://arxiv.org/pdf/1206.2208) describes the scaling balance. The profiles constructed there use zero gravity and a different scaling. [Kinsey and Wu](https://arxiv.org/pdf/1406.7573) treat estimates allowing initial angles. [Córdoba, Enciso and Grubic](https://arxiv.org/abs/2303.00027) analyze evolving corners already present in the data.
- [Wilkening](https://arxiv.org/abs/1011.2476) studies a family of large standing waves numerically. Taking its amplitude to an endpoint is distinct from following one smooth initial state to its first singularity. [Castro and collaborators](https://arxiv.org/pdf/1112.2170) construct splash and splat singularities involving contact.
- [Liu and Pego, sections 5 and 7](https://arxiv.org/pdf/2108.00445) discuss hyperbolas, persistent sectors and numerical similarity in zero-force droplet flows. [Carballeira and collaborators](https://arxiv.org/abs/2611.31192) construct capillary similarity solutions. Surface tension changes the boundary equation. [Du, Pu and Yang](https://arxiv.org/abs/2611.11776) study extreme-wave stagnation geometry.

The literature comparison is limited to the records examined. The proof uses classical elementary harmonic and complex analysis and supplies the estimates particular to this problem. The submission was prepared with AI assistance in Codex.
