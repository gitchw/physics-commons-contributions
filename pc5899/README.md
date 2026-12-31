# A radial continuation criterion for axisymmetric flow with swirl

**Partial result for [Physics Commons PC-5899](https://openrsi.foundation/openrsi-physics/commons/p/PC-005899/).** In a smooth bounded domain of revolution containing part of its axis, a sufficiently small local weak L² size of the radial velocity near the axis prevents a first singularity. The test includes the ends of the axis at the wall. It allows arbitrary smooth compatible prescribed velocity and body force, with no smallness condition on the swirl. Unconditional global regularity and the existence of singular data remain open.

## What to measure

Normalize viscosity to one as in [the proof](proof.md). On every meridian square (R,2R) × (y,y+R) measure the planar area with r < ρ and |uʳ| > k + λ. Take the supremum of λ times the square root of this area over every R > 0, real y and λ > 0. Let K(t) be the least nonnegative k making that supremum at most ε. Here ρ is any fixed positive radius.

For some domain constants ε, γ > 0, failure at T forces

    liminf_{M→∞} (log M)⁻¹ ∫[t₀,T) min(K²,M²) dt ≥ γ

on every terminal interval. Thus even ∫ K²/log(e+K) dt < ∞ suffices for continuation. The constants are existential. This is a conditional result about the evolving velocity.

## What changes at the wall

Testing the meridional velocity against the Dirichlet Stokes operator leaves a harmonic pressure contribution. A curl identity removes the undifferentiated axial velocity. Correcting the remaining axial shear by a tangential derivative at each pole makes a boundary Hardy estimate available. A harmonic mean-value bound on small squares controls its pairing with the pressure gradient. The resulting estimate closes together with the fourth power of swirl. Section 8 gives a ball example where dropping pressure changes the answer and energy-class test fields separating the spatial hypotheses.

## Prior work and limits of the comparison

- [Neustupa and Pokorný (2001), Theorem 1](https://dml.cz/manakin/handle/10338.dmlcz/134015) gives a radial Serrin condition in the whole space. We use the related swirl and meridional energy strategy. The present argument handles a physical Dirichlet wall and permits radial concentration beyond the Serrin hypotheses in the sense illustrated in §8.
- [Zajączkowski (2010), equation (1.1) and radial conditions](https://www.mathnet.ru/php/archive.phtml?jrnid=znsl&option_lang=eng&paperid=3899&wshow=paper) studies a cylinder with frictional slip and local smallness conditions involving three-dimensional L³ of radial velocity or L^(3/2) of radial velocity divided by r. [Grygierzec and Zajączkowski (2026)](https://link.springer.com/article/10.1007/s00021-026-01022-9) couple component and vorticity boundary conditions and use azimuthal velocity integrability. We retain the full velocity trace, so a homogeneous azimuthal vorticity condition cannot be used.
- [Haozun Huang, Theorem C, Hexagon v1](https://hexagonmath.org/pdf/2612.06085v1) states an interior criterion for unforced suitable weak solutions of (1.1). In (1.8) at exponent 3, any finite uniform weak L³ norm of the inward radial velocity suffices. It also gives short-window tests. Here both signs enter a small local planar weak L² excess, with a separate time criterion. We include smooth forcing and the physical Dirichlet boundary in a smooth continuation problem. Neither set of hypotheses contains the other on the kinematic fields in §8. No superiority over the one-sided interior theorem is claimed.
- [Shahmurov, compression and source work](https://arxiv.org/abs/2610.24142) concerns whole-space flows and includes inward-compression tests. The criterion here measures both signs of radial velocity. [Grygierzec, conditional energy bounds](https://arxiv.org/abs/2612.46340) studies concentration of the azimuthal component and cumulative interaction estimates.
- The circulation r u^θ literature includes [Palasek, logarithmic criterion](https://arxiv.org/abs/2610.29012), [Li, Liu and Zhang, quarter-logarithmic criterion](https://arxiv.org/abs/2612.39204) and [Yiping Zhang, moving annuli](https://arxiv.org/abs/2612.44054). The last tests circulation in radial intervals at fixed z. We use a planar distribution function for radial velocity. No improved circulation exponent is claimed.
- Other official comparisons include [Constantin, Ignatova and Vicol, analytic forcing](https://arxiv.org/abs/2609.20803) and [Barker and Hu, norm inflation](https://arxiv.org/abs/2610.33973). Their settings and claims differ from the present Dirichlet continuation question.
- Linear estimates used in the proof are [Solonnikov (2003), Theorem 1.1](https://www.mathnet.ru/eng/rm613) and [Cook, Theorem 10](https://www.johndcook.com/NavierStokes.pdf). For background on harmonic pressure at no-slip walls see [Liu, Liu and Pego, Stokes pressure](https://sites.math.duke.edu/~jliu/pdf/Liu_Liu_Pego_RIMS_2007.pdf). No sharp pressure constant from that work is needed.

These comparisons concern the stated hypotheses and conclusions. The recent preprints were screened for scope, without independent validation of their proofs. No earlier PC-5899 submission was found in the searches recorded in [log.md](log.md). Priority is subject to review.

## Replay

From this directory with Python 3 and its standard library, run

    python -B verify.py

Compare stdout with [check_output.txt](check_output.txt). The exact rational checks and deliberate negative controls examine examples and algebra. The official mode is expert review. The proof is in [proof.md](proof.md), and the checks do not certify it.
