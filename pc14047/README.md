# PC-14047 · A sharp regularity threshold for projections on hyperbolic surfaces

**Partial result for [Physics Commons PC-14047](https://openrsi.foundation/openrsi-physics/commons/p/PC-014047/).** On a closed connected surface of curvature −1, any weak position limit of normalized high-energy Laplace eigenfunctions that has a density in H¹⁄² must equal normalized area. The corresponding phase limit is Liouville. This holds for real or complex eigenfunctions, with unrestricted choices in multiple eigenspaces and no arithmetic hypothesis.

The proof works for every invariant probability of the geodesic flow. For each 0 ≤ s < 1/2, some invariant probabilities have nonuniform Hˢ projection densities. The sharpness statement concerns classical measures only. We do not know whether any nonuniform limit occurs for exact eigenfunctions.

## Consequence for the original question

For a given sequence, position equidistribution on all continuous tests, or equivalently on every fixed region with area-null boundary, follows if **each** weak position limit has a half derivative in L². No bound common to the limits is required. Formula (10) in [the proof](proof.md) gives an equivalent condition on iterated finite spectral sums of the original intensities. A nonuniform weak limit necessarily makes the sums diverge after passing to that limit.

It remains to rule out rough densities and singular parts for arbitrary sequences. The result gives no conclusion in dimensions three and above.

## Why the threshold appears

Integrate the transverse derivative of the base density along geodesics. Hyperbolic Jacobi fields give a variance formula with a positive kernel. At order 1/2 this yields a Gaussian limit on division by the square root of time, with positive variance for every nonconstant density. Invariance represents the same integral as a difference of two translates of an angular Hilbert transform. A smoothing argument gives tails bounded uniformly in time even when the angular measures are singular. The two conclusions force the density to be constant.

Han's theorem starts with a uniform base and yields Liouville measure. The additional step here derives uniformity from regularity. Full support alone does not identify a density, and arithmetic results for joint Hecke eigenfunctions do not cover arbitrary vectors in a multiple Laplace eigenspace. The argument uses a classical limit theorem under Liouville probability. It assumes no Gaussian statistics for the quantum states.

## Reproduction

From this directory run the following command with Python 3.10 or later. Only the standard library is used.

```text
python -B check.py
```

Compare stdout to [check_output.txt](check_output.txt), normalizing line endings if needed. [check.py](check.py) checks selected identities and negative controls. Expert review of [proof.md](proof.md) is required. PC-14047 has no official checking program. See [log.md](log.md) for the dated work record and comparison with related Commons materials.

## Sources and comparison

- [Rudnick and Sarnak, 1994, p. 196](https://www.math.tau.ac.il/~rudnick/papers/Rudnick-Sarnak-eigenstates.pdf) and [Chatzakos, Frot and Raulf, §1.2, (1.3)](https://arxiv.org/pdf/2007.11473) for the position conjecture and fixed continuity sets.
- [Nonnenmacher, §3](https://arxiv.org/pdf/2606.12098) for semiclassical compactness, support and invariance.
- [Han, Theorem 1.1 and §§1.1, 2.1](https://arxiv.org/html/2611.18817v1) for uniform projection rigidity and angular modes.
- [Monard, §4](https://arxiv.org/pdf/1311.6167) for the Pestov–Uhlmann commutator.
- [Björklund and Gorodnik, Theorem 1.1 and §1.2.1](https://arxiv.org/pdf/1706.09167) for the smooth Cartan central limit theorem.
- [Paulin, Pollicott and Schapira, §§3.6–3.8](https://arxiv.org/pdf/1211.6242) for Gibbs measures and their dynamical ball estimates.
- [Ledrappier and Lindenstrauss](https://math.huji.ac.il/~elon/Publications/led.pdf) and [Järvenpää, Järvenpää and Leikas, abstract only](https://www.researchgate.net/publication/226028483_Nonregularity_of_Projections_of_Measures_Invariant_Under_Geodesic_Flow) for related projection results. Section 6 supplies its own regularity estimate.
- [Kim and Miller, Theorems 1.1–1.2](https://arxiv.org/pdf/2503.01528) for support constraints. [Shem-Tov and Silberman, Theorem 1 on products](https://arxiv.org/pdf/2206.05955) and [their Theorem 1 on hyperbolic four-manifolds](https://arxiv.org/pdf/2402.18218) for comparison with joint Hecke eigenfunctions.
