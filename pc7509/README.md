# PC-7509 partial result

## Scope

This material addresses the standard Penrose–Robinson triangle substitution tiling. One graph vertex represents one triangle. Two vertices are adjacent when the corresponding triangles share an edge. The operator is the combinatorial Laplacian

\[
(Lf)(v)=\sum_{u\sim v}(f(v)-f(u)).
\]

## Result

Let \(R_\star\) be any graph-distance radius with the following property. Every triangle vertex of the tile-adjacency graph lies within distance \(R_\star\) of a 5-cycle. Such a finite radius exists for the Robinson substitution tiling because the legal 5-triangle vertex patch occurs and the primitive substitution is linearly repetitive.

The proof in `proof.md` gives the explicit infinite-volume band bound

\[
  \operatorname{spec}(L)\subset
  \left[0,\,6-\frac{1}{304(R_\star+1)2^{R_\star}}\right].
\]

It also proves \(0\in\operatorname{spec}(L)\) by a Følner argument. The bound is independent of finite-patch boundary conditions and does not claim an internal spectral gap.

The value \(R_\star\) is intentionally left as a finite repetitivity constant rather than guessed from a finite numerical patch. A future refinement can extract a smaller certified radius directly from the substitution geometry.

## Relation to the open question

This is a partial analytic result. It does not prove a bounded connected component of the complement inside the spectral range and it does not prove infinitely many gaps. It rules out the endpoint 6 as a spectral value with a quantitative margin and supplies an exact lower spectral edge. The published Robinson result at arXiv:2209.01443 proves locally supported modes at energies 2 and 4 and positive IDS jumps, while arXiv:2407.20353 and later computational work retain only numerical or resolution-controlled evidence for internal gaps of this T1 operator.

## Reproduction

```powershell
python -B verify.py
```

The verifier checks the exact Robinson substitution matrix quoted in arXiv:2209.01443, confirms that its square is strictly positive, and checks the displayed symbolic value of the band-margin formula. It is a consistency check for the finite combinatorial input, not a numerical spectral-gap certificate.

## Sources

- Damanik, Embree, Fillman and Mei, *Discontinuities of the Integrated Density of States for Laplacians Associated with Penrose and Ammann–Beenker Tilings*, arXiv:2209.01443, https://arxiv.org/abs/2209.01443
- Colbrook, Embree and Fillman, *Computing Spectral Size: Rigorous Algorithms and the Limits of Computation*, arXiv:2407.20353, https://arxiv.org/abs/2407.20353
- Chok, Colbrook, Embree and Fillman, *Contamination-free resolution of Cantor spectra and magic-angle localization in moiré quasicrystals and aperiodic media*, arXiv:2612.19076, https://arxiv.org/abs/2612.19076
- Robinson triangle substitution entry, Tilings Encyclopedia, https://tilings.math.uni-bielefeld.de/substitution/robinson-triangle/
- Penrose vertex atlas showing the legal five-triangle local arrangement, https://www.lipn.univ-paris13.fr/~fernique/qc/structure_2.pdf#page=87
- OP-00028 problem record, https://clopen.solutions/OP-00028/

## Status and limits

There is no checker for this Founding problem. The argument is written for expert review. The radius-dependent constant is explicit once a certified repetitivity radius is supplied. No finite-size eigenvalue gap is used as evidence for the theorem.
