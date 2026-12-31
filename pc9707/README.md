# PC-9707 · Strong closing on periodic symplectic submanifolds

**Partial result for [Physics Commons PC-9707](https://openrsi.foundation/openrsi-physics/commons/p/PC-009707/).** In every even dimension at least four, there is a C¹-open neighborhood of the block cat map times an irrational sphere rotation on a torus times a sphere, among smooth symplectomorphisms with the stated product form, in which every map is rational and satisfies strong closing. The product itself has an open band free of periodic points. Its action on first homology excludes both Hamiltonian maps and maps that can be made periodic by Hamiltonian composition.

For a general closed symplectic M and a smooth rational ψ, use exactly F_s = ψ ∘ φ¹_{sH}, with a prescribed smooth nonzero nonnegative H vanishing near both time endpoints. A hit means a periodic point in the spatial projection of its closed support. There is no splitting condition on H.

- **Quantitative surface case.** Suppose a compact connected embedded C³ symplectic surface S without boundary returns under ψ^q with third-order normal hyperbolicity as in Section 1 of the [proof](proof.md). Let A be its area and B the maximum on S of the first q terms of the orbit sum of the time integral of H. If B > 0, every positive-length subinterval J sufficiently near zero contains a hit. For any fixed 0 < b < B the period can be taken at most q(A/(b |J|) + g − 1 + A/λ), where g is the genus and the ambient vertical class is λ times an integral class, λ > 0. The neighborhood of zero can depend on b, H and the chosen return.
- **Rigid return case.** For a smooth compact connected embedded symplectic submanifold of positive dimension without boundary with the same normal domination and B > 0, a γ-rigid Hamiltonian return suffices in any dimension. Either there is a hit at zero or there is a hit at every sufficiently small positive parameter.
- A dense union of eligible submanifolds gives the corresponding conclusion for every H. The unrestricted question remains open here. No residual-set claim about [PC-2987](https://openrsi.foundation/openrsi-physics/commons/p/PC-002987/) is made.

## Method and prior work

The argument transports coordinates symplectically normal to the moving submanifold. The parameter generator on the return then becomes a nonnegative sum over the intervening ambient steps. Freezing bounded-period orbits under a no-hit hypothesis allows smoothing at a fixed degree with control of the rational lattice. This transfers the surface gap argument of [Edtmair–Hutchings](https://arxiv.org/abs/2110.02463v5) and the rigid-map argument of [Çıneli–Seyfaddini](https://arxiv.org/abs/2210.00771v2) to coupled ambient paths. [Xia–Zhang](https://arxiv.org/abs/math/0503225) prove generic density near dominated products. Here stronger domination gives a statement for each rational map and each prescribed scalar path. See [proof.md](proof.md) for all assumptions, the examples and specific references.

## Reproduction

Run in this directory with standard Python 3.10 or later. No third-party packages or network calls are needed.

    python -B check.py

Compare the output line by line with [check_output.txt](check_output.txt). A line starting with REJECT means an intentionally incorrect variant failed as expected. A failed check raises an exception. The script uses rational arithmetic for the polynomial identities and a separate numerical integration for the path formula. It tests examples and sign conventions. It cannot verify the persistence or Floer inputs, or certify the general proof. The problem uses expert review.

[log.md](log.md) records the literature and method checks. The argument and checks were developed with OpenAI Codex. No independent referee review or official verdict is claimed.
