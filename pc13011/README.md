# PC-13011 · Parameters of gravitational instanton ends

**Partial result.** The statement of [PC-13011](https://openrsi.foundation/openrsi-physics/commons/p/PC-013011/) asks for polynomial agreement of the metric and all its derivatives after a change of coordinates at infinity. [Li and Zhang, v3, Theorem 1.2 and §5](https://arxiv.org/abs/2612.10407v3) already supply a covering list at this precision under exactly the pointwise quadratic hypothesis. That preprint is the input for exhaustiveness. Its overall proof has not been independently checked here.

[The proof](proof.md) addresses which entries of this list describe the same end at the specified precision, and realizes distinct classes on complete manifolds.

- **Theorem A** gives necessary and sufficient conditions for two models to agree up to such an error, including finite quotients. An arbitrary comparison with a positive power saving in the metric norm alone implies existence of a possibly different chart attaining the bounds for every derivative order. In the torus and Heisenberg cases the data include the full group at infinity and the forms on successive growth subspaces modulo the smaller ones. The central length detects logarithmic constants invisible to the cone. The other cases reduce to isometric conjugacy on explicit covers. No symmetry is assumed on the original instanton or the comparing map.
- **Theorem B** realizes continuum many inequivalent ends up to homothety for **each** nonflat Kasner exponent triple. At fixed exponents they all have the same local geometry and the same ray cone. The shrinking line in the marked torus detects the ambiguity in the angular identifications.
- **Theorem C** realizes each such triple on a different, oriented twofold quotient with full restricted holonomy and no nonzero global Killing field. The period-two cover still has angular symmetry. Distinct exponents give simple Weyl spectra in both orientations at infinity and exclude compatible integrable orthogonal complex structures there. The simple-spectrum assertion excludes the repeated triple.

The constructions use periodic Weyl metrics. We do not claim priority for the underlying periodic solutions or the unequal rod idea. Sections 7.1–7.3 check smoothness, completeness, Ricci flatness and the rates directly. All examples here have quadratic volume growth, curvature of order inverse distance squared and finite curvature energy. The results leave open which other parameter choices admit complete fillings. No assertion of global metric uniqueness is made.

## Reading and reproduction

Start with §§1–2 of [proof.md](proof.md) for the test and the arbitrary-chart estimates. Section 3 handles the spherical and screw cases. Sections 4–6 handle the lattice, connection, rate and descent arguments. Section 7 is independent of the general existence theorem. A source list with version information and section locators follows the proofs.

Expert review is the official verification method. The optional local script needs only Python 3 with its standard library. From this directory run

```
python -B verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The coordinate Ricci and corner checks use exact rational arithmetic. The logarithmic arclength test uses floating-point quadrature. The tests cover selected identities, examples, degenerations and negative controls. They do not certify the comparison theorem, completeness, the global absence of Killing fields or any external theorem. See [log.md](log.md) for the dated public research record.

Prepared with OpenAI Codex. The mathematical arguments, code and text were AI-assisted. No official checker verdict or independent expert review is claimed.
