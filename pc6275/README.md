# PC-6275 | Embedded pages and the Doicu–Fuchs bounds

**Partial result for [Physics Commons PC-6275](https://openrsi.foundation/openrsi-physics/commons/p/PC-006275/).** For positive embedded open-book pages that are global surfaces of section, the harmonic and pinching bounds of Doicu and Fuchs hold **if and only if** the oriented bindings and integral page classes in their complements range over a finite set. This gives compactness for a fixed book class, and for all such pages on rational homology spheres. No binding normal form or path of solutions is needed.

Throughout, the contact three-manifold is closed, the contact form is fixed and nondegenerate including iterates, and J is fixed and compatible. Genus is positive and bounded, with bounded energy and puncture count. Pages have smooth embedded closures and one simple positive end per binding component. The result concerns actual fibers of open books. Only the page being studied has to solve the equation.

## What is new

- For any such pages, two with the same oriented binding and page class are disjoint or identical. The proof compares closed one-forms on both sheets, including the common-ray case at a binding orbit. With one global solution section this gives a uniform graph bound, then an L² estimate by harmonic decay on the ends. Abbas treats a smooth family in a binding model. Von Bergmann's comparison is for a family with additional regularity assumptions.
- On an essential nonperipheral conformal cylinder of length L and circumference one, bounded average of the squared longitudinal component of γ forces the core, on a subsequence, to represent a simple closed nonbinding orbit missing the page. Thus if every nonbinding closed orbit hits the page, any such pinch forces ‖γ‖₂²/L → ∞. This already excludes the bounded-norm period pathology of Proposition 40 in [DF] for those pages.
- Using the zero-area mechanism of [Oh], interior rescalings on degenerating collars yield a cylinder over a disjoint orbit or a plane following a Reeb trajectory. In the closed-orbit hitting case, if ‖γ‖₂ diverges, normalized harmonic energy has Reeb-invariant weak limits on M. These conclusions describe selected regions and a weak limit, without asserting matching across an uncontrolled neck.

The proof uses [DF] for the final broken-building convergence and for the converse via relative homology. It does not establish finiteness of page classes in general, construct a counterexample, or settle the full compactification for arbitrary embedded pages.

## Reading and reproduction

Read [proof.md](proof.md) for assumptions, all arguments and the extra finite-orbit spanning criterion. See [log.md](log.md) for the dated method record. The official verification type is expert review. No machine checker is supplied.

Run `python -B -I -X utf8 check.py` in this directory with standard Python 3. Compare stdout to [check_output.txt](check_output.txt). The [script](check.py) checks local contact graphs, simulated end coordinates, hyperbolic return rays, harmonic collar modes and orbit examples. The rank-one examples violate the embedding condition. The tests do not certify the theorems or produce global positive-genus pages.

## Sources

- [ACH] C. Abbas, K. Cieliebak and H. Hofer, [The Weinstein conjecture for planar contact structures in dimension three](https://arxiv.org/abs/math/0409355), §§1.2–1.3.
- [Ab] C. Abbas, [Holomorphic open book decompositions](https://arxiv.org/abs/0907.3512), Theorem 3.2 and its graph argument.
- [vBC] J. von Bergmann, [Compactness results for H-holomorphic maps](https://arxiv.org/abs/0904.1603), Theorem 2.8 and §3.
- [vBE] J. von Bergmann, [Embedded H-holomorphic maps and open book decompositions](https://arxiv.org/abs/0907.3939), Definition 1.3 and §4.
- [DF] A. Doicu and U. Fuchs, [A compactness result for H-holomorphic curves in symplectizations](https://arxiv.org/abs/1802.08991), Theorem 2, §2 and Proposition 40.
- [DFC] A. Doicu and U. Fuchs, [Asymptotic behaviour for H-holomorphic cylinders of small area](https://arxiv.org/abs/1802.05573), Appendix C.
- [HMS] U. Hryniewicz, A. Momin and P. A. S. Salomão, [A Poincaré–Birkhoff theorem for tight Reeb flows on the three-sphere](https://arxiv.org/abs/1110.3782), §2, especially Theorem 2.14 summarizing the Hofer–Wysocki–Zehnder end formula. Only the general end results are used.
- [Si] R. Siefring, [Relative asymptotic behavior of pseudoholomorphic half-cylinders](https://arxiv.org/abs/math/0702356v2), Theorem 2.2, for comparison.
- [SM] M. Holland and S. Luzzatto, [A new proof of the stable manifold theorem for hyperbolic fixed points on surfaces](https://arxiv.org/pdf/math/0301235), theorem on p. 2.
- [Hopf] [Hopf boundary point lemma](https://mathworld.wolfram.com/HopfBoundaryPointLemma.html), strict boundary minimum version.
- [Oh] Y.-G. Oh, [Analysis of contact Cauchy–Riemann maps III](https://arxiv.org/abs/2103.15376), §8.1, Lemma 8.2 on massless contact instantons.
- [Pr] R. Prasad, [Invariant probability measures from pseudoholomorphic curves I](https://arxiv.org/abs/2109.00102), context for the measure question.
- [CGP] D. Cristofaro-Gardiner and R. Prasad, [Low-action holomorphic curves and invariant sets](https://arxiv.org/abs/2401.14445), related context.

The research, writing and auxiliary checks were AI-assisted in Codex. No session data is included.
