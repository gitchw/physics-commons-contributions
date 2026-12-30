# Research log (UTC)

## 2026-12-30T05:15:27Z

Checked join.txt, the founding record and both companion tables at cab074cdb6880bd088a4a07ef30d4cbadaa305c6 by exact fields with Python -B. Checked the public single-problem page, GitHub issue search including comments under both spellings, and the solution template by GET. No same-problem record found. No checker listed. Checked Labourie's question, the survey, Kahn–Marković and the restricted energy and area results. Cover growth alone does not give a lower bound on leaves.

Investigated parallel surfaces to obtain a uniform local encoding, including nearly tubular regions, with a genus-dependent pairing count. For a lower bound investigated one handle added to each cover via boundary charts, using Smith's Plateau theory. A short returning path in the developing map on the universal disk can mark the handle. Need bounded multiplicity and local control of energy.

## 2026-12-30T05:18:37Z

For fixed genus, investigated packing the Gauss lift by disks and cylinders using its bounded geometry, bounded total projected area and flat tube limits. A short oblique period must follow a bounded closed geodesic, so only long periods need full orbit complexity. For the reverse bound use a Schottky group with one long generator. Estimate energy on unit bands in ideal normal coordinates along its axis. Compare the limit of domains with a sphere minus two points. For general genus, the proposed marker is small univalence radius on the universal Poincare disk. Checked Smith arXiv:2107.14670, especially Theorems 1.2.2, 2.8.2, 4.1.1–2 and Lemmas 4.2.2, 4.6.1.

## 2026-12-30T05:26:55Z

Wrote the separation, combinatorial, local convergence, covering and packing arguments. Checked the height estimate against the actual definition of a liftable asymptotic ball in [S]. Used the strip's returning path on the universal disk to mark one replacement region and finite deck ambiguities to recover covers. Used a finite descending list of scales to remove the packing loss. The short-period case needs a separate closed-orbit argument. Checked publication metadata via arXiv and JEP. All performance claims here concern exact mathematical limits, without fitted data.

## 2026-12-30T05:33:12Z

Completed the Schottky construction and checked the following failure modes. The angular period can be less than a full turn only with nonzero axial translation in the cylinder case. A high degree cover would lose the prescribed genus, so (6) is applied before discarding all proper covers. The unit-band argument uses the ordinary tube and gives one full turn, including the trace factor. For a fixed power in the handle construction the change in energy is only claimed to be o(n), with no rate. Checked the determinant sign at both extrema, the normal equation [S, (3.7)–(3.10)], the rescaling in constant curvature, and the ideal chart bounds. Rechecked both spellings by all-state GitHub issue search including comments and the public single record. No same-problem solution appeared. This search cannot exclude unpublished work.

Reproduction is by the arguments in proof.md. Source checks used read-only HTTP GETs, indexed literature search and Python -B for local JSON field matching. Local manuscript checks used PowerShell readback of the mathematics and inspection of the links and delimiters. No numerical experiment, code-dependent theorem, external checker or formal proof assistant was used. This log is a methods record only.

## 2026-12-30T06:02:38Z

A review found a false shortcut in the topology count. The genus-two face word $abcAdBCDefEF$ has three vertices and tree edges $a,b$, yet erasing the other edge symbols gives $abAB$. The revised proof encodes the plane tree disk first, distributes the extra band ends around its contour, pairs them with twists allowed, and only then reads the unique face. This retains the exponent $q=2-\chi$ in (3). In (6) the remainder is filled with the actual block types before the connected closed count, so no independent boundary permutation is used.

Rechecked the normal-lift image convention and the two displacement cases in descent through the orientation cover. Reopened Smith arXiv:2107.14670v5, including the developed-end estimates and the pointed compactness dichotomy. Section 4 now proves the required comparison of prescribed sheets directly, including tube limits, without invoking Lemma 4.6.1. Section 5 bounds the full contracting homotopies in a fixed larger auxiliary ball. Reviewed the fixed-topology area loss, short oblique periods, boundary parameters, missing ideal sets and the exclusion of proper covers. These checks are analytic and do not give an independent certification of the theorem.
