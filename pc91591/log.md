# Methods and verification log for PC-91591

All dates below are 2026-12-31, UTC. The times mark checks or recording times.
The result is analytic. The finite tests are supplementary.

- 11:35–11:36. Read the project instructions and filtered the founding list by
  number 91591 and the solutions dictionary by problem in data snapshot
  `1742b8c182375362b1a45852ab004a17b734c633` with Python (`-B`, JSON).
  No matching solution or separate benchmark problem appeared. Read the
  [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091591/)
  with urllib and the [proposal and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15777)
  with web.run. The problem specifies expert review and the average of
  individually normalized free correlations.
- 11:36–11:39. Used web.run to check the three listed arXiv papers, the
  clean proof and both versions of its correlation inequalities. See the
  [source list](README.md#sources). Searched for later results using
  "disordered XY", "sharpness", "bond dilution", "susceptibility" and
  the Pei title. Also checked the Ising precedent
  [Correlation length bounds for disordered Ising ferromagnets](https://projecteuclid.org/journals/communications-in-mathematical-physics/volume-120/issue-3/Correlation-length-bounds-for-disordered-Ising-ferromagnets/cmp/1104177846.pdf),
  Section 4. No solution of this XY question was identified in these searches.
  The clean spatial monotonicity argument needs justification in random
  environments. We use only lattice symmetries of the average.
- 11:38–11:39. The public records index gave no match. Some anonymous GitHub
  API requests were rate limited. GitHub CLI 2.96.0 (read-only `gh api` and
  `gh issue list --state all`) confirmed the two proposal comments, intake and
  acceptance, and returned only #15777 for the two number formats, arXiv ID
  and title fragment. Neither comment contains a proposed solution.
- 11:39. Checked the domain split. A single application of Lieb–Rivasseau
  leaves a full-graph factor that shares disorder with the inner factor.
  Splitting again from the far endpoint and bounding the intervening
  correlation by one leaves disjoint induced graphs. The extra perimeter
  factor is linear, so failure of contraction on every square forces a
  divergent harmonic series. The exponent of a pointwise lower bound
  alone would not justify this conclusion.

- 11:40–11:42. Rechecked the boundary convention in published Lemma 17,
  and checked the product inequality independently by conditioning the
  sine signs after fixing a reference spin. The resulting ferromagnetic
  sign model has nonnegative pair correlations. Product association then
  applies to the two fixed-environment correlations. Pairing a shell
  maximizer with its reflection gives the even-axis estimate. A single
  bond handles odd coordinates.
- 11:41–11:45. Ran `python -B check.py` with CPython 3.13.9. Added checks of
  disconnected masks, an isolated path, coordinate parity and the counting
  bound for a side. The final [output](check_output.txt) includes 1,024
  ladder masks. At inverse temperature 1 and retention 2/3, the normalized
  average was 0.031668004. The single-cut factors had covariance 0.000645343
  for the lower left-side exit. Partition weighting gave 0.044188813.
  Both wrong replacements were detected.
- 11:42–11:45. Checked the critical endpoint by openness of the union of
  strict finite-square criteria. For the refinement, counted at most
  8k+4 edges between successive squares of radii k and k+1. Bounding the
  energy of the imaginary angle shift by a harmonic sum gives (10).
  The proof of equality also works with the unweighted perimeter alone.
- 11:45. Repeated the GitHub issue search. The focused query still gave
  only #15777, with two comments. Adding "disordered XY" also found a
  [different O(3) problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15725)
  citing [D'Alimonte–Lammers](https://arxiv.org/abs/2603.28734) on the
  disordered regime. A further web.run literature search on supercritical
  dilution and sharpness did not identify a competing proof. These are
  search results, with no guarantee of exhaustive priority.
- 11:45:57–11:45:58. A separate Python transfer calculation reproduced
  both ladder averages to the nine printed decimals. To repeat, use
  horizontal flux pairs $(j,q-j)$ at each cut, $-8\le j\le8$, with
  $q=0$ for the denominator and $q=1$ for the numerator. Start at
  incoming top flux zero. For each column sum the previous weights at
  top flux $l$ times the vertical coefficient of order
  $l-j+q\mathbf 1_{\{\text{first column}\}}$, multiplying by the two
  outgoing coefficients. At the last column fix $j=0$ and omit outgoing
  weights. For order $k$ in absolute value, use
  $\sum_{r=0}^{17}2^{-k-2r}/(r!(r+k)!)$ on retained bonds and the
  zero-order indicator on deleted bonds. Average with mask weights
  $2^{\#\text{retained}}/3^{10}$. This column recursion provides a
  numerical cross-check on the support enumeration.
- 11:48. Read the staged Git diff (Git 2.56.1.windows.2) and ran
  `git diff --cached --check`. A local Python inspection found the five
  expected files, ten ordered equation tags, balanced math delimiters,
  resolving relative links and no private path or credential patterns.
  The analytical review and both numerical implementations were carried
  out within the same Codex task. External expert review remains pending.
