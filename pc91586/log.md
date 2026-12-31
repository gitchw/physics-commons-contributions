# Methods and verification log

Times are UTC on 2026-12-31. Research and checks used OpenAI Codex, web.run,
PowerShell, Python 3.13.9 (standard library and Beautiful Soup for reading public
pages), GitHub CLI, pdftotext and Git 2.56.1. The mathematical result is analytic.

- 11:11:00–11:11:39. Read the project instructions. In the Physics Commons snapshot
  at 1742b8c182375362b1a45852ab004a17b734c633, filter the founding and other
  catalogues by number 91586 and the values of the contributions dictionary by
  problem. The founding record specifies expert review. There was no accepted
  result for this number. A text search for billiard wave fronts and a check
  of PC-1605 and PC-6521 found the relevant contributions #1096 and #10439.
- 11:11–11:13. Read the live problem, proposal #15768, both comments and the
  current solution form. Some web previews and unauthenticated API requests
  failed. Python urllib retrieved the public HTML and raw form, and gh api
  confirmed two comments and searched all issue states by number and by topic.
  The search located the proposal and related work on other problems.
- 11:12:24–11:13:35. Compared the two related issues and the pinned materials.
  The ellipsoid contribution uses torus frequencies. The generic-table argument
  uses isolated diameter endpoints and a generically irrational switching cost.
  Neither condition on the diameter is available for a constant-width curve.
- 11:13–11:15. Checked Kang and Knill, Section 5, on arXiv, the reflected-front
  question in the Heidelberg problem list, the Clopen disk entry, and the
  Zenodo record and PDF of Shmalo's pentagon result (pdftotext). The publisher
  DOI for Kang and Knill led to a client challenge, so the text used was the
  arXiv version. Searches included "constant width" with "wave fronts",
  "billiard", "density", "Kang Knill" and "Tabachnikov".
- 11:15–11:16. A near-diameter construction for constant width allows slow
  winding at small length loss, but supplies no such family on a general table.
  A fixed winding alone also gives no control over gaps between different
  reflection counts. Switched to the maximum boundary-chain length with two
  integer parameters, edge count and winding. The convex quadrilateral
  inequality gives discrete concavity in the winding. Comparing the two
  end recursions gives the other increment.
- 11:16–11:17. Checked the endpoint test against diameters, including the
  centered disk where it must fail. Reviewed the scope of related challenges
  #2150 and #9526 and of the community review #1126. The new target is the
  entire class of planar convex tables with continuously differentiable
  boundary, including those with flat sides. The earlier generic-table
  conclusion for every source has different quantifiers.
- 11:18:00–11:18:40. The record index had no entry for this number.
  Checked the newer Zenodo description for the pentagon, Ferudun's
  Theorems 1.2 and 1.3 and Sorrentino's arXiv abstract for background on
  the maximal periodic perimeter. The regularity and concavity arguments
  here are proved directly. See the [sources](README.md) for links.
- 11:18–11:21. Wrote the argument for cyclic chains, the two end recursions,
  the diameter comparison and the finite net of arrival lengths.
  To handle flat sides, group equal impacts before taking first variations.
  A tie between ordered paths needs the uniqueness of the next transverse
  reflection, since the weak ordering inequality alone gives no strict gain.
- 11:22:25–11:22:26. Ran the following auxiliary test with Python 3.13.9.

~~~sh
python -B check.py
~~~

  Two grids gave 2,960 dynamic-programming cells through depth 10.
  Brute enumeration through depth 4 checked 19,920 paths in total.
  The sampled unit-disk shift and edge errors at 4,800 edges were
  0.00611614 and 0.00229591. The test uses the exact disk kernel
  $2n\sin(\pi(y+k-x)/n)$ from concavity of the sine on $[0,\pi]$.
  Separately, the disk shooting test uses conserved signed angular
  momentum $p$. A positive boundary step has size $\arccos(p)/\pi$.
  For an axial endpoint at radius $a$, the angular offset of the remote
  impact is $\arcsin(p)+\arcsin(p/a)$ by the right triangles with common
  distance $p$ from the center to the ray. The code checks the resulting
  Cartesian velocities directly. Four negative cases were rejected.
  In particular a discrete sample can have affine pieces in its mean
  length, so a grid computation cannot justify strict concavity.
- 11:22–11:25. Rechecked the proof with a second calculation of the
  edge increment. Iterating the approximately additive end recursion for
  a fixed number of steps and then bounding the terminal fractional turn
  gives the same supporting-line intercept. Checked the two signs of the
  endpoint drifts and the strict time window. The resulting bound on
  axial exceptions is (12). This was a same-run verification.
- 11:23:22–11:23:52. Repeated the issue search across all states with
  both number spellings and rechecked the official page. The only matching
  issue was #15768 with two comments. The public solution form matched Git
  blob adb4a7cd1446cedce725f47b89ee28efb09915e9.
- 11:26:09–11:26:12. Repeated the auxiliary test in the release folder.
  [check_output.txt](check_output.txt) contains the complete output.
  There is no official machine verdict for this expert-review problem.

## Public lookup details

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091586/)
and the [solution form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-solution.yml)
specify the scope. The related discussions [#2150](https://github.com/OpenRSI-Foundation/physics-commons/issues/2150)
and [#9526](https://github.com/OpenRSI-Foundation/physics-commons/issues/9526)
help distinguish the different formulations. Public issue lookups used
GitHub CLI GET requests of the following form.

~~~sh
gh api repos/OpenRSI-Foundation/physics-commons/issues/15768
gh api repos/OpenRSI-Foundation/physics-commons/issues/15768/comments --paginate
gh api --method GET search/issues -f 'q=repo:OpenRSI-Foundation/physics-commons "PC-91586" OR "PC-091586"'
~~~
