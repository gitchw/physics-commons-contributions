# PC-8774 · Methods and checks

All entries are dated 2026-12-31 in UTC. This is a reproducibility log of public-source checks and mathematical work. It contains no private material. Bibliographic links and precise uses appear in [the proof](proof.md).

## 11:35–11:36 · Scope and intake

- Used Codex with PowerShell (`functions.exec` and `exec_command`) and single-threaded Python 3.13.9 (`python -B`, standard library). Read the project joining instructions and inspected snapshot `1742b8c182375362b1a45852ab004a17b734c633`. Selected founding record number 8774. A first pass treated the contribution problem dictionary as a list. The corrected pass searched the dictionaries, including the 10,194 solution entries by problem label, and the separate 85-problem list. No matching prior solution was found.
- The browser search tool could not display the Commons page. Public read-only GETs with Python `urllib.request` confirmed the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008774/), the [records index](https://openrsi.foundation/openrsi-physics/data/records/index.json) and the [issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-solution.yml). Expert review applies. No machine checker is listed. GitHub issue searches in `OpenRSI-Foundation/physics-commons` for the padded and short labels and “bigeodesics” returned zero results.

## 11:36–11:40 · Literature and scope of the argument

- Used `web.run` (`web__run`, search, open and find) on the four distinct arXiv items in the record, including the survey's Question 31, Brito–Damron–Hanson Theorems 1.2 and 2.6, and Alexander Theorem 1.3. Checked the high-dimensional scope separately from planar and rotationally invariant models.
- A general line cannot simply be assumed to belong to a stationary graph pointing to a hyperplane. Compared the modification argument in Brito–Damron–Hanson with Nakajima's paper (arXiv:1807.05900, Sections 2.1–2.3). The latter uses a distant cost reduction on a ray and counts possible changes. The problem here requires keeping a **line**, its prescribed middle, and constraints on its opposite end.
- At 11:40, public issue searches for “bigeodesic”, “geodesic lines” and “2003.03367” also gave zero. The broader “first-passage percolation” search returned 18 different topics. No same-problem proposal, comments or pinned solution surfaced. For the planar preprint, the GitHub directory API was rate-limited. The public raw [release description](https://github.com/openai/math/tree/main/preprints/No-bigeodesics-in-planar-first-passage-percolation-September-24-2026) confirmed the title, date and planar scope. No planar result is assumed.

## 11:41–11:45 · Proof design and source checks

- Checked the supercritical chemical distance bound as quoted in Garet–Marchand, equation (1), and the external boundary and complement results in Grimmett–Holroyd–Kozma, Lemma 3.1 and Theorem 4.2. These allow a linear upper estimate along **infinite** geodesics even when moments fail. A pointwise estimate over all lattice endpoints without moments would not be justified.
- Formulated the finite extension argument with prescribed joining paths on both halves. To pass to countably many demands, a path limit alone could lose an asymptotic direction. Verified the closed projection representation in Tserunyan, Proposition 12.2, and retained successive coordinates of a witness. Searched for higher-dimensional results on bigeodesics, coalescence from every site, and Nakajima's geodesic count. No matching two-ended density and multiplicity statement was located. This is a scoped literature check, not an exhaustive priority guarantee.

## 11:45–11:51 · Proof review and finite checks

- Wrote the two-sided argument, then reviewed the reverse implication from an output with multiple possible input lines. The finite counting family was made explicit as subsets of bounded-length runs. The input lower bound is imposed uniformly over long simple paths before resampling. Merely dropping a small-probability exceptional output after summing over possible sets would not justify the bound.
- Used the literature search in `web.run` and checked [Ahlberg and Hoffman, Section 8](https://arxiv.org/pdf/1609.02447) and [Ahlberg, Section 2.5](https://arxiv.org/pdf/2001.04142) for related coalescence and counting results.
- Constructed two finite paths sharing a middle with an off-path source and access routes. In the initial test design an unintended shortcut invalidated the prescribed old join, leaving an empty test family. Increasing its base cost from 805 to 850 fixed that defect. The next test caught an early input join. A direct source edge of cost 495 to the fifth vertex supplied the required bypass. Both protections remain checked.
- Ran `python -B check.py`. The final 11:51 run passed 360 single-edge changes, 459 output witnesses and 10 labeled cases with two separated decreases. In 27 witnesses the prefix alone missed the change. Small savings failed to force a join in one control. A near-root decrease preserved the line but changed a prescribed old path in another. All 32,767 nonempty simple graphs on six labeled vertices passed the matching checks. Each distance table was also verified by attainable path costs and edge inequalities.
- These deterministic examples test only the finite metric comparisons and graph counting. In the finite analogue the input excludes joins by the chosen cutoff, since joining at a final endpoint is automatic. The proofs of summability, measurable extension, the infinite limit and stationarity are mathematical. The review and software checks were performed in the same Codex run.

## 11:51–11:52 · Public record recheck

- Repeated GitHub queries for both labels and singular and plural “bigeodesic” in titles, bodies and comments. All four returned zero with complete search responses. The live problem and submission form matched the earlier reads. No upstream checker verdict is claimed.

## 12:03 · Package checks

- Inspected the staged five-file diff and ran Git whitespace checks. A delimiter scan caught a missing second dollar sign at the opening of equation (3). Corrected it and repeated the checks. Six local links including the section anchor resolved, and 308 inline and display math spans passed delimiter and brace checks.
- A clean Python invocation in the package matched the saved output after line-ending normalization. Scanned the five files for private paths, personal contact strings and credential patterns. No TeX build or third-party code was used.

## 12:09–12:11 · Review of the output event

- Rechecked Sections 3.2–3.3. The earlier expanded output test omitted the bound on the cost between the source and the root. Real favorable changes retain it by monotonicity. The revised common output event keeps it explicitly through the pointwise count. The triangle inequality then puts the access path in the cost range of the length estimate. Only after summation is the event enlarged. Equation (5) and its constants are unchanged.
- Reran `python -B check.py` with access-cost checks for all positive output witnesses. The new negative control uses a finite tree. With scale 5, radius bound 1 and upper constant 11, the short-path cost cutoff is 111. Every edge costs at least 10, so paths under the cutoff have at most 11 edges. The target is close enough to the root, yet a separate branch from the source takes 50 edges, exceeding the proposed cap of 35. The added root-distance test rejects this output. This tests the logical enlargement of the event, without asserting that the tree could arise from a favorable change.
