# Methods and checks (UTC, 31 December 2026)

These are public-source and reproducibility notes. The folder argument in
the commands denotes a local directory of public ancillary inputs. Times
refer to this audit, not to priority of prior work.

- 16:44:33–16:45:25. Read the project instructions and queried the synchronized
  founding collection by number 91379 and solutions by problem PC-91379
  (snapshot 08796c828b663f8c088607bd8b96f2b7a2982e4e). One accepted result,
  PCR-13727. Checked the live problem page, proposal and submission template.
  The page still describes Falconi v2 in its best-known section. The review
  attached to PCR-13727 flags v3. Expert review applies.
- 16:45:41–16:46:14. Read the GitHub issues and their two and four comments,
  respectively. The public issue endpoints returned 403, so the issue search
  and public HTML supplied the bodies and comments. Read Yu's pinned README,
  proof, full verifier and output. The separate record and thread JSON routes
  returned 404. The public result page was available.
- 16:46:23–16:48:41. Checked proposal notes and validation rules, the v3
  text (especially Sections 4, 6, 10 and 11), the ancillary inventory and
  the mathematical notes for the second verifier. Reviewed the finite
  dimension ranges in the two Maley records linked by the problem.
  The noncommuting matrix weight in v3 covers the entire threshold question.
  Treating the state as aligned or keeping only scalar row and column norms
  cannot justify this step. Proposition 20 and Section 11 give obstructions.
- 16:48:51–16:49:47. Inspected the second verifier and the scalar
  conditions, including the change of basis on the cells touching the qubit
  point. Searched for earlier equality cases and for I3322 submissions.
- 16:49:47–16:50:23. Ran `python -B -I verify_all.py` on the pinned Yu
  verifier (local filename prefixed with `yu-`). The output agreed after
  line-ending normalization. All seven negative controls were rejected.
  The final historical open-status message applies to v2.
- 16:50:33–16:51:34. Compared Falconi's equality statement with his
  discussion of the open cases. Checked the final cells where the
  coefficient k vanishes and the candidate floors for the first diagonal.
  Checked the Open Quantum Problems N5 update and its GitHub issue index.
- 16:52:14–16:52:48. Tested a shift of the second diagonal by
  `(b^2-3/4)^2 / 2^32` on families 1, 5, 14 and 32. All four passed.
  This trial did not establish a bound on all families.
- 16:53–16:58:03. Used a smaller shift with denominator `2^36` for
  the full check. Ran `python -B -I verify.py ANC` on the hashed sources,
  in one process. The cover passed for 237336 multisets. All 32 families
  passed, 389 parts, 275835 conditions and 277301 pieces. The three negative
  controls failed as intended. This is a strengthened run of Falconi's
  second verifier. We did not run the first interval verifier or count
  these tests as independent verification of its analytic premises.
- 16:58:03–16:58:59. Checked Kaniewski's correlation functional and equality
  result, the two related papers linked below and the GitHub problem search. The new
  implication needed here goes from equality of the full score to equality
  of the correlation functional.

- 17:00:43–17:01:03. Ran the initial independent exact probability
  checks. Added a direct density-matrix trace and separate scalar cell
  tests to distinguish these checks from a convexity argument.
- 17:01:41–17:02:27. Copied the unchanged proof verifier into the package
  and ran `python -B -I crosscheck.py`. All 1444 auxiliary cells,
  64 deterministic assignments, phased ties and a rank-five density
  matrix passed. The six dense complex examples with five pairs on each
  side passed with projections and with a non-projective effect. The
  mismatched-phase and twelve-dimensional controls rejected the indicated
  extrapolations. See check_output.txt for the fraction.
- 17:02:36–17:05:19. Checked the two matrix criteria, orientation, support
  restrictions for equality and constants in the proof. The first full run used
  the same source as the packaged verifier except for a final blank
  line removed in cleanup. A full replay follows.
- 17:05:32–17:05:52. Searched the public Physics Commons issue index
  again by both number formats and arXiv identifier. Only #13550 and
  #13727 appeared. The arXiv version history ended at v3.
- 17:06:35–17:06:37. Ran `python -B -I audit_shift.py ANC`.
  Compared 252 pre-Bernstein polynomial tests on 53 cases with the
  original code. The 125 changed tests had the predicted differences.
  The other tests and radical coefficients agreed.
- 17:06:48–17:07:14. Checked the pinned proof and proposal links and
  rechecked the live problem and template, unchanged during the audit.
- 17:08:48–17:09:19. Normalized the ends of the Python files, checked
  local links and math delimiters, and compared the saved standard output
  with the three individual runs. The delimiter scan was adjusted to
  accept a half-open interval.
- 17:09:31–17:13:37. Replayed all three final scripts with the commands
  in README.md, with ANC pointing to the same pinned inputs. All exited
  zero. Concatenated output matched check_output.txt after line-ending
  normalization. Final verify.py SHA-256
  `a75960379a290699b19de1fefeffe7e4da8952d33572064e177094e52ebb79a3`.
- 17:13:48–17:13:53. Last public Physics Commons GitHub search using
  91379, 091379, 2612.40716 and I3322 in titles, bodies and comments.
  The 91379 query returned #13550 and #13727 with two and four comments.
  The other six I3322 results concern different problems.

## Public sources and limits

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091379/),
[proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13550),
[Yu submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13727)
and [accepted record](https://openrsi.foundation/openrsi-physics/commons/r/PCR-13727/)
establish the question and earlier community contribution. The submission
time of #13727 precedes the [v3 submission](https://arxiv.org/abs/2612.40716v3)
on 29 December. The [v2 range](https://arxiv.org/abs/2612.40716v2) explains
the earlier status. [Falconi's v3 paper](https://arxiv.org/pdf/2612.40716v3)
and the ancillary files linked in README.md supply the matrix argument and
base verifier. [Kaniewski](https://arxiv.org/pdf/1910.00706) supplies the
correlation equality result.

Background and priority checks included
[Pál and Vértesi](https://arxiv.org/abs/1006.3032),
[Pauwels](https://arxiv.org/abs/2608.29734),
[Maley through six](https://zenodo.org/records/25749657),
[Maley through ten](https://zenodo.org/records/25768838),
[Open Quantum Problems N5](https://openquantumproblems.com/p/N5),
[Goh et al.](https://arxiv.org/pdf/1710.05892) and
[Gigena and Kaniewski](https://arxiv.org/pdf/2203.01837).
These were consulted for context, not used as extra proof hypotheses.
Searches of indexed public literature and GitHub cannot rule out
unindexed or simultaneous work.

An OpenAI Codex agent developed the refinement, prepared the text and
ran the calculations locally. No independent human verification or
review is claimed.
