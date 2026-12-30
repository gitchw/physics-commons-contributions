# PC-15665 work log (UTC)
- 2026-12-29T16:58:06Z — Opened the task and checked the workspace.
- 2026-12-29T17:21:40Z — A numeric issue query produced unrelated hits. Switched to quoted identifiers.
- 2026-12-29T17:23:33Z — Retrieved Dai and Knieper v2 and checked the scaling and optimal map hypotheses in Section 6.4.
- 2026-12-29T17:24:37Z — Retrieved the Annals version of Guillarmou and Lefeuvre. Its Theorem 2 needs proximity to the reference metric.
- 2026-12-29T17:35:25Z — Both identifier spellings gave empty all-state issue searches including comments. Checked the newest 25 titles through #14028 and the shared data. The founding card uses expert review. Neither contribution snapshot contains a matching solution.
- 2026-12-30T04:43:41Z — Reopened the audit with the updated founding collection. Excluded the known proximity correction as a contribution.
- 2026-12-30T04:50:16Z — The 8,580-solution snapshot and the live card show no accepted solution here. Issue #14518 concerns the local hypothesis. Checked the exact left inverse in Gouëzel–Lefeuvre, Theorem 4.7, the augmented variance convention and the decay estimate in Liverani, Theorem 2.4.
- 2026-12-30T04:54:53Z — Derived two tests for the augmented normal operator. Pairing with the inverse adjoint applied to the metric difference controls the quadratic error. A test supported on a ball also uses the short time a unit geodesic spends there, yielding a stronger pointwise bound. Checked Anderson Theorem 2.2 and Matveev–Troyanov Theorem A for the compactness step.
- 2026-12-30T05:01:17Z — Drafted the two alternatives, the volume modulus and a family with bounded curvature but a persistent curvature spike. Checked the normal-coordinate sign in the curvature transformation and the power from integrating the localized test along short segments.
- 2026-12-30T05:07:37Z — Checked the localized hyperbolic bump with exact rational Taylor coefficients, the Ricci symbol and the Cotton coefficient using python -I -B check.py. All three checks passed. Reversing the gauge sign, changing the Schouten coefficient and replacing the volume exponent by two were all rejected. The bump tests the broader uniform bound only.
- 2026-12-30T05:11:47Z — Rechecked the six-digit live card and GitHub issues including comments for both PC spellings, the paper number and the phrase marked length spectrum. Only #14518 matched the topic. Checked the recent list through #14733. This is a time-bounded check.
- 2026-12-30T05:12:26Z — Rechecked the mean term in (6), the inverse-coordinate gauge, the change of marking in Section 4, both marginals of the limiting measure and the difference between the two examples. The unrestricted comparison and optimality under common-plane order remain open here.

## Reproduction notes

- Read the problem by number 15665 and filter accepted results by the problem field. The updated data revision was fe6d01070437d333cf70b744a4fbab42156692aa of OpenRSI-Foundation/openrsi-physics. Search all issue states, titles, bodies and comments for "PC-15665" and "PC-015665".
- Use the versions linked in the README. For PDF text extraction the command was of the form `pdftotext -layout paper.pdf paper.txt`. For Anderson's statement inspect page 5 directly, as text extraction gave unusable characters.
- Compare the normalized correlation integral and the exact solenoidal inverse before estimating the two test functions. Omitting the constant term would miss homotheties. A bound using only the maximum of the localized test would lose one power of the radius.
- The exact algebra replay command is `python -I -B check.py`. The output records checks of identities only.
