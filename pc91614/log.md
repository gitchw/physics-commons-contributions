# Method and verification log

All times are UTC on 2026-12-31. Links and paper titles are indexed by topic in the [source list](README.md).

## Source checks

- 12:44:13–12:44:30. Read the project join instructions and used PowerShell and Python to inspect the catalogue snapshot at 6e635fd50671827c504162feebabf6f8db7d0d5e. Selected founding number 91614, filtered the solutions dictionary on both spellings of the problem label and checked the separate task list. No earlier accepted solution or machine checker was listed.
- 12:45:05–12:45:22. Read the official page, the solution form on the main branch and proposal 15867. The two public comments concern receipt and acceptance of the problem. Some anonymous REST requests were rate limited. The public issue page supplied both comments. The quoted label search returned only the proposal.
- 12:45:53–12:47:11. Retrieved the arXiv PDFs 2307.05164v2, 2604.01436v1, 2107.12394v2, 1506.06195v1 and 1511.05179v2 using Python urllib. Used `pdftotext -layout input.pdf output.txt` locally. Compared the regulator, the sign of the finite term, the scope of the disk argument and the Hessian normalization. The 2023 paper already treats finite-group quotients. The 2026 review distinguishes disconnected regions from the single-boundary case.
- 12:47–12:52. Searched with web.run for strong superadditivity, geometric MI regularization, separated deformations, rough boundaries and high-frequency control. The strip difference in (4.15)–(4.18) of 1506.06195 prevents an automatic finite-separation SSA argument. A fixed Fourier direction does not control a sequence of growing frequencies.
- 13:15–13:16. Checked 1905.10487v2 with web.run, including the even Dirac subnet, the conditional expectation identity (3.14) and bound (3.49). The parity correction has the plus sign for the finite part when the MI decreases.
- 13:18:10–13:18:40. Rechecked public GitHub issues in all states with the padded and unpadded labels and the phrase “normalized vacuum entanglement”. Each search returned only 15867. Also checked broader scalar/Jordan/entanglement hits, the two-comment count and literature searches on Hölder regularity and Möbius comparisons. No matching uniform estimate or amplification theorem was identified in the material reviewed. This search cannot establish exhaustive priority.

## Analytic checks

- 12:52:43 and 12:53:21. Specified the shape hypotheses and the disk generator with the three null modes. Separated the local order argument from the comparison of two theories. The difference of superadditive functionals need not inherit their order property.
- 13:13:47–13:15:47. Checked the finite block decomposition, the residual tolerance, the pole of the conformal map and the far-sector error. The residual is included at the final level to avoid requiring continuity at arbitrary shapes. The error from the excluded sector pairs a bounded profile with the Fourier multiplier acting only on the changed patch. This keeps derivatives of the shrinking cutoff out of the final bound.
- 13:18:03–13:19:45. Verified the critical Hölder example by rescaling its mode amplitudes and the continuity estimate by the difference integral for the derivative. Separately bounded the cost of matching a tangent arc between modified inner and outer disks. This removes the Hessian assumption from the amplification argument. Rechecked the one-sided set inclusions using union and intersection.

## Finite tests

- 13:17–13:17:40. Ran `python -B -I check.py`. An initial test used integer zero in a rational parametrization, causing ordinary division to produce floats. Using Fraction(0) restored exact arithmetic. The final run passed 8193 adjacent-mode checks, eight spectral sums, 32 rational angle and scale cases, 96 collar identities, a set-function sign test and disk coefficient bounds. The four deliberately altered formulas or signs failed as intended. See [output](check_output.txt).
- 13:20:34–13:21:16. Static checks detected single-dollar display fences in two inserted formulas. Corrected them and reran the formula, link and output comparison checks. Git's staged whitespace check passed for the five files.
- These tests neither compute a vacuum finite term nor certify the functional assumptions. The analytic argument requires expert review.

## Tools

OpenAI Codex (GPT-6 family) assisted with literature review, the proof, code, checks and drafting. The precise model variant and reasoning setting were not independently verified. The research tools used were web.run, functions.exec with exec_command, PowerShell 7.7.0, Python 3.13.9 (single-threaded standard library), Poppler pdftotext 25.02.0 and Git 2.56.1.windows.2. No external data or software is required by the test script beyond Python.
