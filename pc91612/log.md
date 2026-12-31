# Method log

All times are UTC on 2026-12-31. This log describes sources, calculations and checks. The accompanying proof is self-contained. No machine verdict is available for this expert-review problem.

## Sources and scope

- **11:18–11:19.** Read the project instructions, [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091612/) and [proposal #15764](https://github.com/OpenRSI-Foundation/physics-commons/issues/15764) with its two comments. Used PowerShell, web.run, curl.exe and public GitHub REST GET requests. The local gh search was unavailable. The public API supplied the issue search and comments. The proposal concerns $m$ columns, $n$ rows and nonadjacent terminals. Both dimensions have lower bounds and the aspect ratio is free.
- **11:18–11:21.** Filtered collection snapshot 1742b8c182375362b1a45852ab004a17b734c633 in Python. Selected number 91612 in commons_founding.json, checked commons.json and filtered the solutions dictionary in commons_contributions.json by problem label. No same-problem solution occurred among 10,194 entries. The [records index](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/main/data/records/index.json) also had no matching problem. The problem page specified expert review.
- **11:19–11:21.** Read [Salas and Sokal, arXiv:1002.3761v2](https://arxiv.org/pdf/1002.3761v2), especially (5.29), Proposition 7.1, (7.6)–(7.7), Conjectures 7.2–7.3 and the discussion of the largest modulus. Web searches for the authors, extra vertices, width uniformity, chromatic-root density and maximum modulus found no matching prescribed-length theorem.
- **11:19–11:21.** The [OpenAIRE query linked by Physics Commons](https://api.openaire.eu/search/publications?title=chromatic-root%20density%20square%20strips&format=json) returned Zixuan He's abstracts for Zenodo 24803604 and 24872017. Both already state the qualitative density result. The first describes a width asymptotic and the second reports coefficient cutoffs. The Zenodo API returned HTTP 410 for each record. The DataCite lookups returned 404. No result here depends on obtaining those manuscripts.

## Estimates and tests

- **11:21–11:24.** Tested bounds for the generating series with one marked crossing and joins at clean columns. Counting unrestricted crossings alone loses too much after normalizing by the leading power. Kept the column coverage cost, treated the two signed linear terms separately and used the exact span correction for the missing vertical placements. A scalar Python scan at auxiliary radius $1/64$ and width weight $23/20$ gave about 0.138599 for the interior error at $Q=512$. At $Q=480$ the same estimate exceeded 0.15, insufficient for this choice of contour.
- **11:24–11:26.** Used two logarithms to handle finite zeros. The integer in the log of $1-q$ tracks the length, while the local log of the equation for the width power uses a bounded branch at the center. This keeps relative errors under control for arbitrary lengths. Checked the sign on the negative axis in the coordinate $p=\Phi(q)$. The large-root direction has displacement $\pi/m$ from that axis.
- **11:26.** Ran `python -B check.py`. Exact rational comparisons passed for the interior, its two derivatives, the side and the whole-block sums. Inclusion-exclusion and direct four-color assignments agreed for eight grids in both pin sectors. The normalized order-two slopes from successive heights were $7/2,7/2,-6,-13$. Reversing the sector sign, dropping the row correction and substituting 480 for 512 in the bounds all failed as intended.
- **11:26–11:30.** Wrote out the finite-length and threshold proofs, the local zero measure in the logarithmic coordinate and the comparison equation for the maximum modulus. Rechecked equality in the threshold using a slightly smaller radius, and used a modulus comparison with an odd phase for the extremal upper bound.
- **11:30–11:31.** Added a separate calculation on unpinned grids. The weighted count of pairs in a common edge component at heights 2 and 3 recovers the unrestricted clean-ended coefficients through relative order two. Series inversion gave interior quadratic coefficients $0,-3,-3,1$ at steps 2 through 5. This gives the pole coefficient 6 at order two. The angular test covers widths 2 through 101. Repeating the command above also rejected an omitted join and an erroneous half-angle. The full output is in [check_output.txt](check_output.txt).
- **11:30–11:33.** Rechecked the literature via web.run and [a wider OpenAIRE query](https://api.openaire.eu/search/publications?title=chromatic%20roots%20square%20strips&format=json). This yielded a third He abstract, Zenodo 24775689. It already describes a one-pole expansion and the use of fixed-width length limits. The original record also returned HTTP 410. All three claims are credited. Comparison is limited to the publicly retrieved abstracts. Checked Table 12 in Salas and Sokal against the finite test.
- **11:30–11:33.** Repeated public GitHub searches for PC-91612 and PC-091612. Only the proposal matched. The [issue form](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/main/.github/ISSUE_TEMPLATE/submit-solution.yml) was unchanged between reads. Some repeat REST requests hit rate limits. The HTML page still showed the two comment IDs retrieved earlier. Rechecked the official page at 11:33.

- **11:34–11:35.** Replayed the supplementary checks and compared the complete output. A static Markdown check caught two single-dollar display delimiters in the unpinned comparison. Corrected the pair before packaging. Checked equation numbering, braces and local links without typesetting.

## Reproduction environment

OpenAI Codex assisted with literature checks, mathematical development, drafting and software. The local tools were Python 3.13.9 with bytecode disabled and one thread, PowerShell 7.7.0, curl 8.16.0, gh 2.96.0 and Git 2.56.1.windows.2. Network access was used for public sources only. The supplementary checks run offline. From the directory containing [check.py](check.py), run

```sh
python -B check.py
```

The printed decimals summarize exact rational comparisons. A rejected lower-radius mutation tests this particular bound and gives no necessary lower limit on the density radius.
