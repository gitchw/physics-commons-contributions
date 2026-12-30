# PC-91419 | Public work log

All dates and times are UTC. These checkpoints describe reproducible methods and limits. Source links are in [README.md](README.md).

## 2026-12-30

- 04:15:21 — Read the Physics Commons instructions. At snapshot fe6d01070437d333cf70b744a4fbab42156692aa the Founding problem with number 91419 has expert review. The solutions table had no matching problem field and the separate collection of in-house problems had no such entry.
- 04:16:11 — Checked #14056 and the #9163 review via GitHub GET requests. The review introduced a bounded-loss chain. Checked the fixed proposal version 672dce615fcd25a436e44e0ca2b01f38ddf378e7. Its proof gives an upper bound for all graphs and sharp leading loss for a specified single-chain class.
- 04:18:15 — Compared #10747, #11471 and #8500 and read the solution form. A change of weights depending only on reverse temperature cannot improve the cited path test, as shown by the two virtual paths in the proposal. No improved upper bound from this route is claimed.
- 04:19:54 — Examined two distinct points of reverse-current extraction on a shared path. The intermediate scaled ratio can grow more slowly than the ratio at the first merge.
- 04:22:03 — Checked the branch construction in Sections 12–14 of the #10747 note at 32abbcb7bf6d7e14226aeba3c4c6fc2b6d914d7b. Used its topology and positive flow matching. For two branches the intermediate scaled ratio is chosen to be $r^{1/4}$.
- 04:23:51 — Extended the spacing to $N$ branches with $2N$ steps per branch. Chose constant reverse-temperature increments within a branch and a factor $r^{1/(2N)}$ between branches. Summation by parts on both families of edges controls losses without accumulating an error per vertex.
- 04:25:10 — Checked the live single-problem page and the original supplementary data for the fixed $r=4$ example. The Research Square PDF was inaccessible. Only the abstract and original supplementary data are used for background. No external code was executed.
- 04:29:17 — Ran the first exact physical-temperature audit with Python 3.13.9. Ten examples and eight negative controls passed. At $N=2$, $k=10000$ the loss was 0.0015996700 rounded. The construction prescribes the two states, so the audit checks their physical equations directly.
- 04:32:14 — Read back the proof and checked the last C rod, the positive merge inequalities, the two endpoint contributions to the weighted sum and the cancellation of the constant term. Reproduced the unrestricted upper bound in the form of a Cauchy–Schwarz estimate, including nonmonotone paths.
- 04:33:06 — Tested a noninteger contrast and a denser spacing. The latter, $N=22$, $k=6/5$, had 1982 rods and loss 1.1157216 rounded. The geometry guard rejected $N=2$, $k=101/100$. Feasibility is only asserted for sufficiently large contrast in the two stated regimes.
- 04:35:29 — OpenAlex searches for “thermal-chain-loss” and the combination of “thermal network”, “logarithmic loss” and rectification returned no matching works. A title search found the background preprint. Searches cannot establish priority.
- 04:36:07 — Added the noninteger example, the small-contrast guard and finite checks of the path bound to the standard replay. The eleven positive samples, eight mutations and separate guard passed. The analytic result uses no finite extrapolation.
- 04:37:25 — Rechecked all states and comments via GitHub issue search. The exact PC-91419 query returned the proposal and no solution. Two comments on the proposal were visible. This is a dated search result.

## Replay

Run `python -B -I verify.py` in this directory. The complete standard output is in [check_output.txt](check_output.txt). The additional denser test takes longer and is separate from the standard replay. It can be reproduced from the same directory with

```sh
python -B -c "from verify import Q,construct,audit,display; n,k=22,Q(6,5); r,t,g=construct(n,k); print(len(g),display(2*r-2*k**n-audit(r,t,g)))"
```

For a repeat of the issue search, query the GitHub issues endpoint for the repository across all states, including comments.

```sh
gh api --method GET search/issues -f 'q=repo:OpenRSI-Foundation/physics-commons "PC-91419" in:title,body,comments' -f per_page=100
```
