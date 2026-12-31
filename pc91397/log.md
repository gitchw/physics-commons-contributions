# PC-91397 research record

All dates and times are UTC on 2026-12-31. This is a reader's method and verification record.

- 17:08:14–17:09:24. Looked up problem number 91397 and solutions by problem in the local Physics Commons snapshot 511ce77a25ec2860d7d4d2a17dfcdd035e091532 using Python 3.14.6 with -B. Read the official page, submission form, GitHub issues 13863 and 13894, and their two and four comments. Used public search and issue pages after the direct API requests failed. Expert review, one accepted result.
- 17:09:29–17:10:56. Read Yu's pinned proof, README, supplementary verifier and saved output at 63abf921fa599d45a8c69017823810c09f0e8b6f. Checked the proposal, its sources, prior small scenarios and PCR-13894. Screened all eight background abstracts on the problem page and the Oreshkov, Costa and Brukner paper. Web and catalogue searches for causal inequalities and facets found no second solution in the material examined. A separate PCR-13894 thread JSON request returned 404. The proof in Section 7 bounds the coverage of the two-message method. It gives no impossibility theorem for other protocols.

- 17:11:29–17:13:53. Examined perfect forward decoding with additional shared measurements, including parity constraints. A construction using contextuality would require extra hypotheses. The final argument below dispenses with that route.
- 17:13:53–17:15:05. Checked background work on quantum colouring and tested graph losses in which each answer designates a neighbour. In the reciprocal graph, a maximal matching leaves receivers whose neighbours are matched. The useful quantitative threshold is pairwise discrimination bias strictly above 1/2 in both directions.
- 17:15:05–17:17:34. Extended the matching argument to weighted losses and one-sided restrictions on equal-weight mutual choices. Replaced normalized simplex vectors by doubled centred coordinate vectors to make the matrices rational. An arbitrary directed support need not provide two suitable senders to each receiver. No conclusion is drawn for the missing cases. Checked the distinction between separate sender and receiver settings and the biased OCB game of Liu and Chiribella. No OCB upper bound is used.
- 17:17:05–17:18:15. Repeated the GitHub issue search and searched for related work on graph-based causal inequalities, anticommuting encodings and state discrimination. In the pair construction, three separate questions per pair give orthogonality after conditioning on the two answers. This avoids approximate state-discrimination bounds.

- 17:18:29–17:20:55. Built verify.py. The first full exact run gave losses 11 at bound 12 and 15/2 at bound 8. The respective homogeneous ranks were 1152 modulo 1009 and 166 over the rationals. The perfect matching regression gave 97/52 at bound 2. Two separate balanced components gave rank 47 instead of 48.
- 17:21:03–17:21:48. Replaced rational Schur updates by fraction-free elimination with divisibility checks and reused identical tensor effects. Both runs retained the same output. The verifier uses the original loss cells and output-diagonal Choi traces. It does not compute the witness score from a pairwise bias formula.

- 17:22:15–17:24:27. Wrote the process and matching proofs, a test for selected pairs of general loss profiles, and the one-way communication argument.
- 17:25:27–17:25:36. Checked the connected variant (rank 1225 modulo 1009, loss 11) and the 4096 unit-weight 3+3 menus. All 85 orbit ranks agree with the graph formula. Of those, 66 orbits covering 3220 tables are tight.
- 17:25:57–17:26:25. Rechecked the problem page, Yu's proof against the pinned version, the issue form and the GitHub issue search. Read [review #16511](https://github.com/OpenRSI-Foundation/physics-commons/issues/16511), which discusses scope and verification. It does not supply a competing solution. The proof file at the project head agreed with the pinned proof.

- 17:27:14–17:27:25. Ran the final finite suite with python -B -I verify.py and saved its complete standard output, normalizing line endings to LF. The exit code was zero. All listed invalid controls were rejected. This checks the finite examples, with no official checker or formal proof verification.
- 17:27:39. A preliminary link pass encountered the pending method log. Included the log before checking the assembled directory.

## Reproduction

Run the following command in the directory containing verify.py and compare all lines with check_output.txt.

    python -B -I verify.py

The [README](README.md) links the public sources. The [proof](proof.md) specifies the rank calculation, the quantum matrices and the scope of the finite tests. The AI-assisted mathematical work, implementation and drafting used Codex. The checks here were run locally.
