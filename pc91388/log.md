# PC-91388 work log

All times are UTC. Entries describe the records visible at the time of each check. The current claim is only the 493-qubit upper bound. Denis Titov's accepted PCR-15478 supplies the lower bound of 127.

## Initial construction

- 2026-12-30T05:16:28Z — Read the project instructions. Scope limited to the labelled graph-state question.
- 2026-12-30T05:16:40Z — Queried the verified catalogue snapshot cab074cdb6880bd088a4a07ef30d4cbadaa305c6 using Python -B with the standard JSON reader. Exactly one Founding problem with no = 91388, no own-problem match and no solutions entry with problem = PC-91388. Expert review.
- 2026-12-30T05:17:25Z — Read proposal 13663 and both comments. Public GitHub issue search including titles, bodies and comments in all states returned only the proposal for the label and for the distinctive title terms. Checked E24 and looked for subsequent results.
- 2026-12-30T05:17:58Z — Read Kang's fixed preprint, script and table as data. The separate example has 18 sites and 2,194 masks. The order 79 claim concerns the preceding levels. No external program executed.
- 2026-12-30T05:19:10Z — Inspected the relevant statements of Claudet, Claudet and Perdrix, Zeng et al. and Zhang via public GET and pdftotext -layout. Distinguished one net local gate from a generated group. Inspected the submission form.
- 2026-12-30T05:20:51Z — Confirmed the live six-digit problem page. Checked the two low-weight shapes of Kasami and Tokura as restated by Huang, Ofek and Reichstein. For graph level four the completed parity set has zero moments through degree five. The two-flat lift leaves quadratic ranks six and eight to handle. Ignoring the even masks would lose available corrections.
- 2026-12-30T05:23:23Z — Independently summed the pinned Kang example. The 153 pair moments gave one change, and the 816, 3,060 and 8,568 higher tests had the required divisibilities. This is a comparison with existing data only.
- 2026-12-30T05:24:21Z — Tried modular elimination on small lists of block charges, first with pairs only and then using triples and quadruples. The mixed sizes yielded a 1,604-mask candidate before compression. The pairs-only examples tested with at most four missing blocks did not yield certificates.
- 2026-12-30T05:26:24Z — A smaller set of patterns used three pairs, positive and negative triples and a quadruple. Removed unused blocks. A constant term in the dual requires a change of affine coordinates before using a graph. For the lower bound the external even masks in the rank-six case can be addressed by four six-dimensional slices.
- 2026-12-30T05:30:18Z — Developed a signed cancellation on products of nonempty binary blocks. The cancellation tests use the sum of four products of linear bits, the fourth bit being parity on a three-bit block. This avoids an exhaustive search for physical masks.
- 2026-12-30T05:31:39Z — An initial 653-vertex certificate passed the degree-one through degree-five phase tests, the rank test, the mod-eight dual and six rejection tests.
- 2026-12-30T05:33:05Z — Replaced four forms by five, and combined the three patterns containing the four-bit block by cancellation at a zero triple. The independent incidence check now gives 494 masks before deleting a frame and 493 vertices after converting masks to a graph.
- 2026-12-30T05:33:19Z — Recomputed the ranks by explicit deletion. All 468 have rank 25. There are 95 changed edges. The degree-at-most-two evaluation ranks in the two quadratic cases are both 36.
- 2026-12-30T05:33:36Z — Rechecked GitHub in all states including comments. PC-91388 returned the proposal with two comments, PC-091388 returned no issues. Searches on the title and related papers showed no further same-problem result.
- 2026-12-30T05:34:00Z — Checked the comparison table's row charges, matching-pair residues and two disjoint rank-18 sets of rows.
- 2026-12-30T05:37:03Z — Ran python -B -S cross_check.py with a local copy of graph_level4.json from the cited commit. The independent row expansion, explicit deletions, quadratic ranks, weighted charge and optional prior example passed.
- 2026-12-30T05:39:44Z — Replayed python -B -S verify.py and python -B -S cross_check.py without external inputs. Both passed. Saved their full output to check_output.txt. Read back the mathematical statements and all finite checks. No platform checker or formal proof run.
- 2026-12-30T05:41:30Z — Reviewed the single-gate conversion, the two parity shapes, the two external-weight budgets and the site-axis argument. Checked the six intended release files against the problem scope. Exact order within 127 through 493 is unresolved.
- 2026-12-30T05:43:41Z — Rechecked the live problem, the issue form and all-state GitHub searches for the label and distinctive title words. Only the original proposal appeared. The live page still lists expert review and no solution.

## Comparison with PCR-15478

- 2026-12-31T11:13:05Z — Queried snapshot 1742b8c182375362b1a45852ab004a17b734c633 by exact Founding number, solutions problem field and own-problem number. Titov's PCR-15478 was the only accepted result. The problem is partially resolved and assessed by expert review.
- 2026-12-31T11:13:47Z — All-state searches for PC-91388 and distinctive title terms returned proposal 13663 and solution 15478. Read the issue discussions, including the correction to the historical comparison with Kang.
- 2026-12-31T11:14:38Z — Compared the proofs at 0843a0368a2ead23bbc83bd5d58ed037f223919c and 8d6dada7830238191b988f70f59bd7779d67a3e5. The revision only adds the Kang comparison. Read the instructions, checker source and output. Both investigations used low-weight words and the same two exceptional quadratic sizes. This contribution excludes the previously accepted lower endpoint from its claim.
- 2026-12-31T11:15:06Z — Confirmed the official problem page and result page list the interval 127 to 719. The issue form was unchanged.
- 2026-12-31T11:16:51Z — Reconstructed the comparison pair from Titov's Section 4 numerical parameters using original code. Both examples passed phase, rank and modular checks. The optional Kang comparison passed again. The shared 25-bit block design gives savings of 38 and 188 masks in different groups. The edge count increases from 5 to 95.
- 2026-12-31T11:17:18Z — Counted the rule 1 zeros on the seven nonzero triples. For 42 ordered pairs the count is four, for four it is three, and for three it is zero. This accounts for 180 deleted masks per pattern.
- 2026-12-31T11:18:49Z — Replayed python -B -S verify.py and python -B -S cross_check.py and recorded check_output.txt. The unchanged 493-qubit witness passed all six rejection tests. The second check reconstructed Titov's 694 rows and five changes, and confirmed the difference of 226 rows.
- 2026-12-31T11:19:01Z — Repeated the public issue searches, including the related E24 question. No closer same-problem example was found in the results reviewed. The exact minimum remains open.
