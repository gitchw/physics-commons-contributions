# Research log for PC-91315

All entries are dated 2026-12-29 in UTC+08:00. This is a work log assembled from the local dated research notes. It contains no session export.

| Time | Work and outcome |
| --- | --- |
| 21:55:50 | Verified the working directory, recorded the task and read the local join instructions. |
| 21:57:32 | Selected the founding record by numeric no 91315. Checked the local solutions collection, GitHub issue 12128, its two comments and the fixed note at 42211e140c798da77b44e37de89df87f7c47a304. All-state GitHub GET searches for 91315 and Leidenfrost found the proposal. The record specifies expert review. |
| 22:00:02 | Read the central matching discussion and Appendix D in arXiv:2105.06433v3, the oscillation and autonomous neck theorems in arXiv:1107.5917 and the different gravity assumptions in Morris (2024). A direct attempt to propagate signs of all minors of the centre variational plane encountered an indefinite coupling. |
| 22:01:21 | Tried the early gravity-free scaling. Running `python -B nongrav.py` with SciPy DOP853 gave shifted values about 0.15516, -1.31089 and -1.81988 at beta 0, 1 and 2. The sample gives no proof of a sign or a fold. The reduction in squared radius retained the full source in the main calculation. |
| 22:02:18 | Live collection had 7,645 solutions, no matching record or thread. Introduced the first polynomial root T and incoming slope magnitude K. The first scaling estimates suggested a full phase turn at small flux. |
| 22:03:38 | Derived the common passage scaling, the outgoing section at twice the reference squared radius and the logarithmic return map. The lower bound on incoming flux in the proposal cannot be used uniformly across centre data. |
| 22:03:57 | The flux contribution of the next bubble can be significant. Accounting for it suggested a moving exceptional arc initially of order inverse log flux. |
| 22:05:18 | Planned power estimates on the regular return so that derivatives of the infinite series can be summed. The iteration uses real steps with complex neighborhoods only for one-step estimates. |
| 22:06:54 | Checked the two extreme regimes of the first bubble. The degree and a sign on every preimage are needed to rule out extra sheets. |
| 22:07:39 | Recalibrated the pressure before a large bubble to avoid amplifying its error over the long logarithmic interval. The first three middle-section data then have power errors, with a scalar flux correction of bounded size for bounded beta. This improved the phase width to order inverse squared log flux. |
| 22:08:27 | Chose the three overlapping estimates in Sections 5–7 and enlarged the regular return inequalities so that the direct case enters them strictly. |
| 22:10:58 | Wrote the one-step proof. Checked the outgoing fifth power of the neck scale and the integrated curvature tail, of order inverse fifth power of scaled time. |
| 22:13:04 | Wrote the differentiated infinite series and direct case. At fixed D the derivative of Q with respect to x is asymptotically 8. The initial flux derivative in (19) keeps the determinant positive when the polynomial parameter derivative is tiny. |
| 22:15:26 | Checked that bounded beta also occurs for large a. Used the graph only at small a and bracketed its range using the two end limits of H. This controls every preimage of a multiple value, including possible preimages outside the original graph. |
| 22:16:17 | Rechecked the recurrence coefficient, the indexing factor eight, the orientation reversal of the inner coordinates and the constant 21/256 in the rescaled phase derivative. |
| 22:17:20 | Extended the derivative convergence to each fixed finite order. Analyticity of the nonconstant limiting profile and Rolle's theorem then gave uniform finite multiplicity. |
| 22:18:59 | Ran `python -B verify.py`. An early check compared floating zero to symbolic zero. Changed its coefficient to an exact fraction. All identities and inequality checks passed and five altered formulas were rejected. |
| 22:20:28 | Rechecked the site. The latest downloaded collection contained 7,703 solutions (22:17:55), with no matching solution. The founding record was unchanged (22:19:32), with no corresponding thread in the records index (22:19:38). GitHub GET searches at 22:19:51–57 in titles, bodies and comments across all states for 91315, Leidenfrost, levitation-neck-phase and vapour flux with neck found only the original proposal as relevant. Rechecked its two comments. These are dated search results, not a priority guarantee. |
| 22:22:50 | Replayed both release scripts. Output matched the recorded algebra audit, five negative tests and 38 exploratory samples. Checked equation numbering and mathematical delimiters. The proof still needs expert review. |

No script certifies the singular asymptotics or settles the unknown sign on the compact part of the scalar problem. No public posting or independent external review occurred during this work.
