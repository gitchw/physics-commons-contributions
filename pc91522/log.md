# Method and verification log

All timestamps below are UTC on 2026-12-31. This is a reader-facing method log for an AI-assisted result. It describes the tests used to develop and check the argument. No session export is included.

| UTC | Operation and outcome |
| --- | --- |
| 14:18–14:19 | Read the project instructions and looked up no. 91522 and the solutions keyed by problem in the official snapshot ee652eb2cc7cdb922e6f2b4bea020898a08374fc. Read the live problem, proposal #15286, solution #15573 and two comments on each. Confirmed expert review. |
| 14:19–14:22 | Read the proof, code, recorded output and method notes pinned in #15573 at adcdf9ccfa1980597b420e1654dc86812044cd16. Checked the distinction between the density conjecture and a finite-island bound against the sources linked in the README. Searched for GKL, Bernoulli density classification, restricted classification and erosion. |
| 14:21–14:23 | Tested the rightmost retreat rule for 11 and 1001 on every nonempty mask fitting in 19 bits. Measured the remaining span at formation of a group. The deterministic proof in §§1–3 replaces these exploratory checks. |
| 14:24–14:28 | Tested record-time recursions at several cutoffs. A width-19 screen failed at 0.27. Discarded preliminary tables with capped gap charges, incomplete record times or inadequate bit width. The final generator retains all charges, runs to extinction in 128 bits and records the late ordinals from time 10. |
| 14:37–14:38 | Screened the width-29 table, then replaced floating point by a fixed tilt of 10001/10000 and exact upper bounds over seven intervals. The last interval passed with Δ rounded up to 0.91710661. |
| 14:39–14:40 | Checked §3 of Gonzaga de Sá and Maes directly, including the propagation of good configurations. Compared the generator with a scalar majority implementation that splits masks at every candidate last join. |
| 14:41:14–14:42:08 | Ran `python -B verify.py` with Python 3.13.9 and GNU g++ 4.9.2. All seven interval checks passed. The run generated 125785 histogram entries. It matched all 8452 reference entries through width 17. The real-history checks included a simultaneous chain and a join over a deleted seed. |
| 14:42–14:45 | Rechecked the live problem, GitHub issue search by PC number, fixed solution and issue template. The search returned the proposal and #15573, with unchanged update times and comment counts. Some additional API requests were rate limited. No stronger applicable result was found in these searches. |
| 14:45:50–14:46:02 | Diagnostic cross-check on the last interval using 60-digit decimal arithmetic, subtracting all short seeds from the unrestricted seed series and iterating the affine maps. The value before directed rounding was about 0.9171066093. Separately checked the width-29 bins with at most three internal zeros by scanning all 3304 such endpoint-fixed masks. No discrepancy was found. These spot checks are supplementary. The exact certificate is the one reproduced by the command above. |
| 14:46 | Completed the inventory of the earlier fixed materials, including the public timing markers. |

## Limits

The [saved output](check_output.txt) is from a local verifier. No official checker is provided. The test at p = 0.31 fails the sufficient late discriminant condition. It gives no counterexample to density classification. The other negative tests distinguish a missing vacancy condition and a corrupted count. The independent full histogram comparison stops at width 17. The analytic argument, especially the coverage of the infinite sum, still requires expert review.

The earlier initiative, problem and paper links are in [README.md](README.md). Codex assisted with public-source checks, mathematics, code, testing and drafting.
