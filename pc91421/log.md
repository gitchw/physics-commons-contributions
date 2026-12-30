# Research log for PC-91421

Times are UTC. This is a methods and verification log.

- 2026-12-30T04:30:58Z — Checked the campaign instructions and the three catalogues at snapshot fe6d01070437d333cf70b744a4fbab42156692aa. Selected the Founding entry by number and checked the problem field of accepted solutions. No matching solution or in-house task was present.

- 2026-12-30T04:33:55Z — Read the online problem, proposal #14069 and its two comments, the pinned proof, README and crossover verifier. The all-state queries for PC-91421 and for Nagel + Schreckenberg found only the proposal. Compared the rules against de Gier et al., Section II, and Fu et al., (3). Checked the review category, the submission form and related traffic and TASEP work. The proposed blank-slab estimate is nonuniform because the reset probability decays exponentially in N²p.

- 2026-12-30T04:37:41Z — Examined disjoint optimal paths for the parallel speed-one rule and compared endpoint costs with stationary profiles. Checked the increasing-event BK inequality. Tested the analytic decomposition of a new stop versus a propagated stop using a forced first stay. A blank slab makes a poor uniform coupling event. The alternative uses path-score fluctuations and cuts of the mark sequence.

- 2026-12-30T04:38:48Z — Derived a candidate polynomial regime with L = N sqrt(p) diverging and L^4/N vanishing. The argument uses a lagged projection of the stop flag, bounded variation under the comparison update, a stationary mark-count covariance, and the BK inequality on slabs. Remaining checks concern conditional independence at cuts, the tails of the variation, and the count near the maximum of the bridge.

- 2026-12-30T04:39:47Z — A direct fourth-moment recursion over subdivisions loses powers of the slab length. Switched to a maximal bound for the free maximum and the worst-start score, using independence after stopping and the opposite concatenation inequalities. This yields a coupling trial at a deterministic length within the allowed slab. Checked the slope-variation tail recursion at small and large thresholds.

- 2026-12-30T04:45:55Z — Wrote the analytic argument for the two shifts relative to the exact finite speed-one rate. Verified the powers in the perturbation count by counting monotone arrival sequences over N rows. Added a second-moment estimate via two killed walk kernels to justify exchanging the near-maximum count with the small variation error.

- 2026-12-30T04:47:21Z — Ran python -B verify.py. Direct motion, rational drift and covariance checks passed. The first harness required a positive synchronization certificate even for three cars in three rows. Exhaustion gave zero at that length, so the harness stopped on an empty positive test.
- 2026-12-30T04:47:39Z — Retained the short slab as a negative case and added a five-row central-mark positive case for three cars. Reran python -B verify.py. Both projection rules passed 23,872 two-row cases combined. There were 48 strict meeting certificates in 256 two-car histories and zero in 512 short three-car histories. Allowing equality gave 16 and 69 false positives, respectively. The checks of 5,000 variation cases and 4,706 bridges passed. See check_output.txt for the exact fractions and scope.

- 2026-12-30T04:48:27Z — Rechecked the online entry and all-state issue searches for the two number formats, traffic-restart, and both model names. Only the proposal was returned for this question. It still showed two comments. The repeated direct comment request hit the public rate limit after both comments had been read earlier.
- 2026-12-30T04:51:37Z — Reviewed the signs, order of limits, conditioning in the drift calculation, tail integration and disjoint-witness argument. Included the elementary small-p BK proof. The method does not bound the normalized correction for arbitrary larger rings.
