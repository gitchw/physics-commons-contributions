# PC-5067 work log

All times below are UTC. The first release mixed UTC and UTC+8 wall-clock readings with the same `Z` suffix. The first documentation correction converted the seven later labels by subtracting eight hours. Some of those readings were progress checks or estimates. This chronology uses contemporaneous UTC notes where available and labels file or Git timestamps separately. Exact start and finish times of the later computations cannot be reconstructed from those labels.

## Research notes, 29 December 2026

- 16:42:43Z — Began the single-problem review.
- 16:45:03Z — Reviewed the problem statement, expert-review status, contribution snapshot and all-state issue search. Related Problem 33 submissions [523](https://github.com/OpenRSI-Foundation/physics-commons/issues/523), [4760](https://github.com/OpenRSI-Foundation/physics-commons/issues/4760) and [5121](https://github.com/OpenRSI-Foundation/physics-commons/issues/5121) concerned other targets.
- 16:48:53Z — Recorded the HHT and Kapela–Simó preprints, the numbered HHT tables, the GCY v1 ledger and its row-5 status. Exploratory DOP853 symmetry tests on a small set of candidates suggested a quarter-period isosceles crossing. Selected global row 5. The sampled minimum distance near 0.00549 was exploratory.
- 16:54:51Z — Recorded the cyclic-difference recurrence and the first point and linear trials. A preliminary 162-term point calculation had an endpoint position radius around $4\times10^{-83}$. The final point calculation used 194 force terms.
- 16:57:11Z — Recorded a successful interval shooting test. The center residual was below $4\times10^{-99}$ and the contraction norm below $10^{-20}$.
- 17:34:29Z — Recorded the eight interior quarter crossings, the reconstructed word and a successful full twist calculation near 371.37320344864327. An earlier attempt had used an executable predating the crossing output with a newer parser and failed. Rebuilding the matching executable resolved this.
- During final testing, a negative control intended to check orbit identity initially triggered the resonance guard first. A nonresonant calibration orbit was then used to exercise the intended guard. The final calibration and all 11 rejection tests passed.

## Reproduction records

- 2026-12-29 17:56:15Z — Last-write time of the saved 51-line reference output. The main cubic pass used 333 steps at 352 bits and the rotated-axis pass used 374 steps at 416 bits. The entries and determinants overlapped. Both used the same implementation.
- 2026-12-29 19:51:37Z — Committer time of the original material commit `73dd7b72fe14a1b7d35d0c2a0f4254483949ff41`.
- 2026-12-29 21:07:57Z and 21:16:46Z — Last-write times of the controls and two-grid output from a separate local Windows build of the four published sources. The concatenated output matches all 51 reference lines after normalizing line endings.
- 2026-12-30 00:03:51Z — Committer time of the first documentation correction. The longer README velocity display was shortened and the three complete third-party tables were removed from the new tree.
- 2026-12-30 00:08:42Z — Compared the verifier literals with the numbered HHT row using exact decimal arithmetic. Checked the shorter velocity prefixes in the public issue, the source hashes and the replay output. Checked the residual and Lipschitz constants using rational upper bounds.
- 2026-12-30 00:12:06Z — Checked the Windows instructions using a locally installed wheel, a fresh build directory and the four unchanged sources. The analytic calibration and 11 negative controls passed. The full two-grid evidence above comes from the existing runs. Expanded the proof to make the interval bounds, coordinate reductions and normal-form convention explicit.
