# PC-91634 work log

All times are UTC on 2026-12-31. The [source list](README.md#sources) identifies the mathematical references. The proof is analytic. The finite calculations used for the result are in [check.py](check.py).

## Problem and prior work

- 14:10:45–14:11:45. Read the project instructions. Selected problem 91634 by number and filtered the solution records by problem in catalog snapshot `ee652eb2cc7cdb922e6f2b4bea020898a08374fc`. Found zero matching accepted solutions. Checked the live problem and issue template. The problem calls for expert review.
- 14:11:56–14:12:58. Read proposal #15979 and both comments from the public issue page after a comments API rate limit. The issue search by number returned only the proposal. Checked the listed sources, the [E14 overview](https://openquantumproblems.com/p/E14) and [Gilliland's support notes](https://gist.github.com/cngilliland/2faa41c6970a3632d4c4932558aac6e1). Fixed-basis support bounds do not imply the same lower bounds for complex border rank.
- 14:13:14–14:13:57. Read Ware's BR-04, Section 2, and the [pinned proof of 261](https://github.com/wareshubham/AME-11-3/blob/6b73df9f0d627a64b1eb7cebf3f09e341532adc0/proofs/product-border-rank-261.md). Checked the [Left to Solve listing](https://lefttosolve.com/p/OpenQuantumProblem35.ame_11_3_open) and recent public notes.

## Estimates and checks

- 14:14–14:16. Screened overlap bounds with single-threaded Python. Exploratory weight-enumerator optimization did not enter the proof. Under exact mixing, the excess five-site partial trace is at most 2I. With only this estimate, subtracting the lower side of (1) from the resulting upper bound gives
  `21r + 42[243 + 4(r−243)] − 49r − (14r)²/(2187−r)`.
  This is about −30.019 at 273 and +49.948 at 274. The sign test alone stops short at 274.
- 14:18–14:20. Applied the exact-cover quantum entropy inequality to the six reductions of each normalized rank-31 difference projector. The half-integer trace gives a rounding cost. Extended the bounds to nonzero purity errors using compression by the physical support and the traceless part of the Hilbert–Schmidt pairing.
- 14:21–14:23. Checked the fixed BR-04 version and the arXiv entropy reference. Evaluated the final rational comparisons and wrote the argument for the 28 local cuts and the grouped factor. The compactness step uses only restricted products on the seven single sites.
- 14:24:33. Ran `python -B -I -S check.py` with CPython 3.13.9. The incidence, arithmetic, projection and negative checks passed.
- 14:25:11–14:25:29. Additional exploratory tests in NumPy 2.3.5 sampled the scalar inequality and complex rotations of six-qutrit projections. The initial rotation exceeded the test's chosen marginal-error range. A smaller rotation and its orthogonal partner tested a reduced eigenvalue above one and noncommuting matrices. All six compression checks passed. These floating-point tests supply no premise to the proof. The released script includes an exact rotation example.
- 14:25:41–14:25:46. Rechecked the problem, proposal comments, solution form and public issue searches by label and by “eleven qutrits”. Only the proposal matched.
- 14:26:33. Replayed the updated script and saved stdout in [check_output.txt](check_output.txt). The negative controls include omitting the rounding term and increasing the gap to 1/3,100,000. Failure of the estimate at that value does not disprove a stronger theorem.
- 14:26:47–14:26:52. Checked all six source URLs in the README by public HTTP GET. All returned HTTP 200.

Codex assisted with research, derivation, verification and writing. No formal proof assistant or official checking program was run.
