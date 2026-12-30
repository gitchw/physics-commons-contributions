# PC-91399 research log

All dates below are 2026-12-30 UTC. Times identify checks or saved work products. This public mathematical log records methods and limitations. It is not a session export. The references are linked in [README.md](README.md).

| UTC | Work and outcome |
| --- | --- |
| 04:31 | Checked the founding problem by number, the accepted solution entries by problem, and the separate problem list. Read proposal #13865 and both comments. No accepted solution for PC-91399 was found in the snapshot. |
| 04:32–04:33 | Checked the live problem page, the two background articles, the Zenodo metadata, Wang's pinned manuscript and four-copy material including the factor data, #12103 and #12347 with comments, and the rank-three argument. The benchmark lower bound was 0.7473632. The five- and six-copy results and the rank-three proof concern different parameters. |
| 04:38–04:40 | Tested projector profiles and fourth-order moment constraints with one CPU thread. A real projector fit had normalized residual about 0.0062074, consistent with the proposal. A preliminary dual signal disappeared after removing nearly null directions. There was no certified unrestricted separator. |
| 04:42–04:46 | Constructed fifth-order Pauli contraction and positive-matrix tests. These numerical relaxations were exploratory. No conclusion about membership follows from them. |
| 04:47 | Compared local magnetizations and spectra of sample public factors. Optimized a sparse seed with five rank-one blocks on labels 0, 1, 2, 4, 6. The real angle and trace parametrization with two equal blocks gave a candidate near 0.747363361860278. Searched for diagonal multipliers on the cube rank patterns. The exceptional pattern needed exact kernel equations. |
| 04:48–04:52 | Checked Wang's later projector restrictions. Used the determinant inequality for arbitrary two-by-two complex blocks and paired it with the profile equations. Preliminary rational root and matrix checks covered 504 allocations. |
| 04:53 | A further fifth-order test including complement constraints still did not give an unrestricted upper certificate. |
| 04:56–04:58 | Checked the transverse quadratic form in a rank-five Schur complement chart. Mask splitting reduced the test to 16 real matrices. Exact elimination gave 259 positive directions after deleting 11 coordinates. |
| 04:59 | Rechecked the public issue search, problem page and proposer index. The unrestricted question remained open in those sources. |
| 05:02 | Added a direct 256-word check at the rational center. An integer zero divided by two introduced a float in that additional calculation. Replacing it by a rational zero and checking types fixed the replay. Ran `python -I -B check.py` successfully, including the five negative controls. |
| 05:03–05:06 | Reviewed the written equations and fixed-source links. Rechecked the all-state issue search and author index. The only PC-91399 match was the proposal. No claim of exhaustive priority is made. |

The search used Python 3.13.9 with NumPy 2.3.5 and SciPy 1.16.3. The exact replay needs only Python's standard library. OpenAI Codex assisted with the mathematics, search code, verification and writing. No third-party solver output or floating-point feasibility decision enters the proof.

## Reproducible evidence

Run `python -I -B check.py` in this directory and compare to [check_output.txt](check_output.txt). All polynomial data, the initial rational Newton point, dual multipliers and rejection controls are in [check.py](check.py). The exploratory optimizations are unnecessary for reproducing the bounds. The global sign of the witness on arbitrary rank-five matrices is unresolved.
