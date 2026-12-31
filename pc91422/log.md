# Work log

Dates and times are UTC. The earlier entries document the work done with the sources then visible. The accepted record [PCR-15302](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15302/) takes precedence for the overlapping results.

## 2026-12-30

| Time | Publicly reproducible work |
| --- | --- |
| 05:49–05:51 | Checked the project instructions, proposal 14083 and its two comments, including the assignment PC-91422. In snapshot cab074cdb6880bd088a4a07ef30d4cbadaa305c6 the exact number was absent from both problem lists. Filtering accepted solutions by problem label returned none. The public site route served a JavaScript shell. The proposal and fixed source were used. |
| 05:51–05:53 | Read the fixed note, guide and audit. Checked the scope of the coefficient calculation and the existing large-budget argument. Searched for prior work on least-speed pendulum stabilization, vertical vibration, periodic acceleration and the issue label. |
| 05:54 | A direct square completion along a guessed profile did not yield a global proof. For example, on the critical positive ramp with trough height scaled to $b=\sqrt A\,a_0/\sinh(ha_0)$, the ratio of speed magnitude to mode-slope magnitude tends to $A/(h^2 b)$ at the trough. That ratio becomes unbounded as $A$ decreases to one. An argument requiring the ratio to be at most one was discarded. |
| 05:59–06:01 | Checked the critical square wave, phase changes of repeated copies, strict descent of the ground eigenvalue, the high-level second variation and the local curvature test at accumulating switches. |
| 06:02–06:09 | Derived monotonicity bounds for the scalar matching equations. Checked signed slopes at the two free endpoints and compared the heights at fixed peak, including the case when the minimum could lie outside the free piece. |
| 06:10–06:14 | Wrote the analytic proof, including direct junctions of zero duration. Checked the normalized switching function as the parameters approach the critical curve. Read back the displayed equations. |
| 06:17 | Ran `python -B -I check.py`. The initial Wronskian check used the unit normalization for a mode starting at height $Z$. Correcting the comparison to $Z$ gave seven passing cases and eight rejected perturbations. Repeated the run for the recorded output. |
| 06:18–06:20 | Added the repeated-visit test and the common first integral, excluding shorter periods and overlap between the open velocity ranges of different free pieces. Rechecked the proof file. |
| 06:20–06:23 | Repeated all-state GitHub issue searches including comments for the label and both pendulum phrases. Each returned only the proposal. Rechecked the scope of the prescribed-waveform literature and the 1981 bibliographic record. The 1981 full text remained unavailable. |

## 2026-12-31

| Time | Publicly reproducible work |
| --- | --- |
| 11:46–11:48 | Rechecked the proposal, the [solution issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/15302), all four comments on the two threads, and the fixed proofs of Zhang and Cui and Xie. In snapshot 1742b8c182375362b1a45852ab004a17b734c633 the founding entry had number 91422 and verification by expert review. The accepted solution filter returned Xie alone. Compared the objectives in arXiv:2507.13125 and arXiv:2508.00006. |
| 11:49–11:51 | Removed overlapping threshold, accessibility and onset claims. Used Xie's equation (6) as an input. Checked the high-level second variation, the zero-curvature contact, the phase rotation of two closed pieces, signed join inequalities and monotonicity of the one-block period. Read back the equations. |
| 11:52 | Replayed the local Python checks with the same command. Added conservation and root derivative checks and a ninth negative test. A perturbed join satisfying the state and velocity conditions failed the switching moment. Repeated the run to record the output. Read the accepted PCR record and compared its scope. |
| 12:03–12:04 | Checked the issue and comment identifiers against GitHub HTML. Clarified the signed slopes and the branch definition. Repeated searches across all issue states including comments. PC-91422 and both pendulum phrases returned only the proposal and Xie's submission. PC-091422 returned no issues. |

The analytic claims are confined to the structure of minimizers and the specified one-block matching equations. The diagnostic script is original and uses only the Python standard library. No third-party code was executed.
