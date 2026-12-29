# PC-5067 work log

- 2026-12-29T16:42:43Z. Created restricted research and control directories and recorded the handoff.
- 2026-12-29T16:45:03Z. Read join.txt, the founding snapshot, the contribution snapshot and the official solution form. PC-5067 uses expert review and has no checker.
- 2026-12-29T16:45:03Z. Searched current Physics Commons issues by 5067 and PC-005067. No matching issue was returned. Read Problem 33 issues 523, 4760 and 5121 to avoid duplicate claims.
- 2026-12-29T16:48:53Z. Opened arXiv:2510.22802, arXiv:1105.3235, the Hristov data page, the GCY catalogue report and the GCY dual KAM report. The GCY ledger lists Hristov row 5 as linearly stable and leaves it open for validated C3 KAM certification.
- 2026-12-29T16:48:53Z. Downloaded the Hristov data files and Zenodo 24634224. The archive checksum matched the Zenodo API record.
- 2026-12-29T16:48:53Z. Explored a small set of short catalogue rows with CPU DOP853. No claim was based on this exploratory calculation. Row 5 was selected because it is short, collisionless in the published record and open in the latest public ledger.
- 2026-12-30T00:54:51Z. Implemented an Arb Taylor integrator for the three-body equations using 2 D F' + 3 F D' = 0 for inverse-distance powers and a weighted tail bound.
- 2026-12-30T00:57:11Z. Interval shooting on a radius-1e-85 box passed. The period and three scalar Euler half-twist residuals were enclosed, and the Krawczyk contraction norm was below 1e-20.
- 2026-12-30T01:34:29Z. Strict interval crossing tracking reproduced the 34-symbol syzygy word.
- 2026-12-30T01:38:57Z. The full cubic return-map calculation gave elliptic cosines, a positive order-four gap and a twist determinant near 371.37320344864327.
- 2026-12-30T01:42:13Z. Analytic calibration and eleven negative controls passed. Controls included a singular twist, a broken symplectic map, a fourth-order resonance, a double eigenvalue, failed shooting inclusion, oversized steps and an underresolved flow.
- 2026-12-30T01:47:20Z. An independent replay used 120 Taylor coefficients, 416-bit arithmetic, a different mesh and a fixed 3-4-5 component rotation. Every twist entry and the determinant interval overlapped the main run.
- 2026-12-30T01:50:00Z. Prepared this local release. No GitHub issue, repository, gist, comment or other public write was made.