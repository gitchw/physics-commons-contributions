# Public work log

- 2026-12-29T17:21:25Z. Read the official PC-16066 statement and the live problem page. It asks about exact finite-depth free-surface Euler waves for 0 < Bo < 1/3, Fr > 1, and permits a phase shift between ends.
- 2026-12-29T17:23:20Z. Checked the shared founding and contribution snapshots and searched current Physics Commons issue metadata. No accepted or open submission for PC-16066 was found.
- 2026-12-29T17:24:00Z–2026-12-29T17:43:29Z. Opened Beale (1991), Iooss (1998), Gao-Wang-Vanden-Broeck (2016), Dutykh-Clamond-Duran (2016), Wilkening-Zhao (2023), and He-Xiao-Cao (2026). The finite-depth exact spatial-dynamics framework and its isolated-spectrum centre-manifold reduction were checked against the source text.
- 2026-12-29T17:43:29Z. Verified the one-variable phase-speed calculation. For 0 < Bo < 1/3, the exact linear dispersion function has one strict minimum below one and tends to infinity. For Fr > 1 it therefore has one simple positive physical wavenumber.
- 2026-12-30T00:09:29Z. Derived the local-tail result. A bounded full-state tail is exponentially shadowed by the two-dimensional exact Euler centre manifold. Its non-flat small Hamiltonian levels are closed curves, hence exact periodic travelling waves. The conserved spatial Hamiltonian identifies the two end orbits, leaving only a phase shift.
- 2026-12-30T00:10:00Z. Recorded the limits. The result does not classify large-amplitude persistent tails, does not prove global pulse existence, and does not use infinite-depth or model-equation quasiperiodicity as an Euler counterexample.
- 2026-12-30T00:11:35.2245354Z. Ran validator.py with Python -B. check_output.txt contains three PASS lines, including the two excluded-boundary negative checks. Git diff --check passed.
