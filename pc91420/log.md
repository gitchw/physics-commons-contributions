# Work log for PC-91420

All entries are UTC on 2026-12-30. This record covers methods and
checks. No agent trajectory is included. Source links are in [README.md](README.md).

* **04:15–04:18** — Read the instructions and checked the official
  snapshot at fe6d01070437d333cf70b744a4fbab42156692aa using Python
  with bytecode disabled. Selected the founding entry by integer number
  91420 and filtered accepted solutions by the exact problem field.
  There was no match among accepted results or own tasks. Read
  [issue 14057](https://github.com/OpenRSI-Foundation/physics-commons/issues/14057),
  its two replies and the fixed proof at
  664c3287a329f00de233b25a2932702c42dbadaf. Reviewed the four background
  sources. The polygon equivalent concerns a particular choice of radius.
* **04:19–04:22** — Examined a semicircle density on a segment and
  compared midpoint sampling with the polygon. Checked the earlier
  continuous lens in arXiv:1803.03424. The target coefficient for
  equally spaced nodes was $4\sqrt2$. A two-positive-image count alone
  left an uncontrolled set of sources with one positive image.
* **04:23–04:26** — Separated those sources in the excess-area identity.
  Used both parities in the threshold loss, a smaller enclosing-disk
  radius and level integration up to $1+\pi/M$. This gives (1) on
  the lower side and (2). The remaining obstruction is large negative
  image area contributing to one-positive-image sources.
* **04:27–04:30** — Worked out the row asymptotics. Checked the
  widely separated and finite-spacing limits, midpoint remainder
  at both endpoints, two sides of the row, separation of faint images
  and integrated transition flux. Optimizing the competing terms
  gave $L^2=\pi\sqrt2/\epsilon_N$.
* **04:30–04:32** — Rechecked issue search and the online listing.
  The individual entry in the live founding file matched the verified
  snapshot in a byte-range GET. The canonical problem page lists
  expert review. No problem-specific checker or source cutoff was
  indicated. The proposal's polygon certificate concerns a different
  construction.
* **04:32–04:35** — Extended the calculation to analytic simple arcs.
  Checked the exterior-map background in Totik. A Vandermonde
  comparison using arc length bounds the exterior conformal coefficient.
  In the complex chart each side needs its own cotangent correction.
  Rechecked the two-image bound by considering three near-coincident
  preimages in the chart.
* **04:36–04:37** — Ran the standard-library checks, reproducible with
  ~~~sh
  python -B -I check.py
  ~~~
  The rational interval for $c_*$ lies above $0.1601$ and the squared
  leading upper coefficient is 32. Four grids and six synthetic flux
  budgets passed, and five changed inputs were rejected. See
  [check_output.txt](check_output.txt). These checks leave the proof
  to expert review. Re-read the formulas and checked that $M$ counts
  image area and $W$ counts source area.
* **04:37** — Repeated all-state public issue searches including titles,
  bodies and comments using PC-91420, PC-091420, the phrase “twofold
  brightening” and the source repository name. Only the proposal was
  found, with the receipt and acceptance comments. These searches
  cannot establish exhaustive priority.
