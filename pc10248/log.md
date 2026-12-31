# Methods and verification log

Dates and times are UTC on 2026-12-31. The entries describe public sources,
methods and checks. This is an AI-assisted research record.

- 15:46:19–15:47:22. Read join.txt. Used Python 3.13.9 with -B and one
  thread. Filtered the Founding Collection at snapshot
  38153a27249ce8e70b85b95fdbeb911bac08c906 by no = 10248 and the accepted
  solutions by problem = PC-10248, including the padded spelling. Zero matches
  in solutions. Checked the live problem page and solution form. The entry is
  in the Founding Collection, with expert review. No linked proposal, solution
  or checking program was indicated. Compared the scopes of PC-4335 and PC-15840.
- 15:47–15:49. Opened the papers listed on the problem page and searched for
  final motions, parabolic-bounded and parabolic-elliptic escape, clusters,
  binary pairs, invariant manifolds and superhyperbolic solutions. Checked the
  original conjectures and the all-distances condition in the expansive
  literature. The two parabolic-torus papers in the README are closer for
  bounded groups. The construction below uses rotating collinear configurations.
- 15:49:07–15:49:13. GitHub issue search in OpenRSI-Foundation/physics-commons
  returned zero for each of "PC-10248" and "PC-010248" with no state filter.
  Also checked "final motions", "superhyperbolic" and "2302.12410".
  No proposal or review discussion for this problem surfaced.
- 15:49–15:51. Checked the scope of the parabolic-torus results, including
  the mass restriction and configurations in the double-escape theorem.
  Compared related search hits with the accepted index. Requests for two
  other problems' issue details were rate-limited. Neither was a submission
  to PC-10248. No claim uses those results. The 1976 article's DOI did not
  resolve in the search tool. The comparison with Marchal–Saari uses the
  cited restatement in Polimeni–Terracini.
- 15:51. Separated the classification by bounded pairs from realization.
  A direct terminal integral of an order t^(-2) driving term can give an
  order t^(-1) error in angular speed, insufficient to prescribe a final phase.
  Computed the periodic tidal response before inverting the remaining linear
  equations. Checked the versions of the seven papers cited in the README.
- 15:51:50–15:54:05. Wrote the argument for (4) using induction and
  projected relative motion, then the construction (1)–(3). Checked
  the sign of the logarithmic term against the center acceleration, the
  gap matrix against an increasing step, and the characteristic roots
  for the transverse modes. Used a first-order chart with inertial
  velocities to keep the error estimates independent of input derivatives.
  The three output norm factors are T^(δ−1/3), T^(−1/6), T^(−1/6).
- 15:55:55–15:56:50. Tested raw pair forces and center averages, the
  ordering and gap calculation, the inverse rotating chart, the unreduced
  Jacobian, and periodic response to zero, isotropic and anisotropic tides.
  The coordinate tests used Cartesian directional differences, including
  a displaced block in the field of an external particle.
- 15:57:25. The first full run of python -B check.py failed in the
  manufactured center inverse at H = −1/4. Isolating the three cases
  showed that the repeated-root result was twice the manufactured
  solution. The test had used the same Jordan mode in both integrals.
- 15:57:44–15:57:47. Restricted the repeated eigenvalue +1/2 to the
  backward integral as required by (15), added duplicate counting as
  a negative test and reran the suite successfully.
- 15:57–16:00. Repeated literature searches for parabolic-bounded and
  two-binary escape. Opened the versioned records linked in the README
  and checked the theorem statements against the comparisons. Added a
  four-unit-mass example distinguishing individual and center speeds.
  Replaced trial velocity amplitudes in the test with the radii obtained
  from the stated masses and signed frequencies.
- 15:59:21. Ran python -B check.py again. The largest scaled center and
  internal-force remainders in the mixed example were 9.4607 and 0.38338.
  These are finite sample maxima. The proof supplies asymptotic orders
  independently. Full local output is in check_output.txt.
- 16:00:53–16:00:56. Rechecked title, body and comments in the GitHub
  issues index for both label spellings and "classification of final
  motions". Each returned zero results. The live problem page was
  unchanged and showed no linked issue or accepted result.
- 16:01:12. Replayed the local checker in a separate Python process with
  -B. Output matched after newline normalization. Checked equation labels
  1 through 17, relative links, file inventory and text hygiene.
