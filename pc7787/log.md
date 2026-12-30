# Work log for PC-7787

All dates below are 2026-12-30 in UTC. Times mark checks or saved
milestones. The mathematical notes and the offline program contain
the derivations and tests.

- **01:18**. Located the founding entry and its three references.
  The question concerns coarse-graining, for which stability of
  unrenormalized sound waves would be insufficient.
- **02:15–02:16**. Checked the numbered entry and the solutions
  dictionaries. Searching only top-level JSON keys would miss
  submissions. Queried GitHub issues across states including
  comments, using PC-7787, the padded identifier and author or model
  terms.
- **02:19**. Compared the original JL equations and supplement with
  the number-conserving equations of Chen et al. and the 2026 survey.
  Used the versioned arXiv PDFs for all equation references. The
  publisher supplement could not be retrieved independently.
- **02:21–02:24**. Checked how the two real brackets of SM (58)
  contract. Reversing the order of the correlation and response
  projectors interchanges which coupling contributes. The tensor
  calculation in the program tests this sign. Checked the comment
  and reply about rotational symmetry without assuming angular
  conservation. Matched the live problem page and the three Git
  blobs for the 02:04 data revision linked in the README.
- **02:26**. Ran `python -B check.py` in the calculation directory.
  An initial hand calculation of the last two coupled rates failed
  the characteristic-polynomial comparison. Differentiating in
  independent coordinates and using the corrected block in the note
  gave rates 7/8 and 2/3. Both real-frequency integrations agreed
  with the contour reductions. The finite integral divided by its
  leading term was 0.947876, 0.996142 and 0.999742 at H = 8, 32 and
  128 respectively.
- **02:28**. Completed the shell argument and the independent
  second-harmonic test. The latter would fail if the density
  curvature depended on the fluctuating transverse field in the
  test chart. Included a negative control for this assumption.
- **02:44**. Completed the split integral estimates, the reduced
  stability calculation and the direct rank-one projection.
  Taking the large-parameter limit at fixed internal momentum
  misses the contribution from the moving scale.
- **02:46**. Repeated the program with exact first variations of
  periodic Fourier–Galerkin equations. The tests use three forward
  time steps of size 1/16 and fixed conjugate-symmetric increments
  shared between the histories. They include transverse advection,
  damping, linear pressure feedback, nonlinear pressure and a
  current with both squared density and squared momentum. They
  check the zero mode and all retained axial harmonics in 15 and
  45 modes. Introducing an axial contribution to the transverse
  pressure gradient breaks the harmonic identity as expected.
  These are algebraic tests for specified forcing, without sampling
  estimates. Rechecked the contributions and issue searches. No
  submission for this identifier appeared in those checks.

## Reproduction of the source checks

Use the linked data revision in the README and select the record
with integer `no == 7787`. Filter the values of `solutions` by
`problem == "PC-7787"` (also check the zero-padded identifier).
The result at this revision was 0 out of 8,434 entries.
For the mutable issue index an example read-only command is

```sh
gh api --method GET search/issues -f 'q=repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments "PC-7787"'
```

Search results can change. The proof relies on the versioned papers
and the equations reproduced in the notes. The complete offline
check command for the distributed layout is
`python -B submission/check.py`.
