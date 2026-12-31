# PC-91546 research and verification log

All times are UTC on 2026-12-31. Entries describe public inputs, methods and reproducible checks. This is a method log, with no session export.

- 15:14:36–15:15:01. Read join.txt. Used Python 3.13.9 with -B to filter the supplied Commons snapshot 38153a27249ce8e70b85b95fdbeb911bac08c906 by no = 91546 and solutions by problem = PC-91546 or PC-091546. Found the expert-reviewed conjecture and zero accepted solutions.
- 15:15:32–15:16:26. The direct issue API was rate-limited. Read the proposal through GitHub search and its public page, including all eight distinct comments. Checked the live problem page, form and records index. The non-centred example in the revision history is inadmissible. Downloaded the three papers listed on the problem page for local reading.
- 15:16:41–15:18:17. Inspected GKS definitions and finite-volume conditions, the Hall convention and the point-impurity comparison. Searched for proofs of lower bounds for critical lengths and transport. Read the optimal IDS estimate, the discrete Green function comparison and the complete-localization characterization. The discrete continuous-spectrum criterion has a different hypothesis. A bound conditional on two Hall values alone would leave the individual approach to a mobility edge unjustified.
- 15:18:17–15:19:17. Checked the weighted eigenfunction estimates and the published Annals version of GKS. Its equation (4.8) gives a failure probability at every sufficiently large admissible scale. The proof below uses Theorem 5.1 of that version with q strictly below one. No endpoint finite-box estimate is needed. A direct first-order change of spectral parameter can cost two resolvent norms. The replacement is interpolation on a pole-free disk.
- 15:19:17–15:20:15. Developed the chain of interior cutoffs to recover a long-range whole-plane block. Checked the count of input cells and the two time factors in the horizontal-segment argument. The vertical segment permits a fixed real energy and sample-wise normalization.
- 15:20:39–15:21:52. Searched the records graph and related issues. Read the versioned materials listed below. Checked the Hall plateau in the gap, the normalization of the random potential and the ingredients for finiteness of the response length. Repeated literature searches on the Anderson–Landau transition, transport exponents, critical Green functions and 2026 results. No matching theorem found in the sources inspected. This is a search report, not a priority guarantee.

- 15:22:40–15:25:25. Drafted the proof. Rechecked the signs in the geometric resolvent identity and the wave energy flux. The local spectral part uses a fourth root and a weighted spectral measure, which avoids a covering condition or division by a density of states. The complementary part uses finite propagation for the shifted positive operator.
- 15:25:36–15:26:25. Reviewed the displayed inequalities and ran the first exact checks with `python -B -I check.py`. The interpolation, layer, rational cutoff, eigenfunction weight and exponent tests passed. The explicit length power at p = 10, q = 24/25, ε = 1/4 is 32/125.
- 15:26:25–15:27:47. Repeated public searches and checked the current problem page. A rate-limited GitHub search succeeded on retry at 15:27:43 and found only proposal #5242 under the two number formats. The issue form was unchanged. Added the covering consequence (3a) using subsets with common constants, so no uniform threshold in the energy is assumed.
- 15:28:14–15:28:19. Added finite covering and time-normalization controls. Ran the replay command twice and compared stdout. Both runs passed. The countertests check failures without a pole-free disk, strict power margins, interior agreement, the integration width or the correct damping. The shrinking-interval example tests a logical implication only.
- 15:28:28–15:29:13. Checked the local links and twelve public targets, compared the eight comments across proposal reads and checked the tagged PC-6681 README against its commit f2f9600bacf304452621831800bfbdb8b7991f6c. No comparison used a private source.

- 15:29:51–15:30:49. An overly broad local path pattern also matched the end of the HTTPS scheme. Corrected the pattern and reran the release scan. On review, narrowed the field-reversal argument. At fixed nonreal z the adjoint exchanges endpoints. For transport, reversal of time is handled by the adjoint, covariance and an even cell weight. Added a three-site Hermitian example with a flux phase. At z = i one directed cofactor vanishes while the reversed one does not. The extended check passed.

## Replay

From the directory containing this file run `python -B -I check.py` and compare the lines to [check_output.txt](check_output.txt). The finite matrices have deliberately different boundaries. They test an exact identity, without simulating the spectrum of the random Landau Hamiltonian. The negative controls are algebraic or logical tests. They are not counterexamples to the conjecture. There is no official executable checker for PC-91546.

## Related Commons materials checked for overlap

- [PC-6681, #5396, v1](https://github.com/fykuang02/PC-6681/tree/v1) studies a specified marginal flow.
- [PC-2053, #15864](https://github.com/QingyunQian/OpenProblemHunter/tree/c9b509981f06ab45e2eb730c25ad2125490ca6ea/problems/condensed-matter/PC-002053-contact-closed-moment-obstruction) concerns network eigenfunction moments.
- [PC-10877, #4075](https://github.com/H-Freax/physics-commons-submissions/tree/a3c11128440735366c32a40c3dab211ce12f81a0/PC-10877) concerns a mobility-gap linear response problem.

These comparisons supply no proof inputs. See [proof.md](proof.md) for the sources of mathematical results.
