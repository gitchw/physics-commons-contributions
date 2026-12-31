# PC-91602 | Methods and checks

## 2026-12-31 11:36:47 UTC

The local clock was read in UTC. At 11:35:16 UTC the project instructions were checked. At 11:35:45 and 11:36:20, PowerShell and Python 3.13.9 (-B -I, standard library) filtered the Commons snapshot 1742b8c182375362b1a45852ab004a17b734c633 by problem number, solutions by problem label and related terms, and the separate benchmark by number. A console encoding failure on unrelated text was fixed with UTF-8 output. The Founding entry specifies expert review. No matching accepted submission was found among 10,194 solution entries. The live official page was read with curl after web.run could not display that page. It matched the four-site initial condition, orientation, fresh updates, and two-sided eligible-site maximum. The current GitHub solution form was read from main.

## 2026-12-31 11:37:53 UTC

During 11:36–11:37 UTC, web.run displayed the proposal and both comments (intake, then acceptance), and the public preprint arXiv:2612.41110v1. Section I describes the asynchronous rule. Equation (7) is a numerical estimate, section IV argues from fluctuation epochs, and Appendix A / Figure 7 concern the original four-site maximum. The public records index contained no PC-91602 entry. After an HTTP 403 for anonymous API access, a read-only gh api issue search for both PC labels, the model name or the arXiv number returned only #15756. Web searches with the model name, authors, growth and extinction terms found no corresponding rigorous tail theorem. This search is time limited.

## 2026-12-31 11:39:07 UTC

The two public comments were rechecked via gh api at 11:37:49 UTC. A bare-number search also found an unrelated issue, #2212. A second model-name search found only the proposal. The arXiv literature search via web.run returned related Toom models and the source preprint, with no match for a proven tail at this field. The next calculation used a linear majorant of the single-site update, rotated through the three allowed orientations. The projection-to-count step must include the outer neighbours.

## 2026-12-31 11:39:53 UTC

A first screen at 11:39:06 UTC used all 64 masks. With q = 1-p and projection increments (-1,-2,-1,1,2,1), a majorant with weights (q,0,q,p,p,p) passed at p = 16/17, with tilted multiplier 2qz + p(2/z + 1/z^2) equal to 1 at z = 4. This yields a candidate upper bound without a connectedness hypothesis. For the reverse direction, prescribing every move of a length-n strip would lose a factorial. Instead, one can let the sides move and control exterior births near a moving tip by a separate weighted sum, while only six strip clocks are prescribed at a time.

## 2026-12-31 11:41:16 UTC

At 11:39:53 UTC the single-arm estimate bounded the expected added weight over time 1/256 by (17/2)(7/256)/(1-7/256) = 119/498. Here the sum of neighbour weight ratios for the horizontal tilt is 7. At 11:40:46–11:41:05 UTC a local linear-program search (NumPy 2.3.5 and SciPy 1.16.3, linprog with HiGHS, one thread) tested adding edge and triangle terms to the tilted mass and cancelling weighted translates of monomials. An initial objective dimension mismatch was corrected. At tilt 2.5, floating point bisection suggested feasibility near p = 0.887 for edge terms. These are exploratory values only. The eventual certificate must hold at both ends of a fixed parameter interval in exact arithmetic.

## 2026-12-31 11:45:30 UTC

From 11:41:58 to 11:43:35 UTC, finite searches compared patches. Adding the lateral sites (2,-1), (-2,1) permits a four-site interaction and gives 512 binary patterns. Requiring all one-site increments to be positive cost substantial slack. Only the two-positive-neighbour case depends on p. Enforcing positivity there and bounding the potential by distributing each monomial among its sites gave feasible tests at 5/6 and 83/100. Tests with separate endpoint cancellation terms at 0.82 and 0.825 did not certify a bound. Failure of a search does not exclude a law.

At 11:44:41–11:45:13 UTC the final search fixed base 2 and p = 83/100. For each nonempty subset of at most four patch sites, group by translation. Use one potential variable per shape all of whose site-centred translates fit in the patch, normalizing the singleton to one. Use a difference with the last translate in each group for the zero-sum correction. Maximize extra drift slack per occupied patch site after requiring drift at most -0.001 times the centre bit, distributed potential at least 0.1 times the centre bit, and increment at least 0.005 at two positive neighbours. The exploratory LP slack was about 0.0001652. Coefficients were multiplied by 100000 and rounded. Only the rounded table and independent exact inequalities are used in the proof.

## 2026-12-31 11:46:56 UTC

At 11:46:47 UTC the first rational pass checked every pattern successfully. A negative test expected a sign mutation to violate the mass bound first. The increment condition actually caught it earlier, so the expected reason was corrected without changing the certificate or acceptance inequalities.

## 2026-12-31 11:47:53 UTC

At 11:46:56 UTC the one-arm check passed with five negative controls. A two-arm extension lets the same construction test the limitation of using area to estimate the interface. The horizontal arm is grown before the vertical arm at the first stage, since the wrong order could create a forbidden triple. For the exterior, replace the single coordinate by max(x,y) and use a shorter interval of length 1/1024. The next test covers this change. The area comparison is auxiliary only.

## 2026-12-31 11:48:59 UTC

The final two-arm checks first passed at 11:48:13 UTC. They include the order-sensitive first step, support and dependency ranks through length 32, and an exterior expectation bound of 9/46. At 11:48:41 UTC a separate Python implementation evaluated the full potential on sets with and without the origin for every patch. It grouped the correction coefficients using the opposite lexicographic anchor. The same four rational extrema were obtained. A further direct generator check used the diamond, an empty set, a separated pair, a five-by-five square with its centre removed, that square with an isolated site added, and 18 subsets of the square at 83/100, 9/10 and 1. The subsets used random.Random(91602), consuming randrange(5) in lexicographic order and keeping values below 1 + (j mod 4) for j = 0 through 17. All 23 examples passed. This finite-set cross-check is supplementary. The all-size proof uses translation identities and the exhaustive patch inequalities.

## 2026-12-31 11:51:23 UTC

Review of the two-arm comparison found a possible premature extension if future arm sites were exempted from the exterior process. The proof uses exactly the current target S_m as sources and includes every site outside S_m in the growing auxiliary process, including future arm sites. The same weight bound applies. The public issue search at 11:48:59 UTC still returned only the proposal. The latest commit affecting the solution form was a29a32a4ad73681717d79cee29e79df5c29ccbc0.

## 2026-12-31 11:52:31 UTC

The live problem page and the GitHub search of titles, bodies and comments at 11:51:56–11:52:02 UTC again showed only the proposal with two comments. The official solution template was read again. Sources and links appear in README.md. The [solution form](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/main/.github/ISSUE_TEMPLATE/submit-solution.yml) and [public records index](https://openrsi.foundation/openrsi-physics/data/records/index.json) are available online.

## 2026-12-31 12:03:26 UTC

The package was checked with python -B -I verify.py at 11:52:56 UTC and again at the time above. The full text output agreed, including five rejection tests. The final arm check also verifies that the next possible extension lies outside the current sources. The public GitHub queries were repeated for both PC labels, the title keywords and the preprint identifier. Only the proposal was returned. The current form agreed with the earlier copy.

The proof and checks were prepared with OpenAI Codex. The tools included functions.exec, exec_command, clock.curr_time, PowerShell 7.7.0, curl 8.16.0, GitHub CLI 2.96.0, web.run, Python 3.13.9 and Git 2.56.1. Only the exploratory optimization used NumPy 2.3.5 and SciPy 1.16.3. The released arithmetic check needs no numerical libraries. The official assessment is expert review.
