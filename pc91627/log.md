# Method log for PC-91627

All times below are UTC on 2026-12-31. This is a reader's record of sources, methods and checks. OpenAI Codex assisted with the research, writing and verification. The work used PowerShell, curl.exe, web.run, Python 3.13.9 with bytecode disabled and Git. No outside code or data is needed for the certificates.

## Public sources

- 12:11:52–12:12:08. Read the project instructions and filtered the supplied Physics Commons data at revision 45c30d8a337466a2f23994fb78c3929219b220d4. The founding record with number 91627 specified expert review. No solution matched this problem in the accepted solutions dictionary. There was no separate benchmark entry.
- 12:12:08–12:12:58. Read the [official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091627/), [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868), both intake comments and [submission form](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/main/.github/ISSUE_TEMPLATE/submit-solution.yml). Direct issue API reads hit a public rate limit. The public HTML and issue search supplied the description and the two comments. The search including number variants and “diamond network” returned six issues, only the proposal relevant.
- 12:12:58–12:14:09. Checked [Alves et al.](https://arxiv.org/html/2606.11503v1), Theorem 4.1 and Section 12, Problem 7. Read the abstract and relevant exit-time discussion in [Hammond, Mossel and Pete](https://arxiv.org/pdf/1111.6618). Searched for hierarchical dynamical percolation, persistence, diamond crossing tails and noise sensitivity. The time-pair limit allows repairs between observations.
- 12:28:02 and 12:35:01–12:35:07. Repeated the public searches for both PC labels, then also “critical diamond”. Only the proposal matched the problem. The other result in the broader rerun concerned a flux-threaded chain. Both proposal comments, the problem page and the form were unchanged. Further literature searches using the arXiv identifier and diamond persistence located no earlier resolution in the sources inspected. These searches cannot establish universal priority.

## Derivation and checks

- 12:14:34. A preliminary grid with equal inputs within each branch, step 0.01, gave a largest sampled ratio about 0.59034 for the squared output deviation divided by the sum of squared input deviations. Such a grid cannot control arbitrary inputs or dependent observation times. Section 3 of the [proof](proof.md) instead establishes an analytic one-sided estimate with power 1.99.
- 12:23–12:26. Compared demands on whole histories at one refinement. A direct union bound over all replacement positions loses too much. Conditioning on grid success and estimating the number of positions demanded at least once by entropy gives the summable ratio $2/\zeta^2$. The finite-demand monotonicity proof uses the three symmetry classes of a conducting diamond.
- 12:26–12:29. Used the variance recursion and the power-mean comparison to control large conditional success probabilities, then tested the scalar constants. For the relative equivalent, used words in the projections and the positive generator. The only terms of the current order reduce to the pivotal sum. Moment bounds give a positive quadrature comparison independently of depth truncation.
- 12:30:43–12:31:43. Ran Python exact arithmetic checks against the 16-state chain and the 1296-state quotient of the two-level chain. Tested endpoint-only substitution, omission of the time factor and a single-bond law as negative controls. Clearing common denominators before enumeration reduced the run time and left the values unchanged.
- 12:35:24–12:36:28. Located candidate interpolation and quadrature nodes by low-order polynomial evaluations. Verified the final root intervals by exact determinant signs, and bounded the exponential data by degree-59 and degree-60 Taylor polynomials. These give the coefficient 0.54, rate 0.26121 in the lower bound, and the strict enclosure for $q(1)$.
- 12:37:46–12:37:53. Ran the final command below and compared the complete output with [check_output.txt](check_output.txt). All comparisons passed. There is no official executable verdict. The finite checks do not establish the infinite-order identities or the asymptotic argument.

~~~sh
python -B check.py
~~~

## Final review

At 12:39 UTC, the two PC labels and the phrase “diamond network conduct” returned only the proposal in a public GitHub issue search. Reviewed the staged files and checked the relative links, math delimiters and absence of private paths. The delimiter check caught three single-dollar display pairs in the certificate section. These were corrected before packaging.
