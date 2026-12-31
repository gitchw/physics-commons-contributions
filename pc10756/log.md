# Method log for PC-10756

All times are UTC on 2026-12-31. This log records public sources, mathematical methods and test results.

## Problem and literature

- 14:43–14:45. Read the project instructions and the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010756/). Selected number 10756 in the official collection and filtered the solution records by problem label. Checked the live issue template and searched the public issue tracker for both label spellings and the topic. No corresponding proposal, accepted solution or issue thread was found. This is an expert-review problem.
- 14:45–14:50. Read the two quadratic papers and the projective Baum–Bott paper linked in the [README](README.md). Checked the weak total rigidity statement against the [Math-Net abstract](https://www.mathnet.ru/eng/mmj420). The publisher routes for that full text and the 2008 problem list returned access errors. The 2008 attribution rests on the problem page, with [Crossref metadata](https://api.crossref.org/works/10.1088/0951-7715/21/7/t01) checked. Neither unavailable text is used as a proof step.
- 14:49. Checked the adjacent [PC-10758 submission and comments](https://github.com/OpenRSI-Foundation/physics-commons/issues/8949), including the fixed [polynomial](https://github.com/bochencs/pc10758-complex-foliation-leaf-density-dichotomy/blob/54e9cad3022d5ce8aa1b0082aee3f9cfc6282b9f/POLYNOMIAL-10758.md) and [entire](https://github.com/bochencs/pc10758-complex-foliation-leaf-density-dichotomy/blob/54e9cad3022d5ce8aa1b0082aee3f9cfc6282b9f/PROOF-10758.md) documents. The question there concerns leaf density. No result from it is used.
- 14:57 and 15:07–15:09. Repeated issue searches, read the live page again and checked literature search results and citation lists for the 2011 papers, Ramírez and Lins Neto–Pereira. Early API rate limits and failed catalog connections were retried. Read the statement of Teymuri Garakani–Mafra–Scárdua, Theorem A, to distinguish deformation rigidity. No earlier result giving this finite conclusion in degrees 3–12 was located. Bibliographic coverage may be incomplete.

## Mathematical checks

- 14:46–14:48. Tested the image of the affine index differential along directions preserving the marked third jet. Rank of the marked map alone does not resolve infinitely many changes of marking. The extra calculation differentiates a projective normal along directions fixing the ordinary indices.
- 14:48. Used products of lines for split affine zeros in the finite field. Initial seed 1 gave the expected ranks for degrees 3 and 4 but a collision in degree 5, so it could not supply that witness. Kept the collision as a negative control. Seed 47 gave the ranks 2 through 16 in steps of 2 in degrees 3 through 10 using dual numbers over the field of 10007 elements.
- 14:50–14:54. Checked degree bounds after clearing the three transport equations, the seven orbit directions, the auxiliary constant and the left null line. Replaced dual numbers by differences modulo 10007² and lifted each included zero by Newton's formula. The ranks agreed through degree 10. Degrees 11 and 12 then gave 18 and 20. Higher input degrees were screened for elementary admissibility only. No conclusion for them follows.
- 14:55–14:56. Wrote the one-sided topological and incidence arguments. Checked that a comparison field of lower projective degree is excluded by the singularity count and that both separatrix multipliers are used to remove integral shifts of the eigenvalue ratio.
- 15:06–15:08. Checked rows independently by dividing power series and by differencing actual moving index values. Holding the affine points fixed instead disagreed in every degree. The projected kernel agreed with a directly constructed affine and scale tangent space. Reversing the point order on additional test witnesses gave the same ranks for degrees 3–6 (seed 2 for 3–5 and seed 3 for 6). Only the fixed seed-47 certificates are needed for the proof.
- 15:09:54–15:10:19. Ran the command below on the packaged verifier with Python 3.13.9, without additional packages. Exit status 0. The complete stdout, normalized to LF, is in [check_output.txt](check_output.txt).

    python -B -S check.py

The calculation verifies nonvanishing minors via exact modular arithmetic. The proof of their relevance, the analytic transport and the measure and fiber arguments are for expert assessment. The method and code were developed with OpenAI Codex. No independent external review is claimed.
