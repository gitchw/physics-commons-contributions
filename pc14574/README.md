# PC-14574 · Where the five-boson planar contact gap is attained

With each contact normalized to the orthogonal midpoint projection, the minimum positive energy for **five bosons** first occurs at total angular momentum **15** and satisfies

    0.62940602 < Δ_5(15) = Δ_5(L) < 0.62940603     for every L ≥ 15.

The minimizing eigenvalue is simple in each such sector. Every copy above 15 is a center-of-mass descendant. This includes L = 20, where the Laughlin zero mode first appears, and every higher sector. A common positive change of normalization rescales all the bounds.

The [proof](proof.md) separates three results.

1. **Five particles.** Of all relative degrees only 15 has a positive level at or below 0.64. A finite integer certificate covers degrees 0–54. The largest matrix has dimension 271. An analytic estimate gives 0.650178 as a lower bound for every relative degree from 55 on.
2. **High relative degree.** For fixed N ≥ 3 the first positive relative energy tends to the global (N−1)-body gap. For five particles the limit is in (0.66357, 0.66358). Section 6.4 gives two exponential error estimates.
3. **Location test.** If the proposed sector gap is strictly below the preceding particle number's global gap, Section 6.3 reduces the conjecture at that N to a finite comparison. A strict inequality in the other direction rules out the proposed location. Equality can leave the test inconclusive. The general cutoff can be extremely large.

This is a partial result. It leaves the all-N location open and makes no claim of a new gap bound uniform in N.

## Relation to earlier results

Kuang's #9138 proves the four-particle location, and analyzes its two-coordinate coincidence plane. Here the three spectator directions have intersecting low-occupation spaces of growing dimension. On the intersection associated with a pair of spectators we use the four-body result through internal degree 16. We bound the rest by weighted symmetric-tensor overlaps. A separate ordered decomposition gives the general limit. The full four-body result identifies the five-body limit and supplies the degree-eight state used for its upper error estimate. We derive the spectator identities used in these arguments and credit Seidel and Tang below.

## Reproduction

From this directory run

    python -B -I -X utf8 check.py

The script uses only the Python standard library and no worker processes. Compare its stdout with [check_output.txt](check_output.txt) after normalizing line endings. It checks integer spectral enclosures, constants for the five-body tail, all finite relative traces against total-sector differences and selected original midpoint matrices. Negative controls test a stronger threshold and a count that includes zero modes. The project specifies expert review. This script is an author check and does not mechanically verify the analytic proof. See the [research log](log.md).

## Sources and scope of use

- [Physics Commons PC-14574](https://openrsi.foundation/openrsi-physics/commons/p/PC-014574/), [issue #9138](https://github.com/OpenRSI-Foundation/physics-commons/issues/9138) and [PCR-9138](https://openrsi.foundation/openrsi-physics/commons/r/PCR-9138/).
- Feng-Yuan Kuang, [four-body manuscript, code, output and log](https://github.com/fykuang02/open-problem/tree/15ac31cabeabe1738db94836fb65fe7e0c8ed72c/problems/PC-14574), commit 15ac31cabeabe1738db94836fb65fe7e0c8ed72c.
- Rougerie, Serfaty and Yngvason, [arXiv:1212.1085, Section II B](https://arxiv.org/pdf/1212.1085#page=3), and Rougerie and Yngvason, [arXiv:2209.14215, equation (36)](https://arxiv.org/pdf/2209.14215#page=8), for the conjectured location. Rougerie, [arXiv:1906.11656, Appendix A](https://arxiv.org/pdf/1906.11656#page=14), for the related truncated gap question.
- Seidel and Tang, [arXiv:2612.41373, Section I, equations (10)–(23)](https://arxiv.org/pdf/2612.41373), for the spectator identities. Their [v0.7-draft overview](https://github.com/aseidelusa/laughlin-spectator-formalism/blob/v0.7-draft/README.md) reports uniform bounds. We use no numerical bound from that project.
- For numerical context only, the studies cited near equation (36) by [Viefers, Hansson and Reimann](https://arxiv.org/pdf/cond-mat/0003081) and [Regnault, Chang, Jolicoeur and Jain](https://arxiv.org/pdf/cond-mat/0605343).

Prepared with OpenAI GPT-6 via Codex. The research log summarizes public references and reproducible methods. No session trajectory is included.
