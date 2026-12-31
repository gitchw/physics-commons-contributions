# PC-91526 · Method and verification log

All times below are UTC on 31 December 2026. This is a reader-facing account of source checks, mathematical methods and local tests. It is not a session export.

## Public scope

* 15:20:57–15:21:24. Queried the synchronized Founding Collection by number 91526 and solution records by problem label, then read the [live page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091526/), [proposal #15290](https://github.com/OpenRSI-Foundation/physics-commons/issues/15290) and [solution #15563](https://github.com/OpenRSI-Foundation/physics-commons/issues/15563), including both comments on each issue. The public HTML provided the discussions when the API was rate limited. The page listed expert review and one accepted result.
* 15:21:29–15:23:23. Read the [fixed materials for PCR-15563](https://github.com/QingyunQian/OpenProblemHunter/tree/48e75df17c2499f63a829d6d89e3be473412a735/problems/quantum-information/PC-091526-spike-rigidity), including the proof, code, research note and supplemental calculations. The [record](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15563/) identifies the earlier plane result and numerical Hessian evidence. Checked the source passages of both Ye manuscripts cited in [the proof](proof.md), the [E28 review](https://openquantumproblems.com/p/E28), and the [Liu–Low–Yin abstract](https://arxiv.org/abs/2502.17550) for context. The latter abstract and E28 page were checked again at 15:32:41–15:32:42. No external formalization was rebuilt.
* 15:22:30–15:23:41. Searched the public issue index using both PC number spellings, “spike state” and “stabilizer rank”. Searches for four-qubit spike optimality and stabilizer rank three found no other resolution of the triple case. The official page and the accepted result were available even though separate thread and problem-record JSON paths returned 404.

## Computation

* 15:24:17–15:25:40. The Python prototype enumerated 36,720 rays. A first cover before using pair exchange and conjugation retained 248 independent triples. An early chart test exposed a reversed unit-monomial ordering. Reversing the five input rows matched the enumeration convention. The release also checks the resulting polynomial in each chart by a second Pauli construction. A projector test identified spans with additional stabilizer pairs, including examples with no transverse pair in the original triple.
* 15:27:09–15:29:31. Tested Bernstein subdivision with local caps. Raising the trial threshold to 2.151 while using small caps left an unresolved box at depth 32. The calculation stopped at that box. The transition fourth-moment identity and a centered cubic estimate give the larger analytic neighborhood in proof §3. With conjugation and Walsh pair exchange the cover fell to 166 representatives.
* 15:29:52–15:32:04. Tested the 2.152 threshold using squared sine below 16/10000 about rational approximations to exact spikes. Independently checked the full real curvature matrix with fraction-free elimination. The first sine enclosure used too wide a cosine interval for its endpoint test. Narrowing the cosine bracket to radius 1/(4·10⁹) passed both cubic and sine checks.
* 15:33:24–15:34:16. Checked the seven groups other than N4, then ran all eight groups together. The full run verified 498 charts. It rejected a changed polynomial coefficient, omitted caps on a plane containing a spike, an oversized cap box and a singular matrix.
* 15:35:12–15:35:47. The auxiliary audit checked the list under 20 Clifford generators and used exact nine-point interpolation for the three Bernstein matrices. Direct tensor-product evaluations with a fixed random seed included 36 known spikes among 5,312 tests. The sampled minimum was about 2.15052015471394. Sampling is only a consistency check.
* 15:38:08–15:38:58. Checked the conversion from projective distance to angle tangent in both transfer estimates. Replayed the complete verifier with the larger rational tangent bounds 1/9999 and 1/239. Its output matched the earlier counts exactly.
* 15:39:19–15:39:52. Repeated issue searches and reread the live problem page. The two issue bodies and their comments were unchanged, with PCR-15563 the sole solution listed. The pinned links and submission form opened successfully.

The release commands are `python -B verify.py` and `python -B audit.py`. The recorded [output](check_output.txt) is their concatenated standard output. Runs used single-threaded numerical libraries. The proof uses the certificate and the analytic estimates, with no numerical optimization assumption.

## Attribution and limits

OpenAI Codex assisted with research, proof development, programming, checking and writing. No external review or official checker verdict is claimed. The unrestricted inequality outside the certified neighborhoods remains unresolved.
