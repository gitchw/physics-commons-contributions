# PC-91397 · Quantum violations beyond Yu's two-message criterion

**Partial result.** Each answer names a remote setting. A party pays its own positive setting weight when it names the actual remote setting. The block loss is the larger payment. Every menu has at least two distinct choices and the weights on the two sides have the same sum S.

Join two settings when they can name each other and have equal weight. We characterize the facets in this family and prove strict finite-dimensional violations whenever all vertices on one side have at least two such neighbours. The construction uses a matching and a quantum process that distinguishes any nominated pair of labels in either direction with success strictly above 3/4. A more general sufficient condition is given in [Section 4](proof.md#4-turning-a-matching-into-a-violation).

For every m ≥ 3 the paper gives a facet with h = 3m(m−1)/2 binary settings and m settings of 3(m−1) outcomes per party. Exactly m classical messages are needed to **saturate** the bound in either fixed order, even with finite-dimensional shared entanglement. A process nevertheless beats the bound m+h by (h−m)/(2m). This includes a connected graph variant.

| Example | Causal minimum | Process loss | Strict gap |
| --- | ---: | ---: | ---: |
| Three points and nine tests per party | 12 | 11 | 1 |
| Same example with an extra edge joining the components | 12 | 11 | 1 |
| Unequal weights and asymmetric choices | 8 | 15/2 | 1/2 |

[Huai-Ming Yu's #13894](https://github.com/OpenRSI-Foundation/physics-commons/issues/13894) supplies the facet test and the perfect matching case. Yu's two-message criterion cannot cover the displayed infinite family with m ≥ 3. Our communication bound applies only to exact one-way saturation. The general finite-outcome question remains open.

## How to check

Read [the proof](proof.md), then run the following in this directory with Python 3.10 or later. Only the standard library is used.

```sh
python -B -I verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The script checks deterministic saturating ranks, the quantum matrices and actual Born tables, finite menu counts, and invalid controls. The [method log](log.md) records the checks. Physics Commons specifies expert review. This local verifier only covers the finite examples.

## Sources

* [Physics Commons PC-91397](https://openrsi.foundation/openrsi-physics/commons/p/PC-091397/) and [proposal #13863](https://github.com/OpenRSI-Foundation/physics-commons/issues/13863) give the definitions.
* H.-M. Yu, [PCR-13894](https://openrsi.foundation/openrsi-physics/commons/r/PCR-13894/), [fixed proof and supporting files](https://github.com/hmyuuu/OP/tree/63abf921fa599d45a8c69017823810c09f0e8b6f/problems/op-0091-tight-bipartite-causal-inequalities), Sections 2, 3, 4.3 and 7.
* O. Oreshkov, F. Costa and Č. Brukner, [Quantum correlations with no causal order](https://arxiv.org/pdf/1105.4464), Eq. (7), for the anticommuting process terms.
* Z. Liu and G. Chiribella, [Tsirelson bounds for quantum correlations with indefinite causal order](https://arxiv.org/pdf/2403.02749), for context on biased causal games. No upper bound from that work is assumed.
