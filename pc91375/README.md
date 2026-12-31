# PC-91375 · Raising Yu's lower bound from 76 to 77

**Partial result.** Counting the identity, at least **77** fixed Pauli averages are needed to distinguish every normalized four-qubit pure state up to global phase. Huai-Ming Yu proved $76\le m(4)\le88$ in [#13710](https://github.com/OpenRSI-Foundation/physics-commons/issues/13710). The new result rules out 76 total measurements, leaving **77 through 88**. Whether 87 suffice remains open.

## What is proved

Every set of 75 nonidentity labels misses a hyperplane complement in some maximal commuting group. Two orthogonal joint eigenstates then have identical averages on the entire measured set, even with the identity added. The same follows for smaller sets by enlargement. There is no generic-state restriction. The statement concerns exact, fixed Pauli averages and uniqueness among pure states.

The [proof](proof.md) uses Yu's necessary spanning condition and point quotient. When the point is omitted, Yu's Lemma 5 requires at least 37 commuting measured labels for **any** set spanning all groups. We use this under exactly that hypothesis. For a selected point, a new three-qubit census refines Yu's Lemma 4. Counting neighboring groups around four measured basis points then forces a particular 25-point configuration. A character sum proves that it cannot extend. The upper bound is entirely Yu's.

## Reproduce

Run from this directory with Python 3.10 or later, standard library only, assertions enabled.

```sh
python -I -B check.py
```

Compare standard output with [check_output.txt](check_output.txt). The [program](check.py) proves the finite input in §3 by exhausting masks up to symmetry. It also tests the seven rows, the exceptional extension by a second method, incidence identities on a sample, phase invariance, an ordinary pair of nonorthogonal states, and a rank-two ambiguity. The tensor tests use unnormalized vectors with equal norms in each comparison. They include small Gaussian integers exactly representable in the arithmetic used. The exclusion itself uses integer decisions.

Physics Commons specifies expert review. This is a local verifier. The analytic steps and Yu's Lemma 5 are separate from this program. For Yu's original checks, place his pinned verifier and certificate together as `verify_all.py` and `certificate.json` and run `python -I -B verify_all.py` there. The [method log](log.md) lists the portions actually replayed here.

## Sources

- [Physics Commons, PC-91375](https://openrsi.foundation/openrsi-physics/commons/p/PC-091375/) for the question, counting convention and accepted result.
- Huai-Ming Yu, [proposal #13510](https://github.com/OpenRSI-Foundation/physics-commons/issues/13510), [fixed sources, §§1–2](https://github.com/hmyuuu/OP/blob/e3c79cdba44c3735e6a37274daded9e65d5fefb2/proposals/op-0084-four-qubit-pauli-pure-state-tomography/sources.md) for the rank-two and spanning conditions.
- Huai-Ming Yu, [#13710](https://github.com/OpenRSI-Foundation/physics-commons/issues/13710), [PCR-13710](https://openrsi.foundation/openrsi-physics/commons/r/PCR-13710/), [fixed proof](https://github.com/hmyuuu/OP/blob/dab4bc1ee33d34ffa984d5e5d7ebe18cc5ec0852/problems/op-0084-four-qubit-pauli-pure-state-tomography/proof.md), [verifier](https://github.com/hmyuuu/OP/blob/dab4bc1ee33d34ffa984d5e5d7ebe18cc5ec0852/problems/op-0084-four-qubit-pauli-pure-state-tomography/verify_all.py) and [certificate](https://raw.githubusercontent.com/hmyuuu/OP/dab4bc1ee33d34ffa984d5e5d7ebe18cc5ec0852/problems/op-0084-four-qubit-pauli-pure-state-tomography/certificate.json) for the previous 76–88 interval, quotient reduction, Lemmas 4–5 and upper certificate.
- Qingyun Qian, [review #16466](https://github.com/OpenRSI-Foundation/physics-commons/issues/16466), checked for scope and overlap after the proof was drafted. It discusses the identity convention and the existing 76–88 range.

Prepared with OpenAI Codex. The local checks are reproducible. The result has not been independently peer reviewed.
