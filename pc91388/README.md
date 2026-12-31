# PC-91388 · A 493-qubit upper bound

**The upper bound drops from 719 to 493 qubits.** Two labelled graph states on 25 site vertices and 468 row vertices admit a tensor of single-qubit level-five gates. No choice of one level-four gate at each vertex can map the first state to the second. The proof covers every allowed net gate, including factors with bit flips.

[Proof and exact construction](proof.md) · [Reproduction output](check_output.txt) · [Work log](log.md)

## Relation to the accepted result

Denis Titov established the previous interval of 127 to 719 in [PCR-15478](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15478/). **The lower bound of 127 is Titov's prior result.** Combining it with this construction leaves $127\le c(4)\le493$. The exact minimum remains open.

| Quantity | Titov [T] | This pair |
|---|---:|---:|
| Masks before removing the affine frame | 720 | 494 |
| Frame points removed | 26 | 26 |
| Rows | 694 | 468 |
| Sites | 25 | 25 |
| Total qubits | 719 | 493 |
| Changed site edges | 5 | 95 |

The designs share the same nine block widths, ten active patterns, charges modulo eight, signed block convention and rule for selecting the affine frame. Both force local Pauli axes and use a polynomial obstruction modulo eight. The improvement comes from the weights and two cancellations in [Section 3.1](proof.md#31-masks-and-weights).

- In the two patterns involving three triples, five binary linear forms leave 163 masks per pattern compared with 182, saving 38 in total.
- In the three patterns involving the four-bit block, the correction terms cancel at the common zero triple. The count falls from 315 to 127, saving 188.

Together these changes save 226 qubits. The number of changed edges increases. The question minimizes the total number of qubits. All labels stay fixed within each pair. Kang [K] provided the earlier signed block method and a separate 2,212-vertex example. The 79-vertex claim in that preprint concerns the preceding separation.

## Replay

Run from this directory with Python 3.10 or later. Both commands use only the standard library, exact integers and local files.

```sh
python -B -S verify.py
python -B -S cross_check.py
```

The first script constructs the 493-qubit pair, checks all phase coefficients of degrees one through five and verifies the rank and modular obstruction. The six negative tests perturb a row weight, a site phase, the target edge set, the dual on a row, the final dual residue and the deletion rank. Terms above degree five vanish automatically modulo 32.

To recover the labels and gates in Python, use

```python
import verify
base, basis, rows = verify.frame(verify.raw())
changes, site = verify.target_and_sites(rows)
```

Site labels start at zero, with bit zero first. Label rows by 25 through 492 in increasing mask order. The dictionary maps masks to row exponents, and `site` gives the site exponents. The units are π/16. The row gates include Hadamards on both sides as in Section 3.3.

The second script expands row phases by subsets and directly tests the rank after every individual deletion. For the comparison it independently implements Titov's Section 4 parameters, reconstructs the 719-qubit pair, and checks its rank, phases, dual and mask counts. It reads no external program. To check the older 2,212-vertex benchmark as well, give the path to [K]'s pinned JSON as the only extra argument to `cross_check.py`. The optional check uses that file as data.

Physics Commons uses expert review for this problem. The local tests cover finite calculations. [The proof](proof.md) explains why they suffice for all level-four maps. The work used OpenAI Codex (GPT-6 family), public-source searches, PowerShell, Poppler text extraction, Python and Git.

## Sources

- [PC] Physics Commons [PC-91388](https://openrsi.foundation/openrsi-physics/commons/p/PC-091388/) and [proposal #13663](https://github.com/OpenRSI-Foundation/physics-commons/issues/13663).
- [T] Denis Titov, [PCR-15478](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15478/) and [issue #15478](https://github.com/OpenRSI-Foundation/physics-commons/issues/15478), Sections 1–3 for the earlier lower bound and Sections 4–5 for the 719-qubit comparison. The [catalogue proof](https://github.com/DTitovAI/physics-commons-research/blob/0843a0368a2ead23bbc83bd5d58ed037f223919c/pc-91388/proof.md) and [revised proof](https://github.com/DTitovAI/physics-commons-research/blob/8d6dada7830238191b988f70f59bd7779d67a3e5/pc-91388/proof.md) have identical numbered sections. The revision adds the comparison with Kang.
- [C] N. Claudet, [The 27-qubit Counterexample to the LU-LC Conjecture is Minimal](https://arxiv.org/abs/2603.25219v2), Discussion, p. 6.
- [CP] N. Claudet and S. Perdrix, [Local equivalence of stabilizer states: a graphical characterisation](https://arxiv.org/abs/2409.20183v4), Definitions 8–9, Propositions 13 and 24, Lemma 29 and Theorem 32 in the PDF.
- [K] D. Kang (coordinator), [The minimum order separating levels of local equivalence of graph states](https://raw.githubusercontent.com/d3741141-arch/e24-graph-state-local-equivalence/7f45a687cbbc31e4d7b1d42bf9db7c8b04b6ab8d/paper/E24.pdf), v1.1, Theorem 1.1 and Sections 2–5. Separate [example data](https://raw.githubusercontent.com/d3741141-arch/e24-graph-state-local-equivalence/7f45a687cbbc31e4d7b1d42bf9db7c8b04b6ab8d/graph_level4.json) and [checker source](https://raw.githubusercontent.com/d3741141-arch/e24-graph-state-local-equivalence/7f45a687cbbc31e4d7b1d42bf9db7c8b04b6ab8d/verify_level4.py) at the same commit.
- [E] [Open Quantum Problems E24](https://openquantumproblems.com/p/E24), status and remaining questions.
