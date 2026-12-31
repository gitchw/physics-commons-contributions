# PC-91534 · Conditional moments on a linear number of columns

**Partial result.** For any fixed moment order and all sufficiently large fixed depths, the equal-strip relative Scrooge bound holds for each prescribed positive test on up to $\alpha(d,k)L$ full-height columns of $A$, with $\alpha(d,k)>0$. The columns can be consecutive or scattered. Tests may couple all their sites and all copies, and simultaneously use the whole bulk at distance greater than $4d$ from $B$.

More precisely, above an absolute depth threshold put $q=2\lfloor d/4\rfloor$.

| Test region in the chosen columns | Orders covered |
| --- | --- |
| Full height | $2\le k\le q$, and every fixed $k\ge2$ if $d\equiv3\pmod4$ |
| Bottom $q$ rows, adjacent to the measured strip | Every fixed $k\ge2$ |

For each such test chosen before sampling, the relative error is at most $e^{-cL}$ except with probability at most $e^{-cL}$ over the retained gates and the Born record on $B$. Both constants can depend on $d,k$. The gates outside the backwards cone of $A\cup B$ are averaged **inside** the conditional score. Positive sums also work with smaller constants, even when their supports together span the width.

**Open case.** The proof does not cover arbitrary positive tests coupling the entire interface. No useful numerical depth threshold or column fraction is claimed.

## Why the comparison is relative

A purity bound controls how a Scrooge vector fluctuates on a small register. The actual measurement of $C$ needs its own estimate. Exchanging Fourier labels on every component meeting a Pauli insertion, then counting long boundaries, gives exponential additive control of the reduced quantum states. Additive error alone can swamp the score of the selected observable.

The second step evaluates a fixed-degree polynomial in a linear number of gates. The measured strip can encode a common list of $k$ basis strings in a bounded number of rows when contracted in the spatial direction. Unused columns keep the labels orthogonal. This yields a lower tail bound for the test after compression, even when it is entangled across copies. The test stays fixed throughout the probability estimate.

## Relation to prior work

The original paper gives replica evidence. Kuprel's strip theorem gives entropy and a comparison under typical common rotations. A prescribed direction can be exceptional for a rotation estimate. The Clifford and disconnected-region obstructions have different hypotheses. Dong and Fan bound a classical prediction error for their sampler. We adapt their cancellation to quantum marginals with many Pauli insertions. The polynomial bound of Qian and Yu is used with degree $k$ and a new evaluation for the selected moment, instead of controlling a Schmidt minor.

## Verification

Read the [proof](proof.md), including the [averaged estimates](proof.md#7-two-averaged-estimates). The official mode is expert review. Run the finite checks from this directory with Python 3.13 and no dependencies.

```sh
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The tests contract small integer tensors in physical time and check routing, wall parity, the multi-insertion exchange and rational Pauli identities. Negative examples exercise the parity restriction, the final record and the role of the guard. These checks do not prove asymptotic bounds. See the [method log](log.md) for versions and scope.

## Sources

- [Physics Commons PC-91534](https://openrsi.foundation/openrsi-physics/commons/p/PC-091534/) and [proposal #15312](https://github.com/OpenRSI-Foundation/physics-commons/issues/15312), including both comments.
- [Liu, McGinley, Schuster and Gosset, arXiv:2608.12255v1](https://arxiv.org/pdf/2608.12255v1), Eqs. (1)–(5), Appendix B and Fig. 7.
- [Open Quantum Problems A43](https://openquantumproblems.com/p/A43) and [Kuprel, issue #191](https://github.com/jpbruneton/open_quantum_problems/issues/191), including the [Clifford](https://raw.githubusercontent.com/Kuprel/oqm-a43/ffb6b6314fdb80b9a0768853dba47a5ea7005475/output/pdf/A43-clifford-strips.pdf) and [two-buffer](https://raw.githubusercontent.com/Kuprel/oqm-a43/022d2fe9516b29a2808dff3d9703d4debf739a84/output/pdf/A43-two-buffers.pdf) manuscripts for scope.
- [Kuprel, Min-entropy across a measured strip, revision of 22 December 2026](https://raw.githubusercontent.com/Kuprel/oqm-a43/1f923bc56eec8b6ba1ace668f151e0b4b87d3da1/StripEntropy.tex), Sections 2–9 and 11–13.
- [Dong and Fan, Efficient classical sampling of constant-depth 2D random quantum circuits with weak output depolarization, v1](https://zenodo.org/records/25611958), Sections 2–4 and 6–7.
- [Qian and Yu, PC-90565 #4828](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/aa71402d89fb6ec3e79ed9a9c173c4b5cf3fb7b2/problems/PC-090565-qubit-strip/README.md), local polynomial estimate and Born weighting. Related spectral results checked for scope include [#5401](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/4d22619a9982f587669f523a952f93c1ef185a56/problems/PC-090565-advance/proof.md) and [Damböck, #5912](https://raw.githubusercontent.com/JD-AI-Research-Labs/physics-commons-pc90565/28785e0c476e202fc5d6d8b4b02c27bfed1e8f72/proof.md).
