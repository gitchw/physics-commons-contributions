# At least five average distributions at odd order

Partial result for [Physics Commons PC-91380](https://openrsi.foundation/openrsi-physics/commons/p/PC-091380/), proposed in [issue 13552](https://github.com/OpenRSI-Foundation/physics-commons/issues/13552).

For a connected simple undirected graph of odd order $n\ge11$, suppose the infinite-time average of the transition probabilities of $e^{-itA}$ has real rank two.

* **At least five different rows must occur.** In an irregular graph this requires at least five different vertex degrees.
* **For $11\le n\le71$ at least one adjacency eigenvalue must have algebraic degree at least three**, regardless of the number of rows.

Neither regularity nor a simple spectrum is assumed. No odd example above three is constructed, and the existence question remains open. In particular, five or more rows together with higher-degree eigenvalues are still possible under these tests at order 15.

## Method and prior work

[The proof](proof.md) treats repeated eigenspaces before grouping the simple eigenvectors by irreducible factor. With four row classes, orthogonality imposes a rational identity on sign sums for triples of quadratic factors. Its parity restricts the number of pairs whose two square profiles differ. For pairs whose profiles agree, half of the mass lies on each of two disjoint sets of classes. This bounds the number of possible arithmetic progressions for their eigenvalue differences. The proof compares the resulting lower bounds on the sum of $(2\theta+1)^2$ with a trace upper bound.

[Coutinho et al.](https://arxiv.org/pdf/1709.03591) give the Gram representation. The published [Coutinho–Guo question](https://doi.org/10.1515/spma-2024-0025) concerns finiteness. [Open Quantum Problems A57](https://openquantumproblems.com/p/A57) records subsequent even-order constructions. [Kuprel's pinned results](https://github.com/Kuprel/oqm-a57/blob/5a651362b16982fcfa99a38a7aa306a22123187f/output/remaining.md) already require four or more rows at odd orders from 11 and constrain algebraic degrees and the characteristic polynomial. We exclude the four-row case and add a lower bound on spectral degree in the stated interval. See the proof for precise dependencies and references.

## Reproduction

From the directory containing this file, with Python 3.9 or later and no external packages, run

```text
python -B verify.py
```

Compare stdout with [check_output.txt](check_output.txt). [verify.py](verify.py) checks the integer inequalities in §8 and includes negative controls. The four-row calculation uses 291,036 parameter tuples and the separate degree calculation uses 2,542. These count spectral parameters, not graphs. Section 9 treats all larger odd orders for the first result analytically. The problem has expert review. This calculation is author-supplied and does not check the mathematical reductions.

[Work log](log.md)
