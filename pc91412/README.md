# PC-91412 · A smaller interface budget for a binary mass chain

We prove $A_*\le 9/\log(1.069773)<133.43915$. A single computable infinite sequence works at every truncation with $G_n=O(1/n)$. The [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91412) allows each length to be designed independently. The exact infimum remains open.

The device has masses 1 and 2, unit springs and leads of mass 16. Only internal changes count. The physical quantity is the coherent transmission integrated over $0<\omega<1/2$. The same design serves the entire band.

**Why the constant decreases.** In a block of nine alternating layers, use lengths

$$
 (s,\ x+y,\ d+e,\ z+t,\ f,\ x+z,\ d,\ y+t,\ e).
$$

Each repeated parameter belongs to the same material at every occurrence. This keeps two negative Fourier terms in the inverse-stretch mean even with unequal propagation phases. A bound on all other modes gives a strict net decrease. Integer resonances are handled in the integral, and certified approximate minimization selects a block at each scale.

## Evidence and reproduction

Read [proof.md](proof.md) for the theorem, derivation, resonance estimate and deterministic selection rule. The rule can be very expensive. No large device was generated to infer the asymptotic result.

Run the following from this directory with Python 3.10 or later, using only the standard library.

~~~sh
python -I -B verify.py
~~~

Compare with [check_output.txt](check_output.txt). The [verifier](verify.py) checks rational enclosures, the Fourier constraints, the two mode signs, and the geometric slack. It also compares lead matching against the original displacement recurrence at selected rational frequencies, checks flux and reversal, and rejects ten negative controls. The finite tests do not approximate the conductance integral. The infinite-word argument requires mathematical review. The [work log](log.md) records the checks and their scope.

## Relation to earlier work

* X. Zhang and Z. Cui, [proposal 14022](https://github.com/OpenRSI-Foundation/physics-commons/issues/14022) and [pinned analysis](https://github.com/DelicateNorman/phonon-interface-budget/blob/279b8f7605186eaf46255ef9653492ad08f20e07/proof.md), give the bond transfer, acoustic and logarithmic lower bounds and the independent-layer upper coefficient in $(133.622758841,133.622758842)$. We retain the model and improve that upper coefficient. Their lower coefficient in $(33.468072850,33.468072851)$ is unchanged.
* H. Sun, [issue 12344](https://github.com/OpenRSI-Foundation/physics-commons/issues/12344), [Theorem 1](https://github.com/DavetheSlayer/physics-commons-solutions/blob/95cd30537fcc3f5d8a60fce741f1039704c13da8/pc-91286/proof.md), gives a block and spacer argument for [PC-91286](https://github.com/OpenRSI-Foundation/physics-commons/issues/11453). We adapt its exceptional-set and greedy method to two dispersions and the singular lead weight. The bound here comes from the new correlated lengths and the two-index Fourier estimate.
* Physical background checked includes [Dhar, Eq. (10)](https://arxiv.org/pdf/cond-mat/0210470), [Nishiguchi, Tamura and Nori](https://arxiv.org/pdf/cond-mat/9402078), [Ju et al.](https://arxiv.org/pdf/1609.04972), [Maranets and Wang](https://arxiv.org/pdf/2405.18647) and [Ajanki and Huveneers](https://arxiv.org/pdf/1003.1076). We use no quantitative estimate from these other physical settings.

OpenAI Codex (gpt-6.3-astra, xhigh) assisted with research, construction, proof, verification and writing.
