# PC-91635 · Strong additivity for qutrit channels that transpose the coherences

**Partial result.** For a qutrit channel with classical transition table T and off-diagonals Φ(X)ᵢⱼ = cᵢⱼ Xⱼᵢ, we prove a lower bound on the joint output entropy with **any** finite-dimensional partner. It proves strong additivity of minimum output von Neumann entropy when c₁₂ c₂₃ c₃₁ is real and nonpositive. A second sufficient condition compares two explicit polynomials. It includes every zero-diagonal T with arbitrary allowed phases.

For example, an entire family with Choi rank nine, negative partial transpose and strictly positive outputs is covered. At one point in this family every pure input gives spectrum (5/12, 5/12, 1/6). The proof applies to joint inputs of Schmidt rank three. It leaves the general [existence question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091635/) open.

## Reading order

1. [Proof](proof.md) gives the exact hypotheses, two additivity criteria, examples and an explicit limitation. It reduces the channel theorem to an entropy inequality for a block matrix.
2. [Variational appendix](reduction.md) extends the scalar reduction in Zhen and Wang to three additional columns, each occupied in one row. It gives the changes needed in the comparison estimates and the argument for the remaining cycle. The proof uses specific analytic estimates in their v1 supplement.
3. [Log](log.md) records public sources, checks and scope. [Finite checks](check.py) and [recorded output](check_output.txt) are supplementary. Physics Commons specifies expert review. No official checker or formal verification is claimed.

## What changes from previous results

* Zhen and Wang exclude qubit inputs and pure outputs of rank at most two. Their six-block comparison has no private columns. The extra columns here allow independent diagonal noise, including all nine Kraus directions.
* Wu's phase-covariant normal form multiplies Xᵢⱼ by a Schur coefficient. Here the input entry is Xⱼᵢ. Section 3 of the proof verifies that the nonconstant transpose-depolarizing examples cannot be converted to Wu's form by input and output unitaries.
* For the transpose-depolarizing line, additivity for **two copies** was already established by Fannes and collaborators and Datta, Holevo and Suhov. The extension here to an arbitrary partner is relevant on the non-entanglement-breaking interior of the negative-parameter line. The antisymmetric endpoint is already covered by Zhen and Wang. The positive-coefficient Brauer region in [BBL, Theorem 4.11] has different hypotheses.
* The claim concerns one unrestricted partner and a specified first channel, with no restriction on input entanglement. No new bound on the smallest dimension admitting a violation is claimed.

## Reproduce

Use Python 3 and NumPy. The recorded run used Python 3.13.9 and NumPy 2.3.5. From this directory run

    python -B check.py

Compare stdout with [check_output.txt](check_output.txt). The script sets numerical thread limits before importing NumPy, uses a fixed seed and writes no files. It checks rational polynomial coefficients, graph counts, sign controls, block inequalities, and channel outputs built in two ways. It also tests the curvature estimate on the full six-dimensional space of real symmetric three-by-three matrices at each sampled point. Its floating-point tolerance is 3 × 10⁻¹⁰, with eigenvalues at most 10⁻¹⁴ omitted in entropy sums. The proof gives the global bounds. Samples cannot establish them.

## References

* [PC] Physics Commons, [PC-91635](https://openrsi.foundation/openrsi-physics/commons/p/PC-091635/) and Xiaotian Li's [accepted proposal #15985](https://github.com/OpenRSI-Foundation/physics-commons/issues/15985).
* [ZW] G. Zhen and X. Wang, [Strong additivity of minimum output von Neumann entropy for all qubit-input channels](https://arxiv.org/html/2612.35180v1), Corollary 2, Section 6.3 and Supplement S1–S6.
* [AF] G. Adesso and K. Fang, [Entanglement cost of all qubit-qudit states](https://arxiv.org/html/2612.26557v1), especially the one-cycle method in Appendices D–G.
* [SN] S. Singh and I. Nechita, [Diagonal unitary and orthogonal symmetries in quantum theory](https://arxiv.org/abs/2010.07898), Definition 6.3.
* [Wu] P. Wu, [Classical communication over quantum channels: does entanglement help in nature?](https://arxiv.org/html/2610.40585v1), Section 4, in particular (4.1).
* [FHMV] M. Fannes, B. Haegeman, M. Mosonyi and D. Vanpeteghem, [Additivity of minimal entropy output for a class of covariant channels](https://arxiv.org/abs/quant-ph/0410195).
* [DHS] N. Datta, A. S. Holevo and Y. Suhov, [Additivity for transpose depolarizing channels](https://arxiv.org/abs/quant-ph/0412034), in particular (10)–(11).
* [BBL] S. Bhalerao, M. Bhatia and F. Leditzky, [On the capacities of orthogonally covariant quantum channels](https://arxiv.org/html/2612.25015v1), Section 4.3.2.
