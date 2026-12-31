# PC-91639 · How many calls does the two-program method need?

[Yaolong Shen’s submission #16178](https://github.com/OpenRSI-Foundation/physics-commons/issues/16178) already gives an exact O(n^(3/2)) circuit. **This follow-up improves its forward-call budget and proves a matching leading constant within the modular class defined in the [proof](proof.md).** It makes no priority claim for the subquadratic answer.

Write c = π/√(2 ln 2), and let K be the least positive integer with cos(π/(K+2))^n ≥ 1/2.

| Result for n unknown one-qubit gates | Forward calls |
| --- | ---: |
| Earlier upper bound [11] | n(15 ceil(√(10n)) − 9) |
| Return a common program and reuse one catalyst per label | n(9K − 4) |
| Apply joint inversion [10] to each of the two reversed layers | at most 5c n^(3/2) + n ln n + O(n (ln n)^(1/3)) |
| Lower bound for the modular class, for all sufficiently large n | 5c n^(3/2) − 13n |

**Scope.** The upper bounds apply to the original problem. They use a predetermined sequence of unconditional forward calls. Every permutation, cross-order block, global gate phase and reference input is covered. The lower bound assumes product programs, an order-independent scalar compression built from one local block per gate, and amplification by separately usable exact phase operations. Their implementations can share private memory. The result leaves open whether an unrestricted circuit can beat the exponent or leading constant.

The [proof](proof.md) bounds the channel degree of a joint test on the preparation and phase operations. It derives the sharp cosine bound for arbitrary local polynomial programs, then optimizes the allocation and number of rounds. One round is asymptotically optimal in this class. At n = 4096 the balanced one-round construction uses 6,205,253 calls, versus 12,435,456 from [11]. The [construction](construction.md) supplies the complete circuit algebra, including the shared method, the forward-only inverse and the improved count. Chen’s multi-copy theorem is an external input only for attaining the smaller upper coefficient.

## Reproduction

From this directory with Python 3.10 or later and NumPy installed, run

    python -B check.py

Compare with [check_output.txt](check_output.txt). No downloads or input files are required. The script sets single-thread limits before importing NumPy. See the [method log](log.md) for versions and chronology.

- The construction tests compare Haar quadrature with tensor powers, verify the returned catalyst, and trace the joint environment on every data matrix unit for n = 1, 2, 3. These small simulations use exact-form program projectors evaluated in floating point. A separate n = 2 implementation expands both full preparations and uses the effective matrices of the forward inverse circuit after checking factorization.
- For the converse, the verifier computes the trace norm of the Haar average of |p⟩⟨q| ⊗ U† divided by two. By singular value decomposition this optimizes the absolute average trace overlap over all contractions for the tested programs. It checks unequal degrees and saturation, then tests the amplification angle for real reflections and nontrivial complex phases.
- Exact Laurent-polynomial tests restrict gates to a common diagonal subgroup and use products of cos²(dt) probabilities. These occur by preparing a balanced superposition of all zeros and all ones on d qubits, calling the gate on each, then testing the initial line. The script also certifies the two cutoff examples by rational arithmetic.
- Negative controls are marked REJECT. Floating-point tests use maximum-entry tolerance 2 × 10⁻¹⁰ for equality. These finite checks supplement the general proof. They do not simulate the external multi-copy algorithm or establish the universal lower bound on their own. Official verification is by expert review.

## Sources and attribution

1. [Physics Commons PC-91639](https://openrsi.foundation/openrsi-physics/commons/p/PC-091639/) and [proposal by Xiaotian Li, issue 16000](https://github.com/OpenRSI-Foundation/physics-commons/issues/16000). The proposal specifies the off-diagonal test and the site specifies expert review.
2. [W. Drif, The Query Cost of Coherently Ordering Quantum Gates](https://arxiv.org/pdf/2612.36602), Eq. (1), Theorem 1, Eq. (8), Theorem 3 and the open question on p. 3. The large-dimension exact common-word cost has leading coefficient 1 for all permutations. The coefficient 1/2 concerns fixed positive error with randomization or adaptation in the stated large-dimension regime.
3. [S. Facchini and S. Perdrix, Quantum Circuits for the Unitary Permutation Problem](https://arxiv.org/pdf/1405.5205), Corollary 2.3, Conjecture 2.4 and Lemma 2.6. Their rewiring restriction excludes the processor and phase tests here.
4. [T. Colnaghi et al., Quantum computation with programmable connections between gates](https://arxiv.org/pdf/1109.5987), circuit (6) and Theorem 2. Their independent-selector argument does not impose that architecture on a circuit for permutations.
5. [G. Chiribella, G. M. D’Ariano and M. F. Sacchi, Optimal estimation of group transformations using entanglement](https://arxiv.org/pdf/quant-ph/0506267), Theorem 1 and Eqs. (49)–(50). Background on entangled representation registers. Here we use the matrix element between two opposite parities and keep the processing coherent.
6. [D. W. Berry et al., Exponential improvement in precision for simulating sparse Hamiltonians](https://arxiv.org/pdf/1312.1414), Lemma 3.6 on oblivious amplitude amplification.
7. [S. Yoshida, A. Soeda and M. Murao, Reversing Unknown Qubit-Unitary Operation, Deterministically and Exactly](https://arxiv.org/pdf/2209.02907), Theorem 1 and Eq. (1) on the reusable inverse catalyst.
8. [Y. Mo et al., Parameterized quantum comb and simpler circuits for reversing unknown qubit-unitary operations](https://arxiv.org/pdf/2403.03761), Theorem 1 and Appendix B, especially Fig. S4 and Eqs. (S2)–(S46), on Pauli-based inversion.
9. [T. Odake, S. Yoshida and M. Murao, Analytical Lower Bound on Query Complexity for Transformations of Unknown Unitary Operations](https://arxiv.org/pdf/2405.07625), Corollary 3 and Table I on the single-inverse optimum.
10. [Y.-A. Chen, Multi-Copy Inversion of an Unknown Qubit Unitary](https://arxiv.org/pdf/2612.39346), Eq. (1) and Appendix C. The joint inversion upper bound is used to attain the leading coefficient of the modular converse.
11. [Y. Shen, Physics Commons #16178](https://github.com/OpenRSI-Foundation/physics-commons/issues/16178), [fixed repository](https://github.com/Brandon3555-ops/pc91639-qubit-orders/tree/aaecb6f2c191c2bfa1faf6ce416bd5e7ac9d1eed) and [proof, Sections 1–6](https://github.com/Brandon3555-ops/pc91639-qubit-orders/blob/aaecb6f2c191c2bfa1faf6ce416bd5e7ac9d1eed/proof.md). Prior negative answer, opposite-parity programs, cosine block, all-order composition, one-round amplification and the bound n(15 ceil(√(10n)) − 9).
12. [A. Bisio et al., Optimal Quantum Learning of a Unitary Transformation](https://arxiv.org/pdf/0903.0543), Theorem 1 and Eqs. (24)–(25). The representation coupling is related to their average-fidelity analysis. Our cost lower bound uses two program rays, a scalar block and the channel degree of a sequence of phase operations.
13. [The Stacks Project, Tag 0AFU](https://stacks.math.columbia.edu/tag/0AFU), Nagata’s criterion for factoriality. Used to lift a polynomial qubit-dependent rank-one projector to a normalized polynomial vector.
