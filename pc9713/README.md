# PC-9713 · Spectral returns and sphere classes

**Partial result.** We use the rational Hamiltonian Floer spectral norm with the infimum over generators and a nonidentity time-one map.

1. **Stable orbits.** Along any spectral return sequence, two forward Lyapunov stable contractible fixed orbits with chosen caps determine a sequence of sphere classes. Dividing by the return times, their areas tend to the action difference and their first Chern numbers tend to half the mean-index difference, using the maximum-positive convention. Strict ordering of both invariants gives the two required positive evaluations on one sphere. In particular this proves the implication for every autonomous Morse Hamiltonian.
2. **All autonomous flows under a cohomological condition.** If the lift of $\omega+\lambda\rho$ has a bounded primitive for some $\lambda\ge0$ and $\rho$ representing $c_1(TM)$, every nonconstant autonomous flow has a uniform positive spectral gap for real times $T\ge1$. This applies, for example, to high-degree Fermat hypersurfaces with the restricted Fubini–Study form, even though they contain lines of positive area.

[The proof](proof.md) gives the precise statements, a lower bound using two fixed local spectral values, and time-dependent extensions. The unrestricted conjecture remains open. The global bounded primitive hypothesis is stronger than vanishing of the corrected periods on spheres.

## Method

A localized nonnegative Hamiltonian forces a change of the fundamental spectral value at a sufficiently small return. For several localizations we choose the same near-minimizing generating path. Removing its auxiliary loop preserves differences of actions and of indices. A graph phase estimate then controls recapping in the presence of nonzero sphere periods.

## Reproduction

Read [the method log](log.md). In this directory, run

```sh
python -B check.py
```

Compare stdout with [check_output.txt](check_output.txt). The [script](check.py) uses only the standard library. It tests the graph projection identity exactly and its phase derivative by central differences, checks the sign and factor of recapping for projective rotations, evaluates corrected periods on Fermat lines, and runs six negative controls. These are finite consistency checks. Expert review is required for the analytic proof. No official checker is listed.

## Sources

- [Physics Commons PC-9713](https://openrsi.foundation/openrsi-physics/commons/p/PC-009713/), the problem and its stated baseline.
- [Çineli, Ginzburg and Gürel, On the generic behavior of the spectral norm](https://arxiv.org/pdf/2310.00470), conjecture (i), rational Floer setting and generic results.
- [Alizadeh and Shelukhin, Invariant sets and spectral rigidity of Hamiltonian diffeomorphisms](https://arxiv.org/pdf/2610.12279), Theorems A and B, Proposition 7.3 and Remark 7.11.
- [Irie, Strong closing lemmas in Hamiltonian dynamics](https://arxiv.org/pdf/2512.05523), background survey.
- [Çineli and Seyfaddini, The strong closing lemma and Hamiltonian pseudo-rotations](https://arxiv.org/pdf/2210.00771), Sections 2–5, especially Theorem 9.
- [Kawamoto, On C⁰-continuity of the spectral norm for symplectically non-aspherical manifolds](https://arxiv.org/pdf/1905.07809), Theorem 6 and Section 2.
- [Usher, Spectral numbers in Floer theories](https://arxiv.org/pdf/0709.1127), Theorem 1.4 and Section 1.2.
- [Gutt, Generalized Conley-Zehnder index](https://arxiv.org/pdf/1307.7239), Propositions 8 and 21 and the graph crossing formula.
- [Chance, Ginzburg and Gürel, Action–index relations for perfect Hamiltonian diffeomorphisms](https://arxiv.org/pdf/1110.6728), Sections 1 and 2.4.
