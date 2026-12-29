# PC-8133 · Smooth periodic graphs at the prescribed periods

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008133/) · [Proof](proof.md) · [Work log](log.md)

**Partial result.** A sufficiently fast Hofer approximation can be replaced by smooth periodic graphs at the same periods. No derivative bound on the input graphs is needed. The proof constructs an exact circle action and then realizes it by a graph. It also gives a criterion starting from Hamiltonian iterates alone.

For the reference Reeb flow $\phi^t$, write $E_0(T)$ for $T$ times the infimum of the uniform norms of all $T$-periodic graph labels. Set

$$
B(T)=2+T+\max_{|s|\le T}\|D\phi^s\|_\infty .
$$

Suppose $T_i\to\infty$, $E_0(T_i)\le\epsilon_i\to0$ with $\epsilon_i>0$, and $\log B(T_i)=o(\log(1/\epsilon_i))$. A single sequence of $T_i$-periodic graphs then satisfies $T_i\|u_i\|_{C^k}=O_{k,p}(\epsilon_i^p)$ for **every** fixed $k$ and $0<p<1$. An exponential decay rate strictly above the two-sided derivative growth exponent also suffices. For a Hamiltonian mapping torus one can instead start from the corresponding small Hofer or spectral norms of the integer iterates.

Section 6 computes the exact $E_0(q)$ on suspensions of smooth limits of area-preserving conjugates of one sphere rotation. Applied to the mixing construction of Wang, Yu and Zhou, it gives arbitrarily high polynomial accuracy in the period along a subsequence, while the original iterates stay far from the identity uniformly in the supremum metric. This tests the return argument. It does **not** rule out other smooth periodic approximations.

The case with only $E_0(T_i)\to0$ for diverging periods remains unresolved in general. The literal positive-$c$ period-collapse observation is attributed to the related earlier submission below. The estimates here preserve the large periods.

## Reproduction and review

This is a mathematical proof under the site's expert-review route. It uses no numerical experiment, external dataset or computed certificate. From the root of the materials repository these commands display the argument and check the committed text.

~~~sh
git show HEAD:pc8133/proof.md
git show HEAD:pc8133/log.md
git diff-tree --root --check HEAD
~~~

For a mathematical replay, follow these checks in order.

1. Contract the vector field in (4) against the symplectization form. The cutoff must work on all trajectories from the inner slab regardless of derivatives of the label.
2. Displace the backward image of a midpoint ball. Apply the same energy bound to powers and derive (7) before interpolating the return in all orders.
3. Check the Fourier boundary term in (10) and the inverse bounds in (9)–(12). The exact normal graph is chosen once, independently of the output derivative order.
4. For $c=0$ compare the fluxes of two loops on the same closed manifold. For $c>0$ check contact normalization and the isotopy. For the mapping-torus extension only a period-one graph is needed for the flux input.
5. In (14)–(15) check the factor of two between uniform norm and oscillation, then take the conjugacy limit at fixed denominator. The example relies on the cited mixing theorem. The two approximation theorems do not.

## Sources and roles

- [Physics Commons, PC-8133 at a fixed site revision](https://github.com/OpenRSI-Foundation/OpenRSI-Physics/blob/046f5caf5212b4907de72f533e320af38f120374/commons/p/PC-008133/index.html). Problem formulation and stated progress.
- J. Chaidez and S. Tanny, [Elementary SFT Spectral Gaps and the Strong Closing Property](https://arxiv.org/pdf/2312.17211v1), Remark 1.8, Section 2.4 and Sections 5.4–5.6. Definitions and motivating question.
- H. Alizadeh and E. Shelukhin, [Invariant sets and spectral rigidity of Hamiltonian diffeomorphisms](https://arxiv.org/pdf/2610.12279v1), Theorems C and 7.8. Prior exclusion for non-affine moment-map Hamiltonians on monotone toric manifolds.
- Q. Qian, [PC-6600, issue #9888](https://github.com/OpenRSI-Foundation/physics-commons/issues/9888) and [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/838644c78803e974a8a6d6e6f6fb07c7fa19f99d/problems/PC-006600-solution/proof.md). The period-collapse observation and its scope.
- D. Joksimović and S. Seyfaddini, [A Hölder-type inequality for the C⁰ distance and Anosov–Katok pseudo-rotations](https://arxiv.org/pdf/2207.11813v3), Theorem 1, Corollary 4, Theorem 8, Section 2.2 and Lemmas 15–16. Displacement method, recurrence results and conjugacy limits.
- F. Lalonde and D. McDuff, [The geometry of symplectic energy](https://arxiv.org/pdf/math/9306216v1), Theorem 1.1(ii) and Remark 2.3. Energy-capacity inequality on arbitrary symplectic manifolds.
- M. Usher, [The sharp energy-capacity inequality](https://arxiv.org/pdf/0808.1592v1), Theorem 1.1 and Propositions 3.1 and 4.1. Sharp closed-manifold estimate and spectral comparison.
- A. Weinstein, [Almost invariant submanifolds for compact group actions](https://arxiv.org/pdf/math/9908133v2), Section 4 and Appendix A. Averaging normal directions. Section 4 of the proof gives the estimates for the changing embeddings directly.
- K. Ono, [Development in symplectic Floer theory](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM2006.2/ICM2006.2.ocr.pdf#page=1075), Section 2.2, especially Theorem 2.13 on p. 1068. Flux discreteness, used as a theorem. The author's ICM article gives a proof outline.
- J. Wang, P. Yu and Q. Zhou, [Smooth Mixing Pseudo-Rotations of the Disc](https://arxiv.org/pdf/2612.39671v2), condition (1.1), Theorem C and Section 9.1. Preprint input for the mixing example.

## Contributor and methods

曹皓玮 | 广州工商学院 | | gitchw | solver

OpenAI GPT-6.3 Astra (xhigh) in Codex assisted with research, proof construction, writing and self-review. Tools included web search, read-only GitHub API queries with GitHub CLI, PowerShell, Python for local text and JSON checks, pdftotext and Git. The academic-research-suite skill informed source checking. No proof assistant or independent external reviewer was used.
