# PC-11409 · Local counts of hyperbolic components and prescribed multipliers

[Physics Commons PC-11409](https://openrsi.foundation/openrsi-physics/commons/p/PC-011409/) asks whether hyperbolic parameters for E_c(z) = exp(z)+c are dense in the plane. **Partial result for expert review.** In every disk meeting the bifurcation locus, every sufficiently large exact period occurs. We give matching local growth rates for two different counts. One more exponential is needed when counting parameters that realize a prescribed multiplier.

## Result

Write F(x) = exp(x)−1 and L(x) = log(1+x) on the nonnegative axis. Subscripts denote iteration starting with the identity. Define the singular escape speed

    T(a) = lim_{j→∞} L_j(|E_a^j(a)|).

For a bounded open disk U count period-n hyperbolic components meeting U by C_n, and parameters in U with attracting period n and prescribed multiplier μ by P_n. Periods are exact, 0 < |μ| < 1, and components are counted regardless of multiplier. For **both** sequences

    L_{n−2}(C_n)       and       L_{n−1}(P_n)

the lower limit is at least sup_U T and the upper limit is at most max_{closure U} T. In particular,

- On the fixed disk D(x + 2πik,r), x real and k an integer, both limits exist and equal T(x+r), positive precisely for x+r > −1.
- For disks shrinking to a, take the large-n lower or upper limit first. All four local values equal T(a). At an interior parameter ray point this is its potential in the Förster–Schleicher convention. No endpoint formula is assumed.
- If the singular iterates are nonnormal somewhere in U, then sup_U T > 0. For each 0 < t < sup_U T and fixed 0 < δ < 1, all sufficiently large n have at least F_{n−2}(t) distinct components, each realizing **every** δ ≤ |μ| < 1 at least F_{n−1}(t) times inside U. The upper bound for P_n is uniform even as μ approaches zero.

The [proof](proof.md) makes no assumption about recurrence at the center. It does not rule out stable components without attracting cycles, and it gives no estimate of planar area. We claim no new qualitative solution of the global conjecture.

## How the counts separate

The sum of the cycle entries is a single-valued logarithm of the multiplier. It identifies a parameter uniquely within a component. We close an orbit with two final points, prescribing that sum and choosing an integer branch for the penultimate point. A whole region of sums persists in one disk for each chosen branch. Many sums exponentiate to the same multiplier.

For the upper bound we express the orbit equations on imaginary strips by real Pfaffian functions. The final point can have exponentially more possible strips than the penultimate point. Section 6 proves that an exceptionally large last point forces a correspondingly large number of parameters in the same component. Dividing by this multiplicity is essential even when the original attracting multiplier is close to neutral.

## Relation to earlier work

Ye–Chen–Zhao already claim global density for λ exp(z) in Theorem 1.2. The translation z ↦ z−c gives λ = exp(c), a locally invertible change of parameter. Rempe's Theorem 1.8 also claims density for holomorphic finite-type spaces. The first paper reports Lean verification. Neither manuscript was verified in full here and neither is a premise. The contribution proposed here is the pair of local counting laws and the simultaneous multiplicity statement.

Aspenberg–Cui give qualitative approximation for nonrecurrent parameters. Rempe–Schleicher §4 already perturb rapidly escaping orbits to create attracting cycles with controlled addresses. The additional steps here prescribe a common range of cycle sums on many components and prove upper bounds for **all** components meeting a compact set. The search described in the [log](log.md) found no matching earlier count.

- [PC-11408, issue 16093](https://github.com/OpenRSI-Foundation/physics-commons/issues/16093) and its [fixed proof](https://github.com/gitchw/physics-commons-contributions/tree/91a57b41c6a06119c461ce31d6b17257fcf80efd/pc11408) use moving tails and prescribe returns to critical values. Here no critical points exist and the singular value is omitted.
- [PC-11793, issue 15975](https://github.com/OpenRSI-Foundation/physics-commons/issues/15975) and its [fixed proof](https://github.com/gitchw/physics-commons-contributions/tree/17be90f4e2a523ddc72fbebfb61789c9ae04c21d/pc11793) estimate area at nonrecurrent exponential parameters. No area estimate enters these counts.
- [PC-10769, issue 16284](https://github.com/OpenRSI-Foundation/physics-commons/issues/16284) and its [fixed proof](https://github.com/gitchw/physics-commons-contributions/tree/8d223bcc420ddb54e9311251eb74f8bcdd94e816/pc10769) count critical orbit graphs for rational maps of fixed degree.

## Reproduction

Run `python -B -S check.py` from this directory using standard Python 3. The [script](check.py) uses no packages or network. Compare stdout to [check_output.txt](check_output.txt). It solves the original cyclic equations in a period-five example, checks forward iteration, singular capture samples and multipliers, and tests boundary and negative cases. These floating-point checks do not establish the asymptotic assertions, the existence of a lifted path, or formal correctness. The official verification mode is expert review.

## References

- A. Eremenko and M. Yu. Lyubich, [Dynamical properties of some classes of entire functions](https://www.math.stonybrook.edu/~bishop/classes/math627.S13/EL-Fourier.pdf), exponential family and Theorem 12.
- R. L. Devaney, N. Fagella and X. Jarque, [Hyperbolic components of the complex exponential family](https://www.impan.pl/shop/publication/transaction/download/product/89262), §1, singular capture and uniqueness.
- L. Rempe and D. Schleicher, [Bifurcations in the Space of Exponential Maps](https://arxiv.org/pdf/math/0311480), §2.1, Lemma 2.2, proof of Corollary 1.4 and Theorem 1.1, and §4. Normality, multiplier covering, escaping parameters and related approximations.
- A. Gabrielov and N. Vorobjov, [Complexity of Computations with Pfaffian and Noetherian Functions](https://www.math.purdue.edu/~gabriea/GV02.pdf), §2 and Theorem 3.4. In §5 of our proof the chain is globally defined on real space.
- M. Förster and D. Schleicher, [Parameter rays for the exponential family](https://arxiv.org/pdf/math/0505097), §2.1, Theorems 2.6(2c) and 3.7. Used only for the ray interpretation at potentials above the minimum.
- L. Rempe and D. Schleicher, [Bifurcation Loci of Exponential Maps and Quadratic Polynomials](https://arxiv.org/pdf/0805.1658), Conjecture 1. M. Aspenberg and W. Cui, [Perturbations of exponential maps](https://arxiv.org/pdf/2206.11093), Theorem 2 and Remark 3. Context for the original question.
- Z. Ye, Z. Chen and X. Zhao, [No Invariant Line Fields, Part I](https://hexagonmath.org/pdf/2612.05603v2), Theorem 1.2. L. Rempe, [Absence of invariant line fields and density of hyperbolicity for finite-type maps](https://hexagonmath.org/pdf/2612.07518v1), Theorem 1.8. December 2026 preprints, for scope and priority.
