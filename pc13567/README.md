# One Schur coefficient and rigidity at c₄ = 25/24

Partial result for [Physics Commons PC-13567](https://openrsi.foundation/openrsi-physics/commons/p/PC-013567/), the frozen rank-one IV* theory with Q = 1.

**Result.** Under the hypotheses below, an even Schur field of weight 5/2 forces c₄ ≥ 25/24. At equality the entire conformal vertex algebra must be the Feigin–Tipunin doublet A(4). Hence at the frozen value a positive coefficient of q^(5/2) in the signed Schur index suffices. It excludes W(4), fixes that coefficient to 2 and determines the full index. Positivity at t^(5/2) in a physical Hall–Littlewood trace is also sufficient.

**Hypotheses.** We use a positive-energy Schur algebra with one vacuum, c = −12 c₄ < 0, the good R filtration, graded unitarity and the usual Schur spin grading. Through weight 4 the only even states of R ≤ 1 are the vacuum, one stress tensor and its derivatives. There are no even Higgs chiral states at 3/2, 2 or 5/2. The [precise statement and proof](proof.md) allow additional states of either parity away from these restrictions and assume no finite generating set.

**Prior work and advance.** Deb, Meneghelli and Rastelli [D] identified the candidates. Jiang [J, M] proposed the gauging and A(4) index and already reported a refined comparison through q²⁰. The advance is a sum rule for residual exchanges of weights 3 and 4 in a four-point function, followed by a proof that no extra fields can occur at equality. This turns the sign of one coefficient into a uniqueness criterion independently of conjectured RG monotonicity.

**Application and limit.** Two exact computations of a [specified projection of Jiang's gauge letters](gauging.md) give 1 + u¹⁶ + 2u²⁰ through degree 20 for p = u² and q = t = u⁸. To apply this to the proposed four-dimensional theory one needs the gauging, enhancement, charge map with no accidental mixing and the indicated continuation to compute its Schur trace. Four-dimensional existence and this physical identification remain open here. The calculation alone does not establish an all-orders gauge identity.

## Reproduction

In this directory run `python -B check.py` with ordinary Python 3 and assertions enabled. Only the standard library is used. The script checks the anomaly traces, Virasoro descendants, rational crossing including inconsistent inputs, modes, character expansions through q⁴⁰ and both gauge calculations with a deliberately truncated negative control. Compare with [check_output.txt](check_output.txt), recorded with LF endings. These are local checks of the arithmetic. The official review is by experts. See the [method log](log.md) for scope, chronology and corrections.

## Sources

- [B] Beem et al., [Infinite Chiral Symmetry in Four Dimensions](https://arxiv.org/abs/1312.5344), §4 on the chiral algebra index.
- [G] Arabi Ardehali, Beem, Lemos and Rastelli, [Graded Unitarity in the SCFT/VOA Correspondence](https://arxiv.org/abs/2507.23781), v2, §§2–3 and Table 1. These are the physical positivity inputs and the earlier Virasoro bound.
- [F] Feigin and Tipunin, [Characters of coinvariants in (1,p) logarithmic models](https://arxiv.org/abs/0805.4096), §2.1 on the doublet.
- [D] Deb, Meneghelli and Rastelli, [The Nilpotency Index for 4d N=2 SCFTs](https://arxiv.org/abs/2503.05975), v2, §4.7, candidates, OPE, character and the RG conjecture.
- [J] Jiang, [Emergent N=3 and Frozen N=2 SCFTs from N=1 Gauge Theory](https://arxiv.org/abs/2610.09504), Table 1, §§2–4. Source of the gauge proposal and the original parent integral.
- [M] Jiang, [Higgsless Lagrangian SCFTs, VOAs, and Macdonald indices](https://arxiv.org/abs/2612.41694), §2.2 and §7. The proposed frozen series and reported finite comparison appear at (176)–(178).
- [P] Related Physics Commons [issue 7156](https://github.com/OpenRSI-Foundation/physics-commons/issues/7156), PC-13564, [fixed proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/b0847c004008763fa7f46f233ada242080e94f9e/pc-13564/proof.md), §§4 and 6.1. Methodological comparison with a distinct nilpotency-two problem.
- For the geometry see Argyres, Lotito, Lü and Martone, [Expanding the landscape of N=2 rank 1 SCFTs](https://arxiv.org/abs/1602.02764). Also checked the problem's contextual references [2607.08813](https://arxiv.org/abs/2607.08813) and [2612.28698](https://arxiv.org/abs/2612.28698).
- Recent literature screened for overlap includes [2609.02437](https://arxiv.org/abs/2609.02437), [2612.28691](https://arxiv.org/abs/2612.28691), [2612.44830](https://arxiv.org/pdf/2612.44830), [2612.47014](https://arxiv.org/abs/2612.47014), [2612.47226](https://arxiv.org/pdf/2612.47226) and [2603.29829](https://arxiv.org/pdf/2603.29829).
