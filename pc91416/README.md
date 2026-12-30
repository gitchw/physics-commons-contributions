# PC-91416 · Symmetry at large rotation in a length-limited magnetic lens

For every fixed $\lambda>\tfrac12 e^{-\pi/2}$, the symmetric and unrestricted infima converge to the same value $f(\log(2\lambda))$. The proof also gives this value as a lower bound for each feasible finite-angle lens. There is no claim of exact symmetry at finite angle or of a particular convergence rate.

[Read the proof](proof.md) · [Work log](log.md) · [Check output](check_output.txt)

## What changes relative to the proposal

- [Xinglang Zhang and Zhiqing Cui, #14029](https://github.com/OpenRSI-Foundation/physics-commons/issues/14029) and their [fixed analysis](https://github.com/DelicateNorman/long-rotation-lens/blob/6661d58ff0283b354d31a6a241e613743ae1e718/proof.md) give the geometric threshold, both limiting formulas, and agreement for $\lambda\ge D/2$. Their (24) defines the entrance value $f$. Their (27) makes its convexity decisive for the remaining budgets.
- The new step is to prove convexity. Sections 1–3 turn the entrance cost into an energy with decreasing potential, select a monotone relaxed minimizer, and prove a common saturated arc and an inverse slope bound. Section 4 averages $xv^4$ at equal $r=bh/v$. The length inequality follows by integrating a cumulative comparison against a decreasing multiplier.
- Sections 5–6 return to the exact entrance conditions and apply the proposers' length estimate and terminal family. This covers the entire open interval below $D/2$ without invoking their unconstrained expansion. The five trial checks below concern the proposers' existing bounds and carry no novelty claim.

The authoritative model is [Physics Commons PC-91416](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91416). The [public problem shard](https://openrsi.foundation/openrsi-physics/data/commons/p/4570.json) contains entry PC-091416. For the rotation, ray equation, imaging and Scherzer coefficient see [Khan and Jagannathan](https://arxiv.org/pdf/2009.13943v2), (71), (79), (81), p. 28 and (146).

## Reproduction

The problem is designated for expert review. The theorem is analytic and independent of all scripts here. Run the following in this directory with Python 3.13 and SymPy 1.14 for the first script. The other two need only the standard library. The data argument in the last command is the unmodified [trials.json](https://raw.githubusercontent.com/DelicateNorman/long-rotation-lens/6661d58ff0283b354d31a6a241e613743ae1e718/trials.json) of Zhang and Cui, saved separately. The script verifies its SHA-256 digest. No third-party program needs to be run.

~~~text
python -B -I -X utf8 check.py
python -B -I -X utf8 baseline.py
python -B -I -X utf8 audit_trials.py trials.json
~~~

- **check.py** checks algebra in the energy change, obstacle argument, mixture, length inequality and terminal family, including five intentionally false identities.
- **baseline.py** integrates the proposers' (11) and (15) by classical fourth-order Runge–Kutta, starting one step from zero with the limiting value and limiting initial integrands. Mesh refinement is only a numerical check of the reported orientations. It gives no certified error estimate for the constants.
- **audit_trials.py** independently bounds $Xe^{-2t_*}/2$ and $J_0$ for the five existing rational trials using Taylor expansions and rational arithmetic. The [original checker](https://raw.githubusercontent.com/DelicateNorman/long-rotation-lens/6661d58ff0283b354d31a6a241e613743ae1e718/verify.py) instead uses validated complex integration. Both checks concern strict upper bounds on limiting costs. Seven negative controls cover an impossible budget, an impossible cost, knot order, field cap, early hit and two violations of the Taylor-domain bounds.

## Error bound for the independent trial audit

On one affine piece let $w\in[0,1]$, $x=x_0 U$, $U=1+\delta w$, $R=r_0+\Delta r\,w$, $L_1=1+R^2$, and $Y=(v/v_0)^4$. Here $v_0$ is the speed at the start of the piece. Let $j$ be the piece's doubled cost divided by $v_0^4$. With derivatives in $w$, the equations are

$$
\begin{aligned}
U L_1 Y'&=-4\delta R^2Y,\qquad Y(0)=1,\\
U L_1 t'&=\delta R,\\
L_1 j'&=x_0\delta Y\left[(U L_1\Delta r/\delta-R^3)^2+2R^4+R^2\right].
\end{aligned}
$$

These follow from (1) and the original density in the proof. Coefficient matching over the rationals gives terms through degree 64 for $Y,t',j'$. The script checks $0<\delta\le1/5$, $x_0\le100$, $|\Delta r|\le\min(1/10,\delta)$ and the cap and hit conditions at the knots. These last inequalities on $R$ and $x$ extend along each real affine segment.

On the complex disk $|w|\le2$ we have $3/5\le|U|\le7/5$, $|R|\le6/5$ and $|L_1|\ge\operatorname{Re}L_1\ge1-|\operatorname{Im}R|^2\ge24/25$. Hence the equations are analytic there and $|Y'/Y|\le2$. Integration along radii gives $|Y|\le e^4<81$. Using $|L_1|\le61/25$ in the numerator gives $|t'|,|j'|<10^6$ as well. By Cauchy's coefficient bound, each discarded tail on $[0,1]$ is at most $10^6\,2^{-64}$, including after integration.

The initial saturated part ends at $x=1/2$. The alternating arctangent series gives the angle there within its next term, and the doubled cost is $\arctan x-x/(1+x^2)$. The code rounds angle down, fourth powers of speed and cost up, on a grid of spacing $2^{-80}$. It adds the hit contribution and uses a positive Taylor partial sum for a lower bound on $e^{2t_*}$. The final decimals are rounded upwards. The strict margins allow the zero-field endpoint adjustment in §5 of the proof.

## Scope and background

The comparison concerns the given one-polarity axial model with first imaging and unit absolute magnification. [Sugiura and Suzuki (1943)](https://www.jstage.jst.go.jp/article/pjab1912/19/6/19_6_293/_pdf), pp. 294 and 302, discuss high magnification and a residual in the minimum condition. Their [follow-up](https://www.jstage.jst.go.jp/article/pjab1912/19/9/19_9_544/_pdf/-char/en) discusses regularity. [Al-Obaidi (2026)](https://www.sciencedirect.com/science/article/abs/pii/S0304399126000744) describes a cosine approximation in the abstract. [Issue #11179](https://github.com/OpenRSI-Foundation/physics-commons/issues/11179) concerns small angles without the length cap. None of these background comparisons supplies the convexity argument.

OpenAI Codex (gpt-6.3-astra, xhigh) assisted with research, proof development, verification and writing. The work log records methods and results. It is not a session transcript.
