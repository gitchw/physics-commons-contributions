# PC-8769 · Planar curvature beyond exponential moments

**Partial result for expert review.** On the square lattice with i.i.d. atomless nonnegative edge times, consider the moment condition

$$
\mathbb E\exp\!\left(\frac{b\tau}{\log^\beta(e+\tau)}\right)<\infty,
\qquad b>0,\quad 0<\beta<1/4.
$$

The proposed extension of the planar argument gives $0<c\le g''(t)\le C$ on $[-1,1]$ for $g(t)=\mu(1,t)$. For any two points on the unit sphere of $\mu$ it gives

$$
1-\mu((1-\lambda)z_1+\lambda z_2)
\ge c_F\lambda(1-\lambda)\mu(z_1-z_2)^2
\qquad(0\le\lambda\le1).
$$

For a concrete law beyond the exponential-moment range, take survival probability $\exp[-2t/\log^{1/8}(e+t)]$. Every positive exponential moment is infinite. The argument does not cover all atomless laws or dimensions above two.

### What to review

The [proof](proof.md) is a modification of the pinned planar manuscript. **The curvature conclusion is conditional on the cited unchanged arguments of that work**, particularly the multiscale response comparison. The published Lean statements require a positive exponential moment. This extension has no Lean certification.

- Sections 2–4 derive asymmetric concentration and a lower large-deviation rate estimate with secant slope at most $C(\log\log s)/(\log s)^{1/4}$ near zero. They prove that the contact count still beats the loss in the local upper tail.
- Sections 5–7 cover the integrated shift, the two choices of shift length, and the dependence of the subsequent proof on the moment condition. Section 7 isolates the comparison needed in the final step.
- Section 8 derives the quadratic chord inequality, using the corrected second-difference normalization. Strict convexity alone would not give this conclusion.

### Sources and versions

- [Physics Commons PC-8769](https://openrsi.foundation/openrsi-physics/commons/p/PC-008769/) and [Auffinger, Damron and Hanson, Question 11](https://arxiv.org/pdf/1511.03262#page=31) specify the target.
- [Fluctuations and curvature in planar first-passage percolation](https://hexagonmath.org/2612.02098v1), contributed by Scott Armstrong. All line numbers refer to the [pinned TeX manuscript A](https://github.com/scottnarmstrong/FPP-fluctuations/blob/963cdb40fa18cdf38e3c0b30d5dfa6d30d15770d/paper/planar/planar.tex). See the [project description](https://github.com/scottnarmstrong/FPP-fluctuations/blob/963cdb40fa18cdf38e3c0b30d5dfa6d30d15770d/README.md), [findings](https://github.com/scottnarmstrong/FPP-fluctuations/blob/963cdb40fa18cdf38e3c0b30d5dfa6d30d15770d/lean/ledger/PLANAR-FINDINGS.md) and [formalization differences](https://github.com/scottnarmstrong/FPP-fluctuations/blob/963cdb40fa18cdf38e3c0b30d5dfa6d30d15770d/lean/ledger/PLANAR-DEVIATIONS.md).
- The two formalized results are [the slope-cost statement](https://github.com/scottnarmstrong/FPP-fluctuations/blob/963cdb40fa18cdf38e3c0b30d5dfa6d30d15770d/lean/FPPFluctuations/Frozen/Curvature/ContDiffTwoSlopeCostOfUseful.lean) and [the curvature statement](https://github.com/scottnarmstrong/FPP-fluctuations/blob/963cdb40fa18cdf38e3c0b30d5dfa6d30d15770d/lean/FPPFluctuations/Frozen/Curvature/CurvatureLimitShapePosHolderOfUseful.lean). For comparison, the [Armstrong and Bou-Rabee atomless theorem](https://github.com/nitromannitol/FPP-Geodesics/blob/e1b4f220daaa9cf67076b3b51f465a9dd7a10e48/AhlbergHoffman/Strict/Statements/Main/StrictConvexShapeNormOfNoAtoms.lean) concludes strict convexity.
- The [methods log](log.md) records the scope of the literature check, unsuccessful approaches and local tests. OpenAI Codex developed and wrote this argument with AI assistance throughout.

### Reproduction

There is no official checking program. Run the finite checks from the folder containing [check.py](check.py) with Python 3 and its standard library.

```text
python -B check.py
```

To reproduce [check_output.txt](check_output.txt) including the source index, provide a byte-for-byte copy of the [raw pinned manuscript](https://raw.githubusercontent.com/scottnarmstrong/FPP-fluctuations/963cdb40fa18cdf38e3c0b30d5dfa6d30d15770d/paper/planar/planar.tex) as the optional argument.

```text
python -B check.py planar.tex
```

The source file is read only and is not distributed here. The script checks rational examples and negative controls, the source digest and the line numbers of explicit references. It cannot establish that all implicit uses were identified or prove the mathematical claims.
