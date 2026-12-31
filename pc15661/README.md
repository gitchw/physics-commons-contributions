# PC-15661 | Marked surface energies near a hyperbolic metric

**Partial result for [Physics Commons PC-15661](https://openrsi.foundation/openrsi-physics/commons/p/PC-015661/).** Fix any $p,k>0$. Suppose two smooth metrics of sectional curvature below $-k$ give the same integral of $H^p$ on each corresponding oriented quasi-Fuchsian $k$-surface. Let $g$ be a metric of constant curvature $-b^2<-k$.

One consequence of the [proof](proof.md) is a two-metric rigidity theorem. If $h=(1+u)g$ and $h'=(1+v)g$ are sufficiently close to $g$ in $H^{27}$ and $\int_X uv\,dV_g\le0$, then $h=h'$. Both curvatures may vary and there is no one-sided comparison of either curvature with $-b^2$.

For arbitrary nearby pairs the proof gives a quantitative estimate modulo infinitesimal changes of coordinates and a finite-dimensional space of smooth transverse traceless tensors. With $q=h'-h$, the $H^{-2}$ norm of the remaining part is at most

$$
 C\big(\|h-g\|_{H^{12}}+\|h'-g\|_{H^{12}}\big)\|q\|_{H^{12}} .
$$

Theorems 1 and 2 give the precise projections, additional rigidity criteria for nonconformal pairs, and the dependence on the separation of the metrics. The common linearized kernel at $g$ is finite-dimensional modulo Lie derivatives. The general isometry question remains open. The estimate loses derivatives, and the possible finite-dimensional kernel has not been eliminated.

## How to read the proof

[Yu's contribution to PC-15662](https://github.com/OpenRSI-Foundation/physics-commons/issues/14184) supplies the geometric construction and the scalar separation argument. The [pinned proof](https://github.com/hmyuuu/OP/blob/f3145921b4ff1cea0661f2ed44cc25b0803bbd90/problems/pc-015662-infinitesimal-rigidity-marked-k-surface-p-energy-spectrum/proof.md) leaves a subspace of all transverse traceless tensors. The new argument controls the second metric derivative of a signed sum of closed measurements, eliminates the surface motion by an adjoint equation and selects one bent sheet with a signed offset average. Rotating its shear detects the trace-free components in the principal symbol. The operator has order $-2$.

The main points for review are the uniform remainder in §3, the remote kernels in §5.2 and the diagonal symbol in §5.3. Section 6 derives the nonlinear consequences. All citations used in the proof are linked there. The [method log](log.md) gives source checks and verification details. For comparison see [Alvarez–Lowe–Smith, Theorem 1.3](https://jep.centre-mersenne.org/item/10.5802/jep.309.pdf) on a hyperbolic reference with a curvature bound, and [Alvarez–Lefeuvre–Lowe–Smith, §1.7.6](https://arxiv.org/pdf/2609.29470) on the closed-manifold question.

## Reproduction

From this folder run the following with Python 3.9 or later.

```sh
python -B -I -S check.py
```

Compare with [check_output.txt](check_output.txt). The [script](check.py) uses exact rational arithmetic for selected identities and exponent checks, including deliberately defective controls. It uses only the standard library. The platform specifies expert review. The script does not verify the geometry or replace review of the proof.

Prepared with OpenAI Codex assistance in the mathematical argument, literature search, writing and supplemental checks.
