# PC-13040 · A quantitative partial converse to the Greene–MacKay criterion

For a minimizing $p/q$ orbit let $G$ be its largest angular spacing. Measure $K$ by dividing the largest upper-right entry of $Df^q$ on that orbit by the smallest. Both entries are positive. With the usual residue $R=(2-\operatorname{tr}Df^q)/4$, put $\epsilon=(1+\operatorname{arcosh}(1+2|R|))/q$.

The [proof](proof.md) gives a uniform bound for fixed map and bounded rotation interval,

$$
G\le\epsilon\exp(C K^{3/2}).
$$

Under the [problem's mean-residue hypothesis](https://openrsi.foundation/openrsi-physics/commons/p/PC-013040/), $\epsilon_j\to0$. **The absence of an invariant circle forces $K_j$ to grow at least as fast as $(\log(1/\epsilon_j))^{2/3}$** on the selected convergents. A bounded subsequence of $K_j$ even gives a $C^1$ invariant circle with $C^1$ conjugacy to the rotation. There is no arithmetic restriction beyond irrationality.

The result uses the global positive twist convention and applies to real-analytic maps including the standard map. It allows degenerate minimizing orbits. The trace alone has not been shown to control $K_j$, so the general converse remains open.

## Method and prior work

The full return matrices control the range of a positive Jacobi solution over a finite interval. Minimality at both signs of a trial variation bounds the third derivative of the action there. Comparing the spacings divided by the Jacobi solution against a weighted affine function then bounds the sum of spacings from below in terms of the largest one.

[Meiss, §§VI–VII](https://chaosbk.physics.gatech.edu/library/Meiss92.pdf) describes the ordering and gap geometry. [MacKay](https://doi.org/10.1088/0951-7715/5/1/007) (abstract consulted), [Falcolini and de la Llave](https://www.academia.edu/9970962/A_rigorous_partial_justification_of_Greenes_criterion) and [Fox and Meiss, §2](https://arxiv.org/pdf/1205.6143) give background on the earlier criterion and its partial justifications. [Arnaud and Berger, Theorem 3](https://arxiv.org/pdf/1411.7072) exclude a circle for large mean residue. The estimate here addresses existence from small mean residue with a second observable on the very same periodic orbits.

Wang's [smooth invariant-graph construction](https://arxiv.org/pdf/2611.16294) and [Jacobi-field constructions](https://arxiv.org/pdf/2612.10294) provide context for the difficulty at zero exponent. In particular, Proposition 7.5 of the latter rules out real analyticity of its deformation. The present argument uses a finite-interval inequality and does not transplant a smooth perturbation into the analytic category.

## Reproduction

The [log](log.md) records the source review and the scope of the checks. Read the proof for the theorem. For an independent check of finite identities run the following from this directory using Python 3 with its standard library.

```text
python -B -S verify.py
```

Compare the output with [check_output.txt](check_output.txt). The [script](verify.py) uses rational arithmetic. It checks the return matrices for two explicit analytic generating functions, the mixed Hessian and cubic polarization on a separate finite polynomial example, and four intentional failures. There is no official checking program. Finite examples do not verify the limiting assertion.

### Exact fixtures

Set $\phi(x)=x+\sin(8\pi x)\cos(2\pi x)/(32\pi)$, which has positive derivative and fixes the quarter-grid. Write

$$
S(x,X)=\tfrac12(\phi(X)-\phi(x)-1/4)^2+V(\phi(x)).
$$

For the first example take $V=0$. For the second, set $(m_0,m_1,m_2,m_3)=(2,3,4,3)$, $k_i=m_i+1/m_{i-1}-2$ cyclically, and

$$
V(t)=\frac{1-\cos(8\pi t)}{(8\pi)^2}
\sum_{i=0}^3 \frac{k_i}{16}
\left|\sum_{l=0}^3 e^{2\pi \mathrm{i}l(t-i/4)}\right|^2.
$$

Both choices of $V$ are nonnegative. The lift $x_i=i/4$ has zero action and is minimizing. In both examples $-S_{12}=\phi'(x)\phi'(X)>0$ and the twist is global. Orthogonality on the grid gives $V''(i/4)=k_i$ for the second example. There the straightened Jacobi equation has a solution with successive ratios $m_i$, giving multiplier 72. At the grid $\phi'(i/4)$ runs through $5/4,1,3/4,1$. The two fixtures therefore test phase variation both with and without distinct multipliers.
