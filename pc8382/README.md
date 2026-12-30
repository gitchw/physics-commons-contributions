# PC-8382 | Sharp thresholds for regular billiard returns

For a planar billiard trajectory with $n\ge5$ flights, let $L$ be its length, $\theta_i$ the angle to the inward normal and $\kappa_i$ the signed curvature toward that normal. Define

$$
F_n=2L\sum_{i=0}^{n-1}\frac{\max(\kappa_i,0)}{\cos\theta_i}.
$$

The sharp threshold is **8 for odd $n$ and 27 for even $n$**.

- Below the threshold, a fixed point cannot have identity derivative. On compact regular regions where all fixed points satisfy this strict inequality, the Liouville measure of $d(B^n x,x)\le\epsilon$ is $O(\epsilon)$. Equation (3) in the [proof](proof.md) gives the coefficient for continuous weights.
- At or below the threshold, the exact fixed set is contained in countably many smooth curves. This applies to repeated orbits, nonconvex tables and different boundary components.
- At equality, for every prescribed least period $n\ge5$, a smooth example has an isolated fixed point with displacement comparable to distance from that point raised to $n-1$. Its local near-return measure is asymptotic to a positive constant times $\epsilon^{2/(n-1)}$. This prevents increasing the threshold for the linear estimate.

The argument optimizes the second variation over the distances and positive curvatures of the contacts. It then constructs extremal polygons and prescribes higher Taylor coefficients at their vertices. All general claims are proved analytically in [proof.md](proof.md).

## Relation to the question

[Physics Commons PC-8382](https://openrsi.foundation/openrsi-physics/commons/p/PC-008382/) asks whether each regular fixed set of an iterate from five onward has measure zero on every smooth planar table. The all-period statements of [Peng and Wu, Theorem A](https://hexagonmath.org/pdf/2612.02351v2) and [Hu, Huang and Zou, Theorem 1.1](https://arxiv.org/pdf/2612.30032) cover that question. We claim a quantitative refinement on a specified part of the section, with sharpness at each period. We give no separate proof of unrestricted nullity. The comparison with earlier return estimates and jet perturbation results is in Section 7 of the proof.

## Reproduction

From this directory, with Python 3.9 or later and no additional packages, run

~~~sh
python -B verify.py
~~~

Compare stdout with [check_output.txt](check_output.txt). This is an illustrative check, independent of any platform verifier. See [log.md](log.md) for the work record.

The script uses a rational pentagon and hexagon with the gap totals of the theorem, allowing a common rescaling. They are alternative examples to the cyclic polygons in Section 5. For incoming and outgoing unit directions $u_-,u_+$ it parametrizes each patch by

$$
P+Vt+W\sum_{j=2}^n b_j t^j,\qquad V=u_++u_-,\quad W=u_+-u_- .
$$

The power $2\kappa/c$ equals $8b_2/|V|^2$. The program checks supporting tangents, lengths, powers and the linearized return. It expands unit directions by matching the square of the length series and solves the exact tangential reflection law coefficient by coefficient. At degree $m-1$, varying $b_m$ changes the local stationarity equation by $-m|W|^2 t^{m-1}$ times the variation, to that order. The code propagates this correction by the distance Hessian, solves for the coefficients and replays the nonlinear reflection equations. The test of the final jet uses $n$ distinct slopes to determine homogeneous polynomials through degree $n-1$. A rational polynomial gcd and the direction at infinity exclude common projective roots of the leading pair.

Negative controls change a cubic coefficient, reverse a curvature and duplicate a projective direction by symmetric splitting. The finite tests establish neither a global estimate nor a general upper bound on return order.
