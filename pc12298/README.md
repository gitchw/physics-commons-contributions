# PC-12298 · What can the microscopic boundary predict?

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012298/) · [Proof](proof.md) · [Work log](log.md)

For fixed sufficiently weak crossing bonds, the **best linear prediction** of an area-weighted height pairing from all the bonds crossing a finite region's boundary has a limiting mean-square error equal to the Dirichlet Green quadratic form. This includes mesh-dependent predictors that use individual boundary occupations. The full conditional mean can improve on this prediction. One number measures whether that improvement matters for the Gaussian limit.

## Setting

Take the periodic square-cell model of [Giuliani, Renzi and Toninelli](https://arxiv.org/pdf/2207.10428v2) with their two-simple-zero planar hypothesis, and a bounded convex domain approximated by whole cells as in §1. Sample the cut occupations $b$ from the plane Gibbs law. For each fixed $b$, resample the interior by its own weighted perfect matching law and center the height by **that law's mean**. The boundary anchor is fixed. The macroscopic profile is affine with the slope selected by the plane law. When applying this to the problem we restrict to slopes in the specified liquid region.

For a bounded source $f$, write $\overline C_\epsilon(f)$ for the mean over $b$ of the fixed-cut variance of the area pairing at cell mesh $\epsilon=ma$. Set $Q_D(f)=\langle f,(-\nabla\cdot A\nabla)_D^{-1}f\rangle$ with zero Dirichlet conditions. The matrix $A$ is determined by the plane increment asymptotics in equation (1) of the proof.

| Result | Scope |
|---|---|
| $\overline C_\epsilon(f)\le Q_D(f)+O(\sqrt\epsilon)\Vert f\Vert_\infty^2$ | Averaged fixed-cut covariance, including nonzero integral tests. Theorem 1 also gives a pointwise boundary bound, tightness and deterministic selections. |
| Optimal linear prediction error tends to $Q_D(f)$ | Theorem 4. Equations (23)–(24) isolate exactly the further improvement from nonlinear prediction. |
| $\overline C_{1/N}(1)\to Q_{(0,1)^2}(1)$ on the unit square is necessary and sufficient | Theorem 2. The target is convergence of the conditional laws in probability over the cut to the $A$-Dirichlet GFF in all the indicated domains. The proof uses translated squares, Wick coefficients and removal of partial diagonals. |
| One side gives vanishing predictive information about the linearly corrected residual | Theorem 3 for a reflection-symmetric family, including explicit cells containing $K_{3,3}$. The squared conditional prediction norm is $O(\sqrt\epsilon)$ for a fixed bounded source. |

The scalar condition remains open. So does the thermodynamic identification $A=D^2\sigma(s)$. If the proposed covariance holds for typical cuts at this slope with positive definite Hessian $B$, §7 shows that $B-A$ must be positive semidefinite. The comparison does not address arbitrary prescribed boundaries or varying slopes.

## Relation to previous work

[Giuliani's Open Problem 6](https://arxiv.org/pdf/2110.09372v2) asks for the weakly nonplanar version of Open Problem 4. The plane inputs of [GRT](https://arxiv.org/pdf/2207.10428v2) concern increments and plane tests of integral zero. The finite-volume conclusions here separate the conditional variance, the error of a boundary integral and the best possible linear error. Section 8 adapts a one-sided idea from [the finite-domain six-vertex paper](https://arxiv.org/pdf/2610.07454v1). Section 10 treats the planar pressure needed for local moves, with [Kenyon, Okounkov and Sheffield](https://arxiv.org/pdf/math-ph/0311005) as background. See §11 for precise attribution.

## Exact finite check

The proof is analytic. From this directory run the following with standard Python 3.

~~~text
python -B check.py
~~~

Compare with [check_output.txt](check_output.txt). This supplementary check uses an $8\times8$ grid of vertices in four $4\times4$ cells with the extra-edge pattern of §8. Black means even coordinate sum. East, west, vertical and extra weights are respectively 289, 256, 272 and 1. These rational weights are for the finite check only. Two independent fair bits select pairs of occupied outward bonds at the bottom and right sides, as specified in the code. All other outward occupations are zero. This artificial four-cut distribution is used only to test finite identities.

The recursion pairs the smallest remaining vertex with each possible remaining neighbor once. Integer sums track the partition function, the first two moments of the central increment and the first two moments of the difference between two paths. Positivity of the weights makes zero squared path difference conclusive for all completions. The program detects a reversed sign and rejects equality of linear and full prediction errors in this example. The squared mixed coefficient of the two cut bits is the exact difference. No large-mesh extrapolation or official checker is used.
