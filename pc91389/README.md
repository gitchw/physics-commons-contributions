# PC-91389 · How large could the critical survival probability be?

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091389/) · [Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13665) · [Proof](proof.md)

**Partial result.** In the square-lattice model with Poisson counts and no added seed particle, the possible jump $J(t)=\theta_t(\lambda_c(t))$ admits an explicit upper bound for every fixed lifetime $t>0$. The bound compares $J(t)$ with ordinary bond survival at a specified parameter. For short lifetimes that parameter is $1/2+(3\log 2/32)t+O(t^2)$, giving $J(t)=O(t^\alpha)$ for some $\alpha>0$. The question whether $J(t)=0$ at every positive $t$ remains open here.

Let $L=\log 2$ and $\rho=1-t/(e^t-1)$. The proof also gives

$$
(1-e^{-t})\lambda_c(t)\le \frac{4L}{1+\rho/4}
$$

and places the liminf and limsup of $\lambda_c(t)-4L/t$ in $[L/4,L]$ as $t\downarrow0$. The first inequality strictly improves the first-jump bound of [Mönch and Klippel, equation (5.8)](https://arxiv.org/pdf/2609.29699v2). The second quantifies the correction beyond their leading term.

The argument changes the Poisson intensities of complete walks while keeping track of first exits from a random set of sites. Removing and restoring every walk visiting a boundary site gives a local comparison for activation probabilities. This accounts for shared trajectories and leaves the origin out of the lower estimate that needs a previous arrival. [Proof and references](proof.md) give the precise constants, the derivation and the relation to [Angel et al., Conjecture 1.10](https://arxiv.org/pdf/2512.06640v3).

## Three fixed lifetimes

Here $p_b$ is the comparison parameter in (1) of the proof. The last column gives an upper bound on $p_b$. The bound on $J(t)$ is the bond survival function evaluated at that parameter.

| $t$ | Bounds on $\lambda_c(t)$ | Upper bound on $p_b$ |
|---|---|---|
| $1/10$ | $(27.6157,28.7816)$ | $0.513678$ |
| $1/100$ | $(277.4054,277.9932)$ | $0.500731$ |
| $1/1000$ | $(2772.7593,2773.2859)$ | $0.500066$ |

## Finite verification

From this directory run

```sh
python -B check.py
```

The script uses only the Python standard library. It tests (4) on a three-site, two-step example by two independent evaluations of the derivatives over 8192 grouped path configurations. It also checks the table with outward-rounded rational intervals, a positive Taylor series with a geometric tail for the exponential and the series for twice the inverse hyperbolic tangent of $1/3$ for $\log 2$. The negative tests change a derivative factor and tighten two numerical enclosures beyond the proved bounds.

[Expected output](check_output.txt) · [Public work log](log.md). The problem is evaluated by expert review. The argument for the infinite system is analytic. The finite tests have no role as a substitute for that argument.
