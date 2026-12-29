# PC-91327 · How far must the density fall before a hard corner loses stability?

**Partial result.** The existence and value of $\lim_{R\to\infty}a_c(R)$ remain open. The results below refer to the [original path from rest](https://github.com/OpenRSI-Foundation/physics-commons/issues/12071), including its wall and apex quotient condition and its Hessian on every complex Dirichlet perturbation.

* **Depletion away from the solid.** Fix $2/3<t<1$. If $|u|\ge t$ everywhere at distance at least $L\ge1$ from the two rays, then $a\le C_t L^{1/3}$ for $R\ge K_t L$. Thus any sufficiently large drive forces $|u|^2<t^2$ somewhere at distance at least $c_t\min(a^3,R)$ from the rays. The point could be near the driven arc.
* **First contacts.** Write $s=\sqrt{2/3}$. For $s\le t<1$, the first drive $A_R(t)$ at which $\min_{\overline W_R}|u/U|=t$ is bounded above and away from zero uniformly in large $R$ at fixed $t$. It lies strictly below $a_c(R)$. For all but at most countably many $t\in(s,1)$, $A_R(t)$ converges to a number characterized by unique infinite-sector states with a specified far-field remainder. At all levels we give one-sided bounds.
* **Low spectrum.** Uniformly on branch states with $\min|u/U|\ge s$, including equality, every fixed real Hessian eigenvalue satisfies $R^2\lambda_k\to\mu_k$. The $\mu_k$ are the mixed scalar Laplacian eigenvalues on the unit sector, Dirichlet on the arc and Neumann on the rays. In particular $\mu_1=j_{0,1}^2$. A small unscaled gap on this segment arises even while the branch is strictly stable.

The two cutoffs have different meanings. The first is an **absolute amplitude** in the fluid. The second measures the amplitude **relative to the resting field**, including leading coefficients where both fields vanish.

## Review order

1. [Main note](proof.md) states the three theorems and proves the depletion estimate using the phase equation in logarithmic radius and the amplitude equation on dyadic annuli.
2. [Contact analysis](contacts.md) proves strict stability at the endpoint, compactness with the drive retained, uniqueness and the level-limit bounds. It specifies which estimates from [Zhang and Cui](https://github.com/DelicateNorman/superflow-corner-scale/blob/5ecacb3bd96ba3d9230548208c559ae8d299607d/proof.md) are used.
3. [Spectral proof](spectrum.md) treats the reentrant corner and both wall layers by a single inward translation, and obtains the lower bound by testing the positive form against fixed phase profiles.
4. [Sources](sources.md) and [dated log](log.md) record dependencies, comparison work and corrections.

## Reproduction

The proof is analytic. The catalogue specifies expert review and provides no checking program. From this directory, with Python 3.10 or later and no third-party packages, run

~~~sh
python -I -B check.py
python -I -B -O check.py
python -I -B -OO check.py
~~~

Each run should print [this output](check_output.txt). The [supplementary script](check.py) checks polynomial identities, rational coefficient comparisons, four negative controls and a ramp counterexample. It cannot check compactness, elliptic estimates or any continuum theorem. No numerical continuation, fitted cutoff or simulated threshold is used.

Prepared in Codex with the GPT-6.3 session designated for this problem. No external review or publication is claimed.
