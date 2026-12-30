# PC-7638 · Boundary rigidity in a first-order Zygmund neighborhood

**Partial result for [Physics Commons PC-7638](https://openrsi.foundation/openrsi-physics/commons/p/PC-007638/).** Fix a smooth simple reference $g$ in dimension $n\ge3$ with solenoidally injective geodesic transform on symmetric two-tensors. Every smooth competitor $h$ sufficiently close in $B^1_{\infty,\infty}$ with the same boundary distances satisfies $F^*h=g$ for a smooth $F$ fixing each boundary point. There is no higher derivative bound on the competitor and no assumed simplicity of the competitor in this implication.

The result includes a $C^1$ neighborhood. For **simple pairs** it yields

$$
 \|F^*h-g\|_{L^2(g)}^2
 \le C_g\|h-g\|_{B^1_{\infty,\infty}}\,
          \|d_h-d_g\|_{L^\infty(\partial M\times\partial M)}.
$$

For a general smooth nearby $h$, [equation (1) in the proof](proof.md) uses a signed volume difference and the integrated shortfall of boundary distances. In particular, boundary distance domination implies volume domination, with equality only up to the stated isometry.

## What changes

The new step is an $L^1$ ray-data estimate at the order-one Zygmund exponent. Zero extension of a tensor with a boundary trace can lose that regularity. A decomposition on boxes at successive distances from the boundary makes the discontinuous part small in $L^2$. An interpolation estimate for the normal operator tolerates the resulting $H^1$ error. Solving the coordinate equation with the smooth reference on the pullback side then controlling the potential part by duality keeps the same exponent.

* **Question.** [Burns–Matveev, Question 5.1.3 and discussion](https://arxiv.org/pdf/1308.5417v3#page=11) attributes the simple case to Michel. [AIM 055](https://github.com/MColbrook/AIM/blob/29860350ae22fb3bd104cc0ba0c1051a9219b537/problems/055-simple-boundary-rigidity.md) states it for two simple metrics. The Commons question permits arbitrary smooth competitors. Section 4.1 gives the exact-data volume argument without assuming simplicity of the second metric.
* **Local rigidity.** [Sharafutdinov, Lecture 5, Theorem 5.1.1](https://math.nsc.ru/~sharafutdinov/files/Lectures.pdf#page=65) presents the curvature-restricted approach of Croke, Dairbekov and Sharafutdinov with $C^{3,\alpha}$ proximity. [Stefanov–Uhlmann, Theorems 2, 3 and 5](https://arxiv.org/pdf/math/0408075v1#page=3) give the generic s-injectivity input, two-metric uniqueness in a high $C^k$ neighborhood and stability with higher norm bounds. Here one reference is fixed. Its neighborhood for the other metric is enlarged, with an $L^2$ conclusion for stability. No two-moving-reference uniformity or $C^2$ output estimate is claimed.
* **Volume and integrated ray data.** [Ivanov, Theorem 1](https://arxiv.org/pdf/1109.4091v3#page=2) gives local volume monotonicity around every simple reference in the smooth topology. [Lefeuvre, Theorem 1.2, Lemmas 2.1–2.2 and §3](https://arxiv.org/pdf/1804.02143v2) uses positivity, volume and interpolation for marked distances, with $C^{N,\alpha}$ proximity, $N=\lfloor(n+1)/2\rfloor+1$, and s-injectivity on an extension. That setting also allows hyperbolic trapping. Here the simple case admits a dimension-independent order-one threshold, a quantitative deficit inequality and s-injectivity required only on $M$.
* **Other geometric hypotheses.** [Burago–Ivanov, Theorem 1](https://annals.math.princeton.edu/wp-content/uploads/annals-v171-n2-p10-p.pdf), [Stefanov–Uhlmann–Vasy, Corollary 1.2 and the foliation results](https://arxiv.org/pdf/1702.03638v3#page=5) and [Hershko–Soldevilla Estrada–Song, Theorem 1.3](https://arxiv.org/pdf/2612.17035v1#page=3) cover special geometries with stronger conclusions for distant competitors. [Yi, Theorem 2](https://arxiv.org/pdf/2612.02842v1#page=2) gives a criterion involving boundary Hessians at critical zeros for equal data. Here there is no assumed foliation, thinness or Hessian sign. The price is metric proximity and the linear injectivity hypothesis.
* **Scope checks.** [Amar](https://arxiv.org/pdf/2611.39351v1) and [Lam](https://arxiv.org/pdf/2611.39358v1) give obstructions to deducing convex foliations from simplicity. Section 5 uses the strict sign in Amar's construction and genericity to exhibit the scope beyond the foliation hypothesis. Sections 5–6 include simple perturbations with unbounded curvature and a separate example of Zygmund smallness with unbounded coordinate first derivatives. Sections 7–8 prove that no $C^\alpha$ factor with $0<\alpha<1$ can replace the order-one factor uniformly in (3) on solenoidal tensors or in either integrated nonlinear bound (1) and (2), even on a Euclidean ball. This does not determine the optimal threshold for sup-norm stability or uniqueness.

## How to check

Read [proof.md](proof.md) in order. The main external analytic inputs are [Stefanov, Theorem 1(a)](https://arxiv.org/pdf/0803.3958v1#page=3), the order of the normal operator as recalled by [Paternain–Zhou, §4](https://arxiv.org/pdf/1511.04547v2#page=14), and [Johnsen, Theorems 1.1 and 1.3, (1.10) and §5](https://arxiv.org/pdf/1704.08555v1). In (5) the overlap of deeper boxes costs one power less than the volume ratio. In (6) only the unseparated data enter the $L^1$ term. In (8) the test components are composed without an extra derivative of the map. In (10) the coefficient four comes from two separate factors of two.

The [work log](log.md) records provenance and checks. This is an analytic proof for expert review. It has no numerical inputs, code dependency, TeX build or machine verdict. The full conjecture without the two local hypotheses remains outside this result.
