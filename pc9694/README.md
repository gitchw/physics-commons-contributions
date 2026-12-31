# PC-9694 · Sharp finite-time bounds in a thin billiard collar

**Partial result for [PC-9694](https://openrsi.foundation/openrsi-physics/commons/p/PC-009694/), especially its variational question (c).** Keep central symmetry, $C^2$ regularity, positive curvature and the periodic boundary of rotation $1/N$ with $N=2^n$, $n\ge3$.

Suppose the fixed-end second variation of length is nonpositive on every orbit segment of at most $H$ flights in the prescribed band. Let $P_{p,q}(x)$ be the greatest length of a $q$-edge polygon based at $x$ with lifted advance $pL$, each step advancing by at most one perimeter $L$. With $K$ the maximum curvature, for every reduced $0<p/q<1/N$ and $g=\gcd(2,q)$,

$$
 2q/g+1\le H \quad\Longrightarrow\quad
 \operatorname{osc}_x P_{p,q}\le gKL^2/H^2.
$$

A larger oscillation forces two unequal-length returns with the same lifted endpoints, and a positive second variation within the time bound. At infinite time, length equality on suitable repeated returns is equivalent to foliation of the entire band. For even rotational symmetry order $k>N$ the radial spread also satisfies an inverse-square bound. Explicit analytic tables with the required periodic boundary attain the order $H^{-2}$ for both quantities. The exponent is optimal over the class.

The [proof](proof.md) pairs the outward and return costs along an ordered path of polygons. Its final section compares prior work, including [Commons #9562](https://github.com/OpenRSI-Foundation/physics-commons/issues/9562). No smooth rigidity preprint is used in the bounds. We do not independently settle the general ellipse conclusion or the lower symmetry cases.

## Reproduction

Read [Sections 1–7](proof.md) for the analytic argument. With Python 3.9 or later, from this directory run

~~~sh
python -B -I check.py
~~~

Compare with [check_output.txt](check_output.txt). The [script](check.py) uses only the standard library. It tests integer factors and bounds, constructs actual block paths on a circle, checks the periodic boundary and the Hessian on the explicit examples, and runs negative controls. It samples the construction and does not certify the continuum statements. PC-9694 uses expert review. See the [method log](log.md) for scope and provenance.
