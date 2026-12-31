# PC-91578 · An upper bound of 4.475 for the normalized void threshold

For closed unit-volume Poisson obstacles in $\mathbb R^d$, the [proof](proof.md) gives

$$
\Phi_p(d)\le \frac{179}{40}d
\qquad\text{for all sufficiently large }d.
$$

At this intensity the probability of a vacant path from zero to distance $s$ is at most $\exp(-cds)$ for some absolute $c>0$ and all sufficiently large $d,s$, with lengths measured in units of $r_d/\sqrt d$.

This is a **partial result** on [Physics Commons PC-91578](https://openrsi.foundation/openrsi-physics/commons/p/PC-091578/), proposed in [issue 15747](https://github.com/OpenRSI-Foundation/physics-commons/issues/15747). Charbonneau and Michelen, [On the critical value of void percolation in high dimensions](https://arxiv.org/abs/2611.07196), [Remark 2 and Appendix A](https://arxiv.org/pdf/2611.07196), give coefficients $1/2$ and $5$. Together with their lower bound, the result confines all subsequential limits to $[1/2,4.475]$. It leaves convergence open. The estimate near $3.40$ discussed in their Section VI is a numerical extrapolation.

The proof selects successive groups of path points by last exits from unions of balls. It controls overlap by fixing a bounded number of projections in a nearest-point count. For each step it then bounds the volume of directions that could cause large overlaps with earlier points.

## Verification

The problem is reviewed by experts. To verify the scalar inequality in Section 4 of the proof, run from this folder with Python 3.9 or later.

```sh
python -B verify.py
```

[verify.py](verify.py) uses the standard library and requires no input files. Its [output](check_output.txt) gives a total upper bound of 4.471825387 for the exponent costs, below 4.475. Five invalid cases are rejected. The cost bound uses the density coefficient 4.475 throughout. It is not itself a bound of 4.471825387 on the normalized threshold.

See the [methods log](log.md) for the source checks, exploratory calculations and verification. OpenAI Codex assisted with the mathematics, software, review and writing.
