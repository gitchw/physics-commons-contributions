# PC-4679 · How far is an exact binary collision by time T?

**Partial result for [Physics Commons PC-4679](https://openrsi.foundation/openrsi-physics/commons/p/PC-004679/).** Fix any positive masses and designate a pair. On a set of positive volume in the twelve-dimensional spatial center-of-mass phase space, the distance in initial data to a first forward collision of that pair by physical time $T$ is
$$
T^{-3/2+o(1)} .
$$
The upper bound preserves the initial energy and angular momentum vector. The lower bound allows both to vary, allows any pair, and includes both time directions. The proof gives logarithmic factors and positive induced measure on joint levels over an open range of integrals.

There is also a uniform estimate over **whole open balls**. Around each of these centers, every ball of radius $\rho$ sufficiently small has collision data within $K\exp(-\rho^{-1/24})$ of every point in it, with the comparison made in the ambient space. In particular a subball containing no collision data can have radius at most this large. The estimate still permits tiny holes. Whether there is one fixed nonempty open set with no holes at any scale remains open.

## Reading guide

1. [The theorem and the distance estimates](proof.md) define the first-endpoint convention. A moving-target estimate for translations gives a close return. Varying the frequency in a full chart turns that return into an exact endpoint. An independent tube estimate bounds what any smaller initial perturbation can do.
2. [The spatial construction](lunar.md) derives the chart from the Newtonian Hamiltonian. The short-period quadrupole torque supplies a transverse angular derivative even when the inner masses coincide. The remaining slow rotation is treated as a one-degree-of-freedom system.
3. [The local KAM estimate](kam.md) proves persistence and controls the vector field in the gaps between invariant tori over the time interval used in the proof.
4. [Method log](log.md) records the literature and checks. All arguments concern fixed masses. The small hierarchy parameter is chosen once.

## Checks

The [official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004679/) uses expert review. From this directory run

```text
python -B verify.py
```

Compare with [check_output.txt](check_output.txt). [verify.py](verify.py) uses only Python's standard library. It checks selected algebra using rational arithmetic, including a derivative calculation of the reduced symplectic form from physical Jacobi variables. Six negative controls exercise the checks. No orbit integration, KAM convergence or global density claim is certified by this program.

## Relation to earlier work

* [Alekseev (1981)](https://www.mathnet.ru/eng/rm3000) asks the local density question for double collisions. [Guardia and Paradela, §1.4](https://arxiv.org/pdf/2512.02133) discuss it as an application to pursue.
* [Guardia, Kaloshin and Zhang, Theorem 1.3 and Remarks 1.4–1.5](https://arxiv.org/abs/1805.00800) treat asymptotic density in the planar circular restricted problem and discuss earlier punctured tori. See also [Guardia, Lamas and Seara, Conjecture 1.3](https://web.mat.upc.edu/tere.m-seara/articles/GuardiaLSCMP2025legal.pdf) and the [restricted transverse-orbit computations](https://arxiv.org/abs/2205.03922).
* The closest spatial precedents are [Zhao, §§3, 6–7](https://arxiv.org/abs/1308.2484) and [Palacián, Sayas and Yanguas, especially §9](https://academica-e.unavarra.es/server/api/core/bitstreams/98e6a7f3-1507-4ef6-a405-b6ce190d584d/content). The existence of punctured tori and positive-measure almost-collision motions is prior work. On an irrational regularized torus containing a collision, backward translates of a collision point already give qualitative approximation. The advances claimed here are the sharp power for the distance to **actual endpoint data** and a bound on holes throughout ambient neighborhoods, including gaps between tori. The construction uses the classical KS regularization as presented by Zhao and supplies its own twist, transversality and perturbation arguments.

This is a proposed mathematical result for expert review. The work used Codex with AI assistance throughout.
