# PC-9311 · Three escape channels near the Lagrange triangle

**Partial result.** For nearly equal positive masses and sufficiently small eccentricity, each Lagrange equilateral orbit is the backward limit of a collision-free escape with any specified body separating from the other two. The escaping solution shares the reference energy and angular momentum. Every phase point is approached, in positions and velocities. For equal masses, each escape channel also has positive lower volume density there in the full centered planar phase space.

[Proof and source comparisons](proof.md) · [Work log](log.md) · [Recorded output](check_output.txt) · [Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009311/)

The proof starts at the equal-mass circle. A convergent expansion fixes the orbit in the past. A validated finite passage reaches an open region where energy, radial acceleration and torque estimates ensure perpetual escape with a noncolliding binary. A contraction argument continues the orbit to nearby parameters. No numerical width of this parameter neighborhood is claimed. The universal question, including the stable regimes, remains open.

## Replay

In this directory run

```sh
python -B verify.py
```

The verifier uses Python standard-library integers and fractions, needs no external input, and fails by exception on an unsuccessful check. Tested with Python 3.13.9. Compare the complete output with [check_output.txt](check_output.txt). The run includes an independent calculation of the series force through degree 23, tail and recurrence tests, deliberately invalid controls, the entire finite passage and the endpoint tests. It checks the computational lemmas. The infinite-time arguments and persistence are in the written proof. Physics Commons lists expert review for this problem.

- [past.py](past.py) evaluates the analytic seed.
- [bridge.py](bridge.py) bounds the residual and solution error on every step.
- [verify.py](verify.py) runs the controls and checks the terminal inequalities and integral consistency.

The main comparisons are [Montgomery, Ch. 2](https://www.crm.cat/wp-content/uploads/2022/06/bookQ-copy.pdf#page=81), [Moeckel, Theorem 1](https://www-users.cse.umn.edu/~rmoeckel/research/SymDyn5.pdf), [Guardia et al., Theorems 1.3–1.4](https://arxiv.org/pdf/2207.14351) and [Guardia and Paradela, Theorem D](https://arxiv.org/pdf/2512.02133v2). See Section 7 of the proof for the distinctions and other sources.

## Disclosure

Research, proof development, implementation and checks used OpenAI Codex with GPT-6.3 Astra (xhigh). Exploratory floating-point calculations used NumPy and SciPy. Only the standard-library replay and the written estimates enter the proof.
