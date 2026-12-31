# PC-10085 · An explicit bulk uniqueness interval above two

**Partial result for [Physics Commons PC-10085](https://openrsi.foundation/openrsi-physics/commons/p/PC-010085/).** In the hard disk with background density one, for each fixed $0<\beta\le 2+10^{-8}$ the microscopic law converges along the full sequence to the same stationary law at every deterministic center whose distance to the wall has positive lower limit after division by $\sqrt N$. This includes unbounded, oscillating and macroscopic shifts. For $\beta\le2$ the law is $\mathrm{Gin}_\beta$.

The new claims are an **explicit sufficient endpoint** obtained from a uniform tilted finite-gas estimate, and the quantitative unaveraged stability inequality (11) in [the proof](proof.md). That inequality controls the square of a difference of local Laplace functionals by the specific free-energy excess for every stationary unit-intensity competitor. The interval is conservative. No maximal width, larger interval than the unspecified one in earlier work, or conclusion above this endpoint is claimed. No estimate on growing windows is required.

## Proof guide

1. Sections 2–5 bound both ends of the collision term after dividing out one Vandermonde. A radial square completion retains magnetic kinetic energy outside isolated cores. A Hilbert–Schmidt bound on a one-particle transport operator gives explicit occupation constants on full disks, squares and annuli. At the stated endpoint the coefficient left on the kinetic energy is at least $3137/350000000$.
2. Section 6 uses a test whose orientation follows the macroscopic tag. Matching the orientation of the comparison law in each fiber of the tagged large deviation principle distinguishes stationary laws without first taking their rotation averages.
3. Section 7 gives the passage to prescribed hard-disk centers. A change of smooth cutoff controls the mean exterior interaction. Comparison with a neutral gas of the actual random count gives subarea relative entropy. Stationarity identifies each subsequential law from its expectations. This argument needs no prior (G3) assumption.

## Priority

The original paper [BL] leaves escaping centers open in §1.3. Later Commons work is essential to assessing novelty.

- Jacob Damböck, [#6862](https://github.com/OpenRSI-Foundation/physics-commons/issues/6862), PC-90783. The original [moving-center argument](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/a898ea2aae0d02cb799fb1d65ba3ddc6cd713d42/uniqueness.md) and [minimization note](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/a898ea2aae0d02cb799fb1d65ba3ddc6cd713d42/minimize.md) already give the qualitative bulk implication through two and minimization at every fixed temperature.
- Damböck, [#8825](https://github.com/OpenRSI-Foundation/physics-commons/issues/8825), PC-90783. The [collision argument](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/d9cf41f0844fc5dccf789c0b9e86a794dcefa9e3/beyond-two.md), [transfer](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/d9cf41f0844fc5dccf789c0b9e86a794dcefa9e3/transfer.md) and [uniqueness note](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/d9cf41f0844fc5dccf789c0b9e86a794dcefa9e3/unique-two.md) already assert a qualitative right neighborhood of two. The marked-index reduction and the distinction between isolated and multiple collisions are due to that work. Section 4 here uses the sum of two eigenvalues of a one-particle integral operator to obtain a quantitative local exclusion estimate. The proof gives explicit radial, magnetic and occupation bounds. No collision or uniqueness theorem from those notes is taken as an input.
- Kai-Wen Huang, [#10643](https://github.com/OpenRSI-Foundation/physics-commons/issues/10643), [stationary DLR to minimization](https://github.com/kevinH0203/physics-notes/blob/0c49a7ecbc5d2bc212f57e89daa7842d24cef89c/bulk-states/README.md). The neutral reference with a random count is related to this work. [#10962](https://github.com/OpenRSI-Foundation/physics-commons/issues/10962) treats the [converse](https://github.com/kevinH0203/physics-notes/blob/4fcf82bc9182d9bc885cfcc3702325ba4294dcda/equilibrium-states/README.md). Neither implication is claimed here as a new qualitative result.

## References and dependencies

- [L] Thomas Leblé, [DLR equations, number-rigidity and translation-invariance for infinite-volume limit points of the 2DOCP](https://arxiv.org/pdf/2410.04958), v1, §1.1, §2.1, §4 and §6. Source for the hard-disk limit-point inputs, including the statement of tightness credited there to Armstrong and Serfaty.
- [BL] Jeanne Boursier and Thomas Leblé, [Existence of a fluid phase for the two-dimensional one-component plasma](https://arxiv.org/pdf/2611.17174), v1, especially §§2, 4, 6–7 and Appendix B. We use the deterministic kernel estimate in Lemma 6.4, the correction at Proposition 2.4 and the identification through two. The extension above two is proved separately.
- [LS] Thomas Leblé and Sylvia Serfaty, [Large Deviation Principle for Empirical Fields of Log and Riesz Gases](https://arxiv.org/pdf/1502.02970), v3, Theorem 1, §§2.1, 2.7–2.8 and Lemmas 3.2 and 3.9. Used at the tagged level in both geometries.

The proof relies on these analytic results as stated. The Commons records are prior submissions with limited automated review. Expert assessment of this proof is pending.

## Reproduction

From the directory containing this file, run with stock Python 3.13.

```text
python -B verify.py
```

Compare with [check_output.txt](check_output.txt). The [arithmetic checker](verify.py) uses rational bounds and four negative tests. It checks constants only. A rejected parameter means that this certificate fails at that parameter, with no implication for the physical endpoint. The official problem is assessed by experts and has no checking program. See the [methods log](log.md) for the source and review record.
