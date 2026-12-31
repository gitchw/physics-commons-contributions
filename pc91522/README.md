# PC-91522 · GKL classification through minority density 3/10

For independent Bernoulli(p) initial spins on the integers, the probability of a one at the origin after t synchronous GKL steps is at most

    C exp(−c t^α),    α = log(2)/log(3),    0 ≤ p ≤ 3/10.

Constants are uniform. Spin exchange and reflection cover p ≥ 7/10. Every fixed finite window eventually agrees with the majority almost surely. This is a **partial result**. Minority densities strictly between 3/10 and 1/2 remain open here.

[Qian's #15573](https://github.com/OpenRSI-Foundation/physics-commons/issues/15573) proves the bound with α = 1/2 up to 1/4. This extension retains Qian's tree decomposition and probability charges. A first contact forces simultaneous records of two one-sided excursions. Keeping their times in the probability estimates permits the larger range. Measuring remaining lifetime from each merger gives the larger exponent.

## Check the argument

Read [proof.md](proof.md) for the infinite-volume proof and the exact certificate specification. The problem uses expert review. The accompanying verifier checks the finite part of the argument.

Run the following from this directory with Python 3.10+ and GNU g++ on PATH with C++14 and unsigned 128-bit integer support. No Python packages are required.

```
python -B verify.py
```

[verify.py](verify.py) builds [records.cpp](records.cpp) in a temporary directory, enumerates the short trees through width 29 and uses integer counts and rational upper bounds on seven closed intervals. It also checks a separately implemented last-cut enumeration through width 17, finite histories and negative controls. Compare standard output with [check_output.txt](check_output.txt). The [work log](log.md) describes tests and limits. The finite tests alone cannot establish convergence.

## Sources

- [PC-91522](https://openrsi.foundation/openrsi-physics/commons/p/PC-091522/) and [Li's proposal #15286](https://github.com/OpenRSI-Foundation/physics-commons/issues/15286) specify the infinite-lattice question.
- [Qian, #15573](https://github.com/OpenRSI-Foundation/physics-commons/issues/15573), [fixed proof and code](https://github.com/QingyunQian/OpenProblemHunter/tree/adcdf9ccfa1980597b420e1654dc86812044cd16/problems/statistical/PC-091522-gkl-encounter-trees) and [accepted record](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15573/) give the encounter-tree baseline.
- [Bušić, Fatès, Mairesse and Marcovici, §5.2](https://arxiv.org/pdf/1111.4582) state the conjecture and describe other invariant measures.
- [Gonzaga de Sá and Maes, §3](https://fys.kuleuven.be/english/staff/christ/files/pdf/jspgac.pdf) prove finite-island erosion using good configurations.
- [Taati, Theorem 1 and Corollary 2](https://arxiv.org/pdf/1502.06471) gives the erosion bound and the earlier sparse-island guarantee. [Marcovici, ALEA 2025, PDF page 144](https://gt-alea.math.cnrs.fr/Archives/Marcovici_alea2025_Slides.pdf#page=144) discusses the restricted range.
