# PC-90707 · Regular Liouville volume at energy 1/8

**Partial result.** On the bounded energy component of the classical Hénon–Heiles Hamiltonian, three disjoint tubes around the straight-line periodic orbits together contain more than $1.5\cdot10^{-9}$ of the normalized Liouville measure on which all exponents vanish. On every orbit inside these tubes, including gaps in the certified families, the upper exponential growth rate per unit time is at most $10^{-119}$. The sign of the global metric entropy remains open.

The [proof](proof.md) gives explicit section coordinates. For every $0<r\le10^{-5}$ the annulus of squared radii from $r^2$ to $2r^2$ has a certified invariant-circle area fraction of at least $1-10^{-3}(r/10^{-5})^2$. This is a small neighborhood estimate. It does not estimate how much of the full section is chaotic.

## What is added

* [PC-90707](https://openrsi.foundation/openrsi-physics/commons/p/PC-090707/) asks for the sign of the normalized metric entropy. We bound the measure of its positive-exponent set from above and localize a region with a uniform rate bound.
* [Hénon and Heiles](https://physics-legacy.pbsci.ucsc.edu/~sriram/Courses_All/Physics210-Fall2018/Handouts-Interesting-Papers/Henon-Heiles-Model.pdf) described islands numerically. [Brack, Mehta and Tanaka](https://arxiv.org/pdf/nlin/0105048) studied the straight-line orbit and its linear stability equation.
* [Wilczak and Barrio, Theorem 7.1](https://ww2.ii.uj.edu.pl/~wilczak/papers/invtori/bw_siads_2017.pdf) already establish surrounding invariant tori along a branch covering this energy. We give explicit estimates of area, suspended microcanonical volume and growth including the gaps. The proof uses a triangular frame in the spirit of [Figueras, Haro and Luque](https://arxiv.org/pdf/1601.00084) with all iteration constants derived here.

## Reproduction

From this directory, run the commands separately with standard-library Python 3.10 or later.

```sh
python -B verify.py
python -B verify.py --refine
```

The first command reproduces [check_output.txt](check_output.txt). The second raises the Taylor order from 35 to 39 and the fixed-point precision from 42 to 50 decimal places. Both follow one real period with 121 time cells. The negative tests omit the hitting-time term, try to invert an interval containing zero and corrupt the downward crossing.

[verify.py](verify.py) verifies the finite interval estimates in §§2–3 and selected rational inequalities later in the proof. Its output is a local check. The analytic normalization, invariant-curve argument, derivative bound and transfer to the flow require review of [proof.md](proof.md). Physics Commons lists this problem for expert review.

The [work log](log.md) distinguishes exploratory computations from verification. The verifier needs no data download, third-party dependencies or network access.
