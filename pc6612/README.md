# Convex drums determined up to the first zeros of curvature

Partial result for [Physics Commons PC-6612](https://openrsi.foundation/openrsi-physics/commons/p/PC-006612/).

After normalizing perimeter to $2\pi$, minimize

$$
 \int (k^2/2+bk^3/3)\,ds+\mu A
$$

over smooth convex drums. For all sufficiently small $b\ge0$ and $3(1+2b)<\mu\le\mu_*(b)$, the minimizer is unique up to congruence. Its **entire smooth convex Dirichlet isospectral class is a singleton modulo isometry**. Four heat invariants suffice. The analytic minimizer at $\mu_*(b)$ has exactly two quadratic zeros of curvature. Competitors may have straight sides, with no symmetry or analyticity hypothesis.

The positive cubic weights give nonelliptic drums outside the quadratic elastica equation. Varying the weight at contact gives a continuum of distinct spectra. For each prescribed area and perimeter with $0.819470\le 4\pi A/L^2<1$ there is also a continuum of distinct singleton spectra. The ratio specifies slices on which examples exist. Whether every spectrum has finite ambiguity remains open here.

## Method and references

[proof.md](proof.md) contains the theorem, construction by quadratures, proof and source comparisons. It uses [Dirichlet heat coefficients](https://arxiv.org/pdf/hep-th/0306138) and adapts the halving argument of [Bianchini, Henrot and Takahashi](https://arxiv.org/pdf/1406.7305). The proof controls both smooth and straight-sided minimizing profiles at zero cubic weight, then continues through contact using the integrated equation. Section 7 checks nonoverlap with the quadratic profiles studied in the [earlier variational literature](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1315-13.pdf).

## Reproduce the finite checks

Run the following from this directory with Python 3.8 or later. Only the standard library is needed.

~~~sh
python -B verify.py
~~~

Compare with [check_output.txt](check_output.txt). The script uses rational arithmetic and an analytic tail bound for the integrals in Section 5. It checks the initial moment inequalities, pressure and area enclosures, monotonicity margins and five negative controls. The global argument needs mathematical review. No numerical value for the allowable positive cubic weight is assumed or computed.

[log.md](log.md) records methods and limitations. The project lists this problem for expert review without a checking program.
