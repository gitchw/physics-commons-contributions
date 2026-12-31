# PC-91623 | When stress correlations fix ball entropy

**Partial result.** In a complete five-dimensional bosonic CFT under the hypotheses of [the proof](proof.md), suppose every connected vacuum stress distribution is the same positive multiple $m$ of its free real scalar counterpart. Then $m$ is an integer and the **full** ball/exterior mutual information equals $m$ times the scalar mutual information at every positive gap. With the scalar value in [PC-91623](https://openrsi.foundation/openrsi-physics/commons/p/PC-091623/), this saturates its bound.

The hypothesis concerns all orders of the Ward-normalized stress. The conclusion needs no assumed decomposition of the local observable algebras. The two-point coefficient by itself does not establish the hypothesis. The universal inequality for general interacting theories remains open.

## What is proved

* Sections 2–3 compare complete theories with equivalent vacuum subnets on balls under modular invariance, cyclicity and a local commutant condition. Connectedness of the shell gives maps in both directions. Compatibility under enlargement of the outer ball forces the maps to preserve the product of the two vacuum marginals as well as the vacuum.
* Sections 4–6 give the Ward and Wightman hypotheses and check the free stress domains. Section 7 gives a finite-order positivity test for fractional scalar multiplicities. Section 8 treats sums of stress laws and the obstruction to using an additive sign projection.
* The proof takes the scalar calibration from the problem and [Bueno et al.](https://arxiv.org/html/2604.01436v1). It compares mutual information before extracting any constants. The references and the distinction from fixed-point recovery and earlier bilocal determinant arguments are in Section 9.

## Local checks

With Python 3.10 or newer, in this directory run

```text
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The [script](check.py) uses only the standard library. It encloses the quoted scalar ratio by rational arithmetic, checks the leading contraction coefficient, enumerates the determinant cycle polynomials through order eight and tests a finite sign action. Its negative controls cover normalization, sign, fractional multiplicity and independent projections. These are auxiliary checks. The continuum statements require expert review.

See the [methods log](log.md) for dates, prior work and verification scope.
