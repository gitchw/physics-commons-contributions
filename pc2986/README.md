# PC-2986 · A single-prime criterion for ordinary genus-zero counts

**Partial result for [Physics Commons PC-2986](https://openrsi.foundation/openrsi-physics/commons/p/PC-002986/).** A nonzero point-power correction can force an ordinary rational primary three-point invariant even when every top intersection of integral divisors vanishes modulo the chosen prime.

## A convenient version

Let M be closed, connected, semipositive of dimension 2n, with no p-torsion in integral cohomology. Suppose its positive minimal Chern number is N and the spherical image in integral second homology modulo torsion is p-saturated. This last condition holds for simply connected M and can be dropped if p does not divide N. Let r be the largest number of integral divisors with nonzero cup product modulo p.

If **n−r ≤ N** and QStₚ(μ) differs from Stₚ(μ), there is a nonzero ordinary rational genus-zero three-point invariant in a positive-area spherical class with positive Chern number. If n−r < N one insertion can be taken to be a divisor. At equality the additional alternative has a point insertion. No descendant is needed.

The [proof](proof.md) gives the more general lattice bound, narrower lifting conditions, and tests on an individual correction even outside this uniform range. For a correction in class A the witness B can be chosen with 0 < ω(B) ≤ ω(A) and A−B a sum of sphere classes for a fixed generic compatible J. When N ≥ n+1 and the lattice bound D ≥ n holds, no torsion assumption is needed. At N = n+1 two of the three insertions are points. Above n+1 the point power cannot deform under that bound.

## Method and limits

Keep only sums of classes that can contribute to A. In the absence of a divisor witness, covariant constancy restricts each positive Chern number. Factoring the point into a short divisor product times a complementary class leaves a degree bound on the latter. At equality a scalar term of an ordinary quantum power must be retained. Pairing its last product with the point gives the second type of witness.

Section 7 of [proof.md](proof.md) compares this with Rezchikov and the related PC-1148 submission. Section 4 identifies results independent of the recent p-curvature preprint. The implication for all closed symplectic targets and primes remains open here.

## Replay

From this directory with Python 3.10 or newer, run

```text
python -B -I -S verify.py
```

Compare standard output with [check_output.txt](check_output.txt). The [verifier](verify.py) checks elementary algebra, negative controls and the known Gr(2,4) illustration. It cannot certify the geometric argument. Physics Commons lists expert review and has no checking program for this problem. See the [work log](log.md) for scope and dates. All references are in [proof.md](proof.md).
