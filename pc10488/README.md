# PC-10488 | Exact mutually unbiased bases in twice a square

**Partial result.** Fix any number m of bases. Every sufficiently large real Hadamard order h gives at least m exact complex mutually unbiased bases in dimension h²/2. The construction works even along orders where the least full prime-power factor of the dimension stays at 8. It uses Keevash's design theorem and requires no difference matrix. No explicit threshold is claimed.

Using a prime-set lemma from a recent preprint by Farrell, the number of positive integers t ≤ X with N(8t²) < m is at most O_m(X / √(log log X)). This estimate measures exceptions among parameters t. Uniform divergence across all integer dimensions, including twice an odd prime, remains open here.

**Method.** Two coordinate blocks from different measurements meet at two points. A two-colour design ensures one real and one purely imaginary contribution to each cross overlap, giving squared magnitude exactly 1/d. For odd n in dimension 2n², at most three bases can have mutually commuting grouped measurements with n outcomes of rank 2n each. Three are attainable. This upper bound requires the grouping hypothesis, while the positive constructions give lower bounds for the unrestricted maximum.

[Proof and sources](proof.md) give the construction, the precise hypotheses of the external theorems, and comparisons with Wocjan–Beth, Cárdenes Wuttig–Tindall and Physics Commons [#4099](https://github.com/OpenRSI-Foundation/physics-commons/issues/4099). See also the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010488/) and [method log](log.md).

## Reproduce the finite checks

From the repository root, using Python 3.10 or later with no third-party packages, run

```text
python -B -S pc10488/verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The script builds complete examples and checks every within-basis and cross-basis Gram entry by integer arithmetic in the twelfth roots of unity. It also tests the signed integer combination, the fractional counts and parts of the odd-parameter argument. Three deliberately damaged inputs must be rejected.

These are author checks. The problem uses expert review. The finite tests do not certify the external theorems or the asymptotic statements.
