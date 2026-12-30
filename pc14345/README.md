# Quantitative correlation bounds for polygonal billiards

Partial result for [Physics Commons PC-14345](https://openrsi.foundation/openrsi-physics/commons/p/PC-014345/). The existence of a strongly mixing polygonal billiard remains open.

The [proof](proof.md) uses the full unit-speed flow. It measures the largest correlation error over every pair of position rectangles times direction arcs. Convergence of this discrepancy to zero at all large times is equivalent to the requested mixing property.

* For every irrational simple polygon, Corollary 2 bounds the fraction of exceptional centers in **any** time window of a specified length, using the side angles. The estimate controls whole time intervals around the other centers.
* For a dense $G_\delta$ family admitting very close primitive odd-denominator approximations, Corollary 3 identifies the discrepancy as $1/(4q^2)+O(q^{-3})$ throughout long blocks. A fixed quarter-circle sector has covariance $3/(16q^2)+O(q^{-3})$ on the same blocks. For each prescribed positive decay rate a residual subfamily violates that rate.
* The exceptional times and the shrinking leading term prevent either conclusion from deciding the existence question. The estimates involve very large time scales.

The proof combines a dyadic square function with angular energy identities and a cutoff along whole trajectories. Section 8 distinguishes these steps from prior results and links the primary sources.

## Verification

There is no official checker. Read Sections 2–7 of the proof for the argument. For optional finite arithmetic checks run the following from this directory with Python 3.9 or newer.

```text
python -B -I -X utf8 verify.py
```

Compare with [check_output.txt](check_output.txt). The script checks signs, grid variances, gaps and exponents using exact arithmetic, including three negative controls. It does not simulate paths or certify an infinite-time limit. See the [work log](log.md) for scope and provenance.
