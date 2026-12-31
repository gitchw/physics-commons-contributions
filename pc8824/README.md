# PC-8824 · A seven-symbol survivor set in the open limaçon

For the [specified billiard](https://openrsi.foundation/openrsi-physics/commons/p/PC-008824/), the collision map has a uniformly hyperbolic set carrying the full shift on seven symbols every 42 flights. Every coded orbit avoids the full-angle opening in both directions. Certified 33-flight paths connect it to the opening on both sides.

**Local decay in physical time.** Two events have mass comparable to $e^{-\gamma t}$, with
$$
 0.19798<\gamma<0.19806 .
$$
One event is residence for longer than $t$ in a specified open neighborhood inspected every 42 flights. The other counts first positive returns to the opening after time $t$ along the specified family of passages. The measure is collision area $ds\,dp/4$. Each experiment uses actual flight lengths. Advancing a launch beyond its first flight gives an ordinary open-system initial state.

**A necessary condition for slow escape.** On the closure of the hole-accessible region, consider the two-sided survivor envelope with edge limits allowed. Its compact uniformly hyperbolic subsets admit an increasing invariant exhaustion of their union. Every other orbit in this envelope has a bounded nonzero full tangent trajectory somewhere on its orbit closure. Accessible survivors avoiding a neighborhood of this bounded-vector locus have exponentially small mass. With a polynomial survival lower bound, the longest gaps between visits to each fixed such neighborhood are at most logarithmic in observation time with high conditional probability.

This is a **partial result**. The published numerical intermediate fit near $0.0057$ in [Fig. 21 of Altmann, Portela and Tél](https://arxiv.org/abs/1208.0254) is much slower than the local decay here. We do not derive the measured slope, prove an algebraic tail or show that the entire saddle splits into two closed components.

## Read and reproduce

- [Proof](proof.md), Sections 1–4 for the geometric certificate, coding and rate, Sections 5–8 for the partition, gap estimate and relation between launch ensembles, Section 9 for prior work.
- [Interval verifier](check.py) and [expected output](check_output.txt). Run in this directory with Python 3.10 or later and the standard library.

```bash
python -B check.py
```

The script tests the whole block boxes with outward-rounded integers, then rejects a polar-angle substitution, a duplicate symbol, a perturbed vertex and two false pressure inequalities. It does not simulate the decay or mechanically check the analytic proof. The problem is expert reviewed.

The [methods log](log.md) records the source checks, construction, failed interval test and independent numerical diagnostics. The motivation comes from [Altmann and Tél](https://arxiv.org/abs/0808.3785) and the [2013 review](https://arxiv.org/abs/1208.0254). See the [PC-8826 comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/14218) for a different table, hole and single-orbit bound.
