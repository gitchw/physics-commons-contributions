# PC-7750 · Rectifiability on small Riemann rectangles

**Partial result for [Physics Commons PC-7750](https://openrsi.foundation/openrsi-physics/commons/p/PC-007750/).** For a smooth strictly hyperbolic two-component system with **both** fields genuinely nonlinear, take a bounded weak solution with finite signed productions for all C² entropies. Assume the common least dominating measure ν is locally finite, as in the measure convention of [Ancona, Marconi and Talamini, (1.10)](https://arxiv.org/abs/2502.12840). This holds, in particular, for entropy solutions admitting a uniformly convex entropy.

If the states stay in a sufficiently small rectangle of smooth Riemann coordinates, the set where the **upper** density limsup ν(B_r)/r is positive is covered by countably many Lipschitz time graphs up to H¹-null sets. It agrees with the approximate jump set modulo H¹-null sets. The size bound depends on the system and the fixed compact chart. The proof also localizes to points where the mean distance to one such rectangle tends to zero, even for a larger overall state range.

Neither BV regularity nor decoupling is assumed. With only individual local finiteness, the proof still covers the set of nonvanishing mean oscillation on small rectangles and handles restrictions of the individual productions to σ-finite length sets. The full large-range question, coverage of every exceptional point and rectifiable concentration of all dissipation are not claimed.

## How the argument works

* Factor the productions in a blow-up and use both original conservation laws to find separated levels with the required signs. Order the two phases by a product transport inequality.
* Apply [Talamini's pointwise trace theorem](https://arxiv.org/abs/2606.23497) to one resulting support graph. Its jump determines levels that work for every nonzero limit at the same original point.
* Combine four threshold fields into two conserved densities. Integrating over a moving interval gives a lower mass estimate. This prevents a nonzero limiting graph from missing the center of dilation.

[proof.md](proof.md) gives the derivation, hypotheses, prior work, and a non-BV example. Section 8 treats the upper-density issue, Section 9 distinguishes the candidate set and the jumps, and Section 10 tests the BV shortcut. The [scalar factorization argument](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/FeMiArch.pdf) is a precedent. The [γ = 3 Euler concentration theorem](https://arxiv.org/abs/2601.03739) concerns a special system. The [general covering question](https://arxiv.org/abs/2507.18427) permits both speeds to depend on both coordinates.

## Reproduction

From this directory run

```
python -B verify.py
```

The script uses only the Python standard library and no network. Compare stdout to [check_output.txt](check_output.txt). The p-system tests integrate the flux along the other Riemann coordinate, check physical gradients by finite differences, measure the outward flux on a spacetime box and test both characteristic families. They include reflected signs, an invalid tail ratio, a linear contact and a displaced graph. Packet tests use exact rationals. These finite checks do not certify the analytic steps or set a numerical threshold for the smallness theorem. The platform uses expert review. See [log.md](log.md) for the dated work and corrections.
