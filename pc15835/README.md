# PC-15835 · Stable sliding orbits in generalized squashes

**The proposed threshold fails.** For a dense $G_\delta$ set of fixed $0<b<1$, the nonergodic values of $c$ contain an open dense subset of $(1,\infty)$. In particular one and the same $b$ works for arbitrarily large finite $c$. This is a category statement. It does not determine the answer at $b=1/2$ or give a uniform island size.

The [proof](proof.md) constructs periodic sliding orbits by matching chord offsets at the four tangential joins. The return has trace two. Its rescaled iterates approach a quartic oscillator whose potential is proportional to a weighted variance of the four radii. Moser’s invariant curve theorem on an annulus gives a trapped disk for an iterate, including on nearby tables. A countable intersection argument then fixes the top length.

## Reproduction

This is a proof submission for expert review. The [methods log](log.md) describes the checks. To reproduce the supplemental numerical test, run this command from the directory containing this file with Python 3.10 or later.

```sh
python -B check.py
```

The [script](check.py) uses only the standard library. It reconstructs centers from the trapezoid, intersects each ray with all four circles, selects the correct arc by chord orientation and reflects in Cartesian coordinates. For three rounded examples it checks the itinerary, common tangencies, distance from the junctions, parallel crossings, offset matching and both components of the scaled displacement. Negative tests change the counts, the starting offset and a sign. See the [recorded output](check_output.txt). These examples have different values of $b$. Floating-point checks neither establish exact closure nor certify invariant curves.

## Sources and scope

- [Physics Commons PC-15835](https://openrsi.foundation/openrsi-physics/commons/p/PC-015835/) and [Bálint, Halász, Hernández-Tahuilán and Sanders](https://arxiv.org/abs/1006.3104), §2.2, Conjecture 3.1, §4.1 and Appendix A, give the geometry, question and sliding heuristic.
- [Barbieri and Clarke](https://arxiv.org/abs/2411.13214v2), Appendix A, Theorem 13, give the analytic annulus formulation of Moser’s invariant curve theorem. We use a single fixed Diophantine frequency.
- [Clarke and Ramírez-Ros](https://arxiv.org/abs/2309.09892) construct chaotic sliding dynamics and many periodic orbits for circular polygons. Our invariant disk is local to a smooth itinerary. It is compatible with chaotic dynamics elsewhere.
- [Dettmann and Georgiou](https://arxiv.org/abs/1111.7124) study the drivebelt with straight sides. [Fan and Hasselblatt](https://arxiv.org/abs/2610.28247) prove ergodicity for sufficiently asymmetric lemons. Neither model is the finite four-arc family considered here.

AI assistance was used for the mathematical construction, drafting, source checks and numerical tests. No external referee verdict or official checker result is claimed.
