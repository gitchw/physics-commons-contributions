# PC-5385 · How large can the unequal-flux contribution be?

**Partial result.** A geometric inequality gives a strict gap in a class of nonspherical fillings. Two matching theorems also rule out direct ways to make a splitting core. The general existence question remains open.

Let $B$ denote the positive classical maximum controlling the two-ended infrared contribution in [Di Ubaldo, Iliesiu and Maskalaniec, (5.51)–(5.58)](https://arxiv.org/pdf/2611.33415). At fixed superextremal potential ratio, the classical target is $2B+o(B)$. In the class below the three-ended exponent is at most **$3B/2$** when the curvature terms cover the boundary error. If one flux is negligible on the dominant two-end charge scale the bound drops to $B+o(B)$. For spatially splitting fluxes there is a separate, strictly improved one-variable maximum.

## Which geometries does this cover?

- Positive definite Euclidean Einstein–Maxwell metrics in $D\ge4$ with imaginary electric field, the canonical Maxwell integration identity, a compact smooth core, and three disjoint area constraints. The core may be nonspherical with arbitrary topology. Charges are summed with common $\beta$ and $\Phi$, using the area cutoff of (5.37) at each end.
- Each exterior admits the slicing and mass comparison specified in [the proof](proof.md), §§2–3. Equation (1) tests the error calculated from cut and slice data in (7). The result allows a nonzero error. The simplest test is (3) for static electrostatic exteriors in four dimensions with outward-minimizing spatial spheres. The four-dimensional weak inverse mean curvature flow allows jumps. For time-dependent slices the signed error requires absolute weighted integrability, with the asymptotic hypotheses in §3.
- A bound for the integrated sector additionally needs the weight estimate in §5. The result neither controls arbitrary determinants and topology sums nor decides the integration contour.

The method uses the signed scalar curvature term in charged Hawking mass evolution and the boundary term on the core side of the cut. The remaining radial minimization gives exactly half the two-ended cutoff action per exterior when $c=1$.

## Two exclusions independent of that estimate

1. For three exact Reissner–Nordström exteriors joined to one smooth electrovac core, a spherical patch on **one** constraint suffices to force equal absolute fluxes. This uses a local curvature invariant and analytic continuation. Homology of end spheres is unnecessary.
2. A genuine multicentre Brill region cannot be attached directly to an electric Reissner–Nordström end by a compact pure-area junction, even one tilted relative to the time direction. Maxwell transmission and the pure-trace jump would force a harmonic potential with only one possible pole.

## Reproduction

From this directory with Python 3.10 or later, run

```sh
python -B -I check.py
```

Compare with [check_output.txt](check_output.txt). These standard-library checks test selected identities, reverse the order of optimization and include negative controls. For $D=4$, $\Phi/\Phi_{\rm ext}=1.5$ and $c=1$ the relaxed split-charge maximum is approximately $1.3797342460 B$. This is a numerical check of (9), without any claim of geometric attainment. The proof carries the mathematical argument. [PC-5385](https://openrsi.foundation/openrsi-physics/commons/p/PC-005385/) is assessed by expert review.

[Methods and verification log](log.md) · [Proof and sources](proof.md) · [Related magnetic cavity problem, §VII](https://arxiv.org/pdf/2612.02568)
