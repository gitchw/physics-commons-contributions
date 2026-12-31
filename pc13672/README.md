# PC-13672 · How narrow are the high-frequency instability bands?

**Partial result for pure gravity Stokes waves.** At each smooth nonstagnant wave, in finite or infinite depth, every sufficiently high longitudinal instability is a single loop over one Floquet interval. For resonance order $p$ the interval length is $O(e^{-\sigma p})$ and the peak growth is $O(e^{-\sigma p}/p)$. An order can be missing. These bounds hold uniformly on compact regular families with the bounds in [§2 of the proof](proof.md).

A real periodic potential built from the surface velocity and pressure determines a more precise estimate. Write $G_p$ for its Hill gap, $L_p$ for the physical Floquet width, $M_p$ for the peak temporal growth and $k,\kappa$ for the wave constants of [§1](proof.md). Then

$$
 |\kappa L_p-G_p|+\left|\frac{2p}{k}M_p-G_p\right|
 \le C p^{-2}G_p+C e^{-\sigma p^2}.
$$

This separates a comparison error at the spatial carrier scale $p^2$ from the gap at scale $p$. A gap larger than the additive uncertainty by a sufficiently large factor forces an actual instability. At smaller scales the exact two-mode test (12) retains both the bed and the negative spatial frequencies. The argument works across $\mu=0$ in deep water.

[Section 7](proof.md) gives a rational-center criterion for finiteness in **every** fixed fiber, and bounds on the sets of branch parameters at which a prescribed exponent can see high instabilities. On regular analytic continuations from the flat end specified there, for each depth separately, outside a set of parameters of Hausdorff dimension zero every fixed finite period multiple has only finitely many growing modes.

The proof does not decide which orders always open, the low-frequency bifurcation sequence, or the spectrum at the extreme crest. The steady Morse index plays no role.

## Verification

Read [proof.md](proof.md) for the analytic argument and [log.md](log.md) for the public methods and checks. From this directory run

```text
python -B -I check.py
```

Compare with [check_output.txt](check_output.txt). [The script](check.py) uses only standard-library rational arithmetic to check the differential change of variables, flat crossings, two-mode scaling, Fourier cancellations and averaged coefficients. It includes sign and missing-mode negative tests, plus a regression for the diagonal difference at fixed phase in §5. The infinite-dimensional estimates require mathematical review. Physics Commons lists no official checking program.

## Relation to earlier work

- [Physics Commons PC-13672](https://openrsi.foundation/openrsi-physics/commons/p/PC-013672/) and [Berti, §3.4, P3,1](https://arxiv.org/pdf/2512.22115) pose the large-amplitude question.
- [Rodrigues, Sun and Yang](https://arxiv.org/pdf/2612.24996), especially pp. 3, 9–15, establish generic finite-depth instability and high-frequency bubbles at arbitrary amplitude, including bounds to all algebraic orders. They discuss the expected exponential scale. [Berti, Corsi, Maspero and Ventura](https://arxiv.org/abs/2405.05854) study small-amplitude isolas. [Hur and Yang](https://arxiv.org/abs/2010.10766) treat resonant instability at small amplitude.
- [PC-13674, issue 4281](https://github.com/OpenRSI-Foundation/physics-commons/issues/4281), [pinned proof §§6–12](https://github.com/bochencs/pc13674-stokes-wave-3d-spectrum-certified-instabilities/blob/dbe18d24e8d14bff1cee8096bb387fb390e4e863/PROOF.md), gives a two-list reduction and all-algebraic-order bounds in a broader three-dimensional problem. Its §12 treats fixed nonzero transverse number and supplies the small-wave mean expansion used in our §7.
- [PC-13675, issue 4254](https://github.com/OpenRSI-Foundation/physics-commons/issues/4254), [pinned proof §§7–9](https://github.com/bochencs/pc13675-stokes-wave-full-unstable-invariant-manifolds/blob/0e29f5d9855a3fb2c0af68a364d66ab273817aed/PROOF.md), uses a scalar Liouville equation and obtains exceptional-amplitude estimates for finite period multiples of small deep-water waves. [He and Cao, §§2–3](https://arxiv.org/pdf/2611.38738) compare the deep-water co-periodic operator to a differential one. [Constantin and Varvaruca](https://arxiv.org/pdf/0910.0618) give conformal strip background.
- The near-origin and finite-frequency context includes [Chen and Nguyen](https://arxiv.org/abs/2611.18203), [Dyachenko and Pelinovsky](https://arxiv.org/abs/2503.15713), [Dyachenko, Marangell and Pelinovsky](https://www.cambridge.org/core/journals/journal-of-nonlinear-waves/article/recurrent-bifurcations-of-stability-spectra-for-steep-stokes-waves-in-a-deep-fluid/A0A13A1758256E3F90A63DFE5F72C5CF), and the [finite-depth computations of Byrnes et al.](https://arxiv.org/html/2612.00349v1).
- [PC-91407, issue 14727](https://github.com/OpenRSI-Foundation/physics-commons/issues/14727) and its [proof](https://github.com/gitchw/physics-commons-contributions/blob/dfad837286fd588e6d316ae82d35be1f672ff6a6/pc91407/proof.md) address the small-wave maximum growth. [PC-12209, issue 14697](https://github.com/OpenRSI-Foundation/physics-commons/issues/14697) and its [proof](https://github.com/gitchw/physics-commons-contributions/blob/b9b74ae6446011104f27b402b34036a740f1df09/pc12209/proof.md) concern the steady Morse index.

The contributions here are the exponential estimates for the full longitudinal tail, the comparison with Hill gaps including a separate error exponentially small in $p^2$, the exact opening and single-interval argument through the deep-water kink, and the center and parameter consequences. The good unknown, the differential comparison, Liouville transformation, two-mode reductions and the small-wave speed expansion have precedents above.
