# PC-12213 partial result

## Result

For the exact PC-12213 model, which is finite-depth two-dimensional irrotational Euler flow with gravity and **zero surface tension**, the submission proves a regular-target subclass.

If a prescribed classical solitary wave has a positive conformal Jacobian, is even and monotone, and its fixed-speed linearization is an isomorphism on the even decaying Hölder space, periodizing its conformal profile and applying a uniform implicit-function argument produces periodic Euler traveling waves converging to that prescribed wave on every fixed crest-centered interval. The periodic waves can be normalized to have the same mean depth and zero spatial mean laboratory velocity at the bed. Their speeds converge to the solitary-wave speed.

The proof also isolates the limitation of a fixed-parameter implicit-function argument. At a singular solitary wave, periodization gives a finite-dimensional equation `p_T = p + o(1)`. The model `p(z)=z^2`, `p_T(z)=z^2+exp(-T)` shows that convergence of equations alone cannot ensure a nearby fixed-parameter periodic solution. The physical problem allows the periodic speed parameter to vary and converge, so this example does not exclude variable-speed long-period limits and does not imply that every singular target requires a degree or transversality calculation.

This is a **partial result**, not a proof of the unrestricted “every solitary wave” statement. The official problem uses zero surface tension. The title phrase “capillary-gravity” would describe a different model and is not used here.

## Files

- `proof.md` contains the theorem, the strip formulation, periodization, uniform estimates, physical normalization, and the singular-target obstruction.
- `log.md` records the public source checks and reproducibility steps.
- `check_output.txt` records the checker status. PC-12213 is marked expert review and has no official checking program.

## Reproduction

The proof is analytical. To inspect the fixed source versions used during the work, open the URLs in `log.md`. A local integrity replay is:

```powershell
Get-FileHash proof.md,README.md,log.md,check_output.txt -Algorithm SHA256
Get-Content proof.md -Raw | Select-String 'Theorem \(regular-target subclass\)|Explicit obstruction|Periodization and persistence'
```

No KdV, shallow-water, deep-water, or unverified numerical approximation is used.

## Sources opened

1. Haziot, Hur, Strauss, Toland, Wahlén, Walsh, Wheeler, “Traveling water waves — the ebb and flow of two centuries”, arXiv:2109.09208, §§5.2, 5.6, 5.7. https://arxiv.org/abs/2109.09208
2. Kozlov and Kuznetsov, “The Benjamin–Lighthill Conjecture for Near-Critical Values of Bernoulli’s Constant”, Archive for Rational Mechanics and Analysis 197 (2010), 433–488, DOI 10.1007/s00205-009-0279-9. https://doi.org/10.1007/s00205-009-0279-9
3. Haziot and Wheeler, “Large-Amplitude Steady Solitary Water Waves with Constant Vorticity”, Archive for Rational Mechanics and Analysis 246 (2022), 1–42, arXiv:2110.04901. https://arxiv.org/abs/2110.04901
4. Kozlov, Lokharu, Wheeler, “Nonexistence of Subcritical Solitary Waves”, Archive for Rational Mechanics and Analysis 241 (2021), 535–552, arXiv:2001.10447. https://arxiv.org/abs/2001.10447
5. Chen, Walsh, Wheeler, “Center Manifolds without a Phase Space for Quasilinear Problems in Elasticity, Biology, and Hydrodynamics”, arXiv:1907.04370. https://arxiv.org/abs/1907.04370
6. Amick and Toland, “On periodic water-waves and their convergence to solitary waves in the long-wave limit”, Philosophical Transactions of the Royal Society A 303 (1981), 633–669, DOI 10.1098/rsta.1981.0231. https://doi.org/10.1098/rsta.1981.0231
7. Ramadan and Walsh, “Compressible Steady Water Waves”, arXiv:2610.01883, Lemma 3.6. https://arxiv.org/abs/2610.01883. This is an attribution source for a related generic nondegeneracy statement and is not used to claim a branch-wide extension here.

## AI disclosure

OpenAI GPT-6.3 Astra (xhigh) with Codex shell and web tools. No external model or remote write was used.

## Contributor

曹皓玮 | 广州工商学院 | | gitchw | solver
