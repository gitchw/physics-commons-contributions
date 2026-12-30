# Work log

- 2026-12-29 UTC. Read the official PC-12213 record from the supplied snapshot and the current problem page. The authoritative model is two-dimensional finite-depth irrotational Euler flow with gravity and zero surface tension. It is marked expert review and has no official checker.
- 2026-12-29 UTC. Opened arXiv:2109.09208 v1, especially sections 5.2, 5.6 and 5.7. The survey states that large solitary waves can be constructed as broadening limits of periodic waves and lists the prescribed-wave question as open.
- 2026-12-29 UTC. Opened Kozlov–Kuznetsov, DOI 10.1007/s00205-009-0279-9, including Theorem 2.2 and Corollary 2.3. This gives a near-critical approximation result, which is a settled special regime.
- 2026-12-29 UTC. Opened Haziot–Wheeler, arXiv:2110.04901 v1, including the irrotational specialization of sections 2, 5 and 7. Theorem 7.1(iii) gives invertibility on the small-amplitude branch, while Theorem 7.8 gives global continuation without asserting invertibility at every point.
- 2026-12-29 UTC. Opened Kozlov–Lokharu–Wheeler, arXiv:2001.10447 v1, for the finite-depth supercritical and monotonicity conditions. Opened Chen–Walsh–Wheeler, arXiv:1907.04370 v1, for the linearization/reduction mechanism used by Haziot–Wheeler.
- 2026-12-29 UTC. Formulated and checked the regular-target theorem. Periodization of an exponentially decaying conformal profile has exponentially small nonlinear residual. A contradiction argument using tail barriers and local Schauder estimates yields a uniform inverse for the periodic linearization when the even line linearization is invertible. The periodic implicit-function theorem then gives the convergent periodic waves.
- 2026-12-29 UTC. Added the physical normalization argument for mean depth and bed-current convention. Added the scalar Lyapunov–Schmidt obstruction p(z)=z², p_T(z)=z²+exp(−T), explicitly labeled as a logical obstruction rather than an Euler counterexample.

No KdV, deep-water, shallow-water, or unverified numerical approximation was used. No official checker exists for this expert-review problem.

## Reproduction

Open the six source links listed in README.md, then inspect proof.md. The local text QA used these checks:

```powershell
Get-Content proof.md -Raw | Select-String 'regular-target subclass|Explicit obstruction|Periodization and persistence'
Get-FileHash proof.md,README.md,log.md,check_output.txt -Algorithm SHA256
```
- 2026-12-30T00:04:12.1025520Z. The release proof and README were updated in an ordinary working-tree change. The original commit remains the first parent and is not amended.
