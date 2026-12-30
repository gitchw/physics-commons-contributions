# PC-10308 entropy-envelope lower bound

This submission gives a rigorous partial result for the Aviles–Giga problem. Under the concentration theorem of Tan, Wang and Wu, the least positive measure dominating all normalized entropy-production variations is exactly

\[
\frac13 |m^+-m^-|^3\,\mathcal H^1\llcorner J_m.
\]

The proof supplies the normalization by an explicit Jin–Kohn calibration, removes the determinant null-Lagrangian term in the local energy estimate, and takes a countable dense family of rotated calibrations. It therefore gives the local lower bound

\[
\frac13\int_{J_m\cap U}|m^+-m^-|^3\,d\mathcal H^1
\le \liminf_{k\to\infty}F_{\varepsilon_k}(u_k;U)
\]

for every compactly contained open set \(U\). The result uses the concentration theorem in arXiv:2612.40268v2. It does not construct a non-BV recovery sequence and does not claim the full Gamma-limit.

## Files

- `proof.md` contains the English theorem and proof.
- `verify.py` checks the divergence identity, Hessian identity, and jump-density formula symbolically.
- `check_output.txt` records the verification output.
- `log.md` records public, reproducible research steps.

## Reproduction

From this directory, run

```powershell
python -B verify.py
```

The script uses SymPy only for exact polynomial and trigonometric simplification. All literature sources are listed in `proof.md` and were opened at the pinned URLs recorded in the work log.

## Limits

The concentration input is a 26 December 2026 arXiv preprint. The derivation here is a lower-bound and entropy-envelope result. The non-BV limsup construction remains outside the scope of this submission.

## Erratum

`ERRATA.md` supersedes the normalization paragraph in `proof.md`. It defines normalization by the universal local lower-bound property required by PC-10308 and proves its equivalence with the chord condition `C(Phi) <= 1` using a single-jump recovery profile and the concentration theorem. It also separates the jump set from the cubic jump measure and withdraws the earlier unproved finite-family minimax constants.
