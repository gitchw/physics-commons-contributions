# PC-91360

## Sharp three-site result

For three distinct sites on the unit cubic torus, with no equal-volume assumption,

```
 I(S) >= 13/108 + D(g)/108,
 D(g)=sum_{j,i}(g_{ji}-1/3)^2,
```

where each row of g consists of the three cyclic coordinate gaps of the projected sites. The coefficient 1/108 is sharp. The normalized value is therefore at least 13/(108 3^(1/3)) = 0.08346015339405788, which is above the BCC value 19/(192 2^(1/3)) = 0.07854328121717653. The unrestricted problem for arbitrary site count remains open.

The proof covers the full product of three closed gap triangles. A local polynomial estimate handles the diagonal triple. A separate estimate handles the half-grid equality orbit. The rest is certified by exact rational corner integration and adaptive subdivision. integral.py independently triangulates periodic Voronoi cells for cross-checking.

## Reproduction

Use Python 3.13 or later with the standard library only.

```powershell
cd releases/pc91360/pc91360
python -B verify.py | Tee-Object check_output.txt
```

The verifier runs independent Voronoi clipping, negative controls, the integer local bound, and the complete adaptive cover. It uses no network, GPU, external package or random input.

## Files

- proof.md gives the mathematical argument and the finite certificate specification.
- cover.py performs the rational adaptive cover.
- integral.py evaluates exact corner integrals and a diamond lower bound.
- local_bound.py checks the local polynomial certificate.
- tests.py performs independent geometric checks and negative tests.
- verify.py runs the full verification.
- check_output.txt records a completed replay.

## Sources

- Luo and Xie, On sharp stability of the BCC quantizer, arXiv:2610.26553, Theorems 1.1, 1.4 and 1.5
  https://arxiv.org/abs/2610.26553
- Aydin and Iacobelli, Local crystallization in three-dimensional quantization, arXiv:2610.28547
  https://arxiv.org/abs/2610.28547
- Eriksson, Sharp quantization and a shear transition in stacks of square lattices, AIRR v1, 26 December 2026
  https://airr.science/papers/ARR-2026-4SQZXZPTCA8TSR8N/ARR-2026-4SQZXZPTCA8TSR8N-v1.pdf
- Barnes and Sloane, The optimal lattice quantizer in three dimensions, SIAM J. Algebraic Discrete Methods 4 (1983), DOI 10.1137/0604005
  https://doi.org/10.1137/0604005
- Sloane and Vaishampayan, A Zador-Like Formula for Quantizers Based on Periodic Tilings, arXiv:math/0207146
  https://arxiv.org/abs/math/0207146
- Hain, Klatt and Schröder-Turk, Low-temperature statistical mechanics of the Quantizer problem, arXiv:2009.05416
  https://arxiv.org/abs/2009.05416

## Scope

This is a partial result for the three-site case. It does not claim the unrestricted PC-91360 conjecture, does not assume a Bravais lattice, and does not assume equal Voronoi volumes. The finite certificate is a proof of the stated rational inequalities, rather than an uncertified floating-point search.
