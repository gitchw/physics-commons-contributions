# Methods and verification log

All times are UTC on 2026-12-31. The calculations concern the dimensionless continuum model. No numerical time evolution, fitted limit or experimental measurement enters the argument.

## Source checks

- **11:11–11:12.** Used PowerShell, Python with `-B` and the standard `json` module to filter the public catalog snapshot `1742b8c182375362b1a45852ab004a17b734c633`. The founding list contained number 91599 with expert review. The benchmark list had no corresponding entry. The contributions dictionary had no solution with this problem number.
- **11:11–11:13.** Used `curl.exe` and `web.run` to read [the statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091599/), [proposal #15800](https://github.com/OpenRSI-Foundation/physics-commons/issues/15800), both public comments and the [fixed six-file package](https://github.com/DelicateNorman/wrinkle-force-relaxation/tree/f67f0819b206e51445d470ae75cdf0c5847b9f56). The public HTML timeline had no earlier or later page. The HTML and raw files were accessible after the GitHub REST request returned HTTP 403. The [proposal's script](https://github.com/DelicateNorman/wrinkle-force-relaxation/blob/f67f0819b206e51445d470ae75cdf0c5847b9f56/check.py) concerns a trial bound for the previous existence argument. The live problem has no official checking program.
- Searched for the problem number, floating-sheet force threshold, inertial wrinkling and double zeros. The [inertial equations](https://arxiv.org/html/2510.26529v1) use the opposite force sign. On the positive band, evenness and $u=ka$ give the stated normalization. The [viscous comparison](https://arxiv.org/html/2601.11682v1) uses a different closure. The static and dynamical questions were kept separate.
- **11:19–11:23.** Repeated the [issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-91599%22), including the zero-padded number and broader title terms. The two additional floating-sheet hits, [#9339](https://github.com/OpenRSI-Foundation/physics-commons/issues/9339) and [#10685](https://github.com/OpenRSI-Foundation/physics-commons/issues/10685), concern PC-91054. The public [results list](https://openrsi.foundation/openrsi-physics/data/commons/results.json) and [records index](https://openrsi.foundation/openrsi-physics/data/records/index.json) gave no matching result in the searches. Rechecked the [solution form](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/main/.github/ISSUE_TEMPLATE/submit-solution.yml) and the HTML numbering (32)–(33) for the inertial model. These are dated search results, with no guarantee of exhaustive coverage.

## Estimates and tests

- **11:13–11:16.** Derived a product energy with weight $1/(1+k^3)$. Using only the pointwise minimum $2/9$ for the resulting spectral weight left overlap between the bounds. Testing the pressure identity with $y^2$ improves the lower bound to $331/1260$ under the proposed small derivative ratio. A scalar scan with spacing $1/20$ in $k$ helped select rational majorants. A coarse polynomial coefficient test for $31/100$ was inconclusive on one interval. The final proof uses $5/16$ and explicit polynomial decompositions valid across the band.
- **11:16–11:19.** Checked the removable quotient at the center, the release boundary term and the sign of the wavenumber derivative using the normalized decaying solution. The derivative equals $\mu^2 I-3\int (y')^2-\mu$, in agreement with the [proposal's quadratic form](https://github.com/DelicateNorman/wrinkle-force-relaxation/blob/f67f0819b206e51445d470ae75cdf0c5847b9f56/proof.md). Reworked the force calculation with a uniform bound on the integrated squared Riccati correction.
- **11:20–11:22.** Checked 90 rational substitutions directly in the original variables. As a separate calculation, used $s=\mu t$, kept $\omega^2/\mu^2$ independent of $k$ and verified the scaled identities and square completion by exact polynomial interpolation on 396 tuples. These tuples certify identities by degree bounds given in [check.py](check.py). They are unrelated to quadrature over physical modes.
- **11:22.** Ran the final arithmetic tests and compared output under isolated, optimized execution. Both runs produced [check_output.txt](check_output.txt), including the strict gap $99377/63000000$. Seven deliberate changes tested rejection of incorrect band polynomials, pressure sign, residual sign, energy weight and excessive values of the ratio or viscosity.

## Reproduction

```sh
python -B check.py
python -B -I -O check.py
```

The environment used Python 3.13.9 (standard library), PowerShell 7.7.0, curl 8.16.0 and Git 2.56.1.windows.2. OpenAI Codex with GPT-6.3 Astra (xhigh) assisted with research, writing and verification. The calculations above check algebra. The decay estimates, passage to the continuum force law and use of the earlier existence theorem require reading the [proof](proof.md).
