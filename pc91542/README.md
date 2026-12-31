# PC-91542 · Successive finite gaugings and the all-spin gap

**Partial obstruction.** A family obtained by a bounded number of ordinary finite gaugings from theories with a uniformly bounded chiral primary weight cannot have both central charge and all-spin Virasoro primary gap tending to infinity. The groups, their orders and the spectra at intermediate steps may vary. Each step is assumed to exist as a unitary local full theory in the [class of PC-91542](https://openrsi.foundation/openrsi-physics/commons/p/PC-091542/).

More precisely, take any chiral Virasoro primary of weight d ≥ 2 on either side. For central charge per side c ≥ 8192 d^(5/2) H_(2d), with H the harmonic sum, a non-vacuum chiral primary of weight at most 2d is fixed by all internal symmetries. It survives in the untwisted sector. Iterating gives a necessary logarithmic depth for any positive power-law gap starting from bounded chiral weight. The proof gives much smaller thresholds at low weights.

| Chiral input | Condition | Upper bound after one gauging |
|---|---|---:|
| Weight 1 | c ≥ 10 | 4 |
| Weight 2 | c ≥ 44 | 4 |
| Weight 3 | c ≥ 100 | 6 |
| At least two weight-3 primaries on one side | c > 98 | 4 |
| Weight 4 | c ≥ 87 | 8 |

The proof uses crossed-channel positivity of a contracted chiral four-point function and an estimate on the vacuum Virasoro module uniform in the weight. A chiral state counts at its own dimension in the full all-spin gap. Only the invariant subspace of a pre-existing theory is used. No modular spectrum is promoted to a local CFT.

**Scope.** The [accepted revision of #7286](https://github.com/OpenRSI-Foundation/physics-commons/issues/7286) asks for unbounded growth at any rate. This argument leaves unrestricted growth open and supplies no individual example of gap at least five.

## Review and reproduction

- [Proof](proof.md) includes the hypotheses and the tower argument in §1, the crossed identity in §2, exact small weights in §3, the large-c estimate in §§4–6 and the source comparison in §7.
- [Work log](log.md) records the public sources, methods and checks in UTC.
- [Verifier](verify.py) and [recorded output](check_output.txt) use only Python 3.9+ standard-library arithmetic. Run from this directory.

~~~sh
python -I -B verify.py
~~~

To compare bytes without shell-dependent output encoding, run

~~~sh
python -I -B -c "import pathlib,subprocess,sys; b=subprocess.check_output([sys.executable,'-I','-B','verify.py']); sys.exit(0 if b==pathlib.Path('check_output.txt').read_bytes() else 1)"
~~~

A zero exit code in the second command means an exact match. The checks include an independent free-boson realization of the small Gram matrices, degree-bounded interpolation, sample changes of variables and four deliberately rejected mutations. They do not certify the full analytic proof. The problem uses expert review.

## Background and credit

[Ji and Tian](https://arxiv.org/pdf/2611.23231) discuss the unbounded-gap question. [Yu, #14288](https://github.com/OpenRSI-Foundation/physics-commons/issues/14288) already proved the weight-one row for PC-13568. The weight-two obstruction is related to the [Matsuo–Yamauchi trace formula in Hashikawa](https://msp.org/pjm/2016/284-1/pjm-v284-n1-p05-s.pdf). [Tuite and Van](https://arxiv.org/pdf/1401.5229) and [Höhn](https://hexagonmath.org/pdf/2612.04061v1) develop the Casimir and projection methods. [Keller and Maloney](https://hexagonmath.org/pdf/2611.00909v1) discuss the limitations of single orbifolds. The proposed advance is the quantitative bound for general d, its application to successive gaugings and the low-weight refinements at d = 3,4.

AI assistance was used for literature searches, derivation, testing and writing. The mathematical argument remains subject to review.
