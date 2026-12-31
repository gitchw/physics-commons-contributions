# Methods and verification log

All times below are UTC on 2026-12-31. The proof requires only [check.cpp](check.cpp). The optimization, numerical cross-check and prior-work audit are separate from that proof.

## Problem and literature

- **12:11:47–12:13:05.** Read the project instructions and the collection snapshot at `45c30d8a337466a2f23994fb78c3929219b220d4`. Matched number 91630 against the founding collection, checked the separate problem list and filtered the solutions dictionary by problem. Read the [live page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091630/), [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876) and both comments (intake and acceptance). The direct comments API returned 403. Both comments were available in the public issue HTML and the count matched GitHub search. The project lists expert review. No earlier accepted solution or corresponding entry in the [record index](https://openrsi.foundation/openrsi-physics/data/records/index.json) was found.
- **12:12–12:15.** Searched for 27-cycle approximate or epsilon-uniform mixing and constrained cyclic roots. Read [Cao and Zhu v1, Sections 5–6](https://arxiv.org/pdf/2607.04207#page=17), [Balani v2, Section 9(1)](https://arxiv.org/pdf/2612.33602#page=9) and [Aw, Cao and Ku v2, Corollary 1.4](https://arxiv.org/pdf/2612.36095v2#page=5). The prime-square approximation construction covers nine sites. The exact-time obstruction for prime powers leaves the approximation question separate.
- **12:29:19–12:30:23.** Renewed searches included GitHub, the phrase “uniform mixing”, 27 and prime powers. This located [Ilia Gradina's large-wave-effect repository](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/README.md), missed by the initial search. Pinned the revision `b200e5b65771c06c9ea0a73fa5da78d134a99117`, dated 2026-11-19 UTC. Read the [infinite-time saturation theorem and proof](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/paper/sections/linear.tex#L1388-L1565), the [generator description](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/numerics/b27_psatz_certificate.py), [Python verifier](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/numerics/verify_b27_psatz.py), [PARI/GP check](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/exact/pari/b27_psatz_check.gp) and [data](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/exact/pari/b27_psatz_cert.gp.gz). This work has priority for the qualitative exclusion. The present claim concerns a quantitative interval for the maximum single-site probability error.
- **12:37:00–12:37:03.** The public problem and [solution form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-solution.yml) were unchanged. A repository-wide search of titles, bodies and comments for the exact problem label returned only the proposal.

## Construction and tests

- **12:13:42.** An exploratory nonlinear least-squares search with 1,800 starts did not reach zero. To repeat, take free angles in the order $(9,1,10,2,11,3,12,4,13)$, complete by zero block sums and reflection as in the proof, and use the real parts of the unnormalized autocorrelations at shifts 1 through 13. Use NumPy `default_rng(91630)`, 9 independent uniform draws on $[0,2\pi)$ per start and SciPy `least_squares` with analytic derivatives, method `lm` and `max_nfev=120`. The best half sum of squares was about 0.12430. This search supplies no lower bound.
- **12:14:39.** A sizing experiment drew one million points in the same coordinates with the generator restarted at the same seed. The fraction with $\|\,|Fz|-\mathbf 1\,\|_2\le16.43/9$ was 0.079516. The point of the experiment was to estimate the cost of a simple center test.
- **12:22:56–12:25:13.** Tested a slice of the cover, then oriented the second unit block as $(2,7,11)$ to preserve the cyclic order under multiplication. A first full version bounded the Fourier moduli individually. Centering the error term using probability conservation gave the stronger test in the proof. The trial with $K=37$ succeeded. Tests with $K=35$ and $K=33$ reached a trial depth limit and are inconclusive.
- **12:24:56.** Minimized a common upper bound for both signs of the 14 relative probability errors using SciPy SLSQP. The best least-squares point above and a second seed gave approximately 0.03406459. Rounded the nine free angles in turns to multiples of $10^{-8}$, then filled in the dependent coordinates exactly. The integers in Section 6 are sufficient to check the upper bound without the optimizer.
- **12:26:44–12:27:53.** A separately coded numerical check kept explicit triangle vertices, used complex arithmetic with the normalized cosine transform, tried nine updates and required an extra 0.00025 in the difference between (1) and (2). With the unit permutation reduction disabled it covered $2\cdot9^8=86\,093\,442$ initial products. The last 412 cells were excluded at depth 24. This is a consistency test only.
- **12:28:53–12:29:04.** The integer implementation, including the coefficient updates, passed the flatness controls and rejected both invalid upper witnesses. Its only square-root estimate is bracketed by integer squares.
- **12:33:20–12:33:58 and 12:36:40–12:36:51.** Built and ran `g++ -std=c++14 -O3 -Wall -Wextra -pedantic -Werror -ftrapv check.cpp -o check` and the build in the [README](README.md). Both gave [the same output](check_output.txt). The run checked 12,574,394 nodes with no undecided leaves. The overflow-trapping build is an extra diagnostic.

## Earlier certificate comparison

**12:31:20–12:32:22.** Independently expanded the earlier integer orbit data. Reducing $X^j+X^{-j}$ modulo $X^{18}+X^9+1$ gives the nine-coordinate representation. The independent minor uses columns $0,17,16,\ldots,10$ of the power basis. Enumerating the word ball and assigning each upper-triangle orbit its next coefficient in lexicographic order gave the symmetric Gram matrix. Accumulating the Laurent coefficients by exponent gave residual mass $613102/4096$. For a separate positive-definiteness check, rounded a Cholesky factor of the matrix shifted down by $5.5I$ to 25 binary places and checked the product with 64-bit integer dot products. The maximum absolute row sum of the residual was $821357597472/2^{50}<1/2$, sufficient for $Q_{\rm G}\succeq5I$. These computations checked the earlier result, independently of the new proof.

To reproduce the coefficient comparison in Section 7, use the pinned gzip data linked above, named `b27_psatz_cert.gp.gz`, and run the following with `python -B`. No external data enter the main verification.

```python
import gzip
from fractions import Fraction

with gzip.open("b27_psatz_cert.gp.gz", "rt", encoding="ascii") as f:
    rows = [list(map(int, s.strip()[1:-1].split(",")))
            for s in f if s.startswith("[2,")]
w = sum(abs(row[-1]) for row in rows)
assert (len(rows), w) == (14075, 5966420042)
print(Fraction((5*3139-150)*4096+21, 729*18*w))
```

The output is `63672341/78291363791124`. The estimate uses the earlier published residual bound of 150 and the weaker Gram bound of five. It makes no claim about an optimal use of that certificate.

## Tools

OpenAI Codex assisted with mathematics, programming, review and writing. Public sources were inspected with web.run, curl 8.16.0, PowerShell 7.7.0 and Python 3.13.9. Exploratory work used single-threaded Python with `-B`, NumPy 2.3.5 and SciPy 1.16.3. C++ checks used g++ 4.9.2 (64-bit). Version control used Git 2.56.1. No official checking program is supplied for this problem.
