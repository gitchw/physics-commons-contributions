# PC-15843 · Strong mixing for a larger class of disk rotation numbers

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015843/) · [Proof](proof.md) · [Work log](log.md) · [Finite checks](check_output.txt)

**Yes.** An affirmative answer already appears in [Wang, Yu and Zhou (WYZ), arXiv:2612.39671v2, Theorem A](https://arxiv.org/abs/2612.39671v2). The additional result here extends the sufficient condition on the prescribed boundary angle. The maps still preserve orientation and normalized Euclidean area on the closed disk, are smooth up to its boundary, have only 0 periodic, and mix area along the full sequence of positive integers.

For continued-fraction denominators qⱼ of an irrational angle α, mark indices j(k) and put Xₖ = log q_{j(k)}. Assume

```
(log q_{j(k)+1}) / Xₖ → ∞.
```

The numerator uses the immediate successor in the full continued fraction. The next condition instead compares consecutive marks.

| Construction | Sufficient gap condition |
| --- | --- |
| [WYZ (1.1)](https://arxiv.org/html/2612.39671v2#S1.E1) | X_{k+1}/Xₖ = O(k^B) for some fixed B |
| This extension | X_{k+1} ≤ Xₖ^1.05 eventually |

The second class contains the first and also includes angles with log q_{j+1} = (log qⱼ)^1.04 + O(1) at every large index. For those angles every subsequence violates the first gap condition. The proof gives an explicit continued-fraction prescription.

**Method.** The proof uses the local maps, random walk estimates, and correlation argument of WYZ §§2–5 and 7. It changes the selection of denominators, gives new bounds on the replication depth and derivatives, and checks the scale requirements in the construction. It yields O(1 / log log log n) correlations for fixed centered Lipschitz observables. The argument leaves the full arithmetic classification open and makes no claim to the extra derivative bound in WYZ Theorem B. [Fayad and Saprykina](https://arxiv.org/abs/math/0502067) established weak mixing for arbitrary Liouville angles.

## Verification

The official problem uses expert review. Read [proof.md](proof.md) alongside [WYZ v2](https://arxiv.org/html/2612.39671v2). The finite checks use only Python's standard library. From this directory run

```console
python -B -I -S check.py
```

Compare stdout with [check_output.txt](check_output.txt), allowing for platform line endings. The script checks rational inequalities, derivative bounds by stage residue, finite block counts and the time-window logic. It includes five negative controls. Rejection means that the indicated proof test fails. It says nothing about impossibility of mixing. The script neither constructs the limiting map numerically nor verifies the analytic lemmas.

The proof and checks were developed with OpenAI Codex. No independent expert review or formal verification is claimed.
