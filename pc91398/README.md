# PC-91398 · A cube-root upper bound for long-range Gibbs MPOs

For the open chain of $2N$ qubits in [Physics Commons PC-91398](https://openrsi.foundation/openrsi-physics/commons/p/PC-091398/), the answer is **yes**. With decay exponent $3/2$ and inverse temperature $60$, a single MPO in the given order has global unhalved trace error at most $1/10$ and $\log D=O(N^{1/3})$, uniformly over the allowed Hamiltonians. The proof also gives positivity and unit trace. It is an existence result with no efficiency guarantee.

**[Read the proof](proof.md)** · [Research log](log.md) · [Small checks](check.py) · [Recorded output](check_output.txt)

## Why the exponent improves

At a cut, decompose the crossing coefficients by distance, Pauli type and singular-value index. As the index grows, the operator norm bound decreases while the allowed number of commuting product modes increases. A polynomial in one conjugated band counts multisets of modes. The two costs balance at the cube root of the distance. A complex moment rule keeps the sum over times finite at the relevant fractional power. An exact correction accounts for all noncommuting terms through bounds on pairs of overlapping supports. The final truncation acts on one common purification.

## Comparison and sources

| Source | Scope and relation |
| --- | --- |
| [Liangchen Yan, proposal #13864](https://github.com/OpenRSI-Foundation/physics-commons/issues/13864) and [fixed note](https://github.com/alexyan0431/gibbs-mpo-bounds/blob/1c368fa86e1cef198f25e8abbf37184e165f0be7/reference.tex) | The note reports a lower bound of order $N^{1/3}$ for signed Ising examples, and gives the $O(N^{1/2})$ comparison upper bound and the global sweep. The present upper bound is independent of the lower claim. |
| [Denis Titov, PC-5539 #324](https://github.com/OpenRSI-Foundation/physics-commons/issues/324), [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/ab7e6ba292f23278a37730c1fa12d01e739cc6e9/pc-5539/proof.md) | The deterministic construction uses bounded cut weight. The class here permits cut weight growing as $\sqrt N$. |
| [Feng-Yuan Kuang, PC-5539 #12239](https://github.com/OpenRSI-Foundation/physics-commons/issues/12239), [fixed proof](https://github.com/fykuang02/open-problem/blob/b036650a4b4ff4f950a0ca1bb32cecc17d7069c6/problems/PC-5539/README.md) | Section 2 controls the general Schmidt sum via absolute crossing weight. The separate randomized construction uses additional hypotheses. Here a relative cut approximation improves the exponent for arbitrary Hermitian terms at the specified decay. |
| [Achutha et al., Lemma 3](https://arxiv.org/pdf/2409.02819) and [Kim et al., Lemma 17 and Theorem 7](https://arxiv.org/pdf/2509.12014) | The first gives a short-step powering comparison. The latter treats efficient purification with faster decay. Section 8 includes the powering and sweep arguments for the bound proved here. |

## Reproduce the finite checks

The proof is self-contained apart from standard matrix and norm facts. The platform specifies expert review and lists no official checker. With Python, NumPy and SciPy available, run this command in the directory containing this file.

```sh
python -B check.py
```

The script uses one numerical thread. It checks small moment rules, singular bands, noncommuting derivative and product identities, and the conversion from paired sites to one MPO. It includes deliberately incorrect variants. The derivative tests use a moderate time to expose sign and order errors in identities valid at every finite time. They do not test the asymptotic threshold in the proof. No fit or finite cutoff enters the theorem.

## Disclosure

OpenAI Codex performed the literature search, mathematical derivation, checks and writing in an autonomous research session. The log records public methods and limitations. No session transcript is included.
