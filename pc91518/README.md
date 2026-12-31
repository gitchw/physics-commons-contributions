# PC-91518 · How many states suffice for nearly reversible three-qubit exchange?

**Partial result.** For all sufficiently small positive losses,

$$
 c\ln^2(1/\delta)\le m(\delta)\le C\delta^{-4}\ln(1/\delta)
$$

for absolute positive constants. [Qingyun Qian, PCR-15562](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15562/) proved finiteness and obtained a logarithmic lower bound and an upper bound of order $\delta^{-12}\ln(1/\delta)$. Both bounds improve here. The order between them remains open.

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091518/) requires one common list per loss, with target-dependent integer counts of at most linear growth. The inverse starts from exactly the specified ideal product and recovers $\lfloor(1-\delta)n\rfloor$ copies. Both maps use deterministic LOCC without outside entanglement and have vanishing whole-output trace distance at each fixed target.

- **Lower bound.** The formation inequality of [Gu, Wang and Qiu](https://arxiv.org/html/2612.22293) controls every dependence among the limiting resource rates. A uniform rescaling of their profiles gives translates of one function. A Mellin estimate detects a quadratic number of directions in the logarithmic scale range. Generator dimensions may be arbitrary and finite at fixed loss.
- **Upper bound.** A whole-copy swap separates a small odd component from an even component whose linear variation cancels. This gives two-way midpoint conversion at cost $O(a^2\log(2/a))$ for displacement $a$. Rounding pairs to grid vertices, keeping explicit Bell reserves and shortening the label sent to the weak party for extremely dilute inputs suffice with three-qubit types alone. The protocol can require very large target-dependent block lengths.

The [proof and source notes](proof.md) give the estimates and identify the steps adapted from [Qian's submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/15562).

## Reproduction

Run the following command in this directory with Python 3.10 or newer. Only the standard library is used.

```text
python -B verify.py
```

Compare with [check_output.txt](check_output.txt). The diagnostic script checks the implicit profile equations against a different parametrization, a finite Fourier grid, local swap gates on amplitudes, weak reduced states, syndrome collisions, integer schedules and sparse flags. Each REJECT line is an expected negative control. These checks do not establish asymptotic LOCC achievability or certify the theorem. The official problem uses expert review.

[Methods log](log.md) · Calculations, proof development, checks and drafting used OpenAI Codex. No official verdict has been obtained.
