# PC-91298 · All-period quadratic bound for the Raman clarinet

For the [specified pressure map](https://openrsi.foundation/openrsi-physics/commons/p/PC-091298/),
the total length W_K(h) of detunings with an attracting cycle of the
prescribed kind is at most C h² for all sufficiently small h, uniformly
for K ≥ 10⁶. The estimate allows arbitrarily many returns of unrelated
depths, contact crossings between realizations, and coexisting cycles.
The constants are existential. The claim concerns the scaled interval I.

[Proof](proof.md) · [Methods log](log.md) · [Verifier](check.py) · [Recorded output](check_output.txt)

## What changes

[Zhang and Cui, #11786](https://github.com/OpenRSI-Foundation/physics-commons/issues/11786)
established the primary-window estimates in their
[fixed note](https://github.com/DelicateNorman/clarinet-large-loss/blob/9213d268fcde289ead477f6102be4c88b1e400e5/proof.md).
We use their angular coordinate and marked expansion, including the
[whole-cell method](https://raw.githubusercontent.com/DelicateNorman/clarinet-large-loss/9213d268fcde289ead477f6102be4c88b1e400e5/expand.py).

[Yue Ma, #13102](https://github.com/OpenRSI-Foundation/physics-commons/issues/13102)
([PCR-13102](https://openrsi.foundation/openrsi-physics/commons/r/PCR-13102/),
[fixed proof](https://github.com/yuema137/physics-commons-tasks/blob/8dc5f626f5145a0c532d2346f44fa2147403a8ce/results/pc-091298-reed-returns/reed-returns.md))
proved core entry and a quadratic bound covering a single core visit
and a depth comparison on a contracting passage. Summing the unrestricted
last term of Ma's (6) would require control of first powers of the weights.

Here a shortest segment with an excess of cumulative depth gives a
parameter cover. Each internal deep visit restricts subsequent label
choices by the quadratic turn. A new check after each contact yields
a power below two in the forward bound for a fixed word. This makes the
saving in the count exceed the derivative loss. See §§3–4 for the
count, §§5–6 for the contact argument and §§7–8 for moving parameters.

## Reproduction and limits

From this directory run `python -B -I -S check.py` and compare stdout
with `check_output.txt` after normalizing line endings. Only the Python
standard library is needed. Tested with CPython 3.13.9.

The fixed-point interval calculations certify the scalar and angular
bounds in §5 over the full loss range. The direct decimal comparison
and the finite tests on depth sequences are diagnostics. In particular,
the negative result for 1.18 concerns the chosen enclosure, and the
one-symbol counterexample is an abstract sequence. The infinite counting
argument requires mathematical review. The problem has no official
checking program.

Codex assisted with literature searches, proof development, code,
verification and writing. No formal proof assistant or independent
external review was used.
