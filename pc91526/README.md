# PC-91526 · The sharp four-qubit bound through stabilizer rank three

**Partial result.** Among arbitrary complex superpositions of three stabilizer states the minimum Pauli fourth moment is the spike value, between 2.150520 and 2.150521. The only equality rays are Clifford images of the spike or its conjugate. This gives the exact maximum of −ln(F/16) on that set.

Every strictly better state must have projective distance greater than 1/10000 from the entire rank-at-most-three set. For a stationary point, in particular any better global minimizer, the distance must exceed 1/240. Distance here is the sine of the projective angle. Global optimality remains open.

## How the proof works

The [proof](proof.md) covers all stabilizer triples by 166 representative spans. In each span, a degree-eight Bernstein subdivision proves either F > 269/125 or distance below 41/1000 from an exact spike in that span. A separate analytic estimate certifies strict local growth for angle tangent up to 1/22 in the full state space.

[Physics Commons PC-91526](https://openrsi.foundation/openrsi-physics/commons/p/PC-091526/) and [Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15290) specify the question and the original plane calculation. [Qian's #15563](https://github.com/OpenRSI-Foundation/physics-commons/issues/15563) proves rank two and local growth up to tangent 1/50. We use and independently check the second-order bound in that work. [Proof §1](proof.md#1-claim-and-prior-work) gives pinned sources, including Ye's spike calculation and the unrestricted bound.

## Replay

Use Python 3.10 or newer and NumPy. The recorded run used Python 3.13.9 and NumPy 2.3.5 with one numerical thread. From this directory, with numerical library thread counts set to one, run

```text
python -B verify.py
python -B audit.py
```

The first command regenerates the full certificate and runs negative controls. An unsuccessful check raises an exception. A successful complete run ends with 498 charts. For diagnosis a case name such as `N4` may be supplied as an argument to the first command, which then checks only the named case. The second command is an auxiliary cross-check. Its sampled last line can vary in the final digits across platforms.

Compare with [check_output.txt](check_output.txt). These are author checks for an expert-review problem without an official checking program. See the [method log](log.md) for the scope of verification and the AI disclosure.
