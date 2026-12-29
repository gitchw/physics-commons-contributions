# PC-12477 · A sharp force bound for a complex stratum of diagram 94

**The posted physical question has a negative answer in a prior preprint.** Tejasvi Singh Tomar, [arXiv:2612.44272v1](https://arxiv.org/pdf/2612.44272v1), Proposition 7.3, excludes the diagram for positive curves. His Theorem 1.1 gives a second implication. The [source audit](sources.md) traces both implications, the earlier generic results, and the scope of the author's Lean evidence. The large formal computation was not replayed here.

**Local result in this folder.** Even without a physical real arc or a real total potential, no signed complex germ can lift the first degenerate shape of Tomar §7.3. This note gives a geometric criterion for that shape and determines how closely the Newtonian equations can be satisfied. It retains fixed positive masses, the inverse-cube force, all fifteen exact distance equations and the specified gauge. The approximants can have exactly zero center of mass.

In [the proof](proof.md), the four-body limiting potential must vanish and at least one of the following must hold. The far second moment vanishes, the three wing points are complex collinear, or two spoke cubes coincide. The leading cluster equations and vanishing crossed torque are assumed, as they must hold at an exact end. These conditions force equal wing masses. In their common mass unit, (17) gives every attainable limiting acceleration error in the gauge of the card. Its sharp lower bound (18) is

$$
 \liminf \frac{\|\mathcal R^g\|_m}{|\delta_{15}|^3}
   =\frac{3|BC|}{\sqrt 6}>0 .
$$

Here $B$ is the cubic coefficient in (10), $C$ is the limiting gauge factor defined in §7, and the norm weights both force equations by each mass as specified in §6. Analytic families attain the bound. Section 4 treats all triangle phases by a signed projection inequality. The example in §8 has non-real potential, so it lies outside the real-energy argument. The second degenerate shape and arbitrary complex limits outside the stated stratum are **not** excluded by this local theorem.

## Review and reproduce

1. Read [proof.md](proof.md) for the analytic proof, including the nonvanishing argument, recovery paths, and centering. Equations (2), (15) and (18) refer to three distinct error measurements.
2. Read [sources.md](sources.md) for prior work and [log.md](log.md) for the work record.
3. From this folder run the following command with Python and SymPy available. Tested with Python 3.13.9 and SymPy 1.14.0.

```text
python -B check.py
```

Compare stdout with [check_output.txt](check_output.txt). The script checks symbolic identities, the example and six deliberate mutations. A failed check raises an exception. It contains no input download or approximate root search. It does not automate the analytic proof or certify Tomar's theorem. [Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-012477/) specifies expert review and supplies no official checking program for this entry.

This is a research draft. The local result is offered for review as an extension of a special case, with no claim of independent priority for the all-mass solution.
