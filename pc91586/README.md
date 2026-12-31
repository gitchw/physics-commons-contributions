# PC-91586 · Every planar convex table with $C^1$ boundary

**Partial result.** Fix any diameter. From any one interior point off its
line, the unit-speed reflected front covers the closed table to any desired
accuracy at every sufficiently late time. This is uniform on compact sets
of such sources. The table can have flat sides. For a noncircular $C^1$
table of constant width, every interior source works.

In fact, for interior $P,Q$ off the line, **every** sufficiently late
interval $(t,t+\eta)$ contains a specular travel time from $P$ to $Q$.
For possible exceptional sources on the diameter, Section 7 of the
[proof](proof.md) gives a bound in terms of the maximum perimeter of an
inscribed triangle. The case of arbitrary convex tables with corners remains
open here.

## Method and prior work

Maximize the length of a lifted chain of boundary points. At a suitably
chosen ratio of winding to edge count, changing either integer by one
has a limiting effect on length. The two limits can be chosen with
irrational ratio. Near half a turn, comparison with a diameter forces
the first and last impacts away from the artificial endpoint cuts.
Consequently the length maxima are actual billiard paths.

The mean periodic length used here is the positive-length counterpart
of the usual minimal average action for the negative chord length.
The proof develops the required properties directly, including strict
concavity when there are straight boundary segments.

Related work on PC-6521 includes #10439, which covers **all sources on
generic positively curved tables** by optimizing lengths near an isolated
diameter. We use the idea of optimizing paths and approaching targets
from slightly later arrival times. Here the table is arbitrary in the
stated planar class. No unique diameter, generic perturbation or irrational
switching cost is assumed. The source restriction matters, as the disk
center illustrates. The ellipsoid result #1096 and the ball and ellipse
analysis by Ferudun use special geometry. Shmalo treats a polygonal example
from its center. We make no assertion on angular measure or on higher
dimensions.

## Verification

Read [proof.md](proof.md) for the complete argument. PC-91586 is reviewed
by experts. Its page lists no checking program. To repeat the supplementary
checks, from this folder with standard Python 3.10 or newer run

~~~sh
python -B check.py
~~~

[check.py](check.py) compares exact integer grid maxima with brute force,
checks ordering, repetition and both recursions, and tests the two increments
on the analytic disk kernel. An independent angular-momentum construction
checks the velocity reflection law on finite paths. Negative tests cover
an invalid ordering, false strictness on a finite grid, a forbidden source
for the disk comparison and a broken reflection. These tests cannot certify
an asymptotic theorem. See [captured output](check_output.txt) and the
[methods log](log.md).

## Sources opened

- [Physics Commons PC-91586](https://openrsi.foundation/openrsi-physics/commons/p/PC-091586/) and [proposal #15768 with comments](https://github.com/OpenRSI-Foundation/physics-commons/issues/15768).
- [Kang and Knill, Density of wave fronts, Section 5, Conjecture 4](https://arxiv.org/html/2501.14611v1) and [Tabachnikov, Density of reflected wave fronts, in the Heidelberg problem list](https://arxiv.org/html/2602.12896v1).
- [Damböck, Physics Commons #10439](https://github.com/OpenRSI-Foundation/physics-commons/issues/10439), [fixed proof, especially switch.md and paths.md](https://github.com/JD-AI-Research-Labs/physics-commons-pc1605/tree/327e1f4880ce786e1353fa7e6f4a5f880b5d2888).
- [Chen, Physics Commons #1096](https://github.com/OpenRSI-Foundation/physics-commons/issues/1096), [fixed overview](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/99d241e435b03148d9ec6c9509bdc4025a86b464/PC-6521/README.md) and [review #1126](https://github.com/OpenRSI-Foundation/physics-commons/issues/1126).
- [Ferudun, Balls and Ellipses, Theorems 1.2 and 1.3, preprint](https://zenodo.org/records/23454031/files/AMR-129-0019-paper.pdf), [Clopen disk entry](https://clopen.solutions/OP-00515/) and [Shmalo, regular pentagon, preprint](https://zenodo.org/records/25157741) with [PDF](https://zenodo.org/records/25157741/files/pentagon-wave-fronts.pdf).
- [Sorrentino, Computing Mather's beta-function for Birkhoff billiards, abstract](https://arxiv.org/abs/1309.1008) for the connection between periodic perimeters and average action.
