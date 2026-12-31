# PC-10756 · Total rigidity in the plane, degrees 3–12

**Partial result for [Physics Commons PC-10756](https://openrsi.foundation/openrsi-physics/commons/p/PC-010756/).** For each integer degree from 3 through 12, for Lebesgue-almost every complex planar polynomial vector field of that degree, the induced foliation on the projective plane has only finitely many affine classes of topologically equivalent members of the same class. The homeomorphism preserves orientation of the ambient space and of the leaves. The comparison member can be arbitrary. No closeness restriction is used.

The result does not assert uniqueness or a numerical bound. Higher planar degrees and dimensions at least three remain outside this proof. The argument does not treat arbitrary homeomorphisms defined just on the affine plane.

## How the proof works

For a labelled field, vary its affine Baum–Bott indices while keeping the order-three holonomy of the line at infinity fixed up to conjugacy. The resulting space of variations is a hyperplane. Its normal can be computed by rational linear algebra, even though actual holonomy depends on analytic continuation.

There are two separate uses of this hyperplane in the [proof](proof.md).

- Sections 3–4 and 7 show that adjoining it to the ordinary index data leaves just the seven infinitesimal affine and field-scale directions. This includes a computer-assisted rank calculation in each of ten degrees.
- Sections 5–6 show that almost every source shares this hyperplane with all equivalent targets after matching singularities. A critical-value argument treats the countably many marking changes at once. The target classes then lie in a single algebraic fiber with finitely many components.

## Reproduction

Run the following from the directory containing this file, with Python 3.9 or later and no additional packages.

    python -B -S check.py

Compare against [check_output.txt](check_output.txt), allowing for platform line endings. [check.py](check.py) uses exact arithmetic modulo 10007 and its square. It checks ranks, moving singularities, the affine orbit, and negative controls. The final column should run from 2 to 20 in steps of 2. The checker is local to this contribution. The problem calls for expert review. A passing run does not certify the analytic argument. See the [method log](log.md).

## Prior results and scope of the advance

- [Ilyashenko and Moldavskis, Theorem 2 and §4](https://arxiv.org/pdf/1010.5736) give the quadratic finite bound of 240 and suggest adjoining higher jets in larger degree. The new part here is the rational hyperplane, the argument controlling all markings, and the degree-specific certificates.
- [Ilyashenko, 2011, Math-Net abstract](https://www.mathnet.ru/eng/mmj420) states at most countably many classes for arbitrary planar degree in the space with distinct singularities at infinity, for orbital topological equivalence. The conclusion here is finiteness in the specified projective category and degree range.
- [Ramírez, Theorem 1 and Corollary 1](https://arxiv.org/pdf/1410.5840) establish stronger quadratic rigidity. No quadratic calculation is part of the new claim.
- [Teymuri Garakani, Mafra and Scárdua, Theorem A, p. 68](https://smm.org.mx/boletin_anterior/v19/n1.pdf#page=71) treats small deformations with topological triviality in the affine plane. The proof here imposes no deformation hypothesis.
- [Lins Neto and Pereira, §§1.1 and 6.2](https://w3.impa.br/~jvp/bb.pdf) give background on the index sum and ask about maximal rank with one fixed invariant line. The calculations also give rank d²+d−1 on that locus in the tested degrees. The rank for unrestricted projective foliations concerns a larger parameter space.
