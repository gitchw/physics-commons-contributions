# PC-4743 | One adiabatic equivalence class for binding potentials

The [proof](proof.md) gives an affirmative answer to [Physics Commons PC-4743](https://openrsi.foundation/openrsi-physics/commons/p/PC-004743/). For each fixed particle number, dimension and admissible pair interaction, the real external potentials with a simple bound fermionic ground state are path-connected in the specified sum norm. Each resulting path has a strictly positive minimum spectral gap. The proof gives existence without a quantitative lower bound or an algorithm to find the path.

## Where to check the argument

- Sections 1–2 lift a Dirichlet path with variable kinetic matrices to a path on the full space using bounded external potentials. The two endpoints may have nondecaying bounded parts.
- Sections 3–5 extract a local analytic identity from hypothetical separation, allow higher-order contact, and propagate that identity to averaged kernels. The pair kernel is varied only in this contradiction argument.
- Sections 6–7 use a mixed resolvent derivative to raise the power of a sum over the other particles. Interpolation on refined partitions yields arbitrary symmetric tests and contradicts the rank bound at a polynomial choice of coefficients.

## Prior work

The target is [Garrigue, Remark 3.3](https://arxiv.org/pdf/2012.04054). Binding alone allows degeneracies. [Corso, Theorem 2.1 and Remark 2.5](https://arxiv.org/pdf/2503.18440) address simplicity in one dimension. [Corso on convexity](https://arxiv.org/pdf/2611.40980) concerns the particle number on the line. [Penz and van Leeuwen, Theorem 8](https://arxiv.org/pdf/2206.12366) concerns finite matrices.

The scalar effective mass in [Abylkairov, #8689](https://github.com/OpenRSI-Foundation/physics-commons/issues/8689) inspired the variable-matrix construction. [Its pinned proof](https://github.com/sultan11th/physics-commons-research/blob/ca1536dc8c4875255ec1448b7661a68c125bc4dd/pc-4746/proof.md) proves density, which by itself leaves the possibility of separation. [Abylkairov, #7882](https://github.com/OpenRSI-Foundation/physics-commons/issues/7882) gives [a bounded-domain example](https://github.com/sultan11th/physics-commons-research/blob/73ef8a5fc09f4f2d3a3b7ac5727a88bddd3aa223/pc-4745/proof.md) where all one-body compressions are scalar. The proof here does not assume first-order splitting of any original many-body level. The regularity input is [Costabel, Dauge and Nicaise, Theorem 1.7.1(i)](https://costabel.perso.math.cnrs.fr/publis/CoDaNi_Analytic_Part_I.pdf).

## Reproduction and scope

Read [the method log](log.md). Run from this directory with Python 3.13 and the standard library.

```sh
python -B -I verify.py
```

Compare with [check_output.txt](check_output.txt). The [script](verify.py) checks the projector span in selected dimensions, the sign and factor of the mixed derivative on Dirichlet sine products, centered kernel variations and exact interpolation with negative controls. The cell checks test algebra inside the continuum proof. No discretization is used to infer the spectral gap.

This problem is assigned to expert review. The argument was developed with AI assistance and has no official checker verdict or independent expert certification.
