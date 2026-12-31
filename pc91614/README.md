# PC-91614 · Scalar comparison on smooth planar domains

**Conditional partial result.** Let $G$ be the disk-normalized real scalar finite part minus the corresponding quantity in theory $T$, on the same shape. The [proof](proof.md) gives two results.

1. **A local test for the global conjecture.** If even one violation exists, there are smooth nonconvex inward modifications of the disk with $G\to-\infty$. They can be confined to arbitrarily short arcs with perimeter tending to $2\pi$. Hence even a finite lower bound on this restricted family suffices. This part uses Möbius invariance, strong superadditivity for separated changes and smooth-profile continuity at the disk.
2. **A sharp regularity threshold.** Add the disk Hessian with a remainder uniform on compact sets of smooth profiles. If $C_T/F(D)$ is strictly smaller for $T$ than for the scalar, the comparison holds throughout a $C^1$ neighborhood of the disk. At any fixed smooth background $A$, the finite limits of the gap on smooth nonconvex normal graphs approaching $A$ in $C^{1,1/2}$ fill $[G(A),\infty)$. The gap can also tend to $+\infty$. For higher Hölder exponents it is continuous.

The key estimate controls arbitrarily many frequencies even when the total change is unbounded. Split the deformation into signed local changes. Zoom each change to a disk, bound its cost between two smooth tests, and sum their errors using a Fourier norm of order $3/2$. The amplification argument in §7 can be read separately after §§1–2.

The hypotheses concern the actual symmetric mutual information finite parts. We do not derive them from the existence of the expansion alone. The sign for arbitrary shapes and theories remains open. No counterexample is claimed.

## Reproduction

Read [proof.md](proof.md) for the analytic argument and [log.md](log.md) for source checks and method details. From this directory run the [supplementary tests](check.py) with Python 3.10 or newer.

~~~sh
python -B -I check.py
~~~

Compare with [check_output.txt](check_output.txt). The standard-library tests include four negative controls. Physics Commons lists expert review. These checks cover finite identities and signs only.

## Sources

- [Physics Commons PC-91614](https://openrsi.foundation/openrsi-physics/commons/p/PC-091614/) and [proposal #15867](https://github.com/OpenRSI-Foundation/physics-commons/issues/15867) give the local-algebra MI prescription and scope.
- [Bueno, Casini, Lasso Andino and Moreno, 2307.05164](https://arxiv.org/pdf/2307.05164), (3), (6)–(9), (15)–(16), (A1)–(A3), for the conjecture, orbifolds and normalizations.
- [Bueno et al., 2604.01436](https://arxiv.org/pdf/2604.01436), §2 and §3.1, for the symmetric offsets and the three-dimensional evidence.
- [Bueno, Casini, Lasso Andino and Moreno, 2107.12394](https://arxiv.org/pdf/2107.12394), §1, §2.1 and §5, for the disk and strong superadditivity.
- [Casini, Huerta, Myers and Yale, 1506.06195](https://arxiv.org/pdf/1506.06195), §4, for the regulator and strip terms.
- [Faulkner, Leigh and Parrikar, 1511.05179](https://arxiv.org/pdf/1511.05179), §4.2, for the shape Hessian.
- [Casini, Huerta, Magán and Pontello, 1905.10487](https://arxiv.org/pdf/1905.10487), §2 and §3, for additive observables and the finite symmetry bound.
