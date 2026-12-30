# PC-8126 · Rational rotations of nonplanar wires near an ellipse

**Partial result.** [Physics Commons PC-8126](https://openrsi.foundation/openrsi-physics/commons/p/PC-008126/) asks for a nonplanar integrable wire without total integrability. This work rules out classes of proposed deformations of the noncircular ellipse. The existence question remains open.

For a concrete example consider the nice wire

$$
 (2\sin x,\ \cos x,\ (\pi/1000)\cos 2x,\ (\pi/1000)\sin 2x).
$$

Its only rational rotations supporting invariant circles **filled with periodic points** are $1/4$ and $3/4$. It still has a positive-area family of rotational circles near grazing. It admits no continuous first integral whose regular level components are curves off a closed union of singular levels of phase area zero. This leaves open continuous invariants with arbitrary fibers.

## What is proved

* **Theorem A** treats analytic families with trigonometric-polynomial normal velocity of degree $m\ge3$ and an arbitrary trigonometric-polynomial planar correction at order two. The second-order closing defect is nonzero as a function of phase at all but at most $2\lfloor m/2\rfloor+1$ rational rotations in $(0,1/2)$. For a nonisotropic highest coefficient the bound improves to one and includes $m=2$.
* **Theorem B** treats the circular double harmonic added to any noncircular ellipse. An exact drift detects fourth-order splitting at all lower rational rotations except $1/4$. A family of stationary quadrilaterals realizes the exception.
* The smallness threshold for loss of a particular periodic graph can depend on its rotation. Analytic continuation gives simultaneous exclusion outside a countable set of amplitudes in the connected nice interval through zero. For polynomial families those exceptional amplitudes are algebraic over the coefficients. The [proof](proof.md) explains the scope and the topological use of phase-area nullity in Sections 6–7.

## Reproduction

The catalog specifies expert review. Read [proof.md](proof.md) for the argument and [log.md](log.md) for the development and checks. For optional exact checks use Python 3 with SymPy 1.14.0, tested with Python 3.13.9. From this directory run

~~~text
python -B -I verify.py
~~~

Compare with [check_output.txt](check_output.txt). The five lines beginning with REJECT are expected negative controls. The script checks the chord drift, the equality family, an explicit twist estimate, a real triangle at rotation $1/3$, and finite Laurent identities. The arguments for all frequencies, analytic continuation, the algebraicity statement and the topology of level sets are mathematical proofs and require reader review.

## Sources and scope

1. [Bialy, Mironov and Tabachnikov, Wire billiards, the first steps, v1](https://arxiv.org/pdf/1905.13617v1), §§2, 4, 6, 8.3. Twist, grazing circles, rotation examples and the question.
2. [Bialy and Mironov, Integrable Billiards and Related Topics, v2](https://arxiv.org/pdf/2510.03790v2), §§8, 9.7(2). The ellipse-deformation question.
3. [Dragović and Mironov, On differential equations of integrable billiard tables, v1](https://arxiv.org/pdf/2207.09585v1), Example 4 and Theorem 1. Rotation-orbit integral.
4. [Pinto-de-Carvalho and Ramírez-Ros, Nonpersistence of resonant caustics in perturbed elliptic billiards, v1](https://arxiv.org/pdf/1108.5582v1), Propositions 7 and 14. Planar variational and complex-phase methods. We derive the real shift in our coordinate convention.
5. [NIST DLMF §22.4](https://dlmf.nist.gov/22.4) and [§22.5](https://dlmf.nist.gov/22.5). Jacobi poles and residues.
6. [Fierobe and Sorrentino, On the existence of periodic invariant curves for analytic families of twist maps and billiards, v1](https://arxiv.org/pdf/2407.17090v1), §3 and Theorem 8. Graph theorem background and parameter dichotomy.
7. [PC-9702 #14147](https://github.com/OpenRSI-Foundation/physics-commons/issues/14147) and [Yu's pinned proof](https://github.com/hmyuuu/OP/blob/b870c206250600d721322b4515fc9102e1058438/problems/pc-009702-integrable-nonplanar-deformation-elliptic-wire-billiard-r4/proof.md). Separatrix splitting in an overlapping family. See proof §8 for the distinction between rational graph splitting and the extremal-value obstruction.
8. [PC-8125 #7109](https://github.com/OpenRSI-Foundation/physics-commons/issues/7109) and its [pinned proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/8bcde928b0a58609227c07c55625ba8272fa5ded/pc-8125/proof.md). Total integrability and rotation-orbit deformations.

Prepared with AI assistance in Codex. Source checks, proof development and verification were performed in one session. No independent referee assessment is implied.
