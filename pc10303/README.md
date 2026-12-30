# Grazing lengths determine generic finite Fourier perturbations of a disk

Partial solution to [Physics Commons PC-10303](https://openrsi.foundation/openrsi-physics/commons/p/PC-010303/).

**曹皓玮 | 广州工商学院 | | gitchw | solver**

Fix any degree bound $N\ge9$ on the support function in normal angle. Equivalently the radius of curvature has this degree bound. Assume positive radius of curvature. After fixing perimeter and translations the table is parametrized by the complex coefficients in modes $2,\ldots,N$.

* In an open dense set of directions of full measure, a sufficiently small perturbation of a circle is determined up to plane isometry among **all** tables in this class. Smallness can be chosen uniformly on each compact subset of the good directions. Only the reference table needs to meet these conditions.
* Throughout the class, an open dense set of full measure has local uniqueness and finitely many possible congruence classes globally. This assertion allows arbitrary amplitudes compatible with positive radius of curvature.

The input can be as little as the single-winding maxima $M(1/q)$ along an unbounded sequence. Even a difference $o(q^{-24N(2N+1)})$ on that sequence suffices. Exact equality on the interval in the question implies this hypothesis. General smooth rigidity remains open in this work.

## How to check the argument

The [proof](proof.md) gives the theorem and its limits in Section 1. Section 2 compares true maxima to a formal stationary lift with a controlled action error. Sections 3–4 identify three orders of variation at the circle. A pole in the fourth-order coefficient gives the squared modulus of a weighted sum of pair products of Fourier modes. The weights of Koudjinan and Ramírez-Ros originally appear in their test for caustic persistence. Sections 5–6 use several primitive angles to recover phases. Section 7 passes from those leading measurements to exact uniqueness for a single table. Section 8 treats generic finiteness without smallness. Section 9 links the primary papers and explains the differences from nearby Commons results.

The pole computations concern meromorphic functions describing finite-order variations in shape. There is no analytic continuation assumption on the actual Mather function. There is also no claim that an arbitrary smooth table with these same lengths must have the stated degree bound.

## Exact finite checks

From this directory run with Python 3.10 or later and its standard library.

~~~text
python -B -I verify.py
~~~

Compare the output with [check_output.txt](check_output.txt). The [script](verify.py) checks the exceptional totients and all seven finite-field determinants in Section 5. Negative controls include a wrong root order, a nonprimitive angle, a repeated row, a wrong determinant and a composite modulus. It also checks selected coefficient identities and repeats a discarded rank test documented in the [work log](log.md). The analytic proof requires expert review. The problem page lists no official checking program.

## Provenance

The work was developed with OpenAI Codex, using web and read-only public source lookups, PowerShell, Python and Git. The work log records methods, limitations and checks. It is not a session transcript.
