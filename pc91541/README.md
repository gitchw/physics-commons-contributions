# PC-91541 · Disordered fermions at zero flux

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091541/) · [Proposal and clarifications](https://github.com/OpenRSI-Foundation/physics-commons/issues/5251) · [Proof](proof.md) · [Methods log](log.md) · [Checks](check_output.txt)

**Partial result toward milestone 1.** The normalized disk pump is $O(L^{-\infty})$ for every number-conserving quadratic model in the question with full Fock ground rank one or two, with arbitrary disorder. No flux gap is assumed. A separate test covers higher bounded degeneracy if one sign space has a uniformly conditioned local spanning matrix with $o(L^2)$ excess columns. Section 8 gives a rank-four example where both signs gain rank on twisting. The general multi-zero-mode problem is open here.

The proof also covers interacting parents with the specified full ground space and its bounded-depth, number-conserving circuit images. Only the stated zero-flux gap and microscopic bounds on the physical Hamiltonian are used. Frustration freeness gives local positive particle and hole matrices. Their zero product survives twisting exactly. At most one of the two ranks can grow if there is just one zero mode. With more modes the second test instead bounds the Chern number on the generator space. A local comparison at a single disk crossing relates these bundle arguments to the prescribed finite-volume pump.

[Qian's accepted result PCR-15588](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15588/) supplies the full-boundary replacement strategy for a trace. The new proof needs no commuting virtual charges. The last example in Section 8 violates that exact criterion even after bounded blocking. The introduction to [proof.md](proof.md) details the relation to prior work, including the standard polynomial obstruction, [BDF Remark 2.12](https://arxiv.org/pdf/2610.21172) and [ZLB Eqs. (8)–(11)](https://arxiv.org/pdf/2107.10316).

## Reproduction

From this directory, run the following commands in order.

```text
python -B -S verify.py
python -B disk_control.py
```

The first uses only Python 3.10+ and its standard library. It checks rational rank and gap calculations, simultaneous rank growth, inconsistent twists, a 16-state interacting Fock example including complex rephasing, a collar obstruction and finite seam geometry. The second is an optional numerical control using NumPy. Output is concatenated in [check_output.txt](check_output.txt). The recorded run used Python 3.13.9 and NumPy 2.3.5. Last digits of the numerical output can depend on the platform.

The numerical control uses the [Qi–Wu–Zhang two-band model, page 1](https://kawabata.issp.u-tokyo.ac.jp/lectures/2024CMP/QWZ.pdf) with hopping one. It forms the lower projector $W$ by Fourier transform and evaluates the split string from $aW+Wa-2WaW$ against the second disk. Only the block from the inside to the outside of the second disk and its adjoint are needed. For antipodal endpoints the midpoint choice for this block is inherited by its adjoint. The full boundary must cancel. The lower signal distinguishes the masses $-1$ and $-3$ and checks the sign and factor $2\pi$. This control uses no local frustration-free decomposition and makes no claim of a counterexample.

There is no official checking program. The analytic proof requires expert review. The scripts exercise specific implications and failure modes only.

Prepared with Codex assistance. No session transcript is included.
