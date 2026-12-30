# PC-13457 · What the unmarked area spectrum determines near an ellipse

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013457/) · [Proof and comparisons with prior work](proof.md) · [Work log](log.md)

This is a **partial result** for centrally symmetric symplectic billiards. Affine perimeter is one throughout the comparison. No symmetry axis, integrability or prescribed vertex is assumed.

**For all tables in a sufficiently small neighborhood** the unmarked spectrum determines area and every set of once-winding periodic actions, including nonmaximal ones. The recovery is uniformly Lipschitz in Hausdorff distance from the spectrum truncated at $2.05$ times the area of the normalized disk. The proof resolves symmetries of winding numbers by reversing the orbit and changing signs at alternate vertices. The remaining action deficits separate by period.

**Three shape consequences** are proved with different quantifiers.

| Result | Class and conclusion |
|---|---|
| Theorem 1 | At each fixed radial bandwidth $N\ge4$, open dense coefficient directions in (2) admit local charts modulo rotation. A list of $2N-3$ even-period maxima recovers the coefficients. The lower Lipschitz bound has order $\varepsilon^2$ for coefficient directions at scale $\varepsilon$. |
| Theorem 2 | In the radial $C^7$ topology, a residual set of continuous families over any fixed compact metric parameter space has pairwise distinct spectra. For an open dense set of $C^1$ families over a finite cube, one high even period separates the parameters with a Lipschitz inverse. |
| Theorem 3 | At a residual set of individual radial $C^7$ tables, any centered isospectral radial velocity of class $C^{6,\alpha}$, $0<\alpha<1$, vanishes in that frame. The local estimate (16) controls differences with bounded relative Hölder norm. |

The first two give equi-affine rigidity for paths staying within the corresponding classes enlarged by translations and determinant-one maps. The third is conditional on regularity of the displacement or velocity. A general path need not satisfy any of these extra conditions. The full neighborhood conjecture remains open here.

## Verification

The problem uses expert review. The proof is analytic. For supplementary exact checks, run the following in this folder with standard Python 3.

```text
python -B verify.py
```

Compare with [check_output.txt](check_output.txt). The script solves a cyclic second-difference system and independently evaluates the Fourier expression at three phases for period 12, including two deliberately incorrect variants. It checks an odd-period coincidence and rational inequalities for the cutoffs. These examples do not certify a uniform estimate or a genericity theorem. No download, installation or random seed is needed.

The [source comparison](proof.md#scope-and-sources) distinguishes the 2026 journal article from earlier versions and the dissertation, and separates the related marked-spectrum question from the present unmarked one.
