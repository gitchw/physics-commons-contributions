# PC-91566 · Disk maximality past the first crossing

For **every** smooth bounded simply connected planar domain $\Omega$ of area $\pi$ and **every** $b_*\le b\le3.8476$,

$$
 E_b(D)-E_b(\Omega)\ge \frac{1-s(\Omega)^2}{500},
$$

where $D$ is the unit disk and $s(\Omega)$ is the maximum of $|\Phi'(0)|$ over conformal bijections $\Phi:D\to\Omega$. Only translated disks have $s=1$. We certify $3.8475387<b_*<3.8475388$. Together with the known radial theorem this gives strict disk maximality for all $0<b\le3.8476$.

**Partial result.** The field interval is uniform over the entire class of shapes. The comparison for arbitrary shapes at $b>3.8476$ remains open here.

## Argument

The [proof](proof.md) compares two gains with the same geometric quantity $1-s^2$. Away from the disk, a logarithmic derivative on torsion levels gives a deficit large enough to cover the disk branch gap. Near the disk, a conformal trial in angular momentum one corrects two low frequencies. An area estimate with multiplicity controls the nonlinear terms even for rapidly varying boundaries. No compactness assumption on the boundary geometry is needed.

## Reproduction

This is an expert-review problem. The accompanying verifier checks the finite inequalities in the proof. It uses integer interval arithmetic and rational calculations in the Python standard library. Run from this directory with Python 3.11 or later.

```sh
python -B check.py
```

Compare with [check_output.txt](check_output.txt), including three negative controls. The [method log](log.md) records searches, diagnostics and verification. For a separate floating-point check of the gauge and signs, [direct.py](direct.py) uses NumPy and SciPy. This optional diagnostic has no role in the bounds.

```sh
python -B direct.py
```

## Sources and prior scope

- [Physics Commons PC-91566](https://openrsi.foundation/openrsi-physics/commons/p/PC-091566/) and [proposal #15707](https://github.com/OpenRSI-Foundation/physics-commons/issues/15707) give the question and normalization.
- [Fournais and Helffer, arXiv:1706.01950](https://arxiv.org/abs/1706.01950) give the torsion gauge and fixed-domain weak and strong field results.
- [Colbois, Léna, Provenzano and Savo, arXiv:2403.11336](https://arxiv.org/abs/2403.11336), Definition 1.1, Conjecture 1.5, Theorem 1.6 and Section 2, give the radial threshold and level-line method.
- [Duncan, The magnetic Neumann disk under deformation](https://zenodo.org/records/24760329), [PDF](https://zenodo.org/records/24760329/files/magnetic-reverse-fk.pdf) and [repository overview](https://github.com/Vexpatrix/magnetic-reverse-fk) cover second variations and ellipses. We did not run the separate certificates of that preprint.
- [Léna and Sundqvist, arXiv:2609.08774](https://arxiv.org/abs/2609.08774) discuss the disk branches and monotonicity. The short interval used here is checked directly.
- [Kachmar and Lotoreichik, arXiv:2312.06161](https://arxiv.org/abs/2312.06161) and [Lotoreichik and Morin, arXiv:2509.08412](https://arxiv.org/abs/2509.08412) were checked for related results on torsion, ellipses and strong-field shape optimization.

OpenAI Codex assisted with the mathematics, code, literature checks and writing. No official machine verdict is claimed.
