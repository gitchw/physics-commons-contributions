# PC-6790 · Nodal contacts on differences of convex graphs

**Partial result.** On a local boundary graph $f=g-h$, where $g,h$ are convex and Lipschitz with no smallness restriction, the contact set of interior zeros has upper Minkowski dimension at most **$d-2$** on compact Dirichlet subpatches. A reentrant sector times $\mathbb R^{d-2}$ attains this bound. Examples include graphs with a dense set of downward slope jumps.

Both estimates asked for in [PC-6790](https://openrsi.foundation/openrsi-physics/commons/p/PC-006790/) hold also after adding a sufficiently small arbitrary Lipschitz perturbation. In that larger class the dimension conclusion is a uniform gap below $d-1$. For symmetric uniformly elliptic Lipschitz coefficients the interior nodal area satisfies

$$
 \mathcal H^{d-1}(Z\cap B(x,r))
 \le C r^{d-1}\big(1+N(y,S_0r)\big)^\beta .
$$

The frequency is taken once at a specified interior center. The exponent is linear for the Laplacian. The constants are uniform over solutions with the stated chart and coefficient bounds. For the single frequency the threshold radius may depend on the boundary point. A fixed-ratio volume growth estimate holds on all small chart scales. The proof bounds the number of exceptional dyadic intervals at each center. General Lipschitz graphs without the structural hypothesis remain open here.

## Method

Convexity bounds the number of scales at a fixed center where the boundary normal obstructs the frequency identity. At those scales a separate interior propagation argument replaces monotonicity. A weighted subdivision counts losses point by point. The resulting geometric series bounds both the number of cubes meeting boundary contacts and the sum of interior nodal areas. For the sharp dimension bound, the Hessian measures of the two convex functions control how many cubes still need subdivision before Qian's local estimate applies.

## Reading and verification

- [Proof](proof.md) gives the hypotheses and proof, including the cutoff, the locality of the sharp estimate and examples.
- [Method log](log.md) records source checks, verification and limitations.
- [Finite checks](verify.py) use only Python 3.9 or later. The [expected output](check_output.txt) includes negative controls.

From this directory run

~~~sh
python -B verify.py
~~~

PC-6790 has expert review. The script checks finite geometric and algebraic calculations only. It cannot certify the elliptic estimates or the theorem.

## Sources

- [PC-6790](https://openrsi.foundation/openrsi-physics/commons/p/PC-006790/) and the [submission form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-solution.yml).
- [Gallegos, arXiv:2201.12307](https://arxiv.org/pdf/2201.12307), Theorems 1.1 and 1.5 and the further questions on p. 5. Small-slope contact and frequency estimates.
- [Zhu and Zhuge, arXiv:2303.02046](https://arxiv.org/pdf/2303.02046), Sections 3–6 and Appendix A.2. Admissible-center frequency, boundary subdivision, interior nodal estimate and the quasiconvex area theorem.
- [Cai, arXiv:2405.05044](https://arxiv.org/pdf/2405.05044), Theorem 1.3 and Corollary 1.4. Quasiconvex contact estimate.
- [Cai and Zhuge, arXiv:2403.00279](https://arxiv.org/pdf/2403.00279), Lemma 4.1 and Theorem 5.2. Local harmonic estimates on polytopes, including reentrant corners.
- [Kenig and Zhao, arXiv:2402.08881](https://arxiv.org/pdf/2402.08881), Theorem 1.1. Critical-set control under stronger smoothness.
- [De Silva and Savin, arXiv:1909.00062](https://arxiv.org/pdf/1909.00062), Theorems 1.1–1.3. Boundary Harnack and local bounds.
- [Georgiev and Roy-Fortin, arXiv:1704.04484](https://arxiv.org/pdf/1704.04484), Theorem 4.2. Interior polynomial bound for Lipschitz coefficients.
- [Qian, PC-6788, #13447](https://github.com/OpenRSI-Foundation/physics-commons/issues/13447), [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/3e1728d07ad49a3d3893c9c7da8fa3f5227407a1/problems/mathematical-physics/PC-006788-boundary-contacts/proof.md), Sections 1–6. Source of the local simplex and Carleman argument used only for the sharp DC bound.
- Titov, [PC-6787, #10717](https://github.com/OpenRSI-Foundation/physics-commons/issues/10717) and [PC-6789, #10718](https://github.com/OpenRSI-Foundation/physics-commons/issues/10718). [First proof](https://github.com/DTitovAI/physics-commons-research/blob/3c867094b53ad8d6d879eeb6fe94176a001934bb/pc-6787/proof.md) and [second proof](https://github.com/DTitovAI/physics-commons-research/blob/e0363448fb8f53134e492cb2bf7e8b3e971ae4a8/pc-6789/proof.md). Limits of dimension and length conclusions.
- [Jeznach and Tolsa, arXiv:2612.42592](https://arxiv.org/pdf/2612.42592), Theorems 1.3–1.4. On harmonic functions in $C^1$ domains, their Minkowski bound concerns infinite order and their Hausdorff bound concerns singular points.
- [Cai, Jeznach, Pacati and Puliatti, arXiv:2612.37415](https://arxiv.org/pdf/2612.37415), Theorem 1.1. Quantitative propagation from the boundary in the small-slope setting.
