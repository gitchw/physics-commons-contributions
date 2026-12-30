# PC-15665 · Volume comparison beyond smooth proximity

**Partial result.** Fix the shorter smooth negatively curved metric $g=h'$ on a closed connected three-manifold. Assume $L_h(c)\ge L_g(c)$ for every nontrivial class and $-B\le K_h<0$. The common-plane hypothesis permits $B=-\min K_g$.

The [proof](proof.md) establishes a volume gap if **either** the unmarked Gromov–Hausdorff distance is sufficiently small **or** the average departure from conformality $\mathcal A_g(h)$ is sufficiently small. The latter is the infimum, over smooth diffeomorphisms homotopic to the identity, of the normalized integral of mean directional stretch minus the cube root of the Jacobian. It vanishes for conformal changes of arbitrary size. A sufficient test uses only small $L^{3/2}$ norm of the excess of largest stretch over geometric mean stretch, measured as a ratio minus one.

For $D$ the log of the optimal unmarked bi-Lipschitz constant, $R=\sup_c\log(L_h(c)/L_g(c))$, and $d=\min(1,\max(D,R))$, the bound is

$$
V_h/V_g-1\ge c_0 d^{5/2}/\log(e/d)
$$

with value zero at $d=0$. Volume equality forces isometry and identical marked lengths. The constants depend on $g,B$ and are existential. No claim is made for arbitrary pairs outside the two conditions. The test of the power in §7 concerns the uniform curvature bound only.

## How the comparison changes

- **Local theorem.** Guillarmou and Lefeuvre require high-order proximity, with regularity above $n/2+2$ in their volume result. Sections 2–3 use their positive-period reduction. Testing the augmented normal operator against its inverse adjoint, with a mixing-time split, bounds the quadratic volume error by the mean times a $C^{1,\alpha}$ norm for any $0<\alpha<1$. This yields the sign and rigidity for smooth competitors close in that weaker norm, without a competitor curvature bound.
- **Geometry.** With a uniform curvature bound the pointwise test in §2 uses time spent in small balls. Section 3 obtains its spatial scale in divergence-free coordinates. Section 4 handles arbitrary changes of marking in compactness. Section 5 extends the sign and gap to averaged departures from conformality. Croke and Dairbekov prove the exact conformal case. Their averaging idea supplies the starting inequality in §5.
- **Curvature and length.** In Dai and Knieper's notation, $S(h,g)\le1$ by length order. For globally separated ranges $\min K_h\ge\max K_g$, a least Lipschitz constant $L>1$ would satisfy their strict (23) and imply $S=L$, a contradiction. Their Corollary 6.12 compares extrema at points paired by an optimal map. Neither test follows just by comparing each common plane. Section 6 gives pairs satisfying the problem that escape those tests and fail to approach $g$ even in $C^2$ after rescaling and pullback. The examples separate hypotheses. They do not require the new theorem to check the volume sign.
- **Entropy.** Marked length order gives $h_{\rm top}(h)\le h_{\rm top}(g)$ by [DK, Theorem 3.17]. In negative curvature these are the volume entropies. If $g$ is hyperbolic, the Besson–Courtois–Gallot lower bound on entropy cubed times volume gives the desired inequality. A common lower bound for two such products leaves the relative order of the volumes undetermined. Mostow rigidity handles normalized hyperbolic structures. The proof of the new estimate uses neither entropy rigidity nor equality of maximal stretch and least Lipschitz constant.

## Reproduction

The main check is mathematical. Read (6) with its mean term, apply (7) to the two tests in §2, then check the inverse change of coordinates, curvature scale, finite-order action and limiting graph in §§3–5.

Run the following from this directory with Python 3.10 or newer, standard library only. The command compares stdout exactly up to line endings, including the negative controls.

```sh
python -I -B check.py
python -I -B -c "import pathlib,subprocess,sys; a=subprocess.check_output([sys.executable,'-I','-B','check.py'],text=True); sys.exit(0 if a==pathlib.Path('check_output.txt').read_text(encoding='utf-8') else 1)"
```

The [checker](check.py) verifies the gauge symbol on a symmetric basis, the cubic Cotton variation, and the small-ball coefficient through degree five with rational arithmetic. The latter uses $\delta=3s$ and tests three rational amplitudes. The coefficient is affine in the amplitude by degree counting. Each check also rejects a deliberate error. The [recorded output](check_output.txt) is supplementary. Physics Commons lists expert review and provides no checker for this problem.

## Sources

**Question and baselines**

- [Physics Commons PC-15665](https://openrsi.foundation/openrsi-physics/commons/p/PC-015665/) and [Xiao Huang's challenge #14518](https://github.com/OpenRSI-Foundation/physics-commons/issues/14518) on the missing local hypothesis. The challenge is prior clarification.
- Alvarez, Lowe and Smith, [Rigidity of the hyperbolic marked energy spectrum and entropy for k-surfaces](https://jep.centre-mersenne.org/item/10.5802/jep.309.pdf), §1.4.1, p. 1202. The domination question appears in the paragraph following Conjecture 1.9.
- Croke and Dairbekov, [Lengths and volumes in Riemannian manifolds](https://www.researchgate.net/publication/38337487_Lengths_and_volumes_in_Riemannian_manifolds), author manuscript, Theorems 1.1–1.2 and proof of 1.2.
- **GL** · Guillarmou and Lefeuvre, [The marked length spectrum of Anosov manifolds](https://annals.math.princeton.edu/wp-content/uploads/annals-v190-n1-p06-s.pdf), Theorem 2, Propositions 2.2 and 4.5, Lemmas 4.1–4.3, §§4.3 and 4.6. The solenoidal injectivity and finite outer automorphism inputs are used as stated there.
- **DK** · Dai and Knieper, [Maximal stretch and Lipschitz maps on Riemannian manifolds of negative curvature](https://arxiv.org/pdf/2507.02617v2), Remark 3.2, Theorems 3.17 and 6.11, Corollary 6.12 and Proposition 7.1.
- Gogolev and Marshall Reber, [A counterexample to marked length spectrum semi-rigidity](https://arxiv.org/pdf/2309.10882v2), Theorem 1. Their obstruction concerns a shrinking diffeomorphism on a surface. It does not reverse the volume order.
- Besson, Courtois and Gallot, [1994 announcement](https://www.persee.fr/doc/cras_0764-4442_1994_num_319_1_59096), Theorem 1 and Corollary 5. See also U. Lang, [Riemannian and Metric Geometry](https://people.math.ethz.ch/~lang/RG.pdf), January 5, 2026 notes, Theorems 8.22–8.23 with proofs of entropy and Mostow rigidity in the setting used for comparison.

**Analytic and geometric inputs**

- **GoL** · Gouëzel and Lefeuvre, [Classical and microlocal analysis of the X-ray transform on Anosov manifolds](https://arxiv.org/pdf/1904.12290v2), Theorems 1.1 and 4.7, (4.8) and the operator bounds following Lemma 4.8.
- **GKL** · Guillarmou, Knieper and Lefeuvre, [Geodesic stretch, pressure metric and marked length spectrum rigidity](https://arxiv.org/pdf/1909.08666v2), pp. 8–10, centered correlations, the mean term and the solenoidal inverse. For the underlying normal operator see Guillarmou, [Invariant distributions and X-ray transform for Anosov flows](https://arxiv.org/pdf/1408.4732v2), Theorems 1.1 and 3.5.
- **Liv** · Liverani, [On contact Anosov flows](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n3-p06.pdf), Theorem 2.4 and the subsequent Hölder extension.
- **ST** · Su and Thieullen, [Lipschitz sub-actions for locally maximal hyperbolic sets of a C¹ flow](https://arxiv.org/pdf/2205.10135v2), Theorem 1.3, alternate positive Livšic input. The Hölder form of Lopes and Thieullen is quoted through GL and GoL.
- **Mur** · Murphy, [A Course in Harmonic Analysis](https://pages.uoregon.edu/jamu/harmonic-analysis.pdf), Theorem 7.1.1 for the frozen system.
- **And** · Anderson, [Cheeger–Gromov theory and applications to general relativity](https://www.math.stonybrook.edu/~anderson/cargese.pdf), Theorem 2.2, p. 5.
- **MT** · Matveev and Troyanov, [The Myers–Steenrod theorem for Finsler manifolds of low regularity](https://arxiv.org/pdf/1605.03850v1), Theorem A in the Riemannian case.
- **Bei** · Beig, [TT-tensors and conformally flat structures on 3-manifolds](https://arxiv.org/pdf/gr-qc/9606055v1), §2, the Cotton–York criterion.

## Work record

[log.md](log.md) records methods and checks. AI-assisted analysis and drafting used OpenAI GPT-6.3 Astra (xhigh) in Codex. The written argument is open to expert review.
