# PC-4693 · Instability at joint C³ regularity on the sphere

**Partial result.** Every family in an explicit nonempty open set has a bifurcation germ that disappears under arbitrarily small joint C³ perturbations, even if one looks for it at *any* new control in the window. There are only two equilibria per slice. The perturbations can be smooth, have a uniform finite bound on the number of cycles per slice, and retain the simultaneous collapse of two cycles at the original control.

The key distinction is the type of the equilibrium receiving those cycles. Two shrinking cycles force the linear and cubic return coefficients to vanish. Either sign of the fifth coefficient can then be imposed at every candidate control at once at arbitrarily small C³ cost. The sign determines attraction or repulsion, which an oriented orbital equivalence preserves.

- [Theorem A and proof](proof.md) give the open set, finite-cycle variant and a separate Baire-category theorem. In the unrestricted C³ space, residually within this open set, a Cantor set of controls has infinitely many hyperbolic cycles accumulating at one pole. Section 7 treats a prescribed degeneracy and explains why a fixed control without a degeneracy constraint gives a different answer.
- [Theorem B and proof](classification.md) classify the germs covered by the section hypotheses. These include all germs of that residual subset. Besides the ordered cycle and direction data on the control plane, one compares integer turn counts up to bounded error when central cycles disappear. Section 5 derives an exact function invariant for a nongeneric pair of synchronized folds.

The negative result concerns bifurcations occurring in generic families in the **joint C³ topology** of [Physics Commons PC-4693](https://openrsi.foundation/openrsi-physics/commons/p/PC-004693/). It does not classify arbitrary sphere families, decide the corresponding C⁵ or smooth-topology conjecture, or assert instability at every control. Changing the angular and radial speeds together by the same positive factor preserves all the orbital tests. Matching periods is unnecessary.

## Reproduction and review

No program is used to prove a mathematical claim. The [problem entry at a fixed revision](https://raw.githubusercontent.com/OpenRSI-Foundation/OpenRSI-Physics/c8363062a32ff7132e354b8bd31f252edeb681d0/commons/p/PC-004693/index.html) specifies expert review. Read from the root of the materials repository with PowerShell.

```powershell
Get-Content -Raw -LiteralPath pc4693/proof.md
Get-Content -Raw -LiteralPath pc4693/classification.md
Get-Content -Raw -LiteralPath pc4693/log.md
git show --check HEAD -- pc4693
```

A short independent check starts with the factorizations in proof §7. Then check the signed-section regularity in §3, the two opposite displacement signs in §4 and the order of the choices of amplitude and support in §5. For the classification, try mapping the two families with ratios 1 and 1+b in §5 of the companion proof. A test based only on the limiting ratio at the origin would give the wrong answer.

To repeat the public issue search with GitHub CLI, use GET for each spelling. Search results can change over time.

```powershell
foreach ($label in 'PC-4693','PC-004693') {
    $query = 'repo:OpenRSI-Foundation/physics-commons "' + $label + '" in:title,body,comments'
    gh api --method GET search/issues -f q="$query" --jq '[.total_count,.incomplete_results,[.items[].number]]'
}
```

## Prior work and scope of comparison

The proofs derive the needed return-map and perturbation facts directly. The following references identify the question, conventions and closest comparisons.

- Ilyashenko, Kudryashov and Schurov, [Global bifurcations in the two-sphere](https://arxiv.org/pdf/1506.06797v2), §1.1, Conjecture 3 and Problem 5, also [Inventiones Mathematicae](https://link.springer.com/article/10.1007/s00222-018-0793-1). The preprint defines joint C³ families and gives instability examples from three controls onward. Its introductory moderate definition is developed there for hyperbolic singularities. We use the broader two-sided marks required by PC-4693.
- [Bakiev et al., Russian Mathematical Surveys 80 (2025)](https://www.mathnet.ru/php/archive.phtml?jrnid=rm&option_lang=eng&paperid=10227&wshow=paper), p. 353, describe the open two-control program. [Goncharuk and Kudryashov](https://arxiv.org/pdf/2003.01269v2), §5.1 discussion of open questions, give higher-parameter examples. The present argument uses loss of control of the fifth jet.
- [Filimonov and Ilyashenko](https://arxiv.org/pdf/2410.11465v2), Theorem 1 and Remark 2, give a C⁵ singularity list and explain the quantifier on occurring fields. The fifth focus jet cannot be assumed controlled in the stated problem. [Bifurcation theory for finitely smooth planar autonomous differential systems](https://www.sciencedirect.com/science/article/pii/S0022039617306150) studies finite-regularity bifurcation functions. Our radial calculation is given directly in §3.
- [Dorovskiy](https://arxiv.org/pdf/2605.12636v1), Definitions 2.4–2.7 and Theorems 2.1 and 3.1, distinguishes moderate equivalence near the large bifurcation support from weak equivalence on the sphere. [Dukov](https://www.mathnet.ru/php/archive.phtml?jrnid=mmo&option_lang=eng&paperid=615&wshow=paper) treats a heart polycycle. Neither configuration is used here.
- [Goncharuk, Ilyashenko and Solodovnikov](https://arxiv.org/pdf/1707.09779v2), §§1.4 and 2.3, study passage near a parabolic cycle in one-control bifurcations. [Bakiev and Ilyashenko](https://arxiv.org/pdf/2510.07036v1), Definition 1, Theorem 2 and Example 7, give a finite-multiplicity setting, a conditional product theorem and a synchronized disappearance example. Theorem B works directly with integer turns and proves a two-sided criterion on the whole sphere in its specified class.
- [Goncharuk and Ilyashenko, Various Equivalence Relations in Global Bifurcation Theory](https://www.mathnet.ru/php/archive.phtml?jrnid=tm&option_lang=eng&paperid=4094&wshow=paper) discusses different equivalences. For this paper and Dukov's paper only the records and abstracts were accessible. No proof step is imported from either.

See the [work log](log.md) for the checks and limitations of the search.
