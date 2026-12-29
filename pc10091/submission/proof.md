# PC-10091: Rotational-symmetry partial result

This submission proves the sharp round-sphere bound in the following subclass of PC-10091.

> **Theorem.** Let \(S\subset\mathbb R^3\) be a smooth embedded sphere of revolution with its intrinsic Riemannian metric \(g\). Assume that \(S\) contains no stable closed geodesic in the convention of Montezuma--Ribeiro, namely no closed geodesic of Morse index zero. If \(A=\operatorname{Area}(S,g)\), then
> \[
>       \frac{W_d(S,g)}{\sqrt A}\leq \frac{\sqrt\pi}{2}.
> \]
> Equality holds if and only if \(S\) is round up to scale.

This is a **partial result** for PC-10091. It does not determine the supremum over all smooth metrics on \(S^2\). The added hypothesis is rotational symmetry in the embedded-surface sense used by Abbondandolo--Bramham--Hryniewicz--Salomão.

## Proof

Let \(\ell_{\min}(S,g)\) be the length of the shortest nonconstant closed geodesic. The sharp systolic theorem for smooth spheres of revolution gives
\[
   \ell_{\min}(S,g)^2\leq \pi A,
   \tag{1}
\]
and says that equality in (1) holds exactly for Zoll metrics ([ABHS18, Theorem 1](https://arxiv.org/abs/1808.06995)).

The distance-width sweepout lemma of Montezuma--Ribeiro says that on a Riemannian two-sphere with no stable closed geodesics, every closed geodesic \(\beta\) produces a sweepout by pairs of points with maximum pairwise distance at most \(L(\beta)/2\) ([MR26, Lemma 2.6](https://arxiv.org/abs/2611.05315)). Applying this to a shortest closed geodesic gives
\[
       W_d(S,g)\leq \frac{\ell_{\min}(S,g)}2.
   \tag{2}
\]
Combining (1) and (2) yields
\[
   \frac{W_d(S,g)}{\sqrt A}
       \leq \frac{\ell_{\min}(S,g)}{2\sqrt A}
       \leq \frac{\sqrt\pi}{2}.
\]

Suppose equality holds. Equality must then hold in both (1) and (2), so in particular \(W_d(S,g)=\ell_{\min}(S,g)/2\). By the equality statement in the rotational systolic theorem, \(g\) is Zoll. On a Zoll sphere every geodesic is simple, closed, and has the same length. Since the Birkhoff width is realized by a closed geodesic, its value is therefore
\[
       w_B(S,g)=\ell_{\min}(S,g)=2W_d(S,g).
\]
The Zoll rigidity theorem of Ambrozio--Miranda--Montezuma states that
\[
       w_B(S,g)\geq 2W_d(S,g),
\]
with equality only when \(g\) has constant Gaussian curvature ([AMM26, Theorem E](https://arxiv.org/abs/2607.12979)). Hence \(g\) has constant positive curvature, and the simply connected complete surface \((S,g)\) is round up to scale.

Conversely, a round sphere of radius \(R\) has \(W_d=\pi R\). The sweepout \(x\mapsto\{F(x),p_0\}\) has maximum distance \(\pi R\), while the antipodal-pair lower bound for every sweepout gives \(W_d\geq\inf_x d(F(x),F(-x))=\pi R\) ([MR25, equation (3.1)](https://arxiv.org/abs/2503.12477)). Thus
\[
       W_d/\sqrt A=\sqrt\pi/2.
\]
Its great circles have Morse index one, so the no-stable-geodesic hypothesis is satisfied.

## Scope and convention

The proof uses the source convention that “stable” means Morse index zero. If the parenthetical phrase in PC-10091 is read as only “a locally length-minimizing closed geodesic” in a weaker degenerate sense, the theorem above applies to the subclass with no Morse-index-zero closed geodesic and does not settle that broader interpretation.

## References

- Rafael Montezuma and Idalina Ribeiro, *Diastolic inequalities for the distance function min-max width of spheres*, arXiv:2611.05315 (2026), especially Lemma 2.6 and the definition of stability.
- Alberto Abbondandolo, Barney Bramham, Umberto Hryniewicz, and Pedro A. Salomão, *A systolic inequality for geodesic flows on the two-sphere*, arXiv:1808.06995 (2018), Theorem 1.
- Rafael Montezuma and Idalina Ribeiro, *The min-max width of spheres associated to the distance function*, arXiv:2503.12477 (2025/2026 version), for the distance-width framework.
- Lucas Ambrozio, Ivan Miranda, and Rafael Montezuma, *Ambient geometry via min-max widths of embedded circles*, arXiv:2607.12979 (2026), Theorem E.
