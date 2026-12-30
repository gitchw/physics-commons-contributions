# PC-10091: Rotational-symmetry partial result

This submission proves the sharp round-sphere bound in the following subclass of PC-10091.

> **Theorem.** Let \(S\subset\mathbb R^3\) be a smooth embedded sphere of revolution with its intrinsic Riemannian metric \(g\). Assume that \(S\) contains no stable closed geodesic in the convention of Montezuma--Ribeiro, namely no closed geodesic of Morse index zero. If \(A=\operatorname{Area}(S,g)\), then
> \[
>       \frac{W_d(S,g)}{\sqrt A}\leq \frac{\sqrt\pi}{2}.
> \]
> Equality holds if and only if \(S\) is round up to scale.

This is a **partial result** for PC-10091. It does not determine the supremum over all smooth metrics on \(S^2\). The added hypothesis is rotational symmetry in the embedded-surface sense used by Abbondandolo--Bramham--Hryniewicz--Salomão.

## Proof

We use the liftable unordered-pair sweepouts of [MR26, Definitions 2.1–2.2](https://arxiv.org/pdf/2611.05315v1#page=4). Both point maps are continuous, and the unordered map is homotopic to a diffeomorphism paired with a fixed point. The stability convention is given in [MR, §1.2, p. 5](https://arxiv.org/pdf/2503.12477v2#page=5).

### Simplicity of the selected orbit

Write \(s\) for meridian arclength and \(r(s)\) for distance from the rotation axis. Let \(P_{s_0}\) have least length \(L=2\pi r(s_0)\) among the geodesic parallels. On its [Birkhoff annulus](https://arxiv.org/pdf/1808.06995v1#page=14), [ABHS, Lemma 3.1](https://arxiv.org/pdf/1808.06995v1#page=17) gives the return map and time in coordinates \((\xi,\eta)\), where \(\xi\) is arclength modulo \(L\) and \(\eta\) is minus the cosine of the angle from the positively oriented equator,
\[
  \varphi(\xi,\eta)=(\xi+F'(\eta),\eta),\qquad
  \tau(\xi,\eta)=F(\eta)-\eta F'(\eta).
\]
Thus a critical point \(\eta_0\in(-1,1)\) of \(F\) closes the unit-speed orbit with the same velocity after time \(T=F(\eta_0)\).

For \(\eta_0=0\) the orbit traverses a meridian once, since \(F(0)\) is the meridian length. This is an embedded plane section by the [ABHS setup](https://arxiv.org/pdf/1808.06995v1#page=2). For \(\eta_0\ne0\), the Clairaut constant is \(K=-r(s_0)\eta_0\ne0\). The geodesic misses both poles and its lifted longitude is strictly monotone since \(\dot\theta=K/r(s)^2\) by [ABHS, equation (11) and the Clairaut integral](https://arxiv.org/pdf/1808.06995v1#page=12). By [ABHS, Lemma 4.1](https://arxiv.org/pdf/1808.06995v1#page=18), \(F'(\eta_0)=0\) gives
\[
   (\theta(T)-\theta(0))/(2\pi)=-\operatorname{sgn}(\eta_0).
\]
For \(0\le t_1<t_2<T\) the absolute longitude difference therefore lies strictly between \(0\) and \(2\pi\). The points are distinct. This proves simplicity of this orbit without assuming simplicity of an arbitrary shortest closed geodesic.

### Non-Zoll case

Use the alternatives in [ABHS, proof of Theorem 1, §5, pp. 25–27](https://arxiv.org/pdf/1808.06995v1#page=25). By [equation (10)](https://arxiv.org/pdf/1808.06995v1#page=12), half the contact volume of \(T^1S\) is \(\pi A\). If \(L^2<\pi A\), take the embedded equator \(P_{s_0}\). If \(L^2\ge\pi A\), ABHS find a minimum \(\mu=F(\eta_0)\) on \([0,1]\) with \(\eta_0<1\) and prove \(2\mu^2<\operatorname{vol}(T^1S)\). Evenness gives \(F'(0)=0\) if the minimum occurs at zero. Take the first-return orbit just analyzed. In either case we obtain a simple closed geodesic \(\beta\) with \(L(\beta)^2<\pi A\).

The embedded curve \(\beta\) separates the sphere into two disks and has an annular neighborhood. Since every closed geodesic has positive Morse index by hypothesis, we may apply [MR26, Lemma 2.6, p. 6](https://arxiv.org/pdf/2611.05315v1#page=6) in the simple case covered by its two-sided construction. Its sweepout gives
\[
       W_d(S,g)\leq L(\beta)/2<\sqrt{\pi A}/2.
\]

### Zoll case and equality

To check the simplicity convention of Ambrozio–Miranda–Montezuma (AMM), recall that in the Zoll case \(F\equiv L\) and the unique equator is at the unique maximum of \(r\) by [ABHS, Lemma 4.7](https://arxiv.org/pdf/1808.06995v1#page=24). Every orbit with \(|K|<r(s_0)\) meets the annulus by [ABHS, Lemma 2.2](https://arxiv.org/pdf/1808.06995v1#page=16) and hence is simple over its first return by the argument above. Equality \(|K|=r(s_0)\) is possible only for a tangent vector to that equator. Thus the common prime length is \(L\).

By [ABHS, Theorem 1](https://arxiv.org/pdf/1808.06995v1#page=2), \(L^2=\pi A\). The Birkhoff width equals this common length, \(w_B=L\) ([AMM, p. 5](https://arxiv.org/pdf/2607.12979v2#page=5)). By [AMM, Theorem E](https://arxiv.org/pdf/2607.12979v2#page=6),
\[
       2W_d\leq w_B=L=\sqrt{\pi A}.
\]
Equality in the proposed bound forces \(2W_d=w_B\), so Theorem E gives constant Gaussian curvature. It is positive by Gauss–Bonnet, and the metric is round up to scale.

Conversely on a round sphere of radius \(R\), choose the standard scaling \(H(x)=Rx\) from the unit sphere. The reference sweepout \(x\mapsto\{H(x),p_0\}\) gives \(W_d\le\pi R\). The antipodal estimate [MR26, equation (3.1), p. 13](https://arxiv.org/pdf/2611.05315v1#page=13) gives
\[
    W_d\geq\inf_{x\in S^2}d_g(H(x),H(-x))=\pi R.
\]
Since \(A=4\pi R^2\), the claimed ratio follows. Every great circle and every iterate has negative second variation in the parallel normal direction, as required.

## Scope and convention

The proof uses the source convention that “stable” means Morse index zero. If the parenthetical phrase in PC-10091 is read as only “a locally length-minimizing closed geodesic” in a weaker degenerate sense, the theorem above applies to the subclass with no Morse-index-zero closed geodesic and does not settle that broader interpretation.

## References

- **ABHS.** Alberto Abbondandolo, Barney Bramham, Umberto L. Hryniewicz and Pedro A. S. Salomão, [*Sharp systolic inequalities for Riemannian and Finsler spheres of revolution*](https://arxiv.org/abs/1808.06995v1), Theorem 1 and its construction in §§1–5.
- **MR26.** Rafael Montezuma and Idalina Ribeiro, [*Diastolic inequalities for the distance function min-max width of spheres*](https://arxiv.org/abs/2611.05315v1), Definitions 2.1–2.2, Lemma 2.6 and equation (3.1).
- **MR.** Rafael Montezuma and Idalina Ribeiro, [*The min-max width of spheres associated to the distance function*](https://arxiv.org/abs/2503.12477v2), §1.2 for stability.
- **AMM.** Lucas Ambrozio, Ivan Miranda and Rafael Montezuma, [*Ambient geometry via min-max widths of embedded circles*](https://arxiv.org/abs/2607.12979v2), pp. 5–6 and Theorem E.

## Acknowledgment

We thank [u9lyfish for the review of #14126](https://github.com/OpenRSI-Foundation/physics-commons/issues/14126#issuecomment-8199685383), which identified the two citation errors and the need to justify simplicity. The broader rotational argument in that review is the reviewer's contribution. This correction retains the original hypotheses and uses the ABHS construction.
