# A linear bound for the number of single-body candidates

This supplement to [the proof](proof.md) applies even to its exceptional shapes. Fix **one** $k>0,d\in S^1$ and one complex pattern. The spectral counting method and the reference-ball argument below come from [Yin, §8.1](https://arxiv.org/pdf/2612.35174v1#page=17). For analytic obstacles made of several components, Yin obtains a ceiling of the base-two logarithm of family size on the left and gives examples attaining that bound. For a single $C^2$ Jordan boundary we can delete one candidate at a time with strict loss, and replace the logarithm by family size minus one.

For any finite nonempty family $T$ of **distinct** candidates, put

$$
 G_T=\text{unbounded component of }\mathbb R^2\setminus\bigcup_{D\in T}\overline D,
 \quad X_T=\operatorname{int}(\mathbb R^2\setminus G_T),
 \quad Y_T=X_T\setminus\bigcap_{D\in T}\overline D .
$$

Let $N(U)$ count Dirichlet eigenvalues $\le k^2$ with multiplicity, using $H^1_0(U)$, and let $N(\varnothing)=0$. Bounded open sets have compact form embedding by zero extension to a ball. Then

$$
 \boxed{\quad 3(|T|-1)\le N(Y_T).\quad}
$$

**Proof.** At any common support point of two candidates for the same outward direction their tangents and exterior sides agree. The upper half-plane beyond that support line is in their unbounded common exterior. Locally in a graph rectangle the region above both graphs is connected and meets that half-plane. Thus (8) of the main proof applies to each of the two fields. If the graphs differ arbitrarily close, take a sequence with one fixed graph below the other. The field of the lower graph vanishes at both ends of each intervening vertical segment, using agreement from above. Rolle's theorem contradicts (8). Local equality propagates over the whole curve as in [Wu–Yang, Lemma 7.1](https://arxiv.org/pdf/2612.38266v1#page=54). Indeed the set of local coincidences with the same exterior side in the unbounded component is relatively open. At a limit point normals still agree, the region above both graphs meets that component and is connected locally, and the same vertical argument proves local coincidence. The set is therefore closed too. A single connected Jordan boundary is essential in this last step.

For $|T|>1$ choose a farthest point of the union of the closed obstacles from any fixed center. The tangent to the enclosing circle there is a support line, meeting the union at that point alone. Exactly one member contains that point by the preceding paragraph. Delete it to get $S$. The point is in $G_S$ by the outward ray and positive distance to the remaining family. A small ball there meets the deleted interior, so $G_S\cap X_T$ is nonempty. Choose a connected component $Q$ of this open set.

We have $Y_S\subset Y_T$, $Q\subset Y_T$ and $Q\cap Y_S=\varnothing$. The common field of $S$ on $G_S$ vanishes on $\partial Q$. Indeed $\partial Q\subset\partial G_S\cup\partial G_T$. On the first part use the zero trace of a member incident there and continuity of any one representing field from $G_S$. On $\partial G_T$ inside $G_S$ use agreement from $G_T$ with the member incident there. This works even for hidden holes. Both real phases are in $H^1_0(Q)$, since each is continuous to zero and has finite energy there by restriction of a single member's solution. For a real phase $w$ the truncations $\operatorname{sgn}(w)(|w|-\delta)_+$ have compact support in $Q$ and converge in $H^1$ by the Sobolev chain rule and vanishing gradient almost everywhere on the zero level.

The phases are independent over the reals. A dependence on $Q$ extends by continuation to $G_S$ and contradicts the nondecaying sinusoid of a nonzero incident phase at infinity. Thus $k^2$ has multiplicity at least two on $Q$, while the first eigenvalue is simple by connectedness. Hence $N(Q)\ge3$. Zero extension of the low spectral subspaces of $Q$ and $Y_S$ gives disjoint summands in $H^1_0(Y_T)$ with Rayleigh quotient at most $k^2$. The min–max principle gives $N(Y_T)\ge N(Y_S)+3$. Delete down to a singleton to finish. $\square$

**Fixed-data consequence.** Choose one realizing obstacle and a ball $B_R$ containing its closure such that $|v|<1/2$ on and outside the circle. Any other candidate reaching radius $R$ or more would have a farthest point there with outward ray in the unbounded common exterior. The reference total field would vanish there, impossible since its incident part has modulus one. Thus $Y_T\subset B_R$ for every finite subfamily. There are at most $1+\lfloor N(B_R)/3\rfloor$ candidates overall. This is a data-dependent finiteness assertion. No effective choice of $R$ from noisy observations is claimed.

**A deterministic uniqueness class.** Mark a direction for a candidate if some maximizing point in that direction is geometrically nonanalytic. Two distinct equal-data candidates have disjoint sets of marked directions. Indeed, at any marked point, if the other support height were no larger, either the point would be common, already excluded, or it would lie in the other's exterior. In the latter case a small exterior-side chart reaches the outward half-plane, so the other field vanishes along an arc through the marked point by agreement. The real nodal-set argument of §8 forces analyticity there. Thus the other support height must be strictly larger. Reversing roles gives disjointness. In particular the single-wave map is injective among obstacles with a marked point in a common prescribed direction, with no prescribed support height or transverse position.
