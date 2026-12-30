# PC-15660 · Energy growth of closed k-surfaces

For the [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015660/), count each compact leaf once. Write $E=\int(\lambda_1+\lambda_2)\,dI$ on a closed immersion and $E=2\pi\ell$ on a primitive tube. Let $h$ be the entropy of the unit speed geodesic flow.

The [proof](proof.md) gives two limits for a closed three-manifold with sectional curvature at most $-a$ and $0<k<a$.

$$
\lim_{A\to\infty}\frac{\log N(A)}{A\log A}
=\sup_{S}\frac{-\chi(S)}{E(S)},\qquad
\lim_{A\to\infty}\frac{\log N(A,g)}{A}=\frac{h}{2\pi}\quad(g\ge2).
$$

The supremum is over individual closed immersed $k$-surfaces. For constant sectional curvature $-c$ the two values are $(c-k)/(4\pi\sqrt{k})$ and $\sqrt{c}/\pi$. The general formula leaves optimization for a given variable metric separate.

## How to check the argument

1. Check the descent through the orientation cover and the graph comparison in §2. The two extrema require different backward times. In §3 read the band attachments around the thickened tree before tracing the final face. The genus-two example explains why reversing these operations fails.
2. Check the two escape cases and the inverse branches in §4 against [Smith, Theorems 1.2.2, 2.8.2, 4.1.1–2 and Lemmas 3.4.2, 4.2.2](https://arxiv.org/pdf/2107.14670v5). In §5, verify the uniform contraction radius, the short returning path, the bounds on deck choices, and recovery of the original cover. This is where the distinction between leaves and covers matters for the first limit.
3. In §6, check the cost of oblique periods shorter than one angular turn, the area of the remainder, and how its triangulation matches the block boundaries. In §§7–8, follow the missing ideal set in the axis coordinates of the long generator and check the loss on discarding nontrivial covers.

This is an analytic proof for expert review. There is no numerical input, simulation or checker to run. References are linked at the steps that use them and compared in §9. The [work log](log.md) records source checks, methods and limitations.

曹皓玮 | 广州工商学院 | | gitchw | solver

AI assistance involved OpenAI Codex in the mathematical development, source review and writing.
