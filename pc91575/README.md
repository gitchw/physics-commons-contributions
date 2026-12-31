# PC-91575 · Corner free energy on the original boundary

For every curve in [Physics Commons PC-91575](https://openrsi.foundation/openrsi-physics/commons/p/PC-091575/), the [proof](proof.md) gives the proposed logarithmic term **with bounded remainder for every fixed $0<\beta\le2$**. It gives the matching lower bound at all fixed positive inverse temperatures. This is a partial solution.

Write $F_n=\log(Z_{n,\beta}(\eta)/Z_{n,\beta}(\mathbb T))$ for the capacity-one arclength ensemble, with the same $1/n!$ on both sides. With $h(x)=x+1/x-2$, interior angles $\pi\alpha_p$ and exterior angles $\pi\gamma_p=\pi(2-\alpha_p)$, put

$$
L_\beta=\frac{1}{12}\sum_p h(\alpha_p)
 +\frac14\left(\sqrt{\beta/2}-\sqrt{2/\beta}\right)^2\sum_p h(\gamma_p).
$$

| Fixed inverse temperature | Bound on the given curve |
| --- | --- |
| $0<\beta\le2$ | $F_n=L_\beta\log n+O(1)$ |
| $2<\beta<\infty$ | $L_\beta\log n-O(1)\le F_n\le C_{\eta,\beta}(1+\log n)^2$ |

The sharp upper bound for $\beta>2$ is unresolved. Constants need not be uniform as an angle degenerates or the temperature changes.

## How the boundary enters

The proof uses the positive Jack expansion of the squared norm of a holomorphic function with a quadratic interaction. Its stable Gaussian norm has a sharp frequency asymptotic from a convolution calculation at each prevertex. At low degrees the finite norm retains a fixed fraction of the stable mass. For the upper bound we compare polynomials directly on the original boundary and a localized outer contour. At scale $1/n$ its log capacity is $O(1/n^2)$, and the comparison weight and the change of Gaussian log norm cost $O(1)$ in total. The finite Jack factors are at most one through $\beta=2$. Above two, controlling them requires a larger scale in this argument.

A [separate proof at beta two](beta2.md) derives a finite Gram determinant and controls its difference from the smooth infinite determinant in log scale. It recovers the conjectured limit without the Jack argument.

## Reproduction

This problem has expert review. Run the optional standard-library checks in this directory with Python 3.13 or a compatible recent Python.

```console
python -B -I check.py
```

The [recorded output](check_output.txt) and [method log](log.md) give the test results. No network access or input files are required. Finite checks can detect normalization errors and do not establish the theorem.

- The degree-two test takes $f(z)=z+r/z$. At two particles the linear coefficient of (1) in $r$ is $-e^{-i(t_1+t_2)}(b+\cos(t_1-t_2))$, where $b=\beta/2$. The squared norm follows from the beta law of $\sin^2((t_1-t_2)/2)$ with parameters $b+1/2$ and $1/2$. The code compares this with the two Jack factors using exact fractions. It also tests the one-particle length.
- The square test uses no smoothing. A capacity-one exterior map has derivative $(1-z^{-4})^{1/2}$ with limit one at infinity. Indeed the Laurent primitive has leading term $z$, and its boundary tangent has constant direction on each quadrant, rotating by $\pi/2$ between them. The four segments have equal length, so form a simple square and the argument principle gives exterior univalence. Half its side length is $u=\frac12\int_0^{\pi/2}\sqrt{2\sin(2t)}\,dt=\sqrt{2\pi}\,\Gamma(3/4)/(4\Gamma(5/4))$. By rotating the square, the four sides are rotations of $u(1+ix)$ for $-1\le x\le1$.
- For $\beta=2$ expansion of the Vandermonde gives the normalized Gram determinant. Its entries are zero unless $p-q$ is divisible by four. Otherwise they are $(2/\pi)u^{p+q+1}J_{pq}$ with $J_{pq}=\int_{-1}^1(1+ix)^p(1-ix)^q dx$. Differentiating $(1+ix)^{p+1}(1-ix)^q$ gives the recursion in [check.py](check.py). Scaling contributes $n^2\log u$. The code uses two precisions for the moments and matrix elimination, checks small moments independently and prints $(F_n-F_{n/2})/\log 2$ and $F_n-(\log n)/6$. Using perimeter $2\pi$ instead of capacity one is a negative test.

## Context and sources

The [proposal and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15742) ask about [Johansson and Viklund, Conjecture 1.11](https://doi.org/10.1007/s00222-026-01417-5). Their area-gas result and the energy limits on smooth equipotentials leave a finite-particle comparison to be made. [Johansson and Wolfs](https://arxiv.org/abs/2609.20675) provide context for fixed smooth curves with external fields. The main proof identifies the exact inputs from [Jiang and Matsumoto](https://arxiv.org/pdf/1102.4123) and [Lehman](https://msp.org/pjm/1957/7-3/pjm-v7-n3-p12-p.pdf) and acknowledges [Gorbunov](https://arxiv.org/abs/2510.15172). The second proof uses the half-order kernel related to [Kristel, Schippers and Staubach](https://link.springer.com/article/10.1007/s00208-025-03210-w).

Developed with OpenAI Codex assistance. No expert verdict is claimed.
