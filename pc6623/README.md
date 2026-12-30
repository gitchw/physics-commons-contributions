# PC-6623 · Zero entropy for two ranges of negative b

[Theorem 1 and proof](PROOF.md) give a sufficient condition for zero topological entropy of the Lozi map $L_{a,b}(x,y)=(1-a|x|+by,x)$ on the one-point compactification. Let $b=-q<0$ and $q_0=(\sqrt{13}-3)/2$. For $0<q\le q_0$ or $q\ge1/q_0$ we prove

$$
a\le1+q\quad\Longrightarrow\quad h_{\rm top}(L_{a,-q})=0.
$$

This is a partial result for [Physics Commons PC-6623](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6623). It leaves $a>1+q$ open here. Neither the location of the entropy boundary nor the conjecture about countably many algebraic pieces follows from this implication.

## Recurrence in the plane

For $0<q\le q_0$ we classify all recurrent points in $\mathbb R^2$ when $a\le1+q$.

- For $a\le-1-q$ there are none.
- For $-1-q<a<1+q$ there is just the fixed point $(p,p)$, where $p=1/(1+a+q)$.
- For $a=1+q$ the recurrent set contains the **uncountable** segment $x,y\ge0$, $x+y=1/(1+q)$. The map swaps coordinates there. This exhausts recurrence in the plane except at $q=q_0$, where there is exactly one additional orbit of least period three.

The point at infinity is fixed throughout. The proof bounds excursions through $x<0$ and uses the equality cases of a quadratic identity. For negative $a$ a linear recurrence controls the negative parts. The resulting common period bound on recurrent points gives zero entropy by a compactness argument. Inversion transfers the entropy conclusion to $q\ge1/q_0$.

## What the checks cover

With Python and SymPy installed, run the following in this directory. The reference run used Python 3.13.9 and SymPy 1.14.0.

~~~sh
python -B verify.py
~~~

Compare with [check_output.txt](check_output.txt). The script checks algebra in (1)–(5), the parameter transformation, the endpoint orbit and all 1,022 sign words of lengths 1 to 9 at $q=3/10$, $a=13/10$. The count is of formal words, with zero allowed on either branch. Several words can describe the same point. The analytic proof handles arbitrary lengths and nonperiodic orbits.

For a negative control, take $q=1/3$ and $a=4/3$. In coordinates $(x_n,x_{n-1})$ the following cycle lies off the segment.

$$
(1/16,-7/16)\longmapsto(17/16,1/16)
\longmapsto(-7/16,17/16)\longmapsto(1/16,-7/16).
$$

For instance, the first new coordinate is $1-4/(3\cdot16)+7/(3\cdot16)=17/16$. This rules out extending the segment-only description to that parameter. It says nothing about the entropy there or optimality of the parameter range.

## Relation to earlier work

The argument in [PROOF.md](PROOF.md) is self-contained. The references below identify the question and the overlaps with prior results.

1. Zin Arai and Yutaka Ishii, [On parameter loci of the Hénon family](https://arxiv.org/abs/1501.01368v4), §1.3, p. 7. The authors describe the Lozi zero-entropy boundary conjecture.
2. Izzet Burak Yildiz, [Monotonicity of the Lozi Family and the Zero Entropy Locus](https://arxiv.org/abs/1007.0070v2), Theorem 5.1(i), attributed there to Ishii and Sands. This covers $-1\le b<0$, $a\le b-1$, hence our first row for small $q$.
3. Eduardo Liz, Anatoli Ivanov and Juan Bosco Ferreiro, [Discrete Halanay-type inequalities and applications](https://www.dma.uvigo.es/~eliz/pdf/na2003.pdf), Nonlinear Analysis 55 (2003), §5, Corollary 7 and the following remark, p. 677. This gives global attraction when $|a|+|b|<1$.
4. V. Botella-Soler, J. M. Castelo, J. A. Oteo and J. Ros, [Bifurcations in the Lozi map](https://arxiv.org/abs/1102.0034v2), §3.1, equations (5) and (9). The period-two family on $a=1-b$ is known. Their planar coordinates are $(x_n,bx_{n-1})$. Our argument determines which other recurrent points can coexist with this family in the stated small-$q$ range.
5. Jan P. Boroński, Dyi-Shing Ou, Nelson Schuback and Alexandre Trilles, [Discontinuity of the prime end rotation number of a Conley attractor in the Lozi family](https://arxiv.org/abs/2612.30494v1), equation (1), §2 and Theorem 3.14, equation (9). Their determinant parameter equals our $q$. Formally setting $a=1+q$ in their collision polynomial gives $q^2+3q-1$. Their theorem assumes $a>1+q$ and the coordinate rescaling degenerates at equality. The endpoint classification here is proved directly in the original coordinates.

The proof goes beyond the two elementary zero-entropy ranges above by treating $1-q\le |a|<1+q$ and the right endpoint $a=1+q$ for small $q$. See the [work log](log.md) for the checks and corrections.
