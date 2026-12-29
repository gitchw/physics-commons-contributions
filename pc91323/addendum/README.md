# PC-91323 addendum · An upper bound of 31/24 by reusing a four-letter overlap

曹皓玮 · 广州工商学院 · GitHub gitchw

For the [Michelson problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/12157) of Xinglang Zhang and Zhiqing Cui, the limiting cost satisfies

$$
\boxed{\displaystyle 1\le \lim_{r\to\infty}\frac{N_r}{2^r}\le\frac{31}{24}
=\frac43-\frac1{24}.}
$$

The new ingredient is a pair of length 85 with a four-letter overlap that can be reused every two orders. This sharpens the upper bound in [Zhang and Cui's fixed note](https://github.com/DelicateNorman/michelson-blind-frequencies/blob/983e561eabc39feae30b4cc9c93990d4afe93e00/proof.md). It builds on the [single-frequency reduction in our original submission, Sections 1–2](https://github.com/gitchw/physics-commons-contributions/blob/a044736101f4995523c4ae7bcac2a003e2eb9548/pc91323/submission/solution.md), also [available locally](../submission/solution.md). Whether the limit equals 1 remains open.

## A small certificate

For a pair of words $U,V$ of equal length, let $P_{U,V}(z)$ have coefficient $[U_j=A]-[V_j=A]$ at position $j$, starting at zero. Let $M_r$ denote the minimum with the original order-$r$ cancellation requirement and only $P(-1)\ne0$ required of the response. We use the reduction

$$
\lim_{r\to\infty} N_r/2^r=\lim_{r\to\infty} M_r/2^r.
$$

In particular the words below may have other blind frequencies. We claim upper bounds on $M_r$ only at finite orders.

Take $U,V$ to be the first and second lines of [seed.txt](seed.txt). They each have length 85. The first word starts and ends with $W=ABBA$, and $P_{U,V}(-1)=64$. The counts of all $2+4+8+16+32+64=126$ nonempty scattered subwords through length six agree between the words.

These finite statements can be checked with standard Python 3.9+ from this directory.

```sh
python -B verify.py
```

For a direct hand specification of the computation, take each target $t$ of length $k\le6$, start the array of prefix counts at $(1,0,\ldots,0)$, and scan a word. For each letter, visit $i=k,k-1,\ldots,1$. If it matches target letter $i$, add entry $i-1$ to entry $i$. The last entry counts all embeddings by their final index. [The verifier](verify.py) also computes the whole prefix tree at once. Both methods agree for the seed and its first lift. Further checks through order 11 and four negative controls are recorded in [check_output.txt](check_output.txt). Only the seed check is needed for the proof.

## The repeatable step

For word $w$ let $S_w$ be the product, in word order, of $1+X_a$ for its letters $a$ in two noncommuting variables. The coefficient of each monomial is exactly its scattered subword count. Write $O_d$ for series with no terms below total degree $d$. If $S_U-S_V\in O_{r+1}$, the pair has order at least $r$ in the physical test. Indeed substitute $X_a=D_a-I$ with $D_a f(x)=f(x-\epsilon L_a(x))$. Each such difference raises the $\epsilon$-order by at least one. Applying the two products to the identity function gives the required outputs for arbitrary analytic delays.

Suppose $U,V$ have odd length $n\ge9$, $S_U-S_V\in O_{r+1}$ and $U$ starts and ends with $W$. Write $U=LW=WR$ and make the two **positive words**

$$
X=LV,\qquad Y=VR .
$$

They have length $m=2n-4$. To verify cancellation let $B=S_V$, $E=S_U-S_V$ and $T=S_W^{-1}$. This inverse exists in the formal series ring because the constant term is 1. It only represents the deletion of the displayed copy of $W$ in each factorization of $U$. Then

$$
S_X-S_Y=(B+E)TB-BT(B+E)=ETB-BTE\in O_{r+2}.
$$

Indeed both $TB$ and $BT$ have constant term 1, so the two terms of lowest possible degree cancel. For the filter let $A_w$ record the positions of $A$ in $w$. From $A_U=A_L+z^{n-4}A_W=A_W+z^4A_R$ one gets

$$
P_{X,Y}=(1-z^{n-4})P_{U,V}.
$$

The exponent is odd, so this doubles the alternating value. In particular $M_7\le166$.

For the second lift take $U'=XAY$, $V'=YAX$, using one common letter at the join. With $B_1=S_Y$ and $E_1=S_X-S_Y$, the new difference is $E_1S_A B_1-B_1 S_A E_1\in O_{r+3}$ by the same constant-term argument. Its filter is $(1-z^{m+1})P_{X,Y}$, again doubling the alternating value because $m$ is even.

Crucially, $U'$ begins with $L$ and ends with $R$. These retain the first and last copies of $W$, respectively, since $n\ge9$. Its length $2m+1=4n-7$ is odd. All hypotheses therefore repeat. The proof uses no inverse delay or additional beam in the actual paths.

## Cost

Starting at $n_6=85$, after $j$ repetitions the constructed lengths satisfy

$$
M_{6+2j}\le n_{6+2j}=\frac{248\cdot4^j+7}{3},\qquad
M_{7+2j}\le 2n_{6+2j}-4.
$$

The alternating value is $2^r$ at each order. Dividing the even-order formula by $64\cdot4^j$ and using the single-frequency reduction gives $248/(3\cdot64)=31/24$. The bound needs neither optimality of the seed nor any exhaustive search. The full-response transfer uses Zhang and Cui's reversal, auxiliary template and prime joining argument as detailed in the cited reduction.

[Research log](log.md) · [Original solution issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/13646)
