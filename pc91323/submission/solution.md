# A single-frequency characterization and the fifth minimum for PC-91323

曹皓玮 · 广州工商学院 · GitHub gitchw

This is a partial result for [PC-91323](https://github.com/OpenRSI-Foundation/physics-commons/issues/12157).
We refer to the [fixed note of Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/michelson-blind-frequencies/blob/983e561eabc39feae30b4cc9c93990d4afe93e00/proof.md) as ZC.
The model, the original convergence theorem, the first four minima, the lift mechanisms, the 63-entry template and the prime joining argument are theirs.

## 1. Results

A word $w$ of length $n$ acts from left to right by $x\mapsto x-\epsilon L_a(x)$ for each successive letter $a$. Call a pair $u,v$ order $r$ if the two outputs agree through degree $r$ in $\epsilon$ at every starting point for every pair of locally positive real analytic delays. Throughout, length is per word. Set

$$
c_j=[u_j=A]-[v_j=A],\qquad P(z)=\sum_{j=0}^{n-1}c_j z^j .
$$

Let $N_r$ be the minimum length at order $r$ with no zero on the unit circle except at 1, and $M_r$ the minimum with just $P(-1)\ne0$. Our results are as follows.

**Single-frequency limit.** Put $\delta_r=1/3$ for even $r$ and $2/3$ for odd $r$. The sequence $(M_r+\delta_r)/2^r$ is nonincreasing and

$$
\boxed{\displaystyle
\lim_{r\to\infty}\frac{N_r}{2^r}
=\lim_{r\to\infty}\frac{M_r}{2^r}
=\inf_{r\ge1}\frac{M_r+\delta_r}{2^r}
=\inf_{k\ge1}\frac{M_{2k}+1/3}{4^k}.}
$$

In particular $N_r-M_r=o(2^r)$. Since $\ell_r+\delta_r=4\cdot2^r/3$ for $\ell_r=\lfloor 4\cdot2^r/3\rfloor$, a single order with $M_r<\lfloor 4\cdot2^r/3\rfloor$ would lower the limiting upper bound strictly below $4/3$. The value of the limit remains open.

**Lower bounds.** The following additive bounds strengthen the cube-root estimate in ZC.

$$
N_r \ge
\begin{cases}
2^r+2\cdot 3^{(r-1)/2}-1,& r\ge3\text{ odd},\\
2^r+4\cdot 3^{r/2-1}-2,& r\ge4\text{ even}.
\end{cases}
$$

**Fifth order.** $N_5=61$. Exactly eight ordered pairs attain this length. They form one orbit under exchanging the beams, exchanging the two letters everywhere and reversing both words. This last result uses the exhaustive integer computation in Sections 4–6.

## 2. Why one frequency suffices for the limit

**Divisibility.** As in ZC §2, use affine delays $b_a+x$ at zero with distinct positive $b_a$. The output difference is
$-\epsilon(b_A-b_B)\sum c_j(1-\epsilon)^{n-1-j}$.
Thus $P=(1-z)^r H$ with $H\in\mathbb Z[z]$, since reversal preserves the order at 1 and division is by a polynomial with unit leading coefficient. In particular $M_r\ge2^r$.

**Lifts.** We give the details needed to use ZC §4 under the weaker response condition. A letter acts on functions by pullback $D_af(x)=f(x-\epsilon L_a(x))$. The product $D_w$ in word order evaluates at the final point, so order $r$ is equivalent to $D_u-D_v=O(\epsilon^{r+1})$ on all analytic functions. Each factor is $I+O(\epsilon)$ and formally invertible. A common initial or final letter can therefore be removed, changing the filter by at most a monomial. Both endpoints differ in a minimum pair.

Appending the swapped pair at offset $b\ge n$ after identical filler cancels the first possible operator difference and multiplies the filter by $1-z^b$. Starting at $AB,BA$ and always using the smallest odd $b\ge n$ gives lengths $\ell_r=\lfloor 4\cdot2^r/3\rfloor$ by the recursion $\ell_{r+1}=2\ell_r+[\ell_r\text{ even}]$. Hence $M_r<2^{r+1}$. Every shortest relaxed filter satisfies

$$
|P(-1)|=2^r,\qquad H(-1)=\pm1 .
$$

**Dyadic orders.** Such a filter cannot vanish at *any* nontrivial root of unity of power-of-two order. For order $2^k$, $k\ge2$, a zero would imply $z^{2^{k-1}}+1$ divides $H$ over the integers. Its value at $-1$ is 2, a contradiction. Order 2 is excluded by definition. This is what allows the use of a relaxed seed in the joining step.

For completeness, reversing both words multiplies the coefficient of the first possible difference, at degree $s+1$ for an order-$s$ pair, by $(-1)^s$. To see this, first replace each factor by its inverse. Its underlying map is of the same form with formal delay $-L_a+O(\epsilon)$. The identities through degree $s$ are polynomials in finite delay jets, valid on an open set and hence identically, even after substitution of formal jets. At the first possible difference only the constant delay jets of the substitution enter, giving $(-1)^{s+1}$ by changing $\epsilon$ to $-\epsilon$. Inverting the whole products reverses the words and negates the leading difference.

Take a shortest relaxed pair at order $s$, write $n=M_s$, and append its reversal at offset $b=n+e_s$ where $e_s=s\bmod 2$. Use the orientation with multiplier $\sigma=(-1)^{s+1}$ (swap the reversed beams for a minus sign). The difference cancels through degree $s+1$. Its filter

$$
Q(z)=P(z)+\sigma z^{b+n-1}P(1/z)
$$

has degree $b+n-1$, nonzero endpoints, reciprocity sign $\sigma$, and $Q(-1)=2P(-1)$. The same unit argument excludes all nontrivial dyadic orders for $Q$. Hence

$$
M_{s+1}\le 2M_s+e_s,\qquad e_s+\delta_{s+1}=2\delta_s .
$$

This proves the asserted monotonicity. Let its limiting value be $C$. Then $M_r/2^r\to C$ and $\liminf N_r/2^r\ge C$.

**Transfer to the full response test.** Fix $s$. Starting at $Q$, keep lifting at the smallest odd spacing. At order $s+1$ the length has parity $e_s$. Each ordinary lift changes the parity, so the lengths $l_j$ starting with $l_s=M_s$ satisfy $l_{j+1}=2l_j+e_j$ throughout. Thus

$$
\frac{l_r+\delta_r}{2^r}=\frac{M_s+\delta_s}{2^s}\quad(r>s).
$$

The resulting main filter $F$ is $Q$ times factors $1-z^{b_i}$ with odd $b_i$. Its degree $d=l_r-1$ is of order $2^r$, its endpoints are nonzero and its reciprocity sign is $(-1)^r$. The fixed factor $Q$ avoids orders 2, 4 and 8. These are exactly the hypotheses needed by ZC Sections 5–6. For clarity, the transfer argument is included below. It costs $o(2^r)$ for each fixed $s$. Consequently $\limsup N_r/2^r\le(M_s+\delta_s)/2^s$. Taking the infimum proves all the equalities in Section 1, including the even subsequence formula. There is no assumption of a uniform error bound in $s$.

### Details of the transfer from ZC

Use the palindrome $T$ specified by ZC §5 (the 63 signed digits in [template_check.py](template_check.py)). Its moments of orders 0 through 5 vanish and its only root-of-unity orders are 1, 2, 4 and 8. The script independently divides by every possible cyclotomic factor. Indeed $\varphi(q)^2/q\ge1/2$ by the prime-power formula, since only the factor from $2^1$ can be below 1. Hence $\varphi(q)\le62$ implies $q\le2\cdot62^2$.

For a pair of order $m\ge5$, pad both words identically to length $D$. Use the pair as a block for $+1$, its swap for $-1$, and two copies of the second word for 0. Remove the final shared padding. This multiplies the filter by $T(z^D)$ and raises the order by at least six. In fact write the two block operators as $I+X+Y,I+X$, where $X=O(\epsilon)$ and $Y=O(\epsilon^{m+1})$. Two occurrences of $Y$ already exceed degree $m+6$. For one occurrence the difference at $X^aYX^b$ is $\sum T_j\binom ja\binom{62-j}b$, zero for $a+b\le5$ by the moments.

Build an auxiliary pair from $AB,BA$ by ordinary lifts to order $m\in[5,10]$ congruent to $r$ modulo 6, then use the template to reach $r$. At each step choose an odd prime spacing or pad length $D$ between $x$ and $1.01x$ with $x$ the larger of $r^4$ and the current length. Exclude prime divisors of the $b_i$ and of the orders of torsion zeros of $Q$. There are $O(r^2)$ exclusions because there are $O(r)$ spacings of $O(r)$ bits. Also exclude any $D$ sending a non-torsion unit zero of $Q$ to a zero of $T$ under the power map. There are only finitely many such exponents for fixed $Q$, by distinctness of powers. The prime number theorem supplies an allowed prime for all sufficiently large $r$. Thus every nontrivial torsion zero of $F$ keeps its order, outside $\{1,2,4,8\}$, and no non-torsion zero is shared either.

The auxiliary filter $G$ has reciprocity sign $(-1)^r$ and length $O(r^4(63\cdot1.01)^{(r-m)/6})=o(2^r)$. If needed append a copy at another allowed odd prime spacing, multiplying by $1+z^D$ without introducing any shared unit zero away from 1. This makes $g=\deg G$ opposite in parity to $d$.

Finally let $p$ be the least prime at least $d+g+2$ and take $b=(p+d-g)/2\ge d+1$. Concatenation with common filler gives $F+z^bG$ of order $r$. At a unit zero away from 1, both terms are nonzero. Conjugation and the common reciprocity sign give $z^{2b+g-d}=z^p=1$. This would force both $\Phi_p$ and $z-1$ to divide a polynomial of degree $b+g\le p-1$. The contradiction proves the response test. Since $g=o(d)$ and $p/d\to1$, the final length is $d+o(d)$.

## 3. The exact residue lattice at order three

Orient the beams so $P(-1)>0$. Write $t_i=\sum_{j\equiv i\pmod3}c_j$ for $i=0,1,2$. In $\mathbb Z[z]/(z^3-1)$ multiplication by $1-z$ acts on triples by a cyclic difference $D=I-S$, with $S$ the forward cyclic shift. Its image is the entire lattice $\Lambda$ of zero-sum integer triples, as the differences of adjacent coordinate vectors generate it. On $\Lambda$ one has $I+S+S^2=0$, hence $D^2=-3S$. Moreover

$$
D\Lambda=\{t\in\Lambda:t_0\equiv t_1\equiv t_2\pmod3\}.
$$

Indeed adjacent differences of a zero-sum triple are equal modulo 3. Conversely, solving $Dx=t$ gives an integral solution unique up to a constant triple. Its coordinate sum is divisible by 3 when the $t_i$ are congruent (set $x_0=0$, $x_1=t_1$, $x_2=t_1+t_2$), so a constant shift makes it zero.

Thus the image of $(1-z)^r\mathbb Z[z]$ after reduction consists exactly of $3^{(r-1)/2}\Lambda$ for odd $r$ and $3^{r/2-1}D\Lambda$ for even $r$. A nonzero element of $\Lambda$ has minimum $\ell^1$ norm 2. In $D\Lambda$ norm 2 is impossible, the norm is even and $(1,1,-2)$ attains 4. The full response test at a primitive cube root forces $t\ne0$, since $P(1)=0$. Denote the corresponding minimum norm by $L_r$.

Let $a_i=\sum_{j\equiv i\pmod3,\,0\le j<n}(-1)^j$. Each coefficient differs from its alternating target by absolute distance $1-(-1)^j c_j$, so

$$
n-2^r\ \ge\ n-P(-1)\ \ge\ \|t-a\|_1\ \ge\ L_r-\|a\|_1.
$$

For $n\bmod6=0,1,2,3,4,5$ respectively, the values of $\|a\|_1$ are $0,1,2,3,2,1$ by summing a partial period. Put $B=2^r+L_r$. Always $n\ge B-3$. For odd $r\ge3$, $B\equiv2\bmod6$, so $B-3$ and $B-2$ would have norms 1 and 0, respectively, both impossible. For even $r\ge4$, $B\equiv4\bmod6$, and $B-3$ would have norm 1, also impossible. This proves the bounds. At $r=1,2$ the same residue test gives 2 and 7 using $B=4,8$ and $n\ge2^r$. The improved additive term is still $o(2^r)$.

## 4. Order five, the witness and the search domain

In word order, take

```text
ABBBABAAABABABABBBABAAABBBABABABBBABAABBABAABBABBAABABBABBABA
BBAAAABBBABABAABBABBBABAAABABABBBABABABABABBABBABABABABBAABAB
```

Here and below [verify.py](verify.py) uses only integer arithmetic for the mathematical tests. The two words have length 61. Counts of each of the 62 nonempty binary subsequences of length at most five agree, including multiplicities of embeddings. For a target, initialize prefix counts to $(1,0,\ldots,0)$ and scan the word. For each matching target letter, add the preceding prefix count, updating in decreasing prefix length. This counts every embedding by its last index. In the product of $D_a=I+(D_a-I)$ the coefficient of the ordered product of the selected differences is exactly that count. Each selected difference costs at least one power of $\epsilon$, so the matching counts suffice for order five.

The alternating sum is 32. The primitive polynomial remainder algorithm gives
$\gcd(P,z^{60}P(1/z))=(z-1)^5$ with monic normalization. Every unit root would also be a reciprocal root by conjugation. This proves admissibility without sampling frequencies. Neither subsequence equality nor a minimal gcd is imposed as a necessary condition.

A shorter pair can be extended to length 60 by appending the same letters to both words. This preserves order and leaves $P$ unchanged. We therefore search **all** length-60 filters, allowing zero ends. Once these are excluded, length 61 can be searched with both ends nonzero, by common-letter removal. Normalization forces $P(-1)=32$ in both cases. In Section 3, $a$ is zero at length 60 and $(1,0,0)$ at 61, so $\|t\|_1\le28$ and $\le30$ respectively. Since $t\in9\Lambda$ is nonzero with norm a multiple of 18, it is precisely a permutation of $(-9,0,9)$.

## 5. Exhaustive coefficient enumeration

[enumerate.cpp](enumerate.cpp) uses $s_g=\sum_{j\equiv g\pmod6}c_j$ for $0\le g<6$. For each permutation of $t$, loop through all possible $s_0,s_2$. Then $s_4=16-s_0-s_2$ by $P(1)=0$ and $P(-1)=32$. Each odd group is fixed by $s_g+s_{(g+3)\bmod6}=t_{g\bmod3}$ for $g=0,2,4$. Reject totals outside the group capacities.

For each group separately, list every string of coefficients $-1,0,1$ as base-three digits, using the endpoint rule only at length 61. Bucket by $s_g$ and $h_g=\sum_i i\,c_{g+6i}\bmod3$. For $k=1,2,3,4$ the group contribution to the $k$th raw moment is congruent to

$$
g^k s_g+6k g^{k-1}h_g\pmod{18k}.
$$

Indeed replacing the local sum by its residue changes the linear term by a multiple of $18k$. For $k=1$ there is no higher term. For $k=2,3,4$ the higher terms have integer coefficients $(36)$, $(108,216)$ and $(216,864,1296)$ respectively in powers of $g,i$. These are divisible by 36, 54 and 72 respectively. Retain every bucket combination summing to zero in these four congruences.

Within each such job, split the six lists into two sets to minimize the sum of the Cartesian product sizes. Enumerate both products completely. The key of a row is a fixed linear combination of its four raw moments modulo $2^{64}$. Each genuine match has opposite keys. The smaller side stores **every** row in a bucket chain, including repeated keys. For each other row the complete opposite bucket is traversed. On equality of keys, decode both mixed-radix indices and check all five integer moments $\sum c_jj^k=0$, $0\le k\le4$, directly. These are equivalent to divisibility by $(1-z)^5$ by the triangular change to binomial moments. Collisions can only add work. No ordering of tied list sizes matters.

Only key arithmetic uses intentional wraparound. Products and accumulated job sizes have explicit bounds checked before multiplication or addition. Group codes are below $3^{11}$, the smaller table is guarded at eight million entries, and even $61\cdot60^5$ fits in signed 64 bits. The largest actual table has 2,160,000 entries. Visit counts and overall stage totals are checked independently of compiler assertion settings.

Finally, for each prime from 5 through 61 in increasing order, discard a filter if **all** sums by exponent modulo that prime vanish. Then $z^p-1$ divides $P$ for that prime $p$, certifying an extra blind frequency. No converse is needed.

| Length | Group totals | Nonempty jobs after congruences | Moment matches | After prime checks |
|---:|---:|---:|---:|---:|
| 60 | 126 | 1,548 | 235,499 | 9,818 |
| 61 | 140 | 1,860 | 435,070 | 44,626 |

## 6. From a filter to all possible beams

Encode $A,B$ by $+1,-1$ respectively. The letter signs on the two beams are $h_i+c_i$ and $h_i-c_i$ where $h_i=0$ at a difference and $h_i=\pm1$ at an agreement. Use the two-parameter affine delays for sign $w$,

$$
L_w(x)=1+\lambda w+(1+\mu w)x .
$$

These are positive near zero for small parameters. Starting at zero, the exact output is
$-\epsilon\sum_i (1+\lambda w_i)\prod_{j>i}(1-\epsilon(1+\mu w_j))$.
In the coefficient of $\lambda\mu\epsilon^{k+2}$, the intercept is selected at $i$, one slope perturbation at $j>i$, and $k$ other slopes among the $n-2-i$ available. Subtracting the two words and dividing out the common sign and factor 2 gives

$$
\sum_{i<j}(c_i h_j+h_i c_j)\binom{n-2-i}{k}=0,\qquad 0\le k\le3.
$$

The equation at $k=0$ follows from $\sum c_i=0$ and $c_i h_i=0$. For the other three, the column of a free sign $h_i$ has entries
$\sum_{j\ne i}c_j\binom{n-2-\min(i,j)}{k}$.
The verifier computes these by a running prefix sum and the opposite total on the suffix. It lists the signed sums on each half of the free positions and joins all opposite triples, retaining all ties.

Next evaluate two concrete pairs of quadratic delays at zero. Each triple lists the constant, linear and quadratic coefficients in that order.

| Test | $L_A$ | $L_B$ |
|---|---|---|
| 1 | $(1,1,1)$ | $(2,-1,3)$ |
| 2 | $(1,2,0)$ | $(3,2,1)$ |

All have positive constant term. Starting with $X=0$, update $X\gets X-\epsilon(a+bX+dX^2)\bmod\epsilon^6$ for each letter. Any discrepancy refutes universal cancellation. Agreement for these examples alone is never used to prove it.

| Length | Linear completions | After test 1 | After test 2 | Distinct filters after trimming ends |
|---:|---:|---:|---:|---:|
| 60 | 2,442 | 1,048 | 1,048 | 73 |
| 61 | 1,408 | 8 | 4 | 2 |

The counts include every assignment of common endpoint letters. For comparison, the pilot removed common endpoints before assigning signs, still counting once per original filter row. This gave 966, 328, 328 at length 60. We use the full counts above for the proof.

**Excluding the 73.** Remove endpoint zeros only now, which does not affect unit zeros. Each resulting polynomial $R$ has even length and anti-palindromic coefficients, checked individually. Thus $B=R/(1-z)$ is palindromic of degree $2m$ with coefficients given by prefix sums. Set $x=z+1/z$ and $S_i=z^i+z^{-i}$, so $S_0=2$, $S_1=x$ and $S_{i+1}=xS_i-S_{i-1}$. Then

$$
z^{-m}B(z)=f(x)=B_m+\sum_{i=1}^m B_{m+i}S_i(x).
$$

Each line marked `blind` in [the transcript](../check_output.txt) gives the trimmed signs, two integers $k,l$ and $3^m f(k/3),3^m f(l/3)$. The scaled recurrence for $3^iS_i(k/3)$ starts at $2,k$ and uses multipliers $k,-9$. All 73 certificates give strictly opposite signs with $-6\le k<l\le5$. By continuity there is a real root strictly between the endpoints, hence a unit root with $x<2$. The verifier would also accept an exact grid zero away from 2 and fails if neither certificate is found. No assumption about the number of other roots or their multiplicities is involved.

**Classifying the four.** For every surviving length-61 pair we check all 62 counts and the reciprocal gcd as for the witness. The set of four is compared directly with the positive-alternating-sum members of the witness orbit. That orbit has eight distinct elements, and beam exchange restores the other four. This proves both minimality and the classification.
