# A certificate on every real length through 64

**Theorem.** For $1<s\le64$, the zero of $P_s$ at the origin has multiplicity $\lfloor(s-1)/2\rfloor+1$. All its other zeros are simple and strictly negative. In particular no two nonzero roots collide anywhere in this range.

The proof uses only the first split and integer inequalities. The calculations are in [verify.py](verify.py). All approximants are rebuilt in the verification run. The tests in [tests.py](tests.py) include an independent integration check. No approximate zero is an input.

## 1. Endpoints and intervals

For $0\le s<1$ we have $P_s=1$. The stipulated exact fit gives $P_1=z$, and $P_s=z$ for $1<s\le2$. The first split in the problem yields

$$
 (s-1)P_s(z)=z\int_0^{s-1}P_x(z)P_{s-1-x}(z)\,dx.
$$

The two children are independent conditional on the split, with fresh uniform placements in their respective available intervals. Values at isolated split locations do not affect the integral. For $s>1$ the exact support consists of the integers

$$
 (s-1)/2<k<s.
$$

For example this follows by convolving the augmented count functions as in [the support proof](tails.md#1-scalar-denominator). Equivalently, the terminal gaps are shorter than one and an exact tiling has probability zero. Every intervening count has positive probability, since one can prescribe strictly positive final gaps smaller than one with sum $s-k$ and park in small neighborhoods of the resulting rod positions in order.

Use the unit band $s=n+t$, $0\le t\le1$. The bands $n=0,1$ supply constant input polynomials $1,z$ almost everywhere, respectively. Band 0 is used with its left limit at $s=1$ only inside integrals. For $n\ge2$ use the **closed** band, with potential exponents

$$
 a_n=\lceil n/2\rceil,\ldots,n.
$$

All occur for $0<t<1$. At $t=0$ the exponent $n$ disappears. At $t=1$ the exponent $a_n$ disappears if $n$ is even. The support formula gives the precise degree $\lceil s\rceil-1$, including integers.

For a family $F_{n,k}$ of coefficient functions on the bands write $R_{n,k}(F)$ for the right side of the split at the coefficient of $z^k$. With $\widetilde f(t)=f(1-t)$ and

$$
 B(f,g)(t)=\int_0^t f(u)g(t-u)\,du,
$$

the exact operation for $n\ge2$ is the sum of

$$
\begin{aligned}
 & B(F_{i,l},F_{j,m})(t) &&(i+j=n-1),\\
 & B(\widetilde F_{i,l},\widetilde F_{j,m})(1-t) &&(i+j=n-2)
\end{aligned}
$$

over ordered pairs with $l+m=k-1$. Indeed the fractional parts of the two lengths sum to $t$ or $1+t$. In the second case reflect both parts about $1/2$. All inputs come from earlier bands.

## 2. Certifying the functions

Let $D=70$, $W=2^{384}$, $M=2D+1$, $E=2^{48}$, $N=64$. Use the unnormalized Bernstein basis $t^j(1-t)^{D-j}$. Each $F_{n,k}$ is given by a nonnegative integer column $f$ in that basis divided by $W$. The input bands are exact. On all other bands the verifier checks

$$
 (1-E^{-1})(n-1+t)F_{n,k}
 \ \le\ R_{n,k}(F)\ \le\
 (1+E^{-1})(n-1+t)F_{n,k}. \tag{1}
$$

It checks this coordinatewise in degree $M$. This suffices since each basis function is nonnegative throughout the closed unit interval. It also works if a probability vanishes at an endpoint. For instance at a zero of $F_{n,k}$ it forces the numerator to vanish exactly.

By induction, positivity of the integral and $l+m=k-1$ imply

$$
 (1-E^{-1})^k F_{n,k}\le p_k(n+t)\le (1+E^{-1})^k F_{n,k}.
$$

The bounds start with the two exact input bands, ignoring the single inconsistent endpoint of the constant extension of band 0 inside integrals. Each split multiplies child bounds, then (1) supplies one more factor. Thus with $\Delta=2N/E$ we may use $(1\pm\Delta)F_{n,k}$ as bounds, by Bernoulli's inequality and $(1+E^{-1})^N\le 1/(1-N/E)\le1+2N/E$.

Here are the arithmetic details for reproducing (1).

* For a column $f$, its scaled derivatives at 0 are $b_j=j!\sum_{i\le j}(-1)^{j-i}\binom{D-i}{j-i}f_i$. These are derivatives of $WF$. For two columns with derivatives $b,c$, the coefficient of $t^{j+1}$ in $W^2 B(F,G)$ is $\sum_{l+m=j} b_l c_m/(j+1)!$, by integrating the two monomials. Reversing a Bernstein column reflects the function.
* The code packs the signed derivative list as $\sum b_j 2^{jL}$ with $L$ given by `WIDTH`. Integer multiplication performs the convolution. Each input digit is checked to have magnitude below $2^J$ with $J$ given by `LIMIT`. At most $N$ ordered band pairs and at most $N^2$ count pairs for each contribute to one side. Each derivative digit of a product sums at most $D+1$ terms. The check $2N^3(D+1)2^{2J}<2^{L-1}$ is conservative even with symmetry factors. Taking the centered remainder modulo $2^L$ and dividing out the base after subtracting it recovers each signed digit exactly.
* Multiply by $M!/(j+1)!$ and convert powers $v_i$ to unnormalized degree-$M$ coordinates $\sum_{i\le j}\binom{M-i}{j-i}v_i$ using $1=t+(1-t)$. Adding the two triangles after reversing the second gives the column $H$ of $W^2 M! R_{n,k}(F)$.
* The column of $(n-1+t)F_{n,k}$ in the same scaling is $V=W M!(a\ast f)$, where this star denotes ordinary **discrete** convolution and $a_i=(n-1)\binom Di+n\binom D{i-1}$ with out-of-range binomials zero. This is multiplication by $((n-1)(1-t)+nt)((1-t)+t)^D$. The check is $E|V_j-H_j|\le V_j$ for every $j$. The construction of $f$ by rounded triangular solves from the two ends has no role in the validity of the check.

## 3. Certifying all the signs

Each closed band is covered by its two closed halves. In the first substitute $t=x/2$, and in the second $t=1-x/2$, $0\le x\le1$. After multiplying by $2^D$, the first substitution sends the column $f$ to

$$
 b_j=2^{D-j}\sum_{i\le j}\binom{D-i}{j-i} f_i.
$$

This follows by expanding $2-x=x+2(1-x)$. Reverse $f$ first for the other half.

For each half let $d=n-a_n$ and denote these columns in increasing count order by $b^{(0)},\ldots,b^{(d)}$. The code constructs strictly increasing positive rational radii $u_i/v_i$ for $1\le i<d$. For each such $i$ write $w_j=(-1)^{j-i}u_i^j v_i^{d-j}$. The check on **every** coordinate $l$ is

$$
 \sum_{j=0}^d (Ew_j-2N|w_j|)\, b^{(j)}_l>0. \tag{2}
$$

Taking the lower probability bound for positive terms and the upper for negative terms proves
$(-1)^{a_n+i}P_s(-u_i/v_i)>0$ everywhere on the half, since the basis functions cannot all vanish at once. Candidate radii are obtained from integer square roots of scaled ratios of neighboring column sums and a few rational multipliers. Only the order and (2) matter.

At a fixed length retain witnesses corresponding to counts strictly between the **actual** extreme exponents. The signs near radius zero and near infinity are those of the lowest and highest nonzero terms. These signs and the retained witnesses alternate. The intermediate value theorem gives as many distinct strictly negative roots as the difference of the extreme exponents. This exhausts the degree after the zero factor is removed, proving simplicity. The argument also covers a single count or two consecutive counts without any interior witness.

The full run checks 149,668 residual coordinates and 1,860 rational half-band witnesses, including the closed right endpoint $s=64$. See [check_output.txt](check_output.txt).
