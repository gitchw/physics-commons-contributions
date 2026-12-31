# A labelled 493-qubit pair separating gate levels five and four

**Theorem.** For Physics Commons PC-91388, $c(4)\le493$. The graphs below are on the same 493 labels. One single-qubit gate in $\mathcal C_5$ per label maps the first state to the second. No tensor of single-qubit gates in $\mathcal C_4$ does.

Denis Titov [T] obtained $127\le c(4)\le719$ in [PCR-15478](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15478/). The contribution here is the smaller upper bound. The lower endpoint belongs to [T]. Source keys refer to [the bibliography](README.md#sources).

## 1. Gate conventions

Write $D(t)=\operatorname{diag}(1,e^{it})$. For $j\ge2$ multiplication on either side by a Clifford preserves $\mathcal C_j$, by Pauli permutation on the right and inductive Clifford conjugation invariance on the left. Moreover

$$
D(t)\in\mathcal C_j\quad\Longleftrightarrow\quad
t\in(\pi/2^{j-1})\mathbb Z .
$$

The base case $j=1$ is immediate. Conjugating $X$ gives $e^{-it}D(2t)X$, and $Y$ gives the same diagonal factor times $Y$. This proves the induction, including the Pauli step. This is enough for the explicit gates and, after proving axis preservation, for the exclusion. The latter proof allows arbitrary products of gates at a site whenever the **net** gate is in the specified level.

The index 4 in Claudet's $c(4)$ [C] refers to graph level four, which corresponds to gate level five. The moment divisors below are those of [CP, Definitions 8–9]. Sections 3.3 and 3.4 prove the two gate statements directly on the endpoints, without identifying a generated group with a hierarchy level or assuming any particular form for intermediate states.

## 2. Comparison with Titov and the moment conditions

Both pairs use the signed block construction of Kang [K, Section 5] in a closely related way. Titov [T, Sections 4–5] uses the **same nine block widths, ten active patterns, charges modulo eight, sign convention and greedy affine frame rule** as below. Writing $-2$ in place of $6$ changes no charge modulo eight. Both arguments use the local axes fixed by row subsystems and a polynomial obstruction modulo eight. Titov checks two disjoint row bases. Here we check rank directly after deleting each row. These tests establish the same needed property.

The new multipliers and cancellations in Section 3.1 change which masks survive. In Titov's notation a pattern $B$ has index $t=\sum_{i\in B}2^i$.

| Patterns $B$ | $t$ in [T] | Masks in [T] | Masks here | Reduction |
|---|---|---:|---:|---:|
| 01, 02, 12 | 3, 5, 6 | 27 | 27 | 0 |
| 3, 4 | 8, 16 | 14 | 14 | 0 |
| 345, 567 | 56, 224 | 364 | 326 | 38 |
| 58 | 288 | 105 | 29 | 76 |
| 68, 78 | 320, 384 | 210 | 98 | 112 |
| Total before frame deletion | | 720 | 494 | 226 |

For 345 and 567, [T] removes 161 of the $7^3$ possibilities in each pattern by a trilinear expression in the original bits. Rule 1 below uses five binary linear forms in each block and removes 180 per pattern. For the three patterns containing block 8, [T] retains all $3\cdot7\cdot15$ possibilities. Rule 2 cancels contributions across their shared boundary, leaving 127. Both constructions delete 26 frame points and add 25 site vertices. The changed edge count goes from 5 to 95. The quantity minimized in PC-91388 is the vertex count. The two pairs need not share the same frame vectors, row labels or toggles with one another. Each pair separately keeps all its labels fixed.

For integer weights $w$ on binary masks define
$$
M_w(S)=\sum_x w(x)\prod_{i\in S} x_i .
$$
Before deleting a frame we use the following divisibilities.

| degree $j$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| divisor of $M_w(S)$ | 8 | 8 | 8 | 8 | 4 | 2 |

The table is preserved by binary affine changes of coordinates. An XOR of input bits has integer polynomial $(1-\prod_i(1-2x_i))/2$, and complementing a bit subtracts its polynomial from one. A product of $j$ affine bits therefore has coefficients divisible in degree $d$ by $2^{\max(0,d-j)}$, including after reducing repeated powers of a bit. Indeed, reducing powers can only decrease the degree. For each $j\le5$, multiplying this factor by the degree-$d$ divisor (one for $d>5$) gives a multiple of the degree-$j$ divisor. The argument also shows that a polynomial with degree-$j$ coefficients divisible by $2^{\max(0,j-2)}$ retains that property under affine substitution.

## 3. A pair on 493 vertices

### 3.1. Masks and weights

Split 25 bits, low bit first, into consecutive blocks indexed from 0 to 8 with widths

$$
(2,2,2,3,3,3,3,3,4).
$$

For a mask $x$, write $B$ for the indices of its nonzero blocks. Allow precisely the following patterns before discarding zero weights.

| $B$ | initial multiplier $\lambda$ | retained masks per pattern |
|---|---:|---:|
| 01, 02, 12 | 4 | 9 |
| 3, 4 | $-1$ | 7 |
| 58 | $-2$ | 29 |
| 68, 78 | $-1$ | 49 |
| 345, 567 | 1 | 163 |

A string such as 58 means the set of block indices $\{5,8\}$. For each pattern take all nonzero bit strings in each indicated block. Start the multiplier at $\lambda$ and apply these two rules.

1. In either three-block pattern let $a,b,c$ be the three blocks. For a triple $a$ define $L(a)=(a_0,a_1,a_2,a_0\oplus a_1,a_0\oplus a_2)$. Use multiplier
   $1-\sum_{i=0}^4 L_i(a)L_i(b)L_i(c)$.
2. For a pattern ending in 8 let $a$ be its triple and $b$ its quadruple. Set $u=b_0$, $v=b_1$ and $P=(1-a_0)(1-a_1)$. Use the respective multipliers for 58, 68, 78
   $$
   -2(1-u)(1-v)-4uP,\qquad -(1-u)(1+2v),\qquad -(1-u).
   $$

Multiply by $(-1)^{|x|+|B|}$, where $|x|$ is Hamming weight, and take the least nonnegative residue modulo eight. Discard zeros. This gives the 494 masks of `raw()`.

For the rule 1 count, fix $a,b\in\{1,\ldots,7\}$ encoded low bit first. A mask disappears exactly when the sum of the five products equals one. Testing the seven values of $c$ gives three such values for $a=b$ odd, none for $(a,b)=(2,4),(4,2),(6,6)$, and four for each of the other 42 ordered pairs. Thus $4\cdot3+42\cdot4=180$ disappear. In pattern 58 there are $7\cdot3$ choices with $u=v=0$ and $1\cdot8$ further choices with $u=P=1$. In each of 68 and 78 there are $7\cdot7$ choices with $u=0$. These count exactly the nonzero residues.

An explanation of the compression follows. Before changing multipliers the signed sum in one nonzero block is 1 on the empty test, zero on a nonempty proper subset and $\pm1$ on the whole block. The total is 8. The pattern multipliers summed over patterns containing each given block are $(8,8,8,0,0,0,0,0,-4)$. Among joint whole-block tests of degree at most five only two of the first three blocks together can occur, with multiplier 4. This gives the divisibility table in Section 2. The total and block sums here refer to the initial signed integers, before reduction modulo eight.

For rule 1 each subtracted product vanishes when any block is zero. Its integer coefficients in degree $d$ are divisible by $2^{\max(0,d-3)}$ by the XOR expansion. An alternating sum over all nine bits kills every monomial missing a bit, so a test of degree $j$ can only see terms with $d\ge9-j$. For $j\le5$ the surviving sum is thus divisible by $2^{6-j}$, sufficient for the table.

In rule 2 the changes from the initial multipliers vanish at $b=0$ and sum to zero at $a=0$ for every $b$. Thus for the changes we can sum over each full seven-cube, since their extra contributions at the shared zero triple cancel. The degree-$d$ coefficients of the changes are divisible by $2^{\max(0,d-1)}$, and now $d\ge7-j$ is necessary. The signs on the three copies of the boundary $a=0$ agree, and every site monomial takes the same value on those copies. The changes therefore contribute multiples of $2^{6-j}$ for $j\le5$ after combining the three patterns. Reducing each weight modulo eight preserves all required divisibilities. This reduction is made before defining the target edges, since the pair residues modulo sixteen can change.

Define the integer charge

$$
Q(x)=-2+\sum_{i\in B}c_i,\qquad c=(1,1,1,2,2,-2,-2,-2,4).
$$

It is zero on the listed patterns except 567 where it is $-8$. The mass on that pattern is odd by the nine-bit cancellation for the empty test, even after reducing the weights modulo eight. Hence the weighted charge is $8\bmod16$.

### 3.2. The frame and the labelled graphs

In increasing integer order take the smallest mask $o$ as origin. Scan the masks in that order, appending $x\oplus o$ to the basis whenever it increases binary rank. There are 25 basis vectors, as checked in `frame()`. Write $x=o\oplus Ay$ with these basis columns. Keep the weight of $x$ at $y$, deleting zero and the 25 units **in the new coordinates**. Call the remaining 468 masks $R$ and weights $w_y$. This coordinate choice is part of the definition of both graphs. There is no physical change of labels between them.

Label 25 sites by $0,\ldots,24$ and label rows by $25,\ldots,492$ in order of increasing $y\in R$. In $G$ connect each row to the sites in its mask and include no other edges. Put $M(S)=\sum_{y\supseteq S}w_y$ in bit-set notation. In $G'$ add exactly the site pairs

$$
J=\{p:|p|=2,\ M(p)=8\bmod16\}.
$$

There are 95 such pairs. The affine moment rule and the deletion of only zero and unit masks preserve all required moments from degree two on.

For later use, expand $Q(o\oplus Ay)$ as an integer multilinear polynomial in $y$ and reduce coefficients modulo eight. Each nonzero-block indicator before substitution is $1-\prod_{j\text{ in block}}(1-x_j)$. The charge coefficients in degree $d$ are therefore divisible by $2^{\max(0,d-2)}$, and the affine substitution preserves this property. The constant and linear coefficients vanish modulo eight because all frame masks have zero charge modulo eight. The remaining polynomial is of the form

$$
\sum_{2\le |S|\le4} d_S y_S\quad\bmod 8,\qquad
y_S=\prod_{j\in S}y_j,\qquad 2^{|S|-2}\mid d_S .
$$

It vanishes on every retained row. Moreover $\sum_{p\in J}d_p$ is odd. To see this, sum the **integer** expansion with the weights over all 494 masks modulo sixteen. Degrees zero and one contribute zero by the moment table and frame divisibility. Degrees three through five contribute zero by the coefficient and moment divisibilities together, and degrees at least six have coefficients divisible by sixteen. Only pairs contribute, unchanged by frame deletion. Thus $8\sum_{p\in J}d_p=8\bmod16$. The verifier also obtains the coefficients independently by finite differences and directly tests all rows and the residue.

### 3.3. One net gate at each vertex

Use $HD(\pi w_y/16)H$ at row $y$ and $D(-\pi M(\{i\})/16)$ at site $i$. These belong to $\mathcal C_5$ by Section 1. To check the state, conjugate the description at both ends by a Hadamard at every row. The transformed input is the uniform superposition of the computational strings

$$
|z\rangle\,|(y\cdot z)_{y\in R}\rangle,\qquad z\in\mathbb F_2^{25},
$$

with binary dot products. The added phase exponent in units $\pi/16$ is

$$
\sum_y w_y(y\cdot z)-\sum_i M(\{i\})z_i .
$$

The singletons cancel. In each degree $d\ge2$ the coefficient at $S$ is $(-2)^{d-1}M(S)$. Modulo 32 this is 16 on $J$ and zero elsewhere by the table, with degrees above five automatic. Thus the target amplitudes have exactly the extra sign $(-1)^{\sum_{\{i,j\}\in J}z_i z_j}$. After undoing the row Hadamards the output is $|G'\rangle$. In particular each target stabilizer $X_v\prod_{u\sim_{G'}v}Z_u$ fixes it, since flipping bit $v$ in the graph amplitude changes its sign by the parity of precisely those neighbours.

### 3.4. Excluding every tensor of level-four gates

The row incidence matrix still has binary column rank 25 after deleting **any one** row. This finite check is implemented twice, once by covering pivots with dependencies and once by direct deletion. Fix row $y$. In either graph the only nonidentity stabilizer supported inside that row and its site neighbours is the row generator $X_y\prod_{i\in y}Z_i$. Indeed a product of vertex generators contributing there can select no other row generator because of its $X$ component. The selected site vector has zero dot product against all other rows to avoid outside $Z$ components, hence is zero by the rank test.

The reduced density operator on that star is therefore the normalized sum of identity and this generator, by tracing the stabilizer expansion. Any local unitary taking input to output conjugates the generator to itself on this star. Equality of simple tensors forces each factor to preserve the indicated Pauli up to sign. All sites are covered by full column rank. After the row Hadamards **all** factors thus preserve $Z$ up to sign. If they belong to $\mathcal C_4$, each is, up to phase, $X^bD(\pi k/8)$ by Section 1 and the monomial form of such a unitary.

The bit flips must translate the common support subspace to itself. They add some site vector $s$ and its row parities. Evaluating the target quadratic phase at $z+s$ adds only a constant and a binary linear term to its value at $z$. Absorb these in an overall phase and site phases. Consequently some integers $k_y,l_i$ would satisfy

$$
\sum_y k_y(y\cdot z)+\sum_i l_i z_i
=8\sum_{\{i,j\}\in J}z_i z_j\pmod{16}
$$

for every $z$. Finite differences on the Boolean cube recover coefficients over any modulus. For $K(S)=\sum_{y\supseteq S} k_y$, the pair coefficients force $K(p)=4\,1_{p\in J}\bmod8$, triples require $4\mid K(S)$ and quadruples require $2\mid K(S)$. Summing the row polynomial of Section 3.2 against $k_y$ now gives

$$
0=\sum_S d_S K(S)=4\sum_{p\in J}d_p=4\pmod8,
$$

a contradiction. This rules out all level-four maps, including all circuits whose net factors have that level. Combined with the explicit gates it proves the upper bound.

## 4. Scope

The scripts check the finite data in the construction and comparison. The argument above relates those checks to the gate conditions. Combining this upper bound with Titov's lower bound leaves orders 127 through 492 unresolved for minimality.
