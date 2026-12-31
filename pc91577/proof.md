# Uniqueness of the energy-maximizing Sadovskii patch

**Theorem (Physics Commons PC-91577).** In the upper half-plane, any two measurable patches maximizing the stated half-plane energy at unit impulse agree almost everywhere after a horizontal translation. There is no area constraint.

This is a computer-assisted proof. Sections 1–4 give the argument, including the reduction to four finite estimates for one explicit polygon. Sections 5–8 prove the estimates using [check.cpp](check.cpp) and [poly.h](poly.h). The [reproduction instructions](README.md) specify the arithmetic. All terminating decimals in the proof denote rationals.

The main comparison uses **two contacts**. Fit one shape between concentric dilates of another. The potential differences at the outer and inner contacts have a sum in which the speed of the intervening shape cancels. The two regions supplying these differences fill a complete shell. A lower bound for the integral over the shell forces the two dilates to coincide once the shapes have been localized. A separate deletion estimate and global maximality supply that localization.

## 1. Normalization and inputs

Write $z=(x,y)$ with $y>0$, and $p=(a,b)$. Put

$$
I(A)=\int_A y\,dx\,dy,\qquad
G(p,z)=\frac1{4\pi}\log\frac{(a-x)^2+(b+y)^2}{(a-x)^2+(b-y)^2},
\qquad \psi_A(p)=\int_A G(p,z)\,dz .
$$

Thus $E(A)=\tfrac12\int_A\psi_A$. Write $U_A(a,b)=\psi_A(a,b)/b$, with the continuous extension to $b=0$ for the bounded patches used below. Dilation through the origin multiplies $I,E$ by the third and fourth powers of the scale, respectively, and

$$
U_{sA}(sp)=sU_A(p). \tag{1}
$$

We use [Abe et al., Theorem 6.1 and Remark 1.5](https://arxiv.org/abs/2507.00910) and [Qin, Sim and Woo, Theorems 1.1, 1.3 and 1.5](https://arxiv.org/abs/2612.16260), in the versions specified in the [source list](README.md). The larger class at $p=\infty$ in the notation of those papers imposes $0\le\omega\le1$ and $\int y\omega\le1$. It contains every competitor of the question, even without a mass bound. Its maximum is attained by a patch of impulse one. Hence **every** maximizer of the question is a maximizer in that class. After centering horizontally and choosing the open positivity representative, it is bounded, horizontally Steiner symmetric and convex. Its upper boundary is a continuous decreasing graph $f$ on $[0,L]$, reflected to $[-L,0]$, with $f(0)=h>0$, $f(L)=0$. It meets the axis at the ends. The profile is concave. On this free arc

$$
U_A=W_A=\frac{4E(A)}{3I(A)} . \tag{2}
$$

Here and below the same facts hold after a dilation. Equation (2) scales by (1). The arc includes its two limiting endpoints. The geometry used in the argument is weaker than strict positive curvature or the precise contact asymptotic.

For clarity, the extension and monotonicity we need also follow directly from the kernel. In four dimensions $(x,\xi)$ with $\xi\in\mathbb R^3$, lift $A$ to $(x,|\xi|)\in A$. Integrating

$$
\frac{1}{4\pi^2}\int
\frac{{\bf1}_A(x,|\xi|)}{|\xi|\big((a-x)^2+|\eta-\xi|^2\big)}
\,dx\,d\xi,\qquad |\eta|=b,
$$

over the directions of $\xi$ gives $U_A(a,b)$, with the value at $b=0$ obtained by the same integral. This potential is continuous since the compactly supported density belongs to $L^{5/2}$ and the kernel is locally in $L^{5/3}$, so local translation continuity and Hölder's inequality apply. When the density is even and decreasing in the absolute value of each coordinate, the potential has that property too. Indeed, for two observation coordinates $0\le u<v$, pair source points by reflection at $(u+v)/2$ in that coordinate. The kernel difference favors the side nearer $u$ and the density on that side is at least as large. This applies to our centered patches and to the polygon below. This lifting is consistent with the four-dimensional formulation in [Huang and Tong](https://arxiv.org/abs/2612.16441).

For symmetric sets work on $x,y\ge0$ with $d\mu=2y\,dx\,dy$, so $\mu(A)=I(A)$ with the restriction to the quadrant understood. Then $U_A(p)=\int_A K(p,z)\,d\mu(z)$, where

$$
d_\pm=(a\pm x)^2+b^2+y^2,\qquad
K(p,z)=\frac1{2\pi}\sum_{\pm}\frac1{d_\pm}
\sum_{k=0}^{\infty}\frac{(2by/d_\pm)^{2k}}{2k+1}. \tag{3}
$$

This is the power series of the inverse hyperbolic tangent. It includes the limit at the axis. Singularities on null sets do not affect the bounds. All terms are nonnegative.

## 2. The comparison and its finite inputs

Use the closure of each patch reflected also across the horizontal axis when discussing convex bodies, rays and containment. Integrals always count only the original upper patch. The origin is interior to each reflected body. Write $\Gamma_B$ for the outer arc in the closed first quadrant. A radial function is positive and continuous, by convexity and the interior ball at the origin.

Let $tB\subset C\subset B$ with $0<t\le1$, with contacts at $p\in\Gamma_B\cap\Gamma_C$ and $tq\in t\Gamma_B\cap\Gamma_C$. Suppose $U_C$ is constant on its arc. Subtraction at these two contacts and (1) give the exact identity

$$
 U_B(p)-t U_B(q)
 = \int_{B\setminus C}K(p,z)\,d\mu(z)
 + \int_{C\setminus tB}K(tq,z)\,d\mu(z). \tag{4}
$$

In particular, if $B\subset P$ and $k(z)$ is a lower bound for $K(v,z)$ for every $v\in P$ in the quadrant, the right side is at least $\int_{B\setminus tB} k\,d\mu$. The bound can depend on $z$. No ordering of the original maximizers is needed.

Define $P$ by the vertices $(X_i,Y_i)/10^6$ of [poly.h](poly.h), in increasing horizontal order, joining successive points by segments and completing the shape by reflection. This test polygon was chosen by rounding samples of the reference function in [del Pino, Musso and Wei, (1.4), (1.5), (B.8)–(B.10)](https://arxiv.org/abs/2609.13362). Only the integers in the header enter the proof. No assumption about the location, nondegeneracy or maximality of a solution in their band is used.

Write $M=I(P)$, $l=0.15454$, $u=0.15462$. The four estimates below are proved in Sections 5–8.

1. **Polygon and potential.** The polygon is convex, its height at $0.73$ exceeds $0.33$, and
   $3\cdot 10^{18} M=661524271347543316$. On $\Gamma_P$, $l<U_P<u$.
2. **Deletion.** Suppose $C\subset P$ has centered interval sections in the horizontal direction. If $D=1-I(C)/M$ belongs to $[0.055,0.988]$, then for every $p\in\Gamma_P$,

   $$
   \int_{P\setminus C} K(p,z)\,d\mu(z)>u-l(1-D)^{1/3}. \tag{5}
   $$
3. **Caps.** A closed convex body $C\subset P$ symmetric about both axes and with $I(C)>0.945M$ contains $0.75P$.
4. **Shells.** The right side of (4) is greater than $0.160(1-t)$ for $t<1$ in either of the following settings.
   * $B=P$ and $t\ge0.75$.
   * $0.98P\subset B\subset P$ and $t\ge0.96$.

## 3. Global localization from maximality

Dilate a centered maximizer $A$ to impulse $M$. We first need a lower bound on $W_A$. Under dilation of the polygon, differentiating the double integral at scale one gives

$$
4E(P)=\int_{\partial P}\psi_P(z)\,z\cdot\nu\,ds
      =\int_{\partial P} U_P(z)y\,z\cdot\nu\,ds .
$$

Here $\partial P$ is the boundary in the upper half-plane completed by its base. One justification is to add a thin homothetic shell. The cross term integrates the continuous $\psi_P$ over that shell and the self-interaction of the shell is little-oh of its area, by uniform local integrability of the logarithm on a bounded set. Parametrizing each sector by radius gives the displayed derivative. The base has zero weight. Since $z\cdot\nu\ge0$ and $\int_{\partial P} y\,z\cdot\nu\,ds=3M$ by divergence, maximality and (2) imply

$$
 W_A\ge \frac{4E(P)}{3M}>l. \tag{6}
$$

We give coarse bounds on the half-width and height to keep the deletion range away from $D=1$.

**Width.** Dropping the horizontal part of the Dirichlet integral gives

$$
 E(A)\le\frac16\int_{-L}^L f(x)^3\,dx .
$$

Indeed, in $\int_A\psi_A$ integrate vertically to obtain $\int (f(x)-y)_+\partial_y\psi_A$ on the half-plane. Apply Cauchy–Schwarz and use $\int|\nabla\psi_A|^2=2E(A)$. On $[0,L]$ compare $f$ to $g(x)=\sqrt{3M/L}(1-x/L)$, which has the same squared integral $M$. By concavity $f(x)/(L-x)$ is nondecreasing, so $f^2-g^2$ changes sign at most once, from minus to plus. On this half interval the multiplier $(f^2+fg+g^2)/(f+g)$ is nonincreasing since it is increasing in each nonnegative argument. Subtract its value at the crossing to see that $\int f^3\le\int g^3$ (equality of profiles is immediate). Thus

$$
 W_A\le\frac{4}{9M}\int_0^L g^3\,dx
 =\sqrt{\frac{M}{3L}},\qquad L<3.1 .
$$

**Height.** Concavity gives $M\ge Lh^2/3$. The area $S$ is at most $2\sqrt{LM}\le 2\sqrt3 M/h$. At $(0,h)$ the kernel is at most $(4\pi)^{-1}\log(1+4h^2/|p-z|^2)$. A disk of area $S$ about $p$ maximizes the integral of this decreasing radial majorant, by layer integration. Integrating, and using $\log(1+s)\le s$ in the remainder, yields

$$
 W_A\le\frac{S}{4\pi h}\left[1+\log(1+4\pi h^2/S)\right]
 \le \frac{2\sqrt3 M}{4\pi h^2}
 \left[1+\log\left(1+\frac{4\pi h^3}{2\sqrt3 M}\right)\right].
$$

The first bound increases with $S$. The last expression decreases for $h\ge1.4$ by differentiation, and there it is below $0.151$. For example, at $1.4$ the logarithm is less than $3.85$ using $0.2205<M<0.2206$, $1.732<\sqrt3<1.733$ and $3.1415<\pi<3.1416$ (sum the exponential series through degree 10). Hence $h<1.4$ by (6).

Let $s$ be the largest radial ratio $A/P$, and set $C=A/s$. Then $s\ge1$ by equal impulse, and $s<4.3$ since $[0,3.1]\times[0,1.4]$ lies strictly inside the reflected $4.3P$. At an outer contact $p$,

$$
 D=1-s^{-3}<0.988,\qquad
 \int_{P\setminus C}K(p,z)\,d\mu(z)
 = U_P(p)-W_A/s < u-l(1-D)^{1/3}.
$$

By (5), $D<0.055$. Hence $C$ contains $0.75P$ by the cap estimate.

## 4. From two contacts to uniqueness

Take $t$ to be the smallest radial ratio $C/P$, so the outer and inner contacts required in (4) exist. If $t<1$, the first shell estimate and the polygon potential bounds give

$$
 0.160(1-t)<u-tl,\qquad
 1-t<\frac{u-l}{0.160-l}<0.02 .
$$

Thus **every** maximizer after the outer normalization satisfies $0.98P\subset C\subset P$. Its constant speed is at most $u$ by positivity of the kernel at an outer contact.

Now let $B$ and $F$ be any two such normalized maximizers. Let $v$ and $w$ be the largest and smallest radial ratios $F/B$. Set $C=F/v$, $t=w/v$. Then $t\ge0.98^2>0.96$, $C$ has constant boundary value by (1), and (4) applies. Its left side is $(1-t)W_B\le u(1-t)$. For $t<1$ this contradicts the second shell estimate. Therefore $t=1$ and the centered shapes are homothetic. Returning to unit impulse fixes the scale. The choice of representatives and centering leaves precisely the null sets and horizontal translations allowed in the question.

## 5. Polygon and boundary certificate

All function names below refer to [check.cpp](check.cpp). The test polygon can be generated by taking the abscissas $1-(1-i/128)^2$ for $0\le i\le128$, evaluating the reference graph described above at the unrounded abscissas (using zero at 1), multiplying both coordinates by $10^6$ and rounding to nearest integers. The definitive list is [poly.h](poly.h). The routine `polygon` checks monotonicity, strictly decreasing slopes, the specified height, and the exact impulse by summing

$$
 3Q^3 M=\sum_i (X_{i+1}-X_i)(Y_i^2+Y_iY_{i+1}+Y_{i+1}^2),
 \qquad Q=10^6 .
$$

**Edge evaluation.** The upper polygon is traversed clockwise from the left endpoint, with the base included. Work temporarily in integer units $G_0=512Q$ per unit of physical length. At an observation point in these coordinates let $r,s$ be the two endpoint vectors relative to that point for a directed edge, $e=s-r$, $c=\det(r,s)$. Write

$$
 L(r,s)=
 \frac{(e\cdot s)\log|s|-(e\cdot r)\log|r|+
 |c|\,\operatorname{atan2}(|c|,r\cdot s)}{|e|^2}.
$$

A zero coefficient times the singular logarithm or undefined angle means zero. Direct integration gives $\int_0^1\log|r+\tau e|\,d\tau=L(r,s)-1$. Indeed, resolve parallel and perpendicular to the edge and use the primitive $v\log\sqrt{v^2+d^2}-v+d\arctan(v/d)$ with $d\ge0$ the perpendicular distance. The angle traversed has magnitude at most $\pi$. The collinear case follows by the same integral with $d=0$.

Let $S(a,b)=\sum cL(r,s)$ for the integer observation point $(a,b)$. The divergence of $r(\log|r|-1/2)/2$ is $\log|r|$, and the clockwise orientation gives outward flux factor $-c$. Thus the area integral of the logarithm equals $-S/2$ plus an observation-independent constant. Evaluating the reflected potential by reflecting the observation point yields

$$
 U_P(a/G_0,b/G_0)=\frac{S(a,b)-S(a,-b)}{4\pi G_0 b},\qquad b>0.
$$

On the axis the formula is $\sum e_x L(r,s)/(\pi G_0)$. In fact the limiting integral is the integral of the vertical source derivative of the log distance divided by $\pi$, and the outward normal times line element has vertical component $e_x\,d\tau$. Constants cancel around the polygon. These flux formulas remain valid on an edge or at a vertex by excising a small circle, whose discarded flux tends to zero.

The routines `line` and `U` evaluate these expressions. To cover any descending subsegment with endpoints $(a,b)$ and $(a',b')$, $a<a'$, the monotonicity from Section 1 gives a lower bound at $(a',b)$ and an upper bound at $(a,b')$. The routine `checkP` starts with 32 equal subdivisions of each edge, bisecting whenever either bound fails its test. It must certify all boxes before the integer grid is exhausted. The extra margin of $10^{-6}$ in the test is slack. The proved claim only needs the interval $(l,u)$.

## 6. Deleting a prescribed impulse

This step uses the horizontal intervals of the unknown core. Retaining only the deleted impulse and ignoring the section geometry would lose useful information near axial contacts.

**Lower costs.** Partition the observation abscissa into 17 bands of width $0.05$ from 0 to $0.85$ and 15 of width $0.01$ from $0.85$ to 1. On a band $[a,A]$, the observation ordinate lies between $b$ and $B$, obtained by rounding the roof at $A$ down and at $a$ up in millionths (an extra unit above a grid value is harmless). Partition the source rectangle $[0,1]\times[0,0.6]$ into squares of side $h_0=1/n$, $n=400$. For the square with lower left corner $(x,y)$, set

$$
 d_1=B^2+(y+h_0)^2+\max\{(a-x-h_0)^2,(A-x)^2\},
 \quad d_2=B^2+(y+h_0)^2+(A+x+h_0)^2,\quad H=2by .
$$

The two distances squared in (3) are bounded above by $d_1,d_2$ respectively and the numerator is bounded below by $H$. A lower bound on $\pi K$ is

$$
 \frac12\sum_{j=1}^2\frac1{d_j}\sum_{k=0}^6
 \frac{(H/d_j)^{2k}}{2k+1}.
$$

The routine `cell` computes this bound using integer coordinate units before division. It rounds down to a multiple of $1/10000$ and caps at 20. The resulting integer cost $q$ represents the lower bound $q/(10000\pi)$ on $K$.

**Row constraint.** In row $j$ every whole square has $\mu$-mass $(2j+1)/n^3$. Squares with lower left corner above the roof are skipped. Squares with upper right corner above the roof and lower left corner on or below it are counted at full capacity, independently of all other cells. This relaxes the deletion problem. The remaining squares form the complete initial part of the row. The fractions of their masses deleted are nondecreasing from left to right, since for each fixed height the deleted region is a rightmost interval in $P$ and the density $2y$ is the same in every column.

In that complete part, start with one block per cell and pool adjacent blocks whenever the left average cost is **smaller** than the right. Replacing both costs by their joint average cannot increase the charge for any allowed deletion. For block lengths $r,s$, costs $c_1<c_2$ and average fractions $f_1\le f_2$, the decrease in units of the cell mass is

$$
 \frac{rs}{r+s}(c_2-c_1)(f_2-f_1)\ge0.
$$

At each merge the new cost is the exact mean of the original integers in the block. The routine `addRows` uses integer cross multiplication and rounds down only the final means. We can now drop all order constraints. The histogram stores capacities in units of $1/n^3$.

**All deletion sizes.** The least charge in this relaxation fills the cheapest capacities first, by exchange. With $w$ units already filled, cumulative integer cost $c$, and current bin $q$, the next linear piece of the lower bound on lost potential is

$$
 F(D)=\frac{c+q(DMn^3-w)}{\pi\,10000\,n^3}.
$$

On the intersection of this piece with $[0.055,0.988]$, $F(D)-u+l(1-D)^{1/3}$ is concave. Positivity at both endpoints suffices. The routine `removal` checks the equivalent cubed inequality

$$
 l^3(1-D)-(u-F(D))^3>0
$$

at both clipped endpoints, with positive slack, and checks total coverage. Endpoint tests use intervals, including when a bin boundary might straddle a clipping threshold. This proves (5) for all the observation points and all allowed deleted sets.

## 7. Caps and complete shells

Let $z_i=(X_i,Y_i)/Q=(x_i,y_i)$, and index the quadrant triangles with vertices $0,z_i,z_{i+1}$ by $i$. Their masses, including the horizontal reflection, are

$$
 m_i=(x_{i+1}y_i-x_i y_{i+1})(y_i+y_{i+1})/3.
$$

Write a point in such a triangle as $r z$ for $z$ on the outer segment. In these coordinates the measure factors into an angular measure of total mass $m_i$ and $3r^2\,dr$. This follows from one factor of $r$ in the Jacobian and one in the height.

**Support caps.** If $C$ does not contain $0.75P$, separation gives a normal with support value for $C$ less than $0.75$ times that for $P$. By reflection and normalization take the normal to be $(s,1-s)$, $0\le s\le1$. For $s$ between $\alpha=j/512$ and $\beta=(j+1)/512$ use

$$
 H=\max_i\{\beta x_i+(1-\alpha)y_i\},\qquad
 d_i=\alpha x_i+(1-\beta)y_{i+1}.
$$

Then $H$ bounds the support of $P$ above and $d_i$ bounds the normal coordinate everywhere on the outer segment below. Whenever $d_i>0.75H$, the part of that sector with $r>0.75H/d_i$ is missing. Its reflected copy is missing as well. The routine `capcheck` sums $m_i[1-(0.75H/d_i)^3]$ over these sectors and verifies a loss greater than $0.058M$ for every normal interval. This contradicts a loss less than $0.055M$.

**Uniform kernel lower bounds.** On a slab $a\le r\le b$ the source point of sector $i$ has horizontal coordinate in $[x,u]=[a x_i,b x_{i+1}]$ and vertical coordinate at most $v=b y_i$. For an arbitrary observation point of $P$ in the quadrant choose $j$ so its abscissa lies in $[x_j,x_{j+1}]$. Its ordinate is at most $y_j$. Keeping only $k=0$ in (3) gives a lower bound $k_i(a,b)$ for $K$ equal to the minimum over $j$ of

$$
 \frac1{2\pi}
 \left(
 \frac1{y_j^2+v^2+\max\{(x_j-u)^2,(x_{j+1}-x)^2\}}
 +\frac1{y_j^2+v^2+(x_{j+1}+u)^2}
 \right).
$$

In `slab` an additional cap $100/\pi$ may only lower this number. Write $S(a,b)=\sum_i m_i k_i(a,b)$, using the capped values. The estimates hold for either contact point in (4), regardless of how the shell splits between them.

For $B=P$ take the 64 slabs with endpoints $j/256$ for $192\le j\le256$. The routine `shells` verifies at each left endpoint $t$ that

$$
 \sum_{[a,b]\subset[t,1]} (b^3-a^3)S(a,b)>0.160(1-t).
$$

At 1 both sides vanish. Inside a slab the partial contribution is $(b^3-t^3)S(a,b)$, concave in $t$. Interpolating the endpoint inequalities therefore gives strict inequality up to but excluding 1.

For the second setting, let $\rho(z)$ be the radial ratio of $B$ to $P$ on each outer ray. In $B\setminus tB$ we have $0.94<0.96\cdot0.98\le t\rho(z)\le r\le \rho(z)\le1$. The radial integral of $3r^2$ over this interval is at least $3(0.96)^2(0.98)^3(1-t)$. The final check in `shells` is

$$
 3(0.96)^2(0.98)^3 S(0.94,1)>0.160 .
$$

This proves both shell estimates even for arbitrarily thin shells.

## 8. Arithmetic and verification boundary

The executable checks the finite inequalities. The analytic reductions, including the use of the variational and geometry theorems, require mathematical review.

* Use binary round-to-nearest with at least 64 significand bits in `long double`, correctly rounded basic operations, no reassociation or contraction, and the exponent range in `main`. All integers used as point inputs are exact. For a rounded endpoint $x$, `down` and `up` subtract and add $(|x|+10^{-20})10^{-18}$. This dominates the error of the basic operation and the rounding of the widening itself. Indeed the relative unit roundoff is at most $2^{-64}$, and even allowing one unit for the operation and one for the last addition takes less than a quarter of the relative padding. Rounding the padding itself changes it by less than $10^{-17}$ in relative terms. The absolute padding covers zero and underflow. The interval operations use endpoint extrema and division through a positive reciprocal. Constants for $\pi$ and $\log 2$ are bracketed with slack. These brackets can be checked by the first 20 terms of the arctangent series in $16\arctan(1/5)-4\arctan(1/239)$ and the first 24 terms of $2\operatorname{atanh}(1/3)$, using the geometric tail.
* For a positive integer squared length $s=2^k x$, `frexp` gives the exact binary fraction $1/2\le x<1$. The routine `logR` uses $(k/2)\log 2-\operatorname{atanh}((1-x)/(1+x))$. The angle calculation first uses absolute values and a ratio of smaller to larger, folding ratios $v>1/2$ by $\arctan v=\pi/4-\arctan((1-v)/(1+v))$, then restores the quadrant. The series use interval Horner arithmetic. For absolute arguments below $0.334$ and $0.501$, respectively, the omitted tails are bounded by $0.334^{41}/[41(1-0.334^2)]$ and $0.501^{51}/[51(1-0.501^2)]$, each less than $10^{-16}$. This much is added on both sides. No library logarithm or trigonometric function is needed.
* The integer calculations fit signed 64 bits. In the boundary routine the horizontal and vertical differences are at most $2G_0$ and $1.2G_0$, so dot products and determinants are below $1.5\cdot10^{18}$ in magnitude and their doubled values and pair sums fit. The impulse sum is positive with total $T$ from `polygon`. The cone numerators are at most $1.2\cdot10^{18}$. In `slab` even the sum of the two height squares and the largest horizontal square is at most $4.72(256Q)^2$. The histogram has at most $n^3$ units with integer cost at most $200000$ each. Intermediate products that need 64 bits use `I`.
* The [recorded output](check_output.txt) includes rejection of a deliberately false upper bound at the top of $P$. This is a local reproducibility test. Physics Commons lists this problem for expert review.

The proof uses global optimality in importing the shape theorems and in (6). It makes no claim of uniqueness among all traveling free-boundary solutions.
