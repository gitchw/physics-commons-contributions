# Sharp three-site quantization on the cubic three-torus

## 1. Result

Write $\mathbb T^3=\mathbb R^3/\mathbb Z^3$ with unit volume. For a motif $S$ of $n$ distinct sites in $[0,1)^3$, put

$$
 I(S)=\int_{[0,1]^3}\min_{p\in S,\ k\in\mathbb Z^3}|x-p-k|^2\,dx,
 \qquad G(S)=\frac{n^{2/3}}3 I(S).
$$

There are no prescribed cell volumes. For three sites, project onto each coordinate circle, keep all three points with multiplicity, and record the three cyclic gap lengths, including zero gaps. Let $g$ be the resulting three-by-three array. Set

$$
 D(g)=\sum_{j=1}^3\sum_{i=1}^3(g_{ji}-1/3)^2.
$$

**Theorem.** For every triple, including collision limits,

$$
 \boxed{\quad I(S)\ \ge\ \frac{13}{108}+\frac{D(g)}{108}.\quad} \tag{1}
$$

The minimum $13/108$ occurs precisely for the three equally spaced sites on a body diagonal, up to translations and signed coordinate permutations. The coefficient $1/108$ is best possible. Equality in (1) occurs on this orbit and one other, represented by $(1/2,0,0),(0,1/2,0),(0,0,1/2)$.

This gives $G(S)\ge 13/(108\sqrt[3]{3})>19/(192\sqrt[3]{2})$ for every three-site motif. The strict comparison follows by cubing. The unrestricted minimum in PC-91360 for arbitrary $n$ remains open. Section 7 gives consequences for other site counts.

The proof combines estimates in two neighborhoods with an exact computer-assisted covering of the complement. All finite checks use integers and rational numbers. The subdivision in Section 5 interpolates the actual integral even through changes in Voronoi type.

### Coordinates and symmetries

Label the sites $0,1,2$. Reflect each coordinate independently if needed so the cyclic order in that coordinate is $0,1,2$. Ties are allowed. Each row of $g$ now records the gaps $01,12,20$, in that order. A row $(a,b,c)$ represents positions $(0,a,a+b)$ modulo one, up to translation. Every point of the product of three closed probability triangles gives a motif this way. In particular the six parameters range independently. The function $D$ is unaffected by the ordering convention.

Permuting rows is permuting axes. A simultaneous permutation of gap columns is induced by relabeling the sites and, for a reversal, reflecting all axes. Indeed the three unordered pairs carry the full permutation action of the three labels. These operations preserve $I$ and $D$. Independent column permutations in different rows are **not** used for reduction.

### Attainment at the center

When every gap is $1/3$, the periodically repeated set is the orthogonal product of a line lattice with step $1/\sqrt3$ along the diagonal and a triangular lattice in the perpendicular plane. To see this, subtract $(1,1,1)/3$ from each coordinate unit vector. The three resulting vectors have length $\sqrt{2/3}$, pairwise angle $120^\circ$, and sum zero. Any two generate the planar factor. Its Voronoi hexagon has circumradius $\sqrt{2}/3$ by the bisectors of the six shortest vectors. The next shell has length at least $\sqrt{2}$, so no further bisector cuts it. The mean squared radius of a regular hexagon of circumradius $R$ is $5R^2/12$, by splitting into six triangles and integrating a quadratic. Thus $I=1/36+5/54=13/108$.

## 2. A correction for skipped layers

We use the vertical crossing estimate of Eriksson [E, Lemma 2] and the two-branch distance difference in Luo and Xie [LX, Lemma 5.1]. We include the derivations to fix the scale. The correction below works with unequal gaps and permits adjacent layers to be skipped simultaneously. It will be used both locally and as an optional shortcut at rational vertices.

Scale the period to a cube of side $m$. All gaps in this section are lengths in that cube. Use as vertical axis a row with positive gaps. At a fixed horizontal point, layer $i$ at height $z_i$ has horizontal cost $a_i$, the squared distance to its translated $m\mathbb Z^2$. Extend the three layers periodically, write $h_i=z_{i+1}-z_i$, and let $\langle\cdot\rangle$ denote the **mean** over a horizontal period. The vertical integral of the lower envelope, averaged horizontally, equals $m^3 I$.

For periodic costs $0\le b_i\le a_i$, this integral is bounded below by

$$
 T(b)=\sum_i\left[\frac{h_i^3}{12}+
 \frac{h_i}{2}\langle b_i+b_{i+1}\rangle
 -\frac{1}{4h_i}\langle(b_i-b_{i+1})^2\rangle\right], \tag{2}
$$

with indices over one period. Indeed start at the layer nearest in height, then bound any decrease to another parabola by adding all positive drops in each outward direction along the ordered list. Each edge contributes only between its height midpoint and its cost crossing. The distance between those locations is $|b_i-b_{i+1}|/(2h_i)$, and the integral of the drop is the area of a triangle of slope magnitude $2h_i$. Summing those areas gives the subtracted term. The other terms integrate the starting parabola. Periodic translates of an edge contribute exactly one full area per period, even if its support crosses a period boundary.

For a horizontal shift $x$ on a side-$m$ circle, put $L(x)=x(m-x)$. The difference of squared distances has two linear branches, each traversing $[-L(x),L(x)]$ as the observation point moves between antipodes. Thus it has zero mean and second moment $L(x)^2/3$, including the zero-shift limit. The two horizontal coordinates are independent under spatial averaging. For an edge with gaps $(x,y,u)$, the summand of $T(a)$ is therefore

$$
 E(x,y,u)=\frac{u^4+2m^2u^2-L(x)^2-L(y)^2}{12u}. \tag{3}
$$

At a site let the incoming and outgoing gap vectors be $p=(x,y,u)$ and $q=(r,s,v)$. Put $M=u+v$ and

$$
 \delta_i=\left(a_i-\frac{v a_{i-1}+u a_{i+1}}{M}-uv\right)_+,
 \qquad b_i=a_i-\delta_i .
$$

These costs are nonnegative. Expanding (2) gives

$$
 T(b)-T(a)=
 \sum_i\frac{M}{4uv}\langle\delta_i^2\rangle
 +\sum_i\frac{\langle\delta_i\delta_{i+1}\rangle}{2h_i}.
 \tag{4}
$$

Indeed the linear coefficient of the decrease at site $i$ is $M/(2uv)$ times the expression inside the positive part, and the diagonal quadratic coefficient is $-M/(4uv)$. The mixed terms have the favorable sign. This avoids imposing an isolation condition on the corrections.

For a computable lower bound define

$$
 \begin{aligned}
 N&=v[L(x)+L(y)]+u[L(r)+L(s)]-uvM,\\
 P&=v(m-2x)-u(m-2r),\qquad Q=v(m-2y)-u(m-2s),\\
 R&=mM,\qquad W=\max(0,\min(2N,m(R-\max(|P|,|Q|)))) .
 \end{aligned}
$$

Measure horizontal coordinates $(t_1,t_2)$ from the corner opposite the site in the square torus, with $|t_j|\le m/2$. In the first coordinate the site's cost is $(m/2-|t_1|)^2$. The two neighboring costs are at most $(t_1-m/2+x)^2$ and $(t_1+m/2-r)^2$ by using specific images. Applying the same argument in the second coordinate gives

$$
 \delta_i\ge \frac{(N-R(|t_1|+|t_2|)+Pt_1+Qt_2)_+}{M}.
$$

If $W>0$, decrease $N$ in this formula to $W/2$. In each quadrant the supporting triangle now lies in the square, since its intercepts are at most $m/2$. For positive $\alpha,\beta$ the integral of $(d-\alpha t_1-\beta t_2)_+^2$ over the positive quadrant is $d^4/(12\alpha\beta)$ for $d\ge0$. Sum the four choices $\alpha=R\pm P,\ \beta=R\pm Q$, divide by $m^2M^2$ and multiply by $M/(4uv)$. The result is

$$
 C(p,q)=\frac{M W^4}{192uv(R^2-P^2)(R^2-Q^2)}. \tag{5}
$$

Use $C=0$ if $W=0$, without any division. Equations (2)–(5) imply $m^3 I\ge\sum_i(E(p_i)+C(p_i,p_{i+1}))$, with $p_i$ the three edge vectors in cyclic order. When no row is strictly positive the shortcut simply uses $I\ge0$.


## 3. The neighborhood of the diagonal triple

Assume $|3g_{ji}-1|\le1/32$ throughout. Take $m=3$ and write consecutive edge vectors in this scale as
$p=(x,y,u)=(1+a,1+b,1+c)$ and $q=(r,s,v)=(1+d,1+e,1+f)$.
All six deviations have modulus at most $\rho=1/32$. Here $0<N/M<7/2$ and $|P|/M,|Q|/M<1/8$. Indeed $L(1+a)=2+a-a^2$, the product $uv$ lies between $(1-\rho)^2$ and $(1+\rho)^2$, and $|P|/M\le |v-u|/M+2\rho$, with the same bound for $Q$. Consequently $W=2N$ in (5).

Using $1/[(1-A)(1-B)]\ge1+A+B$ for $0\le A,B<1$, bound half the two edge terms plus the correction below by

$$
 H(p,q)=\frac{E(p)+E(q)}2+
 \frac{N^4(9M^2+P^2+Q^2)}{8748\,uv M^5}.
$$

Thus $27I\ge\sum_{\rm cyc}H(p,q)$. Write $z=(a,b,c,d,e,f)$, $B=uv M^5$ and

$$
 K=17496 B\left(H-\frac{78-4(a+b+d+e)+65(c+f)}{72}\right).
$$

This is a polynomial with integer coefficients. Denote its degree-two part by $K_2$. The following finite algebra checks are implemented in [local_bound.py](local_bound.py).

* The constant and linear parts vanish. With $A_i$ the three **deviation** vectors (so $\sum_i A_i=0$),

$$
 \sum_{\rm cyc}\frac{K_2(A_i,A_{i+1})}{17496\cdot32}
 =\frac1{36}\sum_i\big(3|A_i|^2+(\mathbf 1\cdot A_i)^2\big). \tag{6}
$$

  The check substitutes $A_3=-A_1-A_2$ and compares coefficients.
* For $Z=32K-BK_2=\sum_\alpha z_\alpha z^\alpha$, every nonzero coefficient has $|\alpha|\ge3$. Direct multiplication gives

$$
 \max_j\frac{\displaystyle\sum_{\alpha}
  |z_\alpha|\rho^{|\alpha|-2}\alpha_j/|\alpha|}
 {17496\cdot1024(1-\rho)^7}
 =\frac{282868963441231303445133931}{11288159331471163814534184960}
 <\frac1{36}. \tag{7}
$$

  Only nonzero coefficients enter this sum. To reproduce the multiplication, set $T(x,y,u)=12uE(x,y,u)$. The first term $17496BH$ in $K$ is $729M^5(vT(x,y,u)+uT(r,s,v))+2N^4(9M^2+P^2+Q^2)$.

For each monomial of degree $k\ge3$, weighted AM–GM gives $|z^\alpha|\le\rho^{k-2}\sum_j(\alpha_j/k)z_j^2$ where $z_j$ here denotes a coordinate of $z$. Also $B\ge32(1-\rho)^7$. Hence the gap between $K/(17496 B)$ and $K_2/(17496\cdot32)$ has absolute value strictly less than $|z|^2/36$ when $z\ne0$.

In the cyclic sum the affine terms contribute $13/4$. Each deviation vector occurs twice in the error estimate. By (6), for nonzero defects,

$$
 27 I > \frac{13}{4}+\left(\frac1{12}-\frac2{36}\right)\sum_i |A_i|^2
 =\frac{13}{4}+\frac{9D(g)}{36}.
$$

Dividing by 27 proves (1) strictly off the center in this neighborhood.

## 4. The second equality orbit

Put $\eta=1/8192$. Suppose each row has a designated gap $s_j\le\eta$, with the three designated columns distinct, and the other two gaps are $(1-s_j)/2\pm t_j$ with $|t_j|\le\eta$. Center the close pair in each coordinate at zero, placing it at $\pm s_j/2$ and the third site at $1/2+t_j$ with a suitable choice of sign for $t_j$. Each site is the singleton in exactly one coordinate. Denote the integral by $I(s,t)$. We have

$$
 D=\frac12+\sum_j(-s_j+3s_j^2/2+2t_j^2). \tag{8}
$$

First keep $s=0$. The costs of all sites share the squared distance to the origin, plus one independent single-coordinate difference per site. As in Section 2 each difference is uniform on $[-w_j,w_j]$ with $w_j=1/4-t_j^2$. For independent uniform $U_j$ on $[-1,1]$,

$$
 I(0,t)=\frac14-\mathbb E\max_j w_j U_j .
$$

At $t=0$ the mean of the maximum of the three $U_j$ is $1/2$, by its distribution function $((1+u)/2)^3$. Thus $I(0,0)=1/8$. For all widths between $1/4-\eta^2$ and $1/4$, the derivative of the expected maximum in $w_i$ is at least $1/12$. Indeed ties have probability zero. Pairing positive and negative $U_i$ in the derivative gives

$$
 \frac12\int_0^1 u
 \left[\prod_{j\ne i}F_j(w_i u)-\prod_{j\ne i}F_j(-w_i u)\right]du,
$$

where $F_j$ is the distribution function of $w_j U_j$. Each positive argument gives $F_j(w_i u)\ge(1+u/2)/2$ because $w_i/w_j\ge1/2$. By symmetry the bracket is at least $u/2$. Hence $I(0,t)\ge1/8+\sum t_j^2/12$.

We next control opening the three gaps. Throughout this box every site coordinate is within $\eta$ of its value at $(0,0)$. Each partial derivative of $I$ in a single site coordinate is an integral over that site's winning set of twice the signed shortest displacement from the observation coordinate to the site. This follows by dominated differentiation, since ties and antipodal cuts have measure zero and the periodic squared distance in each coordinate is 1-Lipschitz. At the reference triple each such derivative vanishes by reflection.

For the same winning label, the integrand changes by at most $2\eta$ plus a jump of size 2 on a coordinate interval of length at most $\eta$. A switch into or out of the specified label requires its reference cost difference with some competitor to have modulus at most $6\eta$, since each three-coordinate cost changes by at most $3\eta$. This reference difference is the difference of two independent uniforms on $[-1/4,1/4]$, with density at most 2. For two competitors the switch set has measure at most $48\eta$. The integrand has modulus at most one, so each partial derivative has modulus at most $52\eta$. Opening $s_j$ moves two sites by $s_j/2$ each. Consequently

$$
 I(s,t)\ge\frac18+\sum_j(t_j^2/12-52\eta s_j).
$$

Now $52\eta<(1-3\eta/2)/108$ and $1/12>2/108$. Substitution in (8) proves (1) with equality here only at $s=t=0$. The value $D=1/2$ there proves sharpness of the coefficient.

## 5. Finite covering of the complement

[cover.py](cover.py) starts with the whole product of three closed gap triangles. Each row triangle has vertices $(b+h e_i)/m$ for $i=1,2,3$, with $b$ an integer triple and $h$ a signed integer. Initially $m=1$, $b=0$, $h=1$. A product has 27 corners.

**Interpolation lemma.** For such a product write $h_j$ for the three signed side parameters. It suffices for strictness in (1) that at every corner $V$,

$$
 I(V)-\frac{13+D(V)}{108}>\frac{\sum_j h_j^2}{9m^2}. \tag{9}
$$

To prove it, choose independent random row vertices with barycentric probabilities giving the desired rows as their means. Represent each row by the three site coordinates $(0,g_1,g_1+g_2)$ **minus their common mean**. This is linear and changes the integral only by translation. For a unit increment of the row in one of the three gap directions, the possible centered contributions are

$$
 (-2/3,1/3,1/3),\quad(-1/3,-1/3,2/3),\quad(0,0,0).
$$

Thus for each fixed site its coordinate in row $j$ has range at most $2|h_j|/(3m)$ and variance at most $h_j^2/(9m^2)$ by comparison to the midpoint. At any observation point use a minimizing site and periodic image for the mean configuration. At a random vertex, use the same site and the same image in the centered lift as a competitor. Taking expectations adds at most the displayed sum of variances to the mean configuration's cost. Integrating proves $I(g)\ge\mathbb E I(V)-\sum_jh_j^2/(9m^2)$. Convexity gives $\mathbb E D(V)\ge D(g)$. This proves the lemma including tied or coincident projections.

**Algorithm.** First test the linear inequalities of Sections 3 and 4 on row vertices. For Section 4 use a common designated index in each row throughout its triangle and require these three indices to differ. Next try (9), using (3)–(5) when sufficient and otherwise the exact integral of Section 6. Failure of any corner to pass causes subdivision. Split a row of maximal $|h|$ into four closed triangles by its edge midpoints. Double the common denominator and all numerators first if needed. The three outer triangles have parameters $(b+(h/2)e_i,h/2)$ and the central one has $(b+(h/2)\mathbf1,-h/2)$. Retain one representative per symmetry class described in Section 1. All tests are sufficient conditions, so choosing a different tied longest row in symmetry-related boxes does not affect coverage.

The program caches the certified surplus at a corner only for its current denominator. The three successive squared side sums at a new denominator are $9,6,3$. The run in [check_output.txt](check_output.txt) visits 289,796 products across steps 0 through 42. In the last step $m=16384$, six products pass Section 4 and 66 pass (9), leaving zero products. Termination with a nonempty remainder at the depth guard is an error. This checks the entire continuum, including the faces of the gap simplices.


## 6. Exact corner integrals

The following derivation specifies [integral.py](integral.py) independently of any floating-point geometry library. A corner has integer gap rows summing to $m$. In one coordinate with row $(a,b,c)$ shift the observation point by half a period. In scaled coordinates $z\in[0,m]$ the cost of a site at $p$ multiplied by $4m^2$ is

$$
 q(z-p)=(2((z-p)\bmod m)-m)^2 .
$$

Take $p=0,a,a+b$. On each interval cut out by $0,a,a+b,m$ the two differences from the first cost to the other costs are affine, with the values at both endpoints given by this continuous periodic formula. Ignore intervals of zero length. Taking products gives at most 27 boxes. On the unit parameter cube of any box let the two **summed** differences be
$A(t)=a_0+\sum x_i t_i$ and $B(t)=b_0+\sum y_i t_i$, and put $f=\max(0,A,B)$. Then

$$
 I=\frac14-\frac{1}{4m^5}\sum_{\rm boxes}
     (\text{product of the three interval lengths})\int_{[0,1]^3} f(t)\,dt.
$$

The first site's mean cost is $1/4$. The remaining factor accounts for the cost scale and the volume fractions. The following rules evaluate the integral of $f$ in dimension $k\le3$.

1. If one affine function dominates throughout, use its mean. Testing the signs of all relevant affine differences can be done by summing negative increments for a minimum or positive increments for a maximum. A zero increment pair can be dropped.
2. If the two slopes are independent, choose $o$ with $A(o)=B(o)=0$ by solving on two independent coordinates and setting any others to zero. This point need not be in the cube. On every linear piece, $\operatorname{div}((t-o)f)=(k+1)f$. The internal fluxes cancel by continuity. Thus the integral is the sum over coordinates $i$ of the two face integrals at $t_i=0,1$ with weights $o_i,1-o_i$ respectively, divided by $k+1$. This reduces the dimension.
3. For rank one, write $(x_i,y_i)=w_i(x,y)$ with a nonzero reference pair. The upper envelope is a convex piecewise linear function of $\sum w_it_i$. Sort its lines by slope, retain the highest intercept at a tied slope and remove a line if its winning interval is empty. Starting from the leftmost line, add each slope increase times the positive part above the corresponding breakpoint. The mean of $(d+\sum w_it_i)_+$ for $k$ nonzero widths equals the iterated differences $\Delta_{w_1}\cdots\Delta_{w_k}(d_+^{k+1})/(k+1)!$, where $\Delta_h g(d)=(g(d+h)-g(d))/h$. This follows by repeated integration and works for negative widths as well.
4. On a segment the code uses the following direct rule. The chord of the endpoint maxima has mean $(p+q)/2$. If one line wins at both endpoints this is exact. Otherwise, below that chord the two endpoint winners have deficits $At,B(1-t)$, and the third has deficit $C(1-t)+Dt$, with all coefficients nonnegative. Subtract the area $AB/[2(A+B)]$ under the first two deficits' minimum, treating a zero endpoint deficit $A$ or $B$ as the common-winner case. If $Z=AB-AC-BD>0$, add back
   $$\frac{Z^2}{2(A+B)(A+C-D)(B+D-C)}.$$
   Indeed the third deficit cuts off a triangle of height $Z/(A+B)$ at $t=B/(A+B)$. Its two horizontal spans are the height divided by $A+C-D$ and $B+D-C$. For $Z\le0$ there is no cut.

### Independent geometric checks

[tests.py](tests.py) also works in physical space. In the coordinates $t=2m(x-p)$ about each site, start with $[-m,m]^3$. For each other site use the neighboring differences $d$ in integer units, with component choices $d_j$ and $d_j-m$ for residues $0<d_j<m$, and zero for a zero residue. These choices include a nearest image everywhere in the box by coordinatewise rounding. Clip by $t\cdot d\le |d|^2$. Triangulating the resulting faces and coning to the origin gives tetrahedra of volume $V$ whose quadratic integral is
$V(|a|^2+|b|^2+|c|^2+|a+b+c|^2)/20$ for nonzero vertices $a,b,c$, by the barycentric monomial integrals. Rescale volume by $(2m)^{-3}$ and the moment by $(2m)^{-5}$. These checks test the integration formulas and ties on selected instances. The covering argument uses all corners required by Section 5.

## 7. A consequence at arbitrary site count

Here is a way to use the triple theorem without assuming exact repetition. Given any $n$-site motif $S$, any integer $k\ge1$ and any triple $P$ on the unit torus, set

$$
 \epsilon=\max_{p\in S}\operatorname{dist}_{\mathbb T^3}(kp,P).
$$

Then

$$
 G(S)\ge\frac{(n/k^3)^{2/3}}3
 \left(\sqrt{\frac{13+D(P)}{108}}-\epsilon\right)_+^2 . \tag{10}
$$

Indeed the distance from $kx$ to $P$ is at most $k$ times the distance from $x$ to $S$ plus $\epsilon$. Multiplication by $k$ preserves uniform measure, so the $L^2$ triangle inequality gives $\sqrt{I(P)}\le k\sqrt{I(S)}+\epsilon$. Apply (1). For example, take any subset of the $3k^3$ sites folding onto three distinct phases. With arbitrary vacancies, $\epsilon=0$, so this subset satisfies the BCC bound whenever

$$
 \frac{n}{3k^3}\ \ge\
 \left(\frac{19/(192\sqrt[3]2)}{13/(108\sqrt[3]3)}\right)^{3/2}.
$$

This application is conditional on the geometry or occupancy. It gives no uniform BCC bound when the folded phases are widely spread. No argument above requires cells to have equal volumes.

References [E] and [LX] and the comparison with earlier work are in the [README](README.md).
