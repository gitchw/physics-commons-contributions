# A strict Dirichlet Pólya bound for tubes and chambers

## 1. Result

Fix $d=n+1\ge3$. For a bounded connected Lipschitz open set $\Omega\subset\mathbb R^d$ let $N_\Omega(t^2)$ count Dirichlet eigenvalues **at most** $t^2$, with multiplicity. Use

$$
c_j=\frac{\omega_j}{(2\pi)^j},\qquad
L_{\sigma,j}=\frac{\Gamma(1+\sigma)}{(4\pi)^{j/2}\Gamma(1+\sigma+j/2)}.
$$

**Corollary for graphs.** Let $\Gamma$ be any finite connected embedded polygonal graph in $\mathbb R^d$ with at least one edge. For all sufficiently small $\rho>0$, the open Euclidean $\rho$-neighborhood of $\Gamma$ satisfies

$$
N_\Omega(t^2)<c_d|\Omega|t^d\qquad(t>0).
$$

The same radius threshold works for every index. Branches, cycles and noncoplanar edges are allowed. Section 6 gives a sufficient radius. This is a higher-dimensional Dirichlet counterpart to the planar theorem of Liu and Zhang [LZ].

Here is a broader sufficient condition. Take a finite partition of $\Omega$ up to null sets into pairwise disjoint open pieces with Lipschitz boundaries.

* The tubes are rigid copies of $(0,l_i)\times S_i$, where $S_i\subset\mathbb R^n$ is a bounded connected Lipschitz open set of measure $A_i>0$. There is at least one tube. The lateral sides are on the exterior boundary. Both ends may be cut freely, even when the actual openings are smaller.
* The remaining pieces are chambers $C_j$. The only parts of their boundaries allowed to be internal are finitely many planar ports. A port $p$ has section $D_p\subset\mathbb R^n$ of measure $a_p>0$ with the same regularity as the tube sections. Inside its chamber there is a straight collar $(0,b)\times D_p$, with the port at $b$, the lateral wall exterior, and the mouth at 0. Collars have disjoint closures in each chamber. The mouth is a flat interface to the remaining Lipschitz part of the chamber, so matching traces glue across it. All boundary requirements are up to surface-null sets. Count each port on its own chamber side.
* Choose a common $b>0$ so that $A_i,a_p\le b^n$ and $|C_j|\le b^d$ individually. If there are no chambers the collar requirement is empty.

Write $V=\sum_j |C_j|$, $P=\sum_j\mathcal H^{d-1}(\partial C_j)$ including the ports, $A=\sum_i A_i$, $J=\sum_p a_p$. Define

$$
G=\frac{\sum_i l_i A_i}{1600b},\qquad
B=\frac{3d}{\sqrt n}\frac{V}{b}+15\sqrt n\,P
 +\frac{c_n}{c_d}(9J+3A).
\tag{1}
$$

**Theorem.** If $G>B$, strict Pólya holds on $\Omega$ for all indices. More precisely, for $t>0$,

$$
\begin{aligned}
N_\Omega(t^2)&=0 &&(t<\sqrt n/b),\\
N_\Omega(t^2)&\le c_d|\Omega|t^d-c_d(G-B)t^{d-1}
 &&(t\ge\sqrt n/b).
\end{aligned}
\tag{2}
$$

In particular, setting $t=\sqrt{\lambda_k}$ and using $N_\Omega(\lambda_k)\ge k$ gives

$$
\lambda_k>4\pi^2\left(\frac{k}{\omega_d|\Omega|}\right)^{2/d}
\quad(k=1,2,\ldots).
$$

All the terms in (1) scale as length to the power $d-1$. The condition is only sufficient. It allows arbitrary topology of the cross sections and of the chambers away from the collars. One long tube can pay for the other pieces. There is no assumption that a chamber or a section satisfies Pólya.

We use two recent preprints as mathematical inputs. Sections 2–3 strengthen the particular remainder in He, Tang and Wang [H] to a uniform estimate in terms of volume. Section 4 uses Goel [G] for the chambers only. The assembly with no chambers uses only [H] among these two inputs. All source keys and versions are in the [references](README.md#references).

## 2. Quantifying the scalar comparison of He, Tang and Wang

We give details because mere strictness at each energy would not control the cost of a cut. Write $F,H,G_0$ for the functions called $F,H,G$ in [H, §6]. Thus $F=\tfrac34 V_0-U-\tfrac25 T$ in their notation with $V_0$ their $V$, and, for $w\ge0$,

$$
G_0(w)=\frac4{15}\int_0^1 (s+13s^3)\psi(w/s)\,ds,\quad
\psi(v)=(1-v)_+^3(1+3v+v^2),
$$

$$
H(w)=1+G_0(w)-G_0(w/2)-\int_0^1 G_0(tw)\,dt.
$$

For clarity, in the integrals below $-1<s<1$, $a=\sqrt{1-s^2}$, $b=\sqrt{|1-(s+r)^2|}$, $v=(a-b)^2/2$, and

$$
V_0(r)=\int_{s+r>1}a^2\,ds,\quad
T(r)=\int_{s+r>1}\frac{a^3}{b}\,ds,\quad
U(r)=\int_{s+r<1}\left((4/\pi-1)v+\frac{v^2}{ab}\right)\,ds.
$$

**Claim.** With $\eta=1/200$,

$$
F(2w)-(1-\eta)H(w)\ \ge\ \eta\min(1,w^2)\qquad(w\ge0).
\tag{3}
$$

For $0<w\le1$ set $h=1-w$ and $c=5/36$. From [H, §§7.1–7.3] we use the following estimates. We spell out a small change in the first one. The coefficient used to bound $U/(2w)^2$ by $c I_0+(1-c)I_1$ can be taken to be $c'=c-1/600$, since $c'>(4/\pi-1)/2$ by $\pi>157/50$. Indeed in that calculation the integrand before the change of variable is $(4/\pi-1)v+v^2/(ab)$ with $v\ge0$. Increasing the coefficient of $v$ to $2c'$ works exactly as with $2c$. Using the separate estimates on $I_0,I_1$ there gives

$$
\frac{U(2w)}{4w^2}
\le c'(-\log w-h+h^2/2)+(1-c')h^2(1/2-w/7).
$$

Relative to using $c$, this saves at least $(-\log w-h)/600$. Also

$$
\begin{aligned}
\frac{(2/5)T(2w)}{4w^2}
&\le\frac{11}{280}(24-32w+9w^2+w^3),\\
\frac{(3/4)V_0(2w)}{w^2}&=3-2w,\\
\frac{H(w)}{w^2}&=\frac59\log w+\frac13\log 2+R(w),\\
R(w)&=-3+10w-\frac{767}{80}w^2+\frac{77}{27}w^3.
\end{aligned}
$$

With the old $c$ and $\log 2\le7/10$ the resulting lower polynomial for $(F(2w)-H(w))/w^2$ is

$$
P_0(w)=\frac{(1-w)(2-5w)^2}{10}
+\frac{38-160w+169w^2}{252}
+w^2\left(\frac{31}{1680}-\frac{16w}{945}\right).
$$

Keeping the saving above and using $69/100<\log2<347/500$ gives

$$
\frac{F(2w)-H(w)}{w^2}
\ge P_0(w)+\frac1{500}+\frac{-\log w-h}{150}.
$$

The log bounds follow, for instance, by summing the first three terms of $2\sum_{j\ge0}3^{-(2j+1)}/(2j+1)$ and bounding the rest geometrically. Since $1/150>5\eta/9$ and $-\log w\ge h$, the left side of (3) divided by $w^2$, minus $\eta$, is at least

$$
Q(w)=P_0(w)+\frac1{500}
+\eta\left(R(w)+\frac{23}{100}-1-\frac59(1-w)\right).
$$

For completeness, these are lower bounds rounded down for $10^6$ times the four cubic Bernstein coefficients of $Q$ on each interval.

| Interval | 0 | 1 | 2 | 3 |
| --- | ---: | ---: | ---: | ---: |
| $[0,41/100]$ | 531165 | 123606 | 4122 | 227 |
| $[41/100,42/100]$ | 227 | 132 | 106 | 146 |
| $[42/100,1]$ | 146 | 2468 | 227686 | 187500 |

On $[u,v]$ these coefficients before scaling are $Q(u), Q(u)+(v-u)Q'(u)/3, Q(v)-(v-u)Q'(v)/3,Q(v)$. Positivity suffices since the Bernstein basis is nonnegative and sums to one. The table is also checked by [verify.py](verify.py).

For $w\ge1$, [H, §§7.2–7.3] give

$$
F(2w)\ge 1-\frac{8(10/3-\pi)}{5w},\qquad
H(w)\le1-\frac{44}{135w}.
$$

Here $(8/5)(10/3-\pi)<(1-\eta)44/135$, proving (3) in this range. At zero both functions vanish.

## 3. A uniform half-order deficit on arbitrary sections

For a bounded Lipschitz domain $S\subset\mathbb R^n$, $n\ge2$, write $a=|S|$, $r=a^{1/n}$ and

$$
R_S(t)=\sum_j(t^2-\lambda_j(S))_+^{1/2}.
$$

We prove

$$
R_S(t)\le L_{1/2,n}\,a\,t^{n+1}
\left(1-\frac1{1600}\min\{1,(tr)^{-1}\}\right).
\tag{4}
$$

First take $t=1$. We use the unitary Fourier transform with phase $-ix\cdot\xi$. Split off an axis $x$ and write $D_x$ for a section of $S$ of dimension $m=n-1$. Here is the precise input from [H, Proposition 4.3, (4.5), (6.1) and §6.2]. When $R_S(1)>0$,

$$
4(L_{1/2,n}a-R_S(1))\ge\int \mathcal I_F(D_x)\,dx,
\qquad \mathcal I_{H(\cdot/2)}(D_x)\ge0,
$$

where for any such section $D$ and a kernel $f$ the functional is

$$
\mathcal I_f(D)=\frac{1}{(2\pi)^m}\int_{\mathbb R^m}
|\widehat{\mathbf1_D}(\delta)|^2
\int_{|y|<1,\ y\perp\delta}
k^3 f(|\delta|/k)\,dy\,d\delta,\qquad k=\sqrt{1-|y|^2}.
$$

The inner integral for $m=1$ is evaluation at zero. The outer frequency measure here is ordinary Lebesgue measure because the transform is unitary. In particular the sign statement is an **integrated** comparison, using the triangle inequality for translated indicators in [H]. No pointwise sign of $H$ is needed.

By (3), integrated nonnegativity of the $H$ term and $k\le1$, a lower bound follows by replacing $F(|\delta|/k)$ by $\eta\min(1,|\delta|^2/4)$. The normalization follows by integrating first along a chord of the unit ball,

$$
\frac{4}{3(2\pi)^m}\int_{|y|<1} k^3\,dy
=\frac{1}{(2\pi)^m}\int_{B^m}(1-|z|^2)\,dz
=4L_{1/2,n}.
$$

Plancherel in the remaining variable $x$ therefore gives, for $\chi=\mathbf1_S$,

$$
a-\frac{R_S(1)}{L_{1/2,n}}
\ge \frac{3\eta}{4}\int_{\mathbb R^n}
\min(1,|\xi_\perp|^2/4)|\widehat\chi(\xi)|^2\,d\xi .
$$

Average over the $n$ coordinate axes. For each nonzero $\xi$, put $s=|\xi_\perp|^2/|\xi|^2$. Use $\min(1,su)\ge s\min(1,u)$ and the average of $s$, namely $(n-1)/n\ge1/2$. Since $\min(1,u)\ge1-e^{-u}$, the right hand side after averaging is at least

$$
\frac{3\eta}{8}D(1/4),\qquad
D(s)=a-\langle\chi,e^{s\Delta_{\mathbb R^n}}\chi\rangle.
$$

This also holds when $R_S(1)=0$ since $D(s)\le a$. With $Z$ Gaussian of covariance $2sI$, $D(s)=\mathbb E|S\triangle(S+Z)|/2$. The triangle inequality along $M$ equal translations yields $D(M^2s)\le M D(s)$ for positive integers $M$. Take $M=\lceil r\rceil$. The maximum of the free heat kernel gives

$$
D(M^2/4)\ge a\left(1-\frac{a}{\pi^{n/2}M^n}\right)
\ge \frac{2a}{3}.
$$

Since $M\le2\max(1,r)$, we get $D(1/4)\ge(a/3)\min(1,1/r)$. This proves (4) at 1 with $\eta/8=1/1600$. Apply that result to $tS$ and use $R_{tS}(1)=t^{-1}R_S(t)$.

## 4. Counts on the pieces

For later use, for any bounded open $U\subset\mathbb R^j$ write

$$
N_U(t^2)\le(1+2/j)^{j/2}c_j|U|t^j<3c_j|U|t^j.
\tag{5}
$$

Indeed, zero-extend an orthonormal family of all modes counted. Their summed squared Fourier modulus has mass $N_U$, is at most $|U|/(2\pi)^j$ by Bessel's inequality and has second moment at most $t^2N_U$. Filling the centered ball at that density minimizes this moment, giving (5).

### Tubes

Put Dirichlet conditions on the walls and Neumann on both ends. For $T=(0,l)\times S$ the exact count is

$$
N_T^{\rm mix}(t^2)=
\sum_{\lambda_j(S)\le t^2}
\left(1+\left\lfloor\frac{l}{\pi}\sqrt{t^2-\lambda_j(S)}\right\rfloor\right).
$$

At a transverse threshold the zero axial mode contributes one. By (4), (5) and $L_{1/2,n}=\pi c_d$ this is bounded above by

$$
c_d la t^d
-\frac{c_d la}{1600}t^n\min(t,1/r)+3c_n a t^n.
\tag{6}
$$

### Chambers with free ports

On $C$ use the $H^1(C)$ form with zero trace off its ports. If $q^2=t^2+2/b^2$, then

$$
N_C^{\rm mix}(t^2)\le N_C(q^2)+\sum_{p\text{ on }C} N_{D_p}(q^2).
\tag{7}
$$

This is a one-sided version of the type of cut in [B, Lemma 3]. The shift $2/b^2$ works at every frequency. On the spectral space through $t^2$, set to zero the port traces in all transverse Dirichlet modes with eigenvalues $\nu\le q^2$. The codimension is at most the sum in (7). Keep those modes unchanged throughout their collars.

For each higher mode use the axial coordinate $s\in(0,b)$ starting at the mouth. Fix its value $z$ at $s=0$. Set $p_0=\sqrt{\nu-t^2}$ and $p_1=\sqrt{\nu-q^2}$. The minimum of the original shifted energy on this coefficient, with the far end free, is

$$
\inf_{v(0)=z}\int_0^b (|v'|^2+p_0^2|v|^2)\,ds
=p_0\tanh(bp_0)|z|^2.
$$

Replace it by $z\sinh(p_1(b-s))/\sinh(bp_1)$, zero at the port. The new energy shifted by $q^2$ is $p_1\coth(bp_1)|z|^2$. Both formulas follow by solving $v''=p_j^2 v$ with the stated endpoint conditions and integrating by parts. With $x=bp_1$, $y=bp_0$, one has $y^2=x^2+2$ and

$$
x^2\coth^2 x=x^2+\frac{x^2}{\sinh^2 x}
\le x^2+1=y^2-1\le y^2-\frac{y^2}{\cosh^2 y}=y^2\tanh^2 y.
$$

Here $\sinh x\ge x$ and $\cosh y\ge y$. Thus no higher mode increases the shifted form. This comparison stays bounded as $x\downarrow0$.

The collar expansion is in the Dirichlet eigenbasis of $D_p$. The trace condition on the lateral side gives slices in $H^1_0(D_p)$ almost everywhere, and Parseval for the transverse form and axial derivative gives the sum of the one-dimensional forms. For fixed $q$, the eigenvalues above $q^2$ have a positive gap from it, so the summed shifted energy controls the $H^1$ norm on these modes. The replacement series converges in $H^1$ and matches the old mouth trace by continuity of trace. Leaving the rest unchanged gives an $H_0^1(C)$ function. On the unchanged part the larger spectral parameter only lowers the shifted form.

The linear map on the constrained spectral space is injective. Any vector in its kernel would be supported entirely on higher collar modes with strictly positive original shifted form unless zero. The original space has nonpositive shifted form, which rules this out. Min–max proves (7).

### A Dirichlet estimate used for the chambers

We use the following consequence of [G, Part B, Lemma B4.2 and the measure preceding Lemma B3.2] for $U\subset\mathbb R^d$ bounded Lipschitz,

$$
N_U(q^2)\le c_d |U|q^d+5\sqrt{d-1}\,c_d\,\mathcal H^{d-1}(\partial U)q^{d-1}.
\tag{8}
$$

Here are the conversion and constants. Write $P_U=\mathcal H^{d-1}(\partial U)$. Set both dimension parameters in the cited lemma to $d$ and its energy parameter to $q^2$. In our notation the cited bound on $N_U(q^2)/(c_d q^d)-|U|$ is

$$
\mathbb E_h\int \mathcal B(\sigma)\,d\mu(r),\qquad
\sigma=\frac{d-1}{d q^2h^2 r},\qquad
\mathcal B(\sigma)=
\int \frac{\sigma|\xi|^2}{1+\sigma|\xi|^2}
|\widehat{\mathbf 1_U}(\xi)|^2\,d\xi.
$$

The measure is the image of $8.6u^2\,du$ on $(0,3/5)$ by $u\mapsto u^4$ plus mass $4.9$ at $1/2$. Hence $\int r^{-1/2}\,d\mu=5.16+4.9\sqrt2<12.1$. In [G], $h^2$ has beta parameters $2,(d-2)/2$ so $\mathbb E h^{-2}=d/2$.

If $T$ is exponential of mean one and $Z$ conditionally Gaussian with covariance $2\sigma T I$, then $\mathcal B(\sigma)=\mathbb E |U\triangle(U+Z)|/2$ by Fourier transformation. For fixed displacement $z$, the translation difference is at most $\int_{\partial U}|z\cdot\nu|\,d\mathcal H^{d-1}$ by integrating the directional derivative of mollifications of the indicator. Every unit projection of $Z$ has mean absolute value $\sqrt{\sigma}$ by Gaussian integration and $\mathbb E\sqrt T=\sqrt\pi/2$. Thus $\mathcal B(\sigma)\le P_U\sqrt{\sigma}/2$. Cauchy–Schwarz gives the coefficient $12.1\sqrt{d-1}/(2\sqrt2)<5\sqrt{d-1}$ in (8). The count in [G] includes equality.

## 5. Proof of the theorem

Restriction maps the original Dirichlet form domain isometrically for both mass and energy into the direct sum of the mixed form domains. Indeed restrictions of smooth compactly supported functions have the required zero traces and one passes to $H^1$ limits. Removing matching conditions can only raise the count. No volume is assigned to an interface.

For $j\ge2$ we have $3c_j(j+2)^{j/2}<1$. The first two values are $3/\pi$ and $5^{3/2}/(2\pi^2)$. The ratio on increasing $j$ by two is

$$
\frac{(1+2/(j+2))^{(j+2)/2}}{2\pi}<\frac{e}{2\pi}<1.
$$

Consequently (5) gives an empty Dirichlet count for every piece of dimension $j=n,d$ and volume at most $b^j$ at frequency at most $\sqrt{n+2}/b$. For $t<\sqrt n/b$ this applies both to the transverse Dirichlet counts for the tubes and to every term on the right of (7).

For $t\ge\sqrt n/b$, put $q^2=t^2+2/b^2$ as above. Then

$$
q^n\le (1+2/n)^{n/2} t^n<3t^n,\qquad
q^d-t^d\le d q^{d-2}/b^2
\le\frac{3d}{\sqrt n\,b}t^n.
$$

Apply (8) and (5) to the two types of terms on the right of (7). This bounds the sum over chambers by

$$
c_d Vt^d+
\left(c_d\frac{3d V}{\sqrt n\,b}+15\sqrt n\,c_d P+9c_n J\right)t^n .
$$

In (6), $\min(t,A_i^{-1/n})\ge1/b$. Adding the tube counts proves (2), since $V+\sum_i l_i A_i=|\Omega|$. All thresholds used closed counts.

## 6. Geometric consequences

### Euclidean neighborhoods of polygonal graphs

Subdivide at vertices so each edge is a closed segment of positive length and distinct edges meet only at a common endpoint, if at all. Let $m$ be the number of edges, $L$ the total length and $\delta>0$ the minimum of the edge lengths and the distances between disjoint simplices (vertices and closed edges). Choose $R>2$ so that $R\sin(\theta/2)>2$ for every pair of rays meeting at a vertex with angle $\theta$. For two such rays with unit directions $u,v$,

$$
|su-tv|\ge(s+t)\sin(\theta/2)\qquad(s,t\ge0).
$$

In units of tube radius one, build a vertex chamber by taking the union over incident rays of their open unit neighborhoods cut off by the planes perpendicular to each corresponding ray at distance $H_0=R+b_0$ along it. Each truncated neighborhood is convex, contains the unit ball, and consists of a half-ball and a round cylinder up to their common disk. Its radial function is Lipschitz on the sphere since the gauge of a convex set containing the unit ball is 1-Lipschitz and on the sphere is bounded below by the reciprocal of the enclosing radius. The maximum of these finitely many radial functions is Lipschitz and positive, hence describes a Lipschitz domain (use local polar coordinates). Cutting the lengths back to $R$ gives the same regularity at the mouths. Beyond $R$ the tubes of different rays are separated by the displayed estimate. This gives disjoint straight collars of length $b_0$.

Let $D$ be the maximum vertex degree. Choose $b_0\ge1$ with

$$
\omega_n\le b_0^n,\qquad
D(\omega_d/2+H_0\omega_n)\le b_0^d.
$$

Such a choice exists by linear growth of the left side in $b_0$. In (1) evaluate $B$ with $b=b_0$, $A=m\omega_n$, $J=2m\omega_n$ and, for an upper bound $B_0$, use

$$
V\le 2m(\omega_d/2+H_0\omega_n),\qquad
P\le 2m(d\omega_d/2+nH_0\omega_n+\omega_n).
$$

The area estimate sums hemispheres, walls and end disks, including any parts hidden in the union. A sufficient range is

$$
0<\rho<
\min\left\{
\frac{\delta}{4(H_0+1)},\
\frac{L}{2mH_0+1600b_0 B_0/\omega_n}
\right\}.
\tag{9}
$$

Indeed scale the graph by $1/\rho$ and take its open unit neighborhood. The first bound separates nonincident pieces, keeps the vertex chambers disjoint and leaves positive central lengths $l_e=|e|/\rho-2H_0$. For incident edges the ray estimate localizes all overlap inside the common chamber. Decomposing each edge neighborhood into its middle cylinder and the two end portions now gives precisely the partition in Section 1. Near each cut the glued domain is a straight cylinder, hence Lipschitz there as well. Connectivity follows from connectivity of the graph. The second bound gives $G>B_0$. Rescaling back proves the graph corollary.

For example, take the six edges of a regular tetrahedron of side one in three dimensions. Here $L=m=6$, $D=3$, the angles are $60^\circ$ and $\delta=1/\sqrt2$ (opposite edges). Choose $R=5$, $b_0=6$, $H_0=11$. The volume condition per chamber is $35\pi<216$. The total bounds are $V\le140\pi$ and $P\le300\pi$. Hence

$$
B_0/\pi=210/\sqrt2+4500\sqrt2+189\pi<7554.
$$

Both tests in (9) hold for $0<\rho\le 1/(13\,000\,000)$. This example has branches and cycles in a noncoplanar graph.

### One arbitrary chamber and a long outlet

A fixed bounded connected Lipschitz body can be joined across a flat boundary patch to a straight protrusion with any fixed bounded connected Lipschitz section fitting strictly inside the patch, assuming the open union across the patch is Lipschitz and the protrusion clears the body. Assign the first length $b$ to the chamber. Its volume grows only linearly with $b$, so the size conditions hold for sufficiently large fixed $b$. The remaining length $l$ need only satisfy $l>1600b B/A$. The same argument connects two otherwise arbitrary separated chambers, reserving a collar at each end.

Here is a concrete three-dimensional example. Use $(-1,0)\times(-1/2,1/2)^2$ with a closed ball of radius $1/8$ removed at the cube center. Across the face at zero join a tube of section $1/8<|y|<1/4$, with $b=2$ and $l=7\,000\,000$. Include the open interface. The two circular rims at the join have ordinary Lipschitz reentrant corners, seen in local radial and axial coordinates. The chamber including the collar has

$$
V=1-\pi/384+3\pi/32,\quad P=6+25\pi/16,\quad
J=A=3\pi/64,\quad c_2/c_3=3\pi/2.
$$

The area of the removed face patch cancels the new port area. The remaining additions are the spherical boundary and the two lateral cylinders. With $3.14<\pi<22/7$ and $1<\sqrt2<3/2$, these give $B<270$ and $G>300$. This long length illustrates the conservative nature of (1).

The enclosed spherical void has smaller volume than the connected domain, so a congruent tile disjoint from the domain cannot enter and fill it. A bounded Cartesian product of two positive-dimensional open sets has no bounded complementary component, since one can escape by varying the other coordinate whenever one coordinate lies outside its factor. In every direction a positive-measure set of parallel cuts through the void has nonconvex sections. Thus this example also lies outside the single-ball and convex-section hypotheses. The proof uses no small-hole estimate.

## 7. Scope

The conclusion is a sufficient geometric theorem for individual Dirichlet eigenvalues, including ties. It leaves arbitrary bounded connected Lipschitz domains in low dimensions open. In particular, failure of the sufficient test $G>B$ says nothing adverse about Pólya. The argument uses the specified analytic inequalities of [H] and [G] as preprint inputs. The arithmetic replay only certifies the indicated constants and polynomial comparisons.
