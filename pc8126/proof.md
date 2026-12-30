# Rational rotations of nonplanar wires near an ellipse

## 1. Results

Take $a>b>0$ and let $E(x)=(a\sin x,b\cos x)$, with angles modulo $2\pi$.
Consider a jointly real analytic family of nice wires on a connected open interval $I$ containing zero, with $\gamma_0=(E,0)$. We allow the planar member at zero. Use the lift in which every step advances the parameter by strictly between $0$ and $2\pi$.

A **periodic graph of rotation $p/q$** means an invariant essential circle on which the lifted $q$-th iterate adds $(2\pi p,0)$, with $p,q$ coprime. This is stronger than the existence of periodic orbits or of a circle containing some periodic points. By *splitting at order $k$* we mean that after solving the $q$-step endpoint equation for the initial momentum near the elliptic graph, the final minus initial momentum is
$\epsilon^k D(x)+O(\epsilon^{k+1})$ with $D$ not identically zero.

**Theorem A (finite Fourier normal velocities).** Suppose

$$
\gamma_\epsilon(x)=
\big(E(x)+\epsilon^2 g(x)+O(\epsilon^3),
       \epsilon f(x)+O(\epsilon^2)\big),\qquad
 f(x)=\sum_{j=-m}^m v_j e^{ijx},\quad
 v_{-j}=\overline{v_j},\quad v_m\ne0 .
$$

Here $f$ takes values in any finite-dimensional real normal space and $g$ is a planar trigonometric polynomial, of unrestricted degree. Use the complex bilinear dot product. Assume either $m\ge3$ or $m=2$ with $v_2\cdot v_2\ne0$. For rational $0<p/q<1/2$ the following bounds count rotations at which our second-order test might fail.

* If $m\ge 2$ and $v_m\cdot v_m\ne0$, there is at most one exception, and none if $g=0$.
* For every $m\ge3$, including $v_m\cdot v_m=0$, there are at most $2\lfloor m/2\rfloor+1$ exceptions.

At each remaining rotation there is splitting at order two. Section 4 gives the finite Laurent-polynomial test for the exceptions. In particular, for a single circular harmonic of frequency $m\ge3$ and $g=0$ there are no exceptions for odd $m$. For even $m$ the only candidate is
$\tau=(m+1)/((m-1)(a^2+b^2))$ in the notation of Section 3. A candidate need not belong to the rotational range or give a rational rotation.

**Theorem B (circular double frequency).** For

$$
\gamma_\epsilon(x)=(a\sin x,b\cos x,\epsilon\cos 2x,\epsilon\sin 2x)
$$

there is splitting at order four at **every** rational rotation in $(0,1/2)$ except $1/4$. The $1/4$ graph survives exactly throughout $I$. The $1/2$ periodic graph is absent throughout $I$.

**Consequences for both theorems.**

1. Each rotation with splitting has no periodic graph for all sufficiently small nonzero amplitudes, with the threshold allowed to depend on the rotation. The same holds at its reversed rotation $1-p/q$.
2. Outside an at most countable subset of $I$, **simultaneously** only finitely many rational rotations can have periodic graphs. In Theorem B their set is exactly $\{1/4,3/4\}$. At these amplitudes there is no open annulus foliated by rotational invariant circles and no continuous first integral with regular curve levels covering the cylinder off a closed phase-area-null union of singular levels. Section 6 gives the precise topological argument. No restriction on the degree or differentiability of the integral is used.
3. If the coordinates are trigonometric polynomials in $x$ with coefficients polynomial in $\epsilon$ over a real field $K_0$ containing the axes, every exceptional amplitude needed in item 2 is algebraic over $K_0$. Thus $a=2$, $b=1$, $\epsilon=\pi/1000$ in Theorem B gives one explicit nice wire with exactly the two stated rational periodic-graph rotations and no such integrability.

The deformation conclusion excludes an entire analytic path of integrable wires in the given classes. It leaves open other paths and the general existence problem. In particular we do not exclude all individual small algebraic amplitudes. The limit $a=b$ is expressly excluded.

## 2. Periodic graphs and the closing equation

Write $L(x,y)=|\gamma(y)-\gamma(x)|$ on $x<y<x+2\pi$. Use momenta

$$
 P=L_x(x,y),\qquad P'=-L_y(x,y),\qquad |P|<|\gamma'(x)|.
$$

Thus $P$ is minus the signed tangential component times the speed. Matching momenta is the wire law. With this sign the generating function is $-L$ and $P'\,dy-P\,dx=-dL$. Differentiation gives $L_{xy}$ equal to minus the dot product of the tangents projected off the chord, divided by $L$. It is positive by niceness and its positive sign near coincidence. Thus $y_P>0$. The map is analytic in the interior and exact area preserving. It extends continuously at the two boundaries with increments $0$ and $2\pi$, respectively, also jointly in parameters on compact subintervals. Indeed the chord direction tends to the corresponding signed tangent, and transversality excludes any other limiting endpoint. These are the twist coordinates of [BMT, §2](https://arxiv.org/pdf/1905.13617v1) up to scale and sign.

We use the classical Birkhoff graph theorem for area-preserving twist maps, as in BMT's proof of Theorem 3 and [Fierobe–Sorrentino, §3.2](https://arxiv.org/pdf/2407.17090v1) (abbreviated FS). Each essential invariant circle is a Lipschitz graph, and its base map is an increasing circle homeomorphism. One may use normalized arclength to make the boundaries horizontal. The rotation interval is $(0,1)$ in turns. FS Theorem 8 therefore gives the discrete-or-everywhere alternative for each periodic graph in this setting. We detail the argument for these wires to also justify the local equation used below.

On an invariant graph let $h(x)$ be the lifted next base point. Every finite piece of an orbit is stationary for the sum of chord lengths. In the linearized stationarity equations the coefficients of the adjacent variations are $b_i=L_{xy}(x_i,x_{i+1})>0$ and the diagonal is $d_i=L_{yy}(x_{i-1},x_i)+L_{xx}(x_i,x_{i+1})$. There exists a positive solution $u_i$ of

$$
 b_{i-1}u_{i-1}+d_i u_i+b_i u_{i+1}=0
$$

along a periodic graph. Take forward differences of the lifted iterates of $h$ as the starting base point increases, divide by the initial increment, and pass to a subsequence. The iterates are Lipschitz for finitely many steps, the quotients are nonnegative and $q$-periodic, and $u_0=1$. A zero would force both neighbors to vanish. For variations $\xi_0=\xi_q=0$ the second variation is consequently

$$
 -\sum_{i=0}^{q-1}b_i u_i u_{i+1}
 \left(\xi_{i+1}/u_{i+1}-\xi_i/u_i\right)^2 .
$$

It is negative definite. Hence there is a unique nearby analytic stationary chain with prescribed endpoints $x_0=x,\ x_q=x+2\pi p$, including dependence on $\epsilon$. The implicit branches agree by uniqueness and compactness along the graph. Equivalently, the derivative of $x_q$ with respect to $P_0$ is nonzero, since a zero would produce a nontrivial fixed-end variation by twist. For its perimeter $\mathcal A_\epsilon(x)$,

$$
 \mathcal A_\epsilon'(x)=P_0-P_q. \tag{1}
$$

For clarity, a periodic invariant graph of a specified rotation is unique. Let $U'$ be its initial momentum as a function of the base. Then $L(x,y)+U(y)-U(x)$ is maximized uniquely at $y=h(x)$. Its $y$-derivative is $L_y(x,y)-L_y(h^{-1}(y),y)$, of the sign of $x-h^{-1}(y)$. The maximum is constant by the chain rule almost everywhere and Lipschitz continuity. Summing this inequality over a periodic polygon bounds the perimeter, with equality precisely on that graph, since the increment of $U$ over $p$ turns is fixed. A second periodic graph would give the same maximum by the reverse comparison.

For parameters converging inside $I$, periodic graphs of the fixed rotation stay in a compact substrip by the boundary increments of the $q$-th iterate. They are equi-Lipschitz there. Indeed both the next and previous base coordinates increase along the graphs, while their momentum derivatives have opposite strict signs bounded away from zero on a compact neighborhood. Differentiating almost everywhere bounds the slopes on both sides. Compactness and uniqueness now give closedness and continuity wherever these graphs exist. An accumulation of parameters gives, by (1) and the analytic identity theorem in $\epsilon$, closing for every nearby parameter and every $x$. The resulting graph is invariant since its image also solves the endpoint equation near the original graph. Thus every accumulation point is interior, giving the FS alternative by connectedness. In particular a single nonzero splitting coefficient precludes persistence on any interval and leaves only a discrete set of parameters for that rotation.

Reversing the vertices of a periodic graph gives another periodic graph with complementary rotation. On the same base its momentum is negated. This proves the reversal statements.

## 3. Elliptic orbits and their complex phase

Set

$$
 A_0=a^2+b^2,\quad C=a^2-b^2,\quad
 V(x)=|E'(x)|^2=(A_0+C\cos 2x)/2,\quad
 u=(x+y)/2,\quad d=(y-x)/2,\quad S=\sin^2d.
$$

The chord length is $2\sqrt{S V(u)}$. With $N(x)=(b\sin x,a\cos x)$ the unit chord vector has dot products $-\lambda,+\lambda$ with $N(x),N(y)$, where

$$
 \lambda=ab\sin d/\sqrt{V(u)},\qquad
 \tau=\lambda^2/(a^2b^2).
$$

Since $N$ is normal of length $\sqrt V$, $V(x)-P^2=V(y)-(P')^2=\lambda^2$. For $0<\lambda<b$ the lower graphs $P=-\sqrt{V(x)-\lambda^2}$ are invariant by continuity from grazing. The upper ones give reversed orbits. This is the planar ellipse integral. It is distinct from the constant-step integral of the nice rotation orbits of BMT §6.

Preservation of $dx\,dP$ on the lower graphs gives translation in the coordinate

$$
 t(x)=\int_0^x (1-k^2\sin^2 s)^{-1/2}\,ds,\quad
 k^2=C/(a^2-\lambda^2),\qquad K=t(\pi/2).
$$

Indeed $P_\lambda=\lambda/\sqrt{V-\lambda^2}$ is proportional to $t'(x)$. The chord from $-\arcsin(\lambda/b)$ to $+\arcsin(\lambda/b)$ gives step $\delta=2t(\arcsin(\lambda/b))$. The rotation $\delta/(4K)$ varies continuously from $0$ to $1/2$. At the upper end $K$ diverges and the omitted part of the integral stays bounded since its angular width is $O(\sqrt{b^2-\lambda^2})$ and the integrand is at most $1/\sqrt{1-k^2}$. Strict increase follows from twist and the ordering of the graphs. In the translation coordinate of the lower of two graphs the higher one advances by uniformly more. This derives the shift in our axis convention.

We use the complex-phase method of [Pinto-de-Carvalho–Ramírez-Ros, Proposition 14 and its proof](https://arxiv.org/pdf/1108.5582v1), here with a two-endpoint perturbation. Write

$$
 z(t)=e^{ix(t)}=\operatorname{cn}(t,k)+i\operatorname{sn}(t,k),
 \qquad K'=K(\sqrt{1-k^2})
$$

where on the right $K(\cdot)$ denotes the complete elliptic integral. The Jacobi pole and residue formulas recorded there agree with [DLMF Table 22.4.1](https://dlmf.nist.gov/22.4) and [Table 22.5.1](https://dlmf.nist.gov/22.5). At $-iK'$ the residues of $\operatorname{cn},\operatorname{sn}$ are $i/k,1/k$ by parity, so they add in $z$. This gives a simple pole at $t_*=-iK'$ and its translates by $2K\mathbb Z$ on that horizontal line. There are no zeros there, since $1/z=\operatorname{cn}-i\operatorname{sn}$ is finite away from these poles, and $z(t+2K)=-z(t)$. Thus among the $q$ vertices for $\delta=4Kp/q$ just vertex 0 has a pole at $t_*$ for odd $q$. For even $q$ the antipodal vertex $q/2$ also has a pole and its entire local configuration is obtained by negating every $z$. All the other $z$'s are finite and nonzero. At such a vertex a zero of $V$ is simple in $t$, since $V_x$ does not vanish there and $(dx/dt)^2=(V-\lambda^2)/(a^2-\lambda^2)$.

At vertex $z=z(t)$ the next and previous vertices $w_\pm=z(t\pm\delta)$ are the two roots of

$$
 (1+\tau C z^2)w^2-2(1-\tau A_0)zw+(z^2+\tau C)=0. \tag{2}
$$

Indeed $S=\tau V(u)$ gives this equation directly. The real neighbors are distinct and the formulas continue meromorphically. As $z\to\infty$ they tend to the two distinct roots of $1+\tau Cw^2=0$. Moreover $\tau=1/A_0$ gives opposite neighbors and hence rotation $1/4$, since a two-step advance is then exactly a half turn. This value is in the rotational range $0<\tau<1/a^2$.

## 4. Two-endpoint variation and a finite test

For Theorem A the chord length has no linear variation. Hence the fixed-end chain of Section 2 has no linear displacement. Its unperturbed stationarity shows that the coefficient of $\epsilon^2$ in $\mathcal A_\epsilon$ equals the sum of the length variations on the old polygon. Multiplying that coefficient by $ab/\lambda$ gives

$$
 M(t)=\sum_{j=0}^{q-1}\big[W(z_j,z_{j+1})+G(z_j)\big],\qquad z_j=z(t+j\delta),
$$

$$
 W(z,w)=-zw\left(\frac{f(w)-f(z)}{w-z}\right)\cdot
              \left(\frac{f(w)-f(z)}{w-z}\right),
 \qquad G(z)=\frac{2ab\,N(x)\cdot g(x)}{V(x)}. \tag{3}
$$

Here $f(z)=\sum v_j z^j$ in complex notation. Indeed the normal contribution before rescaling is $|\Delta f|^2/(2L)$, with $L=2abS/\lambda$ and $4S=-(w-z)^2/(zw)$. At a vertex the incoming minus outgoing unit velocity is $2\lambda N/V$. This gives the stated planar term. The divided difference in (3) is a Laurent polynomial even at coincidence off zero.

For even $r\ge2$ form the Laurent coefficient at infinity

$$
 B_r(\tau)=[z^r]\big(W(z,w_+)+W(z,w_-)+G(z)\big). \tag{4}
$$

Nonvanishing forces $M$ to be nonconstant. In fact at $t_*$ the displayed incident expression captures all terms of pole order at least two for odd $q$. Other planar terms have at most simple poles by Section 3. For even $q\ge4$ the opposite incident expression gives the same coefficient at even $r$, so the coefficient doubles. This uses $1/z$ as local coordinate. Thus (1) gives splitting at order two whenever (4) is nonzero.

For explicit evaluation write $T_h=w_+^h+w_-^h$ and $Z=1/z$. The root sums and products for the two signs, with $T_0=2$, are

$$
 s_+=\frac{2(\tau^{-1}-A_0)Z}{C+\tau^{-1}Z^2},\qquad
 t_+=\frac{\tau^{-1}+CZ^2}{C+\tau^{-1}Z^2},\qquad
 s_-=\frac{2(1-\tau A_0)Z}{1+\tau C Z^2},\qquad
 t_-=\frac{\tau C+Z^2}{1+\tau C Z^2}.
$$

Use $T_{\pm1}=s_\pm$ and $T_{\pm h}=s_\pm T_{\pm(h-1)}-t_\pm T_{\pm(h-2)}$ for $h\ge2$.
First, at $r=2m-2$ only the $(m,m)$ edge pair can contribute. Indeed for two positive frequencies $j,l$, the monomials are $-z^{j+l-h}w^h$ with multiplicities, $1\le h\le j+l-1$, and $T_1=O(Z)$. Two negative frequencies give negative $z$ powers and mixed frequencies have $z$ powers at most $m-1$. For $(m,m)$ the first two multiplicities are $1,2$. Consequently

$$
 B_{2m-2}=\frac{2(\tau^{-1}+A_0)}{C}\,v_m\cdot v_m+[z^{2m-2}]G .
$$

This proves the first bound.

For the other bound let $s=\lfloor m/2\rfloor$ and take $r=2s$ for odd $m$, $r=2s-2$ for even $m\ge4$. We claim

$$
 B_r=\sum_{j=-s-1}^{s} c_j\tau^j,\qquad
 c_s=
 \begin{cases}
 4(-C)^s\,v_m\cdot\overline{v_m}, & m=2s+1,\\
 -4(m-1)A_0(-C)^{s-1}\,v_m\cdot\overline{v_m}, & m=2s.
 \end{cases} \tag{5}
$$

In particular the leading coefficient cannot vanish even when $v_m\cdot v_m=0$.

To verify the bounds on powers, $[Z^n]T_h$ for $h\ge0$ is polynomial in $\tau^{-1}$ of degree at most $\lfloor(h+n)/2\rfloor$, and $[Z^n]T_{-h}$ satisfies the same bound in $\tau$. Expand the four rational functions above and apply the recurrence, assigning weight one to $s_\pm$ and two to $t_\pm$. For the positive-positive terms $n=j+l-h-r$ so the degree is at most $(2m-r)/2=s+1$. The planar term has degree zero in $\tau$.

For a mixed pair $(j,-k)$, $j,k\ge1$, its ordered monomials with the vector product suppressed are

$$
 \sum_{\alpha=0}^{j-1}\sum_{\beta=0}^{k-1}
 z^{j-1-\alpha-\beta} w^{1-k+\alpha+\beta}.
$$

The reversed ordered pair adds the same expression. Only $n=j-1-\alpha-\beta-r\ge0$ matters. For odd $m$ this requires $j=m$, $\alpha=\beta=0$ and $n=0$. For even $m$ we have $n\le1$ and $\alpha+\beta\le1$. Terms with positive $w$ exponent have at most exponent one and cannot violate the negative-degree bound. For degree $s$ in $\tau$ one must have $j=k=m$, $\alpha=\beta=0$ in both parities. Indeed for odd $m$ one needs $k-1\ge 2s$, and for even $m$ one needs $k-1-\alpha-\beta+n\ge 2s$. Finally,

$$
 [Z^0]T_{-2s}=2(-\tau C)^s,\qquad
 [Z^1]T_{-(2s-1)}=2(2s-1)(1-\tau A_0)(-\tau C)^{s-1}
$$

by the recurrence. This proves (5). Multiplying by $\tau^{s+1}$ gives a nonzero polynomial of degree $2s+1$. Distinct rotations give distinct $\tau$.

For one circular harmonic only the mixed terms survive. For odd $m$ (4) is just $c_s\tau^s$. For even $m\ge4$ the two terms with $\alpha+\beta=1$ add to give the full expression

$$
 4(v_m\cdot\overline{v_m})(-\tau C)^{s-1}
 \big[(m+1)-(m-1)\tau A_0\big].
$$

For $m=2$ this choice would ask for the constant coefficient, which cannot detect splitting. We treat it separately.

## 5. A drift identity and a surviving rational graph

In Theorem B put $h=4\epsilon^2$, $c=-h$ and

$$
 A=A_0/2+h,\quad B=C/2,\quad H(x)=A+B\cos 2x=V(x)+h,\quad
 Z_0=A^2-B^2 .
$$

Then $H$ is squared speed, and

$$
 L=2\sqrt{S(H(u)+cS)},\qquad
 J(x,P)=(Z_0+cH(x))(P^2-H(x)).
$$

The **exact drift** on each chord satisfies

$$
 J(x,P)-J(y,P')=c^2 R(x,y),\qquad
 R(x,y)=(V(x)-V(y))\sin^2(y-x). \tag{6}
$$

For a direct check write $U=H(u)$, $D=U+cS$ and $M=(H(x)+H(y))/2=U-2(U-A)S$. We have $P=(L_u-L_d)/2$, $P'=-(L_u+L_d)/2$ and $P^2-(P')^2=(H(x)-H(y))L_U L_S$. After factoring $H(x)-H(y)$ the left side of (6) is

$$
 \frac{c\big((B^2-(U-A)^2)S+(1-S)(U+2cS)^2\big)
        +(Z_0+cM)(U+2cS)}{D}-Z_0-2cM
 =4c^2 S(1-S).
$$

The equality extends across equal speeds.

On the fixed-end chain the left side telescopes to
$(Z_0+cH(x))(P_0+P_q)(P_0-P_q)$. The first two factors have nonzero product at $\epsilon=0$ on the lower rotational graph. Therefore the order-four mismatch is nontrivial exactly when the sum of $R$ on the old periodic polygon is not identically zero. This deduction uses a necessary closing condition for the actual orbit, with no ansatz for a first integral.

At the pole in Section 3 the incident terms in this oriented sum are $R(z,w_+)-R(z,w_-)$, by antisymmetry. In complex coordinates the expression for one term is

$$
 R(z,w)=\frac{B}{8}(z^2+z^{-2}-w^2-w^{-2})
                    (2-z^2/w^2-w^2/z^2).
$$

Hence the incident difference is

$$
 -\frac{B}{8} z^4 (w_+^{-1}-w_-^{-1})
       \frac{2(1-\tau A_0)z}{z^2+\tau C}+O(z^2).
$$

The limiting inverse roots are distinct. This is a third-order pole unless $\tau=1/A_0$. For even period the opposite incident difference is **identical** by simultaneous sign reversal of $z,w_+,w_-$. All other terms are regular. This proves the splitting assertion including its order. In particular the order-two closing mismatch vanishes identically for the circular double frequency.

**A real-orbit check at $1/3$.** For axes $2,1$, take a symmetric triangle with vertex angles $0,y,2\pi-y$, $\pi/2<y<\pi$. Equating the two values of $\tau=S/V(u)$ gives $(1-\cos y)/(5+3\cos y)=(1-\cos^2 y)/4$, so $3\cos^2 y+8\cos y+1=0$ and $9\tau^2+10\tau-3=0$. All three chords advance on the lower graph (the middle chord points along the negative first axis), establishing the rotation. On the same graph start instead at $x=\pi/4$. For $X=z^2=i$, $Y=w_+^2$, $Z=w_-^2$, the cyclic drift sum divided by $B/8$ factors as

$$
 \frac{(X-Y)(X-Z)(Y-Z)}{XYZ}
 \left(X+Y+Z-X^{-1}-Y^{-1}-Z^{-1}\right).
$$

The script checks that $(X-Y)(X-Z)$, $(Y-Z)^2$ and the parenthesis have nonzero numerators and denominators there, by (2) and polynomial gcds with $9\tau^2+10\tau-3$. This is an independent finite check of a nonzero order-four coefficient.

To see what happens at the exceptional rotation, take vertices $x,y,x+\pi,y+\pi$ with $0<y-x<\pi$. The shift by $\pi$ acts by an ambient isometry. The perimeter divided by four equals

$$
 \sqrt{S}\sqrt{V(u)+h(1-S)}
 +\sqrt{1-S}\sqrt{A_0-V(u)+hS}
 \ \le\ \sqrt{A_0+h}.
$$

Equality holds precisely when

$$
 S=\frac{V(u)+h}{A_0+2h}. \tag{7}
$$

The positive square roots are proportional as required by Cauchy–Schwarz. At equality the perimeter is stationary under variation of the two parameters. Each of those derivatives is twice the corresponding unrestricted vertex derivative by the half-turn isometry and cyclic shift, so all four reflection laws hold. The equality family is a graph over $x$. Indeed $d=\arcsin\sqrt S$ satisfies

$$
 |d'(u)|^2=\frac{B^2\sin^2 2u}{(V(u)+h)(A_0-V(u)+h)}<1,
$$

since the denominator minus the numerator is $Z_0>0$. Both $x=u-d$ and $y=u+d$ increase by one turn per turn of $u$. Advancing one vertex replaces $u$ by $u+\pi/2$ and $S$ by $1-S$, preserving (7). This proves exact $1/4$ survival. Reversal gives $3/4$.

Finally a two-periodic graph would require normal chords at both ends, hence $P=0$ at each starting point. At $x=0,\pi/2$ the unique such outgoing chords go to $x+\pi$ and have lengths $2b$ and $2a$. Their doubled perimeters disagree, contrary to constancy on a periodic graph.

## 6. Why missing periodic graphs obstruct continuous curve levels

This step is relevant to the singular-level allowance. Use only the following interpretation of regular curve levels. Off a closed invariant union of singular levels of zero phase area, each connected level component is a topological one-manifold without boundary, with its subspace topology. Several components may share a level and be permuted. No smoothness, finite critical-value count or global action variable is assumed.

First suppose an annulus is filled by disjoint invariant essential circles. The base lifts on them are strictly ordered by twist. They vary continuously with the height of the graph on any fixed vertical fiber. Indeed evaluation on any other fiber is an increasing bijection between the corresponding intervals, hence continuous. Pointwise convergence of increasing base homeomorphisms to a continuous lift is uniform on compact intervals. Thus rotation numbers vary continuously, also seen from the bounds on rotation by the minimum and maximum displacement of an iterate divided by its order, which differ by at most one turn divided by that order.

On an interior graph of rational rotation $p/q$, the function $h^q(x)-2\pi p-x$ has a zero. It cannot have both strict signs. If it did, choose a left endpoint with positive sign and a right endpoint with negative sign less than a turn later. The $q$-iterate with turns subtracted maps this interval strictly inside itself, uniformly on a small closed band of nearby graphs. This contradicts area preservation, since the band over the interval loses an open strip. If only one strict sign occurs, move slightly to the lower or higher graph respectively to create both signs, using the strict order of iterates at the zero. Thus this graph is periodic throughout. Two distinct interior graphs cannot have the same rational rotation.

Now let a continuous integral as above exist. By [BMT, Proposition 4.1 and Theorem 4](https://arxiv.org/pdf/1905.13617v1), the union of rotational invariant circles near grazing has positive area. The hypotheses used there hold here (smooth wire, strictly positive curvature and the twist law). Only the positive-area assertion is needed. Almost every point is recurrent by finite area, and almost every point is nonperiodic. Indeed for each $q$ the periodic locus has area zero by real analyticity, since the $q$-th power is not the identity by small positive advances near grazing. A recurrent point of a rational circle homeomorphism is periodic, as the $q$-iterates off the fixed set of the adjusted lift move monotonically to its endpoints. We therefore have a positive-area set on irrational invariant circles.

Any continuous invariant function on an irrational circle is constant. Otherwise a component of a superlevel set at an intermediate value has infinitely many disjoint translates (a periodic component gives periodic endpoints). Their lengths tend to zero, incompatible with uniform continuity and the fixed positive excess of a transported interior value over the endpoint value. Each such circle outside the singular levels is consequently a whole regular level component, since an embedded circle in a connected one-manifold is open and closed there.

Choose two distinct such circles bounding a closed annulus free of singular levels. To justify the choice, uncountably many of these regular graphs remain, since each graph has zero area. The space of continuous graphs in the uniform metric is separable, so one graph is approached uniformly by others of the collection. Its compactness and the closed singular set give the required gap. The graphs are disjoint because they are level components.

Every level component inside this annulus stays between its boundary circles by connectedness. It is compact, being closed in the cylinder, so is a circle. None can be contractible. Otherwise the disk bounded by one is filled by such circles, each interior one bounding a smaller disk there. A nested chain of these closed disks has a common point by compactness. Its entire level circle and the disk it bounds lie in every member by disjointness and planar separation. This gives a minimal disk by the chain principle, contradicted by any interior point. All circles are therefore essential. Each is invariant individually, since the map preserves the lower boundary and the area between it and the circle, and two distinct nested essential circles enclose different areas from that boundary.

We have obtained a filled annulus as in the first paragraph. Its two boundary rotations are distinct. For completeness, two strictly ordered lifts $h_1<h_2$ cannot share an irrational rotation $\rho$ in turns. Take $q$ with $0<p-q\rho$ smaller than $\min(h_2-h_1)/(2\pi)$ for an integer $p$. The maximum of $h_1^q(x)-x$ is at least $2\pi q\rho$, and $h_2^q-h_1^q\ge \min(h_2-h_1)$. This forces rotation of $h_2$ at least $p/q$ by iteration at a point attaining the maximum. Thus the annulus requires an interval of rotations with periodic graphs at every interior rational. The same argument rules out a filled open annulus anywhere if only finitely many rational periodic graphs exist, by choosing two interior graphs.

Section 2 and countability of the rationals now prove consequences 1 and 2. This argument does not exclude continuous invariants with arbitrary fibers, nor does it replace phase-area nullity by nullity of a set of numbers in the range of an integral.

## 7. Algebraic exceptions and the explicit example

Suppose there is a periodic graph at amplitude $\epsilon_*$ for a rotation with splitting at zero, in the polynomial family of consequence 3. Work near starting angle 0, using $t=\tan(x/2)$ and rational circle charts for each internal vertex (use the reciprocal chart at infinity). Keep the last vertex at the same circle coordinate as the first, retaining the lifted winding by continuity. Introduce a length variable for each edge, with its square equal to the squared distance. Impose the $q-1$ interior reflection equations in these variables using the actual tangent vectors and chord vectors divided by the lengths. Clearing nonzero denominators gives a square polynomial system over $K_0(\epsilon,t)$. Its Jacobian in all internal coordinates and lengths is invertible at the solution. Eliminate the length equations first by their nonzero derivatives $2L_i$, then use the fixed-end Hessian of Section 2 and the invertible chart changes.

At $t=0$ the analytic solution germs are algebraic over $K_0(\epsilon)$. Here is the elementary field argument. If some of these finitely many germs were transcendental, select a transcendence basis among them and differentiate with respect to one basis element, fixing the others and the base field. This derivation extends to the finite algebraic extension by differentiating minimal polynomials, whose derivatives do not vanish in characteristic zero. Applying it to the system gives a nonzero vector in the kernel of the Jacobian over the germ field, impossible. Successive $t$ derivatives at zero are algebraic too, by solving with this same Jacobian. This applies in particular to every Taylor coefficient in $t$ of the closing mismatch, a rational expression in the data.

If $\epsilon_*$ were transcendental over $K_0$, a nonzero algebraic analytic germ could not vanish there. Clear denominators in its minimal polynomial and evaluate the nonzero constant coefficient in $K_0[\epsilon]$. Yet every mismatch coefficient vanishes there by the graph. Thus all are identically zero as germs, so by joint analyticity the mismatch vanishes locally in both variables. The fixed-end branch continues around the compact reference graph for nearby parameters, and analyticity in the base gives closing everywhere. This contradicts discreteness. This proves consequence 3 without an assumption about a common radius of convergence for infinitely many separate tests.

For $a=2,b=1$ verify niceness throughout $|\epsilon|<1/20$. Elliptic projection gives embedding, at most two intersections per line, transverse chords and nonzero curvature. To check the projected tangent condition compare with the planar mixed derivative
$L_{0,xy}=a^2 b^2\sin d/(2V(u)^{3/2})\ge\sin d/4$.
Write $L-L_0=2\sin d\,U$ with

$$
 U=\sqrt{V(u)+h\cos^2d}-\sqrt{V(u)},\qquad h=4\epsilon^2<1/100.
$$

Then $0\le U\le h/2$, $|U_d|\le h\sin d$, $|U_{dd}|\le h+h^2/4$. Also $|U_{uu}|\le (6/4+27/8)h$ by $V\ge1$, $|V'|\le3$, $|V''|\le6$ and the mean value theorem on the first two derivatives of the square root. Thus

$$
 |L_{xy}-L_{0,xy}|=
 \tfrac12\sin d\,|U_{uu}+U-U_{dd}-2\cot d\, U_d|
 <\sin d/4 .
$$

This proves the required strict twist. The four nonconstant Fourier coordinates are independent at nonzero amplitude, giving affine span four. Since $\pi/1000$ is transcendental and lies in the verified interval, the explicit example follows. More generally in Theorem A the planar sine and cosine coefficients at frequency one are independent at zero. A nonzero component of the $m$-th normal harmonic supplies a third independent vector to first order, so the deformations really leave every affine two-plane for all sufficiently small nonzero amplitudes.

## 8. Relation to earlier results

[BMT §8.3](https://arxiv.org/pdf/1905.13617v1) asks for nonplanar analogues of ellipses. Its Theorem 7 starts with a **circle** and uses translation symmetry. [Dragović–Mironov, Example 4 and Theorem 1](https://arxiv.org/pdf/2207.09585v1) exhibit a linear velocity integral for rotation orbits. [Bialy–Mironov, §9.7(2)](https://arxiv.org/pdf/2510.03790v2) ask about deforming an ellipse in four dimensions. Our harmonic additions obstruct that strategy. The existence question of PC-8126 remains open.

[PC-8125 #7109](https://github.com/OpenRSI-Foundation/physics-commons/issues/7109) concerns total integrability and includes deformation results around rotation orbits. [Huai-Ming Yu, PC-9702 #14147, §§1–2, 5, 8–10](https://github.com/hmyuuu/OP/blob/b870c206250600d721322b4515fc9102e1058438/problems/pc-009702-integrable-nonplanar-deformation-elliptic-wire-billiard-r4/proof.md) studies splitting at the major-axis separatrix, including single-harmonic and mixed-jet tests, with conclusions about infinitely many extremal values. The distinction matters because a closed null singular set can accommodate infinitely many extrema. Here the test is at **rotational polygons**. It separates mixed normal modes by a caustic-parameter coefficient, gives exact quarter-turn survival and a fourth-order closing defect at the other lower rotations in Theorem B, and uses a positive-area argument to treat the stated curve-level criterion. The amplitude quantifiers differ from a uniform small-parameter separatrix obstruction. Neither adjacent submission is used as a premise.
