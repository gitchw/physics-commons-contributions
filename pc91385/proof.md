# Polynomial first integrals of pensive billiards

## Statement

Let a smooth strictly convex plane table of positive curvature have perimeter $P$.
Use the outgoing section and the order $T=S_\ell B$ in [PC-91385](https://openrsi.foundation/openrsi-physics/commons/p/PC-091385/).
The ordinary chord map with specular reflection is $B$ and $S_\ell$ adds
$\ell(\alpha)$ to counterclockwise arclength, preserving the angle.
The slide is smooth on $0<\alpha<\pi$ and nonconstant modulo $P$.

**Theorem.** If the restriction to outgoing rays of a real polynomial
$$
F(v_x,v_y,L),\qquad L=q_xv_y-q_yv_x,\qquad |v|=1
$$
is a nonconstant first integral of $T$, the table is a disk.
There is no degree bound. Equivalently, on every noncircular table all such
invariants are constant on the section. This also excludes their injective
scalar reparametrizations. A disk does admit such an integral for every slide,
since $L=R\cos\alpha$ about its center.

Here $q$ is any point of the directed free flight. The theorem covers the
usual class of integrals polynomial in velocity with smooth position-dependent
coefficients, constant along straight flights and preserved by the impact rule
(see Section 6). A trigonometric polynomial prescribed **only on outgoing
angles**, with arbitrary coefficients in arclength, need not have this
free-flight polynomial property.

Section 7 gives a separate necessary condition for general smooth invariants
at a grazing end. The existence problem for arbitrary smooth invariants on
the open annulus remains unresolved.

## 1. Translation forces a finite Fourier expansion

Scale lengths to make $P=2\pi$, absorbing the scale in $L$ and the slide.
Use $s$ for arclength, $z=q_x+iq_y$ for the boundary point, $w=\bar z$,
$t=z_s$ for the unit tangent and $\rho=1/\kappa>0$ for the curvature radius.
Thus
$$
z_s=t,\quad w_s=1/t,\quad t_s=i\kappa t,\quad
\langle\kappa\rangle=1,
$$
where brackets denote the arclength average. A unit velocity has complex
coordinate $u$, and $L=(wu-z/u)/(2i)$. Write the restriction of $F$ as
a Laurent polynomial in $u$ and a polynomial in $L$,
$$
F=\sum c_{jk} u^j L^k,\qquad
N=\max_{c_{jk}\ne0}(|j|+k).
$$
Identical terms are collected and $c_{-j,k}=\overline{c_{jk}}$.
Nonconstancy gives $N>0$. Substitute $u=t e^{i\alpha}$ to define
$J(s,\alpha)$ for **all real** $\alpha$. It has angular degree at most $N$.
At an arrival the incoming velocity is $t e^{-i\alpha}$. Since $u,L$ stay
fixed along the chord, invariance on outgoing rays is exactly
$$
J(s,-\alpha)=J(s+\ell(\alpha),\alpha),\qquad 0<\alpha<\pi. \tag{1}
$$
Every arrival occurs, by following the incoming line backwards.

Let $f_m(\alpha)$ denote the $m$-th Fourier coefficient in $s$ with basis
$e^{ims}$. Each is a Laurent polynomial of degree at most $N$ in
$y=e^{i\alpha}$. Whenever $m>0$ is active ($f_m\not\equiv0$),
$$
R_m(y)=\frac{f_m(-\alpha)}{f_m(\alpha)}=e^{im\ell(\alpha)}
$$
off finitely many points of the open semicircle. As a rational function,
$R_m$ has degree at most $2N$ after multiplying both terms by $y^N$.
It is nonconstant by continuity and nonconstancy of the slide modulo $2\pi$.
Fix an active $m_0>0$. Then $R_m^{m_0}=R_{m_0}^m$ as rational functions.
Taking degrees gives $m\deg R_{m_0}\le 2Nm_0$. Reality gives the same
finiteness for negative modes. Moreover $R_{m_0}$ has a removable singularity
or no singularity at $y=1$, with modulus one there. A local argument of
this nonzero rational function gives a smooth extension of $\ell$ to zero,
since the continuous lift on a small interval differs by a fixed multiple of
$2\pi/m_0$. Write $d=\ell(0)$ and $e=\ell'(0)$.

For completeness, if there is no active positive mode, $J$ depends only
on $\alpha$. For fixed small $\alpha$ the next reflected angle then lies
in a finite set (a level of a nonconstant trigonometric polynomial) and
depends continuously on $s$, hence is independent of $s$. The expansion
in Section 2 forces $\rho_s$ constant, hence zero by periodicity. This is
already a disk. We now take at least one active positive mode, so $J$ is
a Laurent polynomial in both $x=e^{is}$ and $y$.

The top angular coefficient is especially useful. It equals
$$
A(x)=[y^N]J=t^N Q(w),\qquad
Q(W)=\sum_{k=0}^N c_{N-k,k}\,(W/(2i))^k. \tag{2}
$$
The polynomial $Q$ is nonzero by reality and the choice of $N$.
If it is constant, $t^N$ is a Laurent polynomial of modulus one on the
circle and therefore a monomial. Indeed the extreme modes would otherwise
give a nonzero nonconstant coefficient in its squared modulus. Logarithmic
differentiation makes $\kappa$ constant. Henceforth $p=\deg Q$ satisfies
$1\le p\le N$.

## 2. Two comparisons at grazing

For a short forward arc of length $h$, the chord is
$$
z(s+h)-z(s)=t(s)\left(h+i\kappa h^2/2+
(i\kappa_s-\kappa^2)h^3/6+O(h^4)\right).
$$
Its angle with the initial tangent is
$\alpha=\kappa h/2+\kappa_s h^2/6+O(h^3)$.
Subtracting this from the total turn gives the reflected angle
$\beta=\kappa h/2+\kappa_s h^2/3+O(h^3)$. Thus
$$
h=2\rho\alpha+O(\alpha^2),\qquad
\beta=\alpha-\tfrac23\rho_s\alpha^2+O(\alpha^3). \tag{3}
$$

If $J(s,0)$ is constant, subtract this constant. Write the first terms
$$
J(s,\alpha)=a(s)\alpha^r+b(s)\alpha^{r+1}+O(\alpha^{r+2}),
\qquad a\not\equiv0.
$$
Here $r=0$ means a nonconstant tangent value. Otherwise $r>0$ is finite
by angular analyticity. In both cases $a,b$ are Laurent polynomials in $x$. Along a chord,
$J(s,\alpha)=J(s+h,-\beta)$. The leading terms make $r$ even, and the
next order in (3) gives
$$
b=\rho a_s-\frac r3\rho_s a. \tag{4}
$$
Independently, (1) gives $a(s+d)=a(s)$ and
$b(s)+b(s+d)=-e\,a_s(s)$. Consequently
$$
H a_s-\frac r3 H_s a=0,\qquad
H(s)=\rho(s)+\rho(s+d)+e. \tag{5}
$$

## 3. The curvature radius is rational in $x$

For $r=0$, use $\rho=b/a_s$ and remove any singularities on the real
circle by smoothness. For $r>0$ and constant $a$, (4) gives a Laurent
polynomial for $\rho_s$ whose mean is zero. Integrating gives another
Laurent polynomial for $\rho$.

Suppose $r>0$ and $a$ is nonconstant. We give details since constancy of
the tangent value includes the familiar elliptic caustic integral.

First, on some open arc with $a\ne0$, the functions $t,z,w$ are algebraic
over $\mathbb C(x)$. Indeed, use tangent angle $\theta$ as parameter,
$t=e^{i\theta}$, and let $h_0(\theta)=\det(q,t)$ be the support function.
The tangent identity $F(t,h_0)=0$ uses the Laurent representation after
constant subtraction. It is a nonzero polynomial relation after clearing
powers of $t$. A relation independent of $h_0$ would vanish on the entire
unit circle and is impossible. Away from the finitely many exceptional
values of $t$ (use the square-free part over $\mathbb C(t)$ and discard
zeros of denominators, leading coefficient and discriminant), $h_0$ follows
a simple analytic algebraic branch. So does its derivative. Since
$h_{0,\theta}=q\cdot t$,
$$
z=t(h_{0,\theta}-i h_0),\qquad w=(h_{0,\theta}+i h_0)/t.
$$
Every angular coefficient of $J$ is therefore algebraic over $\mathbb C(t)$.
At least one is a nonconstant Laurent polynomial $C(x)$ by Section 1.
A nonzero polynomial relation between $t$ and $C(x)$ makes $t$ algebraic
over $\mathbb C(x)$, since $C(x)$ is nonconstant. This proves the assertion
on the arc. The displayed analytic parametrization of $q$ gives analytic speed
$ds/d\theta=\rho>0$, so the change between $s$ and $\theta$ is locally
analytic as well.

Set $D=x\,d/dx$, so $\partial_s=iD$. On this arc
$$
iDz=t,\qquad \rho=\frac{t}{Dt}.
$$
In particular $\rho$ is algebraic, and **every continuation of this germ
to infinity is bounded there**. To see this, continue $z,t$ together.
Algebraic functions near infinity have Laurent expansions in a common local
variable $\xi=x^{-1/M}$ for some positive integer $M$. Indeed the finitely
many roots permute around the puncture, so a finite cover makes them
single-valued. A polynomial root bound gives at most power growth there,
hence at worst a pole. Now $D=-(\xi/M)d/d\xi$, so $t=iDz$ has no constant
term and its first nonzero Laurent exponent is nonzero. Thus $Dt/t$ tends
to a finite nonzero limit.

Two continuations of $\rho$ to the same ordinary neighborhood satisfy
(4) with the same $a,b$. Their difference $\Delta$ satisfies
$\Delta^r=K a^3$ for a constant $K$, by the homogeneous equation.
Continue the pair to infinity avoiding the finite exceptional set.
The nonconstant **real** Laurent polynomial $a$ has a positive mode and
is unbounded there. Boundedness of both branches forces $K=0$.
Thus there is no monodromy. The algebraic germ is a single-valued rational
function, since isolated singularities have at most power growth and hence
are removable or poles on the sphere.

It agrees with the original smooth $\rho$ everywhere on the real circle.
On arcs with $a\ne0$ this follows by uniqueness in (4). At a zero of $a$
the rational solution is bounded from the side of agreement, hence regular.
A smooth difference vanishing on one side is flat at that point. On the
other side its $r$-th power is a constant times $a^3$, which has a zero of
finite order. The constant must vanish. This continues agreement across
all the zeros. Thus $\rho$, and also $\kappa=1/\rho$, are rational in
every case.

## 4. Centering the top coefficient

Let $b_0$ be the mean of the roots of $Q$ with multiplicity.
For $0\le j\le p$ the functions
$$
A_j=t^{N-j} Q^{(j)}(w)
$$
are rational in $x$. This follows from $A_0=A$ and
$$
A_{j+1}=(\partial_s-i(N-j)\kappa)A_j.
$$
In particular
$$
V=\frac{A_{p-1}}{A_p}=t(w-b_0)
\quad\text{is rational},\qquad
DV=\kappa V-i. \tag{6}
$$
The last equality uses $w_s=1/t$. It shows $\kappa$ cannot tend to zero
at infinity. If $V$ has a pole there, $DV/V$ tends to its positive pole
order, whereas $\kappa-i/V$ would tend to zero. If $V$ is bounded there,
$DV$ tends to zero whereas the right side tends to $-i$.
Hence $\rho$ is bounded at infinity.

Equation (5) now implies $\rho(s)+\rho(s+d)$ is constant.
For $r=0$ this is immediate. For $r>0$ and constant $a$, (5) gives
$H_s=0$. Otherwise $H^r=K a^3$ as a rational identity, and $H$ is bounded
at infinity since translation sends $x$ to $e^{id}x$. Again $K=0$.
Averaging the constant sum over the real circle and also taking its value
at infinity gives
$$
\rho(\infty)=\langle\rho\rangle.
$$
If the table is noncircular, strict convexity of the function $u\mapsto 1/u$
and $\langle\kappa\rangle=1$ give
$$
0<\lambda:=\kappa(\infty)=1/\langle\rho\rangle<1. \tag{7}
$$
Because $\kappa$ is rational and real on the unit circle,
$\kappa(x)=\overline{\kappa(1/\bar x)}$, so $\kappa(0)=\lambda$ as well.

## 5. A pole would require two roots of excessive multiplicity

Assume the table is noncircular. Equation (6) excludes poles of $V$ at
infinity and zero, since $DV/V$ at such a pole would tend respectively to
a positive or negative integer, incompatible with (7).

Write $Q(b_0+Y)=\sum_{j=0}^p q_jY^j$. For each $j$ with $q_j\ne0$,
$t^{N-j}$ is rational. Indeed start at $j=p$ with $A_p$ and descend using
$$
A_j=\sum_{k=j}^p\frac{k!}{(k-j)!}q_k\,t^{N-k} V^{k-j}.
$$
The logarithmic derivative $D(t^{N-j})/t^{N-j}=(N-j)\kappa$ has integer
limit at infinity, the degree of the numerator of $t^{N-j}$ minus the
degree of its denominator. Therefore $(N-j)\lambda$ is integral whenever $q_j\ne0$.
With $\eta=\exp(2\pi i\lambda)\ne1$ this yields
$$
Q(b_0+\eta Y)=\eta^N Q(b_0+Y). \tag{8}
$$
Every root different from $b_0$ has a distinct rotated partner of the
same multiplicity.

Suppose $V$ has a pole of order $m\ge1$ at $x_0\in\mathbb C^\times$.
The rational coefficient in $Dt=\kappa t$ is regular on the unit circle,
so $t$ is analytic there. Continue it to a punctured neighborhood of
$x_0$ along a path avoiding the finite singular set and the other poles of
$V$. Work on a local branch and use $w=b_0+V/t$. Equations (2) and (6) persist
by analytic continuation. Near $x_0$,
$$
\frac{d}{dx}\log(t/V)=\frac{i}{xV}.
$$
The right side is regular there, so $t/V$ extends holomorphically and is
nonzero at $x_0$ by solving this scalar linear equation. Thus $t$ has a pole
of order $m$, while $w$ has a finite value $w_0\ne b_0$.
Since $dw/dx=1/(ixt)$, the zero of $w-w_0$ has order exactly $m+1$.
The Laurent polynomial $A=t^N Q(w)$ is regular at $x_0$.
Consequently the root multiplicity $j_0$ of $Q$ at $w_0$ must satisfy
$$
(m+1)j_0\ge mN,\qquad j_0\ge N/2.
$$
For $m>1$, (8) already requires more than $N$ roots counting multiplicity.
For $m=1$ equality would require $p=N$ and exactly two such roots.
This borderline pole also cannot occur. Indeed $dz/dx=t/(ix)$ would
have a simple pole with nonzero residue. We justify the required exclusion
of a logarithm below.

Use the conjugate rational function
$U(x)=\overline{V(1/\bar x)}=(z-\bar b_0)/t$ on the circle.
Along the continuation, $z=\bar b_0+tU$ by the identity theorem.
It is therefore meromorphic at $x_0$, so its derivative has zero residue.
This rules out $m=1$.

Thus $V$ has no poles on the sphere and is constant. By (6) this makes
$\kappa$ constant, contradicting the noncircular assumption. This proves
the theorem.

## 6. Extent of the polynomial class

Suppose a smooth integral in the interior is polynomial in velocity of
uniformly bounded degree on unit velocities and is constant on straight
flights. It is enough here to classify the free-flight condition.
Split it into even and odd parts in velocity. Both are constant along each
line segment since the segment can be traversed in either direction.
Homogenize each part separately to its largest degree $n$ with factors of
$v_x^2+v_y^2$. The resulting homogeneous functions are constant on flights
at all nonzero speeds. No parity property of the slide is required.

For one such part, evaluate the velocity at $(1,m)$ on the line
$Y=mX+B_0$. The value $G(m,B_0)$ is independent of $X$ where the line
passes through the interior. It is smooth there by taking a local fixed
$X$. For every interior point $(X,Y)$,
$G(m,Y-mX)$ is a polynomial in $m$ of degree at most $n$. Thus
$$
(\partial_m-X\partial_{B_0})^{n+1}G(m,B_0)=0
$$
for every $X$ in the open chord. This polynomial identity in $X$ makes
all derivatives of total order $n+1$ zero. The domain of lines meeting
the interior is connected, being the image of the product of the interior
and the slope line. Hence $G$ is one polynomial of total degree at most $n$.
Multiplying $G(v_y/v_x,-L/v_x)$ by $v_x^n$ gives a polynomial in
$v_x,v_y,L$. It agrees for $v_x\ne0$ by homogeneity and at vertical
velocities by continuity. Summing the two parts gives the claimed class.
The straight-flight values on outgoing rays are their values on the
corresponding open chords.

## 7. A grazing obstruction without the polynomial hypothesis

**Proposition.** On a noncircular table, suppose the slide modulo the
perimeter has no smooth one-sided extension at a grazing end. If a smooth
invariant $I$ extends smoothly to that end, then $I-C$ has zero Taylor jet
there for some constant $C$ independent of $s$. In particular a first
integral as in PC-91385 cannot be real analytic across this end.

Take the end $\alpha=0$. The ordinary map and its inverse extend smoothly
to the grazing circle. For the forward map this follows from the smooth
chord direction after dividing by $h$, with $\partial_h\alpha=\kappa/2$
at zero. Its extension fixes the circle with invertible derivative by
(3), giving the inverse extension. On the open annulus,
$$
(I\circ B^{-1})(s,\alpha)=I(s+\ell(\alpha),\alpha).
$$
If any Taylor coefficient of $I$ depends on $s$, choose a nonzero Fourier
index $m$ witnessing it. The corresponding coefficient $f_m$ of $I$
has finite vanishing order at zero. The coefficient $g_m$ on the left is
smooth to the end and $|g_m|=|f_m|$ on the open side. It has the same
order, so $g_m/f_m=e^{im\ell}$ extends smoothly with modulus one. Taking
a local argument and using continuity of the lift gives a smooth one-sided
extension of the slide, a contradiction.

All Taylor coefficients are therefore constants. If the first nonzero
power after subtraction of the value is $a\alpha^r$ with $r>0$, $a\ne0$,
write the next term $b\alpha^{r+1}$. In $I\circ T-I$, the coefficient of
$\alpha^{r+1}$ is $-(2r/3)a\rho_s$ by (3), since the coefficients are
independent of the shifted position. The remainders are uniform in $s$
by compactness. This would force a disk. Hence the jet is flat after
constant subtraction. Reversing the arclength orientation and using
$\pi-\alpha$ as grazing angle gives the same conclusion at the other end
(the slide changes sign in the reversed coordinate). A real analytic
extension would then be constant on an open collar, violating dense-open
regularity.

For instance the coin slide $h\cot\alpha$ with any fixed $h>0$ has no
continuous limit modulo the perimeter at either end. The proposition allows
both smooth flat behavior and failure to extend. It does not assume
essential invariant curves or convert the first integral into a foliation.

Two consequences clarify the scope of this argument.

* If the slide fails to extend smoothly at one end, even a finite
  trigonometric polynomial in the outgoing angle alone, with smooth
  arclength-dependent coefficients, must be constant if invariant.
  Its constant-subtracted jet there determines the entire angular polynomial.
* Suppose the noncircular table is real analytic. A nonconstant real analytic
  first integral **on the open annulus alone** forces the slide to be real
  analytic throughout $(0,\pi)$. Indeed $B^{-1}$ is analytic there by
  transversality of the chord and the analytic implicit function theorem.
  The Fourier coefficients of $I$ and $I\circ B^{-1}$ are analytic locally
  in $\alpha$ by compactness of the arclength circle (use a common complex
  neighborhood locally in $\alpha$). If some $f_m$ with $m\ne0$ is not
  identically zero, its zeros are isolated, and the same quotient argument
  gives an analytic local lift at every interior angle. Otherwise $I$ depends
  only on angle. Its levels are discrete in the open interval, so continuity
  in $s$ makes the next angle independent of $s$ for each fixed initial
  angle. Equation (3) again forces a disk. This analyticity condition by
  itself places no restriction on analytic slides such as the coin slide.
