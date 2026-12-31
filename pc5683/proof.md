# Immediate loss of spatial BV for open Riemann data

## 1. Statement

Use the same pressure on the whole state space,

$$
p(v)=1-\exp(-v),\qquad F(v)=v+\exp(-v)-1=\int_0^v p(y)\,dy .
$$

Thus $p'=\exp(-v)>0$, $p''=-\exp(-v)<0$. The speeds are $\pm\sqrt{p'}$ and their derivatives along the corresponding eigenvectors $(1,\pm\sqrt{p'})$ are nonzero. Write

$$
\eta(v,u)=F(v)+u^2/2,\qquad q(v,u)=u p(v).
$$

The Hessian of $\eta$ is $\operatorname{diag}(p',1)$ and $Dq=D\eta\,D(u,p(v))$.

For $i=L,R$ take $v_i>0$. Set $p_i=p(v_i)$, $m=\min(v_L,v_R)$, $J=u_R-u_L$, and, for $0\le V\le m$ and $e\ge0$, put

$$
h_i(V,e)=\sqrt{(v_i-V)(p_i-p(V)+e/2)},\qquad H_e(V)=h_L(V,e)+h_R(V,e).
$$

**Theorem.** For every $(v_L,u_L,v_R,u_R)$ in the open set

$$
\mathcal O=\{v_L,v_R>0,\quad H_0(m)<J<H_0(0)\}
$$

there is a bounded weak solution on the entire positive time half-plane of

$$
v_t+u_x=0,\qquad u_t+p(v)_x=0,\qquad \eta_t+q_x\le0
$$

with these single-jump initial data. Its volume stays in a compact subinterval of $(0,\infty)$. In the weak-star continuous time representative, **each** component has infinite spatial total variation at **every** $t>0$, even on a bounded interval. Neither component is in $W^{s,1}_{\rm loc}$ on that slice for any $0<s<1$. The solution converges strongly to the step in local $L^1$ at time zero.

The entropy production can be taken strictly negative on two outgoing rays and zero elsewhere. On a nonempty four-dimensional open subset of $\mathcal O$ it can alternatively be taken identically zero, with the same loss of regularity.

The conditions are strict inequalities between continuous functions of the four coordinates. For any positive volumes, $H_0$ decreases strictly on $[0,m]$, so the allowed interval for $J$ is nonempty. For example, $\mathcal O$ contains the entire box

$$
1<v_L<5/4,\quad -1/16<u_L<1/16,\quad
7/4<v_R<2,\quad 15/16<u_R<17/16 .
$$

Indeed $7/8<J<9/8$, $H_0(m)^2=(v_R-v_L)(p_R-p_L)<\exp(-1)<1/2$ and $H_0(0)^2\ge v_Lp_L+v_Rp_R>11/8>(9/8)^2$. In particular even the closures of the two volume ranges are disjoint.

At $e=0$ the construction below gives the ordinary two-shock matching equations. The solution claimed here uses $e>0$ and oscillates inside the resulting wedge.

## 2. The filling input and the sign convention

Our starting point is [Lorent and Peng, arXiv:2612.47080v1](https://arxiv.org/pdf/2612.47080v1) (LP). Their Corollary 8.1 gives Riemann nonuniqueness with **equal** exterior volumes. We use their local filling construction, solve an asymmetric matching problem and prescribe interval averages inside the wedge. The last step is important because failure of BV in space-time alone would not establish the stated slice property.

Use columns ordered as $(t,x)$ and the five-dimensional space $H=\{M\in\mathbb R^{3\times2}:M_{12}=M_{21}\}$. A physical matrix and a relaxed matrix are

$$
X(v,u)=
\begin{pmatrix}
p(v)&-u\\
-u&v\\
-q(v,u)&\eta(v,u)
\end{pmatrix},
\qquad
Z(V,W,e)=
\begin{pmatrix}
z&-W\\
-W&V\\
-Wz&E
\end{pmatrix},
\quad z=p(V)-e/2,\quad E=F(V)+W^2/2+e .
$$

For a row $(A,B)$ take the curl to be $\partial_t B-\partial_x A$. The three curls of $X$ are the negative of the second conservation law, the first conservation law and the entropy production, respectively. In LP (5) the variable in the off-diagonal places is $-u$ here and $a=p$. Thus the physical equations above retain both plus signs.

**Filling lemma.** Fix $V_*>0$ and $W_*\in\mathbb R$. There are a compact set $K$ of physical matrices over positive volumes, a bounded relatively open set $U\subset H$ and a number $\epsilon>0$ with the following properties.

1. $Z(V,W,e)\in U$ if $|V-V_*|+|W-W_*|<\epsilon$ and $0<e<\epsilon$.
2. For every $M\in U$ and bounded open convex polygon $D$ there is a Lipschitz map $\phi\colon\mathbb R^2\to\mathbb R^3$, zero off $D$, with $M+D\phi\in K$ almost everywhere on $D$. The Lipschitz bound is uniform in $M,D$.

This is the specialization of LP, Propositions 5.1 and 3.5. In LP (10), (14) and (15) we have $\Delta=5(p'')^2-4p'p'''=\exp(-2v)$, $w=-1/2$ and the two errors $f$ and offset both vanish at $Z$. Uniformity for nearby $(V,W)$ follows from the strict margins in LP (71) with $j=1$ as $e\downarrow0$. A [self-contained derivation](filling.md) is included for this law.

## 3. Two expanding interfaces

Write $y=(t,x)^T$, $\tau_s=(1,s)^T$, $X_i=X(v_i,u_i)$. A middle matrix $M\in U$ and speeds $s_L<0<s_R$ must satisfy

$$
(M-X_i)\tau_{s_i}=0\quad\text{in rows 1 and 2}.
\tag{1}
$$

Indeed, those rows then admit continuous piecewise linear potentials across the rays $x=s_i t$. For row 3 the curl across a ray of speed $s$ has coefficient $-[A+sB]$, with right minus left jumps and measure $dt$ on the graph. This follows by differentiating the indicator of $x>st$. In particular the coefficients on the left and right edges of the wedge are

$$
d_L=(X_L-M)_{3,\cdot}\tau_{s_L},\qquad
d_R=(M-X_R)_{3,\cdot}\tau_{s_R}.
\tag{2}
$$

**Dissipative matching throughout $\mathcal O$.** For small $e\ge0$, solve $H_e(V)=J$ on $(0,m)$. The endpoint inequalities persist and the function is strictly decreasing, so the root $V(e)$ is unique and continuous at zero. Define

$$
W=u_L+h_L(V,e)=u_R-h_R(V,e),\qquad
D_i=v_i-V,\qquad
s_L=-h_L(V,e)/D_L,\quad s_R=h_R(V,e)/D_R .
$$

Now $u_i=W+s_iD_i$ and $p_i=z+s_i^2D_i$. These are exactly (1) for $M=Z(V,W,e)$. Apply the filling lemma at $(V(0),W(0))$. For all sufficiently small positive $e$, this $M$ is in $U$.

For each side subtract the middle flux and the transported energy from their exterior counterparts. Direct expansion cancels all terms involving $W$ and gives

$$
\begin{aligned}
B_i&=u_i p_i-Wz-s_i(\eta(v_i,u_i)-E)\\
&=s_i\left(\frac{D_i(p_i+z)}2-F(v_i)+F(V)+e\right)\\
&=s_i\left(-A_i+(1-D_i/4)e\right),\\
A_i&=F(v_i)-F(V)-D_i\frac{p_i+p(V)}2 .
\end{aligned}
\tag{3}
$$

Strict concavity puts $p$ strictly above its secant on $(V,v_i)$, so $A_i>0$. At $e=0$ both brackets are strictly negative, and continuity preserves this for small $e>0$. By (2), $d_L=-B_L<0$ and $d_R=B_R<0$. This argument uses a separate smallness choice for each datum, which is enough for a single fixed law on all of $\mathcal O$.

**Conservative matching on an open subset.** We first specify a symmetric base point as in LP (86)–(88). Fix $V>0$, $W=0$, take $v_L=v_R=V+D$ with $0<D<4$, and set

$$
e=\frac{F(V+D)-F(V)-D(p(V+D)+p(V))/2}{1-D/4},
\quad u_L=-h_L(V,e),\quad u_R=h_R(V,e).
$$

Here $e>0$ tends to zero with $D$. For small enough $D$, $Z(V,0,e)\in U$ for the lemma centered at $(V,0)$, and the data lie in $\mathcal O$ since $H_0(m)=0<J$ and $J\to0$ while $H_0(0)$ has a positive limit. Both brackets in (3) vanish. Consequently all three rows match on the rays of speeds $-c,c$ where $c=h_R(V,e)/D>0$.

Fix such a base point. For freely perturbed exterior data keep $a=-c$ fixed, write $\Delta p=p_R-p_L$ and $\Delta v=v_R-v_L$, and put

$$
b=\frac{\Delta p-aJ}{J-a\Delta v},\qquad
M=[\,X_L\tau_a\ \ X_R\tau_b\,]\,[\,\tau_a\ \ \tau_b\,]^{-1}.
\tag{4}
$$

The denominator equals $J>0$ at the base point and $b=c$ there. In a neighborhood, $a<0<b$ and the determinant $b-a$ is nonzero and (4) is well defined. This matches all three rows by construction. To check the only linear constraint on the middle matrix, multiply out

$$
(b-a)(M_{12}-M_{21})=\Delta p-(a+b)J+ab\Delta v=0 .
$$

Thus $M\in H$. At the base point it is exactly $Z(V,0,e)$ by uniqueness of the map on the two independent tangents. By continuity and relative openness, $M\in U$ for all four coordinates in a sufficiently small open ball contained in $\mathcal O$. Taking $s_L=a,s_R=b$ gives $d_L=d_R=0$. Neither equality of volumes nor a constraint on the perturbed data remains.

## 4. Prescribing separated spatial averages

Fix either match. Write $\Gamma_0$ for the piecewise constant matrix $X_L,M,X_R$ on the three regions of the upper half-plane, with middle wedge $S=\{t>0,\ s_Lt<x<s_Rt\}$. We will add a gradient to $\Gamma_0$, so all three curls will be preserved. The objective is to force oscillation even at exceptional times when the physical matrix relation is only given almost everywhere in space-time.

Choose $0<\alpha<\beta<s_R$. Partition $[\alpha,\beta)$ consecutively into blocks indexed by $n=0,1,\ldots$, of lengths $(\beta-\alpha)/((n+1)(n+2))$. These lengths sum to $\beta-\alpha$. Divide block $n$ into $2^n$ equal intervals. Each interval $[r,r+3h)$ so obtained gives three adjacent sectors in $x/t$ of width

$$
h=h_n=\frac{\beta-\alpha}{3\cdot 2^n(n+1)(n+2)} .
$$

For this interval put $r_j=r+jh$, $(c_0,c_1,c_2,c_3)=(1,-3,3,-1)$ and define the vector function

$$
P_r(t,x)=\delta\sum_{j=0}^3 c_j
\begin{pmatrix}-r_j\\1\\0\end{pmatrix}
(x-r_j t)_+ \qquad (t\ge0).
\tag{5}
$$

The sums $\sum_j c_j r_j^k$ vanish for $k=0,1,2$. Thus $P_r$ vanishes on and outside the two extreme rays of its interval, including at $t=0$. Each active term has gradient proportional to

$$
\begin{pmatrix}-r_j\\1\\0\end{pmatrix}(-r_j,1)\in H .
$$

The gradients have norm bounded in total by $8\delta(1+\beta^2)$ on one interval. Choose $\delta>0$ so small that the relative closed ball about $M$ of this radius is in $U$. Let $P$ be the sum of the functions (5), zero on the remaining region. The interiors of the supports are disjoint.

Here and below we use a simple gluing fact. If functions vanish off disjoint open convex sets and have a common Lipschitz bound, their pointwise sum has that bound. For points in different sets, use the exit and entry points on the segment joining them and add the two bounds. The same proof covers a point outside all sets. This also applies on the closed half-plane and requires no local finiteness. In particular $P$ is Lipschitz across the accumulation ray $x=\beta t$.

On each open sector of the partition, and in the two remaining sectors of $S$, $\Gamma_0+DP$ is a constant matrix $M_D\in U$. Cut each sector into open trapezoids $D$ by $2^k<t<2^{k+1}$ for all integers $k$. The omitted rays and horizontal lines have area zero. On each trapezoid use the filling lemma for $M_D$, obtaining $\phi_D$ zero on its boundary and outside. By the same gluing fact $\Phi=\sum_D\phi_D$ is globally Lipschitz and vanishes off $S$. In particular $\Phi$ vanishes along every sector boundary, including at the dyadic times.

## 5. Equations, initial trace and time representative

Put $\Psi=P+\Phi$. Then $\Gamma=\Gamma_0+D\Psi$ is a physical matrix almost everywhere, taking values in $K\cup\{X_L,X_R\}$. In particular it defines a bounded state by $v=\Gamma_{22}$, $u=-\Gamma_{12}$. Distributional mixed derivatives commute for the **single Lipschitz map** $\Psi$. Thus even at the accumulating boundaries the curls are exactly those of $\Gamma_0$. By (1)–(2) this proves the two conservation laws and

$$
\eta_t+q_x=d_L\pi_{s_L}+d_R\pi_{s_R},\qquad
\langle\pi_s,\varphi\rangle=\int_0^\infty\varphi(t,st)\,dt .
$$

There is no singular contribution at the initial point. Indeed, outside $S$ the state is exactly the step, and the spatial width of $S$ is $(s_R-s_L)t$. Hence the local $L^1$ error from the step is $O(t)$, also for its bounded entropy. Testing with a time cutoff tending to the indicator of $t>0$ gives the usual initial terms.

For precision at **all** times, let $G_0$ consist of the first two entries of $\Gamma_0 y$, using continuity at the rays by (1), and set $G=G_0+(\Psi_1,\Psi_2)^T$. This is globally Lipschitz on $t\ge0$. For every $t\ge0$ take

$$
(-u(t,\cdot),v(t,\cdot))^T=\partial_x G(t,\cdot)
\quad\text{as an }L^\infty\text{ class in }x .
\tag{6}
$$

This agrees with the space-time state by slicing almost everywhere. Testing (6) against a compactly supported smooth function and integrating by parts gives continuity in time. Uniform boundedness and density give weak-star continuity against every $L^1$ test, hence uniqueness of this representative. Bounds on each component, including a strictly positive lower bound on $v$, pass from almost every time to every time by testing against nonnegative functions. The exterior formula holds for every time, giving the stated strong trace as $t\downarrow0$. The entropy equation is distributional, so it uses the physical relation almost everywhere in space-time.

## 6. Infinite spatial variation at each positive time

Fix $t>0$ and one interval $[r,r+3h)$ from Section 4. Let $I_j=(r_jt,r_{j+1}t)$ for $j=0,1,2$. These intervals have length $\ell=th$. Since $\Phi$ vanishes at the endpoints, the averages in (6) are obtained by differencing $G_0+(P_1,P_2)^T$ there. With $v_M=M_{22}$ and $u_M=-M_{12}$ the first two averages are

| Component | $I_0$ | $I_1$ | Absolute difference |
| --- | --- | --- | --- |
| $v$ | $v_M+\delta$ | $v_M-2\delta$ | $3\delta$ |
| $u$ | $u_M+\delta r$ | $u_M+\delta(r-3(r+h))$ | $3\delta(r+h)$ |

Thus for either component $g$ the mean gap is at least $\gamma=3\delta\min(1,\alpha)>0$, independently of $n$ and $t$. If $g$ were BV on an interval containing $[\alpha t,\beta t]$, its variation on $(rt,(r+2h)t)$ would bound the gap, by the essential oscillation bound for one-dimensional BV functions. These open intervals are disjoint and there are infinitely many of them. The sum of the bounds diverges.

More quantitatively, for $0<s<1$ the contribution of $I_0\times I_1$ to the fractional seminorm is at least

$$
\int_{I_0}\int_{I_1}\frac{|g(x)-g(y)|}{|x-y|^{1+s}}\,dy\,dx
\ \ge\ \frac{\gamma\ell^2}{(2\ell)^{1+s}} .
$$

This uses only the mean gap and $|x-y|\le2\ell$. Summing over block $n$ gives a lower bound proportional to $t^{1-s}2^{ns}/((n+1)(n+2))^{1-s}$, which diverges as $n\to\infty$. All rectangles lie in a bounded square. Both conclusions follow for every $t>0$ without any reassignment of the state on exceptional slices.

This proves immediate loss of BV from one finite-variation jump, an option expressly included in [PC-5683](https://openrsi.foundation/openrsi-physics/commons/p/PC-005683/). The construction imposes the stated mechanical entropy only. It makes no assertion about viscosity selection, a second entropy, or delayed onset.
