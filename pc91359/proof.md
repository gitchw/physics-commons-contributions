# A boundary arc of local planar correlations

## 1. Statement and construction plan

Write $C=\max(|c|,|s|)$ and $S=\min(|c|,|s|)$.

**Theorem.** For
$$
 C^2+S^2\le 1,\qquad C-S\le 10^{-4}(C+S),
$$
the kernel $c\cos\alpha\cos\beta+s\sin\alpha\sin\beta$ is local on every finite pair of lists, with unbiased binary outcomes. In this sector the disk condition is also necessary for locality on *all* lists.

This gives a closed arc on the unit circle, including unequal singular values. It answers part of [PC-91359](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91359), the planar problem of [Wu, Proposition 2(v)](https://arxiv.org/pdf/2611.24604v2). No bound on either list size enters the proof.

Reflections of one party's directions and simultaneous interchange of axes reduce to $c=C$, $s=S$. Scaling towards the origin is a mixture with independent fair signs. We may therefore work on $c^2+s^2=1$ with
$$
 z=(c-s)/(c+s)\in[0,10^{-4}].
$$
For necessity, the sum and difference of Bob's unit directions are orthogonal with lengths $2\cos\delta,2\sin\delta$ for $0\le\delta\le\pi/2$. Aligning Alice's two directions with their images under $D=\operatorname{diag}(c,s)$ and optimizing $\delta$ gives $2\sqrt{c^2+s^2}$ by the sum of squared lengths of the images of an orthonormal basis. The classical CHSH bound is 2. This test need not occur in any particular prescribed lists.

We will represent the **negative first derivative** of the kernel. A sign function on Alice's side with one jump per half-turn can supply this derivative if the pointwise cost integrates to at most one after dividing by two. We first use three and nine jumps to bring the cost within that budget. A small part of the three-jump distribution allows Bob's response to vary with the absolute position of the jumps. This is what accommodates unequal strengths.

## 2. Coordinates for the CHSH extrema

Put $r=\pi/4$, $n(t)=(\cos rt,\sin rt)^T$, $L(t)=|Dn(t)|$ and let $J$ rotate by $\pi/2$. Use the following unit directions, with a half-turn corresponding to translation by 4.
$$
 A(t)=Dn(t)/L(t),\qquad
 B(t+1)=L(t)n(t)+L(t+2)Jn(t).
$$
Indeed $L(t)^2+L(t+2)^2=1$. Both parametrizations cover the circle. For Bob a continuous angle is
$$
 b(v)=rv-\tfrac12\arcsin(d\sin(2rv)),\qquad
 d=c^2-s^2=2z/(1+z^2).
$$
This follows by taking twice the angle from $n(t)$ to $B(t+1)$ and using its cosine $d\cos(2rt)$. In particular $b$ is strictly increasing. Write
$$
 F(t,v)=A(t)^T D B(v),\qquad H(t,v)=-\partial_t F(t,v).
$$
These functions change sign on adding 4 to either argument. Differentiating $A$ and using $DJD=csJ$ gives
$$
 H(t,v)=\frac{r c^2s^2}{L(t)^3}\sin(rt-b(v)),\qquad
 e(t)=H(t,t-1)=H(t,t-3)=\frac{r c^2s^2 L(t+2)}{L(t)^3}.
 \tag{1}
$$
In fact $B(t-1)=L(t)n(t)-L(t+2)Jn(t)$ and $B(t-3)=-B(t+1)$.

Call $1\le t-v\le3$ the outer interval and $-1\le t-v\le1$ the inner interval, extending by a sign change every 4. The integral
$$
 R=\int_{v+1}^{v+3}(H(t,v)-e(t))\,dt
 =1-\tfrac12\int_0^4 e(t)\,dt
 \tag{2}
$$
is independent of $v$. To see this, put $P(v)=F(v+1,v)-F(v+3,v)$. For $a=v-1$, this is $(A(a)+A(a+2))^T D B(v)$. The vector $D(A(a)+A(a+2))$ is parallel to $B(v)$, as seen in the basis $n(a),Jn(a)$ where its components are $L(a)+h/L(a+2), L(a+2)+h/L(a)$ with $h=n(a)^T D^2 Jn(a)$. Thus the terms with $B'(v)$ in $P'(v)$ vanish. The other terms are $e(v+3)-e(v+1)$ by (1), giving constancy. Finally $P(v)+P(v+2)=2$ by substitution of $B(v)$ and $B(v+2)$, which gives (2).

At $z=0$ the derivative is $H_0(t-v)$ with $H_0(u)=r\sin(ru)/\sqrt2$. Put
$$
 R_0=1-r,\quad k=R/R_0,\quad
 T(x)=H_0(1+x)-r/2\quad(0\le x\le2).
$$
Here $T(2-x)=T(x)$, $T(0)=0$, and $\int_0^2 T=R_0$. For fixed $v$ set
$$
 \phi_v(x)=H(v+1+x,v)-e(v+1+x)-kT(x).
 \tag{3}
$$
It is 4-periodic in $v$, vanishes at both ends and integrates to zero in $x$.

We need the following uniform estimates, with tighter control in the middle of the outer interval.
$$
 |k-1|\le60z^2,\quad e(t)>.39,\quad
 |\partial_v H(t,v)+H_0'(t-v)|\le 2.8z,
$$
$$
 |\phi_v(x)|\le z\min(x,2-x),\qquad |\phi_v(1)|\le z/4.
 \tag{4}
$$

To verify them, set $w=d\cos(2rt)$. Then $e/(r/2)=(1-d^2)\sqrt{1-w}/(1+w)^{3/2}$.
Averaging this ratio at $t,t+2$ gives $(1-d^2)(1+w^2)/(1-w^2)^{3/2}$, between $1-d^2$ and $1+3d^2$ since $|w|\le d\le 2\cdot10^{-4}$. Use (2) and $12r/(1-r)<60$.

For the remaining estimates put $\theta=r(t-v)$, $V=2rv$, $C_t=\cos(2rt)$, $A_0=(1-d^2)/(1+w)^{3/2}$, and $\delta=rv-b(v)$. In the next display $[j]$ denotes a possibly different remainder each time, bounded in absolute value by $jz^2$.
$$
 \begin{aligned}
 A_0 &=1-3zC_t+[20], & A_0\sqrt{1-w}&=1-4zC_t+[40],\\
 \delta &=z\sin V+[5], & b'/r&=1-2z\cos V+[5],\\
 \cos(\theta+\delta)&=\cos\theta-z\sin V\sin\theta+[8].
 \end{aligned}
$$
For detail, $|d-2z|\le2z^3$. On $|w|\le 1/5000$ the second derivatives of $(1+w)^{-3/2}$ and $\sqrt{1-w}$ have magnitudes below 4 and 1 respectively. Taylor's formula gives the first line after multiplication. On that same small interval the derivative of $\arcsin$ differs from 1 by at most the square of its argument. Use the formula for $b$ and $b'/r=1-d\cos V/\sqrt{1-d^2\sin^2 V}$ for the second line. The last line uses $|\delta|\le1.01z$.

Multiplying the three factors in $-\partial_v H=(r^2/\sqrt2)A_0(b'/r)\cos(\theta+\delta)$ gives
$$
 -\partial_v H=\frac{r^2}{\sqrt2}
 \left(\cos\theta-z(6\cos^2\theta-1)\cos(V+\theta)+[60]\right).
$$
Indeed the linear coefficient before the minus sign is
$(3\cos(V+2\theta)+2\cos V)\cos\theta+\sin V\sin\theta$.
The remainder bound follows by adding $20+5+8$ and the products of the three bounds on deviations from constant terms $3.01z,2.01z,1.01z$ in pairs and a triple, in units of $z^2$.

The factor $|6\cos^2\theta-1|$ is at most 5 globally and at most 2 on the outer interval. At **fixed $t$**, the $v$ derivative of $H(t,v)-e(t)-k(H_0(t-v)-r/2)$ on that interval is therefore bounded by $(r^2/\sqrt2)(2+120z)z<z$. Integrating from the nearer endpoint, where the expression vanishes, gives the first bound on $\phi_v$. At $t=v+2$ we have $\sin(\theta+\delta)=\cos\delta$. Substituting the first line of the display into (3), the absolute value of the linear coefficient is at most $(r/\sqrt2)(3-2\sqrt2)$, and the rest is bounded by $60z^2$ using $|1-\cos\delta|\le\delta^2/2$ and $|k-1|\le60z^2$. This proves (4).

## 3. How the jumps produce derivatives

Alice outputs a sign which changes from $\sigma_i$ to $-\sigma_i$ at $t_i$, alternating from jump to jump. There are an odd number $N$ of jumps per length 4, repeated by $t_{i+N}=t_i+4$, $\sigma_{i+N}=-\sigma_i$. Bob has conditional mean $B_*(v)\in[-1,1]$, antiperiodic under $v\mapsto v+4$. This notation is separate from the unit vector $B(v)$.

The negative derivative of the product in $t$ is the signed measure with masses $2\sigma_i B_*(v)$ at the jumps. Translate the pattern by a uniform phase of length 4 and average. Translation by a further 4 flips both answers, so the product is well defined. Each jump label then contributes a density
$$
 \tfrac12\,\mathbb E[\sigma_i B_*(v)\mid t_i=t]
 \tag{5}
$$
where conditioning means placing that jump at $t$ by translation and averaging over the shape law. This is just the change of variables from uniform phase to jump position. We also use a nonuniform one-jump phase below. All derivative identities are for each fixed $v$, almost everywhere in $t$. Absolute continuity of the averaged product follows by bounding its change by twice the expected number of intervening jumps. Equality of derivatives determines the product everywhere because both functions are antiperiodic in $t$.

### Three jumps

Let six positive numbers $(p_i,l_i)_{i=1}^3$ sum to 2, repeating the labels cyclically. Define
$$
 q_i=p_i+l_i,\qquad t_{i+1}-t_i=2-q_i,\qquad
 v_i=t_i-1-p_i .
$$
Alice's gaps sum to 4. Bob switches from $\sigma_i$ to $-\sigma_i$ at $v_i$. This is consistent since $v_{i+1}-v_i=2-l_i-p_{i+1}>0$. First use the uniform phase and a law with common continuous marginal distribution function $G$ for all six numbers.

Denote the derivative from (5), summed over the labels, by $D_G(u)$ for $u=t-v$. Given $t_i=t$ and $u=1+x$, $\sigma_i B_*(v)$ is $+1$ exactly when $p_i<x<2-l_{i-1}$ apart from endpoints. Indeed those limits come from $v_i$ and $v_{i-1}$. The two excluded tails are disjoint. Hence
$$
 D_G(1)=-3/2,\qquad
 T_G(x):=D_G(1+x)-D_G(1)=3(G(x)+G(2-x)-1).
 \tag{6}
$$
The integral of $T_G$ is $4$ since the common mean is $1/3$. On $[-1,1]$, $D_G$ is nonincreasing, with endpoint values $3/2,-3/2$. For each $i$ the sole intervening switch as $u$ increases is at $u=-1+q_i+p_{i+1}$, from positive to negative in the signed contribution. This property also holds for singular spacing couplings, interpreting values at jumps by one-sided limits.

One particular law, denoted by subscript $U$, is uniform on the simplex of the six spacings. By ratios of simplex volumes,
$$
 G_U(x)=1-(1-x/2)^5,\qquad T_U(1)=45/16,\qquad |T_U''|\le15.
 \tag{7}
$$
The three $q_i$ have density proportional to $q_1q_2q_3$ on their sum-2 simplex. Each has density $f(q)=5q(2-q)^3/8$ for $0<q<2$. Conditional on the $q_i$, the $p_i$ are independent uniforms on $[0,q_i]$. These facts also follow by integrating the three uniform split coordinates, with $\int_0^{2-q} a(2-q-a)\,da=(2-q)^3/6$.

### Nine jumps

Use equal gaps $4/9$. Define $g(y)=y(2-|y|)$ on $[-1,1]$, $g=1$ on $[1,3]$ and $g(y+4)=-g(y)$. Bob's mean is $\sigma_i g(9(t_i-v))$, independent of the label used. The derivative is
$$
 D_9(u)=\tfrac92 g(9u),\qquad T_9(x)=D_9(1+x)-9/2.
$$
Thus $T_9(0)=T_9(1)=0$, $T_9(2-x)=T_9(x)$ and $\int_0^2 T_9=-8$. Indeed $\int_1^3 D_9=1$ from two full periods of $g$ followed by its positive plateau. Also $|D_9'|\le81$ and $|D_9''|\le729$ almost everywhere, with continuous first derivative.

## 4. Matching the reference profile

Let $\epsilon=3/4000$ and set
$$
 a=\frac{T(1)-3R_0/4+(3/16)\epsilon}{6},
 \qquad b_* = R_0/4+2a-\epsilon .
$$
Here $a$ is the mass for nine jumps, $\epsilon$ for the uniform simplex, and $b_*$ for a second three-jump law. In particular
$$
 0.000308<a<0.000309,\qquad .053<b_*<.054 .
$$
All decimal bounds here can be checked with $3.1415926<\pi<3.1415927$ and $1.4142135<\sqrt2<1.4142136$. The function
$$
 W(x)=T(x)-aT_9(x)-\epsilon T_U(x)
$$
is symmetric about 1 with $W(0)=0$, $W(1)=3b_*$ and $\int_0^2 W=4b_*$. Its derivative is absolutely continuous and $W'(1)=0$. Throughout $[0,2]$ we have, almost everywhere,
$$
 W''\le -r^3/2+729a+15\epsilon<0.
$$
Thus $G_*(x)=W(x)/(3b_*)$ on $[0,1]$, extended as a distribution function supported there, has a nonnegative decreasing density and mean $1-\int_0^1 G_*=1/3$.

We use [B. Wang and R. Wang, Theorem 2.4](https://sas.uwaterloo.ca/~wang/papers/2011Wang-Wang-JMVA.pdf). A decreasing density on $[0,1]$ with mean at least $1/n$ admits a coupling of $n$ copies with constant sum. Here $n=6$ and $1/3>1/6$, so the sum is 2. Each coordinate is positive almost surely. This supplies the six spacings for (6). No independence is required. It is the existence step in this construction.

Since $G_*(2-x)=1$ on $[0,1]$, (6) and symmetry give the following identities for the weighted derivative $M$ and its edge value $m$.
$$
 M(u)=aD_9(u)+\epsilon D_U(u)+b_*D_{G_*}(u),\qquad
 m=M(1)=\tfrac92 a-\tfrac32(\epsilon+b_*)<0,
$$
$$
 M(1+x)-m=T(x),\qquad
 R_0+2m=a+\epsilon+b_* .
 \tag{8}
$$
In particular a three-jump law of the form (6) alone with this integral would have peak excess at most $3R_0/4<T(1)$. The nine-jump component corrects the peak-to-integral ratio.

## 5. Correcting the profile at unequal strengths

Give the branches of $M$ the common multiplier $k$. We modify only the component of mass $k\epsilon$ with the uniform simplex law. The goal is to add exactly $\phi_v(x)$ to the outer derivative, with small changes on the inner interval.

Fix $v$ and abbreviate $\phi=\phi_v$, $L_0=z$. For $x,y\in[0,1]$ let
$$
 h(x)=20x(1-x)^3,\qquad I_v=\int_0^1\phi(x)\,dx ,
$$
$$
 Q_v(x,y)=\phi(x)h(y)-h(x)\phi(2-y)-I_v h(x)h(y).
 \tag{9}
$$
Since $\int_0^1 h=1$ and $\int_0^2\phi=0$, the row and column integrals of $Q_v$ are $\phi(x)$ and $-\phi(2-y)$ respectively. We need a bound adapted to small jump gaps. With $d_0=2-x-y$,
$$
 |Q_v(x,y)|\le \tfrac{25}{2} L_0\min(x,y)d_0^3 .
 \tag{10}
$$
Indeed $|I_v|\le L_0/2$. The fixed-$t$ derivative estimate above does not by itself bound variations of (3) along a fixed $v$. For the bound on $Q_v$ we use the following uniform pointwise refinement. At a given $t=v+1+x$, compare the expression (3) to its value at the midpoint with the **same $t$** and Bob coordinate $t-2$. By (4) at that midpoint and the same derivative estimate, $|\phi_v(x)|\le L_0(1/4+|x-1|)$. Consequently both $|\phi_v(x)|$ and $|\phi_v(2-x)|$ are bounded by $L_0\min(x,5/4-x)\le 5L_0/8$ for $0\le x\le1$.

Suppose $0<x\le y\le1$, and put $j=1-x$, $l=1-y$. After division by $20 L_0 x$ the right side of the triangle inequality in (9) is at most
$$
 y l^3+\tfrac58 j^3+10y j^3 l^3\le \tfrac58(j+l)^3.
$$
For the last inequality, $10(1-l)l^2\le40/27$ and $j^2\le j+l$ give $10y j^3l^3\le(40/27)jl(j+l)$. Also $3l^3/8\le(3/16)jl(j+l)$ and $40/27+3/16<15/8$. Interchanging the arguments gives the same bound for $x\ge y$ since both profiles have identical absolute bounds. Zero factors are immediate. This proves (10).

### Realizing the two integrals by one response

In the uniform simplex branch average Bob's original sign over the splits $p_i$ conditional on the jump positions and $q_i$. Alice's sign is independent of the splits given these data. For $v\in[t_{i+1}-3,t_i-1]$ put
$$
 x=t_i-v-1,\qquad y=v-t_{i+1}+3,\qquad x+y=q_i .
$$
These intervals for successive labels have disjoint interiors, the gap being $q_{i+2}$. The original signed conditional mean $\sigma_i B_*(v)$ is $2x/q_i-1$, since the switch occurs at $p_i=x$. Whenever $0<x,y<1$, add to that **signed** mean
$$
 \eta_v(x,y)=\frac{Q_v(x,y)}{(3/2)k\epsilon f(x+y)} .
 \tag{11}
$$
Make no change elsewhere. We use all translated labels on the line. Since $Q_{v+4}=Q_v$ and $\sigma_{i+3}=-\sigma_i$, the actual new Bob mean is antiperiodic. It uses only Bob's coordinate $v$ and the shared pattern, with no access to Alice's selected setting.

The response stays in range. In fact
$$
 \tfrac{25}{2}L_0\le 1/800<\tfrac{15}{8}k\epsilon,
 \qquad |\eta_v(x,y)|\le\frac{2\min(x,y)}{x+y}
 \tag{12}
$$
by (4), (10) and the formula for $f$. The latter quantity is the distance of the original signed mean to the nearer end of $[-1,1]$.

To check the resulting derivative, the relevant pair of jumps is at $v+1+x$ and $v+3-y$. At the first, (5) sums over three possible labels with common gap variable density $f(q)$, $q=x+y$. For fixed $x$, integration over $q$ is integration over $y$ with unit Jacobian. The change there is
$$
 \tfrac32 k\epsilon\int_0^1 f(x+y)\eta_v(x,y)\,dy
 =\int_0^1 Q_v(x,y)\,dy=\phi_v(x).
$$
The second jump has the opposite sign, and for fixed $y$ the change is the negative column integral, $\phi_v(2-y)$. These cover the two halves of the outer interval up to null sets.

The remaining jump, translated by $-4$, is at
$$
 t_{i+2}-4=v+1-y-q_{i+1}.
$$
It lies in the inner interval, at distance at least $\min(x,y)$ from its ends since $2-y-q_{i+1}=x+q_{i+2}$. Thus for a fixed inner $u=t-v$ the absolute change $|E(t,v)|$ in the derivative satisfies
$$
 |E(t,v)|\le \tfrac32 k\epsilon\cdot 2(1-|u|)
 \int_0^2 \frac{f(q)}q\,dq
 =\tfrac{15}{2} k\epsilon(1-|u|).
 \tag{13}
$$
Here the conditioning in (5) places the third jump at the indicated location, leaving the shape law unchanged. The bound integrates over all shapes even when no change is made.

## 6. Completing the law with one jump

Let $N(t,v)$ be the derivative produced so far. On the outer interval (3), (8) and (11) give exactly
$$
 H(t,v)-N(t,v)=e(t)-km=:P_1(t)>0 .
$$
On the inner interval we claim $|H-N|\le P_1(t)$. First omit the change (13). At fixed $t$, as $u$ goes from $-1$ to 1, the function
$$
 H(t,t-u)-kM(u)
$$
goes from $-P_1(t)$ to $P_1(t)$ and increases by at least $0.27$ times each increment in $u$. Indeed $H_0'(u)\ge r^2/2$ there, so (4) gives the lower rate $r^2/2-2.8z$. The two three-jump derivatives are nonincreasing and the nine-jump term costs at most $81ka$. The resulting rate exceeds $0.27$. This leaves a margin of $0.27(1-|u|)$, more than (13). Antiperiodicity proves the claimed bound on the entire line.

Use one further branch with an Alice jump at $t$ of mass density $P_1(t)/2$ over $[0,4)$, repeated in alternating orientation. Its total mass is
$$
 \tfrac12\int_0^4 P_1(t)\,dt=1-R-2km=1-k(a+\epsilon+b_*),
$$
by (2) and (8). This is precisely the probability left over. With the representative jump going from $+1$ to $-1$, Bob uses conditional mean $(H(t,v)-N(t,v))/P_1(t)$. In this prescription $t$ is the **sampled jump position**, independent of the input settings. This realizes the missing derivative by the jump size 2. Bounded measurable versions of the means suffice, with arbitrary in-range choices at any exceptional points in the phase integral.

By Section 3 the resulting averaged product is $F$ at every pair of coordinates. For any finite lists sample the conditional outcomes locally, for example by one auxiliary uniform variable per listed setting. Multiplying all outcomes of both parties by one more shared fair sign preserves the product and makes each marginal unbiased. The joint distribution is then $(1+abF)/4$ for outcomes $a,b=\pm1$. In particular the finite matrix is a convex combination of deterministic sign products. This proves the theorem.

## 7. What the arc adds

For example, the unit vector proportional to $(10001,9999)$ is in the theorem. It violates $c+(\sqrt2-1)s\le1$, since on the unit circle the difference $(c+(\sqrt2-1)s)^2-1$ equals $2(\sqrt2-1)s(c-s)>0$ for $c>s>0$. Thus even at the outer endpoint the result goes beyond the convex combination of the coordinate axes and the equal-strength points. Convexity also gives all line segments from the arc to those earlier local points.

The result leaves the rest of the anisotropic boundary open, including $(4/5,3/5)$. It does not establish a general Hilbert–Schmidt inequality in higher dimensions, or a locality test using just the CHSH values of an individual finite list.
