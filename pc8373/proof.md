# Periodic quantization of the minimizing part of the standard map

## 1. Statement

Fix any real $k$. On the unit torus use normalized area $m$, the quotient Euclidean metric and its $W_1$. Write

$$
f_k(x,y)=(x+y+k\sin(2\pi x),\,y+k\sin(2\pi x))\pmod 1 .
$$

Use the same formulas without reduction to lift an orbit. Write $X_i$ for the lifted first coordinates, so the second coordinates are $X_i-X_{i-1}$. The generating function is

$$
S(u,v)=\tfrac12(v-u)^2-\tfrac{k}{2\pi}\cos(2\pi u).
$$

A segment $X_a,\ldots,X_b$ **minimizes** if it minimizes $\sum_{i=a}^{b-1}S(X_i,X_{i+1})$ among all real paths with these two endpoints. Let $M$ consist of points for which every finite segment minimizes. Let $M_L$ require this only for $[0,L]$. Put $s=m(M)$. Let $e_L$ be the uniform empirical probability of times $1,\ldots,L$ and $\mu_z$ its almost sure limit. The one-step shift in sampling has no effect on that limit.

For a set $A$, write $D_n(A)$ for the infimum over $n$ arbitrary probability centers of the integral over $A$ of the nearest $W_1$ distance to $\mu_z$. Integrals use $m$ **without renormalization**.

**Theorem.** For every integer $Q\ge 2$ there is a list $\mathcal P_Q$ of at most $9Q^2$ periodic orbit laws of this very map, of periods at most $3Q^{3/2}$, such that, with $d(\nu,\mathcal P)=\min_{\lambda\in\mathcal P}W_1(\nu,\lambda)$,

$$
\int_M d(\mu_z,\mathcal P_Q)\,dm(z)\le 54/Q.
\tag{1}
$$

The same list satisfies the finite observation bound

$$
\int_{M_L}d(e_L(z),\mathcal P_Q)\,dm(z)\le 800/Q
\qquad (L\ge Q^2).
\tag{2}
$$

For every $n\ge1$,

$$
D_n(\mathbb T^2)\ \ge\ D_n(M)\ \ge\ \frac{s^2}{128\pi n}.
\tag{3}
$$

The constants do not depend on $k$. In particular the bounds hold on the entire minimizing set, even without smooth invariant graphs, a Diophantine cutoff or a modulus of continuity of the ergodic decomposition. Section 7 shows $s\to1$ as $k\to0$, while $s<1$ for every $k\ne0$. This makes (1) and (3) simultaneous nonvacuous bounds for every sufficiently small fixed nonzero $k$.

**Consequence for PC-8373.** Write $N_A(\varepsilon)=\min\{n\ge1:D_n(A)<\varepsilon\}$ and $B=\mathbb T^2\setminus M$. For $0<\varepsilon<1$,

$$
N_B(\varepsilon)\le N_k(\varepsilon)\le
N_B(\varepsilon/2)+9\lceil 109/\varepsilon\rceil^2.
\tag{4}
$$

Indeed one can restrict an integral or pool two lists of centers. Thus high emergence at any fixed $k$ is equivalent to high emergence on $B$ with its original area weight. If $m(B)>0$, normalization there merely rescales the tolerance by a constant. This is a partial answer. Neither an upper bound of polynomial growth on $B$ nor a superpolynomial lower bound there is proved. The finite estimate (2) concerns empirical probabilities, with no assertion that a short minimizing window determines a limiting law.

## 2. Geometry of minimizing segments

We include the elementary variational details for clarity. The crossing and periodic-minimizer facts are classical (see [Golé, Chapter 2, §10](https://www.science.smith.edu/~cgole/OLD/KOBO/NEW/chapter2.pdf)).

Adding $a+bi$ to $X_i$ for integers $a,b$ changes the action by an endpoint term plus a constant, so the definitions descend to the torus. The sets are Borel by continuity, testing perturbations of the interior entries with rational increments, and $M$ is invariant. Subsegments of minimizers minimize. On a minimizing segment any two increments $v_i=X_i-X_{i-1}$ differ by at most one. Indeed shifting the intervening block $X_i,\ldots,X_{j-1}$ by $\pm1$ changes the cost by $1\pm(v_i-v_j)$ for $i<j$.

**Single crossing.** Two minimizing paths on the same interval cannot have their strict order reverse twice. To see this, take a subinterval with the same strict order at both ends and a reversed strict order inside. Replace the two paths there by their pointwise minimum and maximum. Potentials cancel from the comparison. Strict inversion across an edge saves the product of the two absolute endpoint differences in the sum of costs. Other edges cost no more. In the equality case both spliced paths would minimize, hence solve the interior equation

$$
X_{i+1}-2X_i+X_{i-1}=k\sin(2\pi X_i).
$$

A change of order through an equality at a vertex violates that equation for the splice, since the outgoing neighbor has been changed and the incoming one has not. Two consecutive equalities force coincidence by the recurrence. This proves the assertion, also against every integer vertical translate in the diagram of position versus time.

**Rational anchors.** For each reduced $p/q\in[0,1]$, minimize one period of the action subject to $U_{i+q}=U_i+p$. A minimizer exists by fixing $U_0$ modulo one and using coercivity of the sum of squared increments. The periodic variation gives the same recurrence at every site. Two such minimizers are ordered. In fact their min and max are periodic competitors of the same type, so strict inversions and changes through equalities are excluded as above. Touching without crossing forces coincidence by the recurrence.

This ordering applies also at type $(rp,rq)$, $r\ge1$. A minimizer of that type and its translate $U_{i+q}-p$ are ordered and $r$ iterations of the translation give the original path, so they agree. The minimum over the longer period is therefore $r$ times the short minimum. Every short minimizer minimizes on arbitrary finite segments, since a strict improvement would fit inside a sufficiently long multiple period.

The integer and time translates of a short minimizer give a strictly increasing array of positions $(u_j)_{j\in\mathbb Z}$ with

$$
u_{j+q}=u_j+1,\qquad u_j\longmapsto u_{j+p}
$$

in one time step. Indeed there are $q$ distinct positions modulo one, since a shorter return to the same position modulo one would imply equality of the translated paths and contradict coprimality. The time shift is an increasing bijection of the array, hence an index shift, necessarily $p$ by iteration. The corresponding law $\lambda_{p/q}$ is uniform on the $q$ states

$$
(u_j,\ u_j-u_{j-p})\pmod1 .
$$

Choose one minimizer per rational once and for all. No uniqueness is needed.

## 3. The rotation distribution from area

For $M_L$, choose the integer shear of the lift making

$$
\alpha_L=(X_L-X_0)/L\in[0,1).
$$

For $M$, first take the lift with initial momentum in $[0,1)$. Its momenta stay in $[-1,2]$ by the increment bound. On the cylinder (position modulo one, real momentum) the invariant set of points staying in this strip in both time directions has finite area. The cylinder map preserves area, being a composition of shears. Birkhoff's theorem applied there to momentum shows that the limiting mean increment exists almost everywhere on these lifts. Shear by an integer to put that limit $\alpha$ in $[0,1)$. This choice does not change the torus orbit. For either lift the increments on the relevant segment are in $[-1,2]$ after choosing the mean. All selections here are measurable.

We will use

$$
m\{z\in M_L\mid \alpha_L\in I\}\le 3(|I|+1/L),\qquad
m\{z\in M\mid \alpha\in I\}\le |I|
\tag{5}
$$

for any interval $I\subset[0,1)$. The second constant is sharp at $k=0$, when every lifted orbit has constant increments and minimizes by convexity, and $\alpha=y\bmod1$.

**A lower bound on crossings.** Take a measurable subset $A$ of mass $h$ with either choice of lift. For two independently integrated points of $A$ count, over a step, the integers crossed by the difference of their linearly interpolated positions. Endpoint coincidences modulo one occur on a null set of pairs, by absolute continuity at each integer time. At step $i$ use the coordinates

$$
(x,v)=(X_i\bmod1,\ X_{i+1}-X_i).
$$

The selected lift has ordinary cylinder area on its image. Indeed it is a section by piecewise integer translations of momentum, followed by area-preserving iterates and a kick. These maps are injective on the section. Write $A_t$ for its image after the additional shear $(x,v)\mapsto(x+tv,v)$, $0\le t\le1$. The integral of the crossing count over $A\times A$ on this step equals

$$
\int_0^1\!\int_{\mathbb T}\!\int_{\mathbb R^2}
{\bf1}_{A_t}(x,v){\bf1}_{A_t}(x,w)|v-w|\,dv\,dw\,dx\,dt .
\tag{6}
$$

For fixed $v,w$ the initial positions giving a meeting at $(t,x)$ are $x-tv,x-tw$ modulo one. The absolute Jacobian is $|v-w|$. Cutting at wraps and counting preimages counts every meeting, which proves (6).

For a velocity fiber $E$ of length $\ell$, one has $\int_{E^2}|v-w|\,dv\,dw\ge\ell^3/3$. The map $v\mapsto |E\cap(-\infty,v]|$ sends length on $E$ to length on $[0,\ell]$ and contracts distances. The integral on that interval is $\ell^3/3$. Jensen's inequality in $x$ now bounds (6) below by $h^3/3$ at each step.

**An upper bound from minimization.** Over $L$ steps the integer part of $X_i-Y_i$ is monotone for almost every pair of selected paths. Otherwise some integer level would have been crossed twice, contrary to single crossing. Thus the total count equals the absolute difference of the two endpoint floors. It is at most

$$
|(X_L-X_0)-(Y_L-Y_0)|+1.
$$

For $A=\{z\in M_L\mid \alpha_L\in I\}$, comparing with $Lh^3/3$ proves the first bound in (5). For $A=\{z\in M\mid \alpha\in I\}$ use the **fixed** infinite-orbit lifts, divide by $L$ and pass to the limit by bounded convergence. If $\sigma$ is the distribution of $\alpha$ under $m|_M$, then

$$
\frac{\sigma(I)^3}{3}\le
\int_{I^2}|a-b|\,d\sigma(a)d\sigma(b).
\tag{7}
$$

First $\sigma(I)\le 3|I|$, so $\sigma$ has a bounded density $g$. Shrink $I$ to a Lebesgue point $a$ of $g$ and divide (7) by $|I|^3$. Rescaled to the unit interval the densities tend to $g(a)$ in $L^1$, so the two sides tend to $g(a)^3/3$ and $g(a)^2/3$. Consequently $g\le1$ almost everywhere. In particular rational limiting slopes have zero area. This argument estimates the original area directly, including any contribution from minimizing sets with gaps in their position projections.

## 4. A block coupling with periodic orbits

For any chosen $p/q$, let $J(x)$ be the unique index with $u_{J(x)}\le x<u_{J(x)+1}$. For positions $X_0,\ldots,X_L$ put

$$
H_i=J(X_i)-ip,\qquad V=\sum_{i=1}^L |H_i-H_{i-1}|.
$$

For **any** path with states $(X_i,X_i-X_{i-1})$ modulo one,

$$
W_1(e_L,\lambda_{p/q})\le 3/q+6V/L+q/L.
\tag{8}
$$

In a block of $q$ steps beginning at time $t$, match position $X_{t+j}$ to $u_{J(X_t)+jp}$, $0\le j\le q$. Use successive matched positions to define the $q$ matched states for $1\le j\le q$. These exhaust the periodic law. If the variation of $H$ in the block is $R$, each position error at target index $l$ is bounded by $u_{l+R+1}-u_{l-R}$. For $j=1,\ldots,q$ the sum of these widths is $2R+1$, because the target indices traverse all residues and one period of gaps sums to one. The same holds for $j=0,\ldots,q-1$. State error is at most twice the current position error plus the previous one. Thus total block cost is at most $3(2R+1)$. Sum over disjoint blocks and charge the final remainder at most one per state (the torus diameter is less than one). This proves (8), including $q>L$.

On a minimizing segment, $H_i$ is monotone. Indeed $H_i\ge l$ means $X_i\ge u_{l+ip}$, a comparison with one globally minimizing path. Crossing the same level back is impossible. For simplicity discard all ties at integer observation times, a null set for area by invariance and countability of anchors and times. For $x'-x=n+r$ with $n\in\mathbb Z$, $0\le r<1$, the difference $J(x')-J(x)$ lies between $nq$ and $(n+1)q$. Hence

$$
V=|H_L-H_0|\le q|(X_L-X_0)-Lp/q|+q .
$$

It follows that

$$
\begin{aligned}
W_1(e_L,\lambda_{p/q}) &\le 3/q+6q|\alpha_L-p/q|+7q/L &&(M_L),\\
W_1(\mu_z,\lambda_{p/q}) &\le 3/q+6q|\alpha-p/q| &&(M).
\end{aligned}
\tag{9}
$$

For the second line use the fixed lift and take $L\to\infty$ in (8) and the endpoint estimate, using compactness of the torus to pass from weak to $W_1$ convergence. These bounds hold simultaneously for all selected rational anchors almost everywhere. The estimate uses no upper bound on the spatial gap between consecutive points of an anchor.

## 5. Choosing the list and integrating the error

Begin with the reduced fractions in $[0,1]$ of denominators at most $Q$. Adjacent fractions have cross determinant of absolute value one and denominator sum greater than $Q$. To verify this, start from $0/1,1/1$ and recursively split a determinant-one interval at its mediant if the denominator sum is at most $Q$. Both new determinants still have absolute value one. In a determinant-one interval each interior reduced numerator-denominator vector is a positive integer combination of the endpoints, so stopping omits no eligible fraction. There are at most $\sum_{j=1}^Q j\le Q^2$ initial intervals.

In each initial interval denote the smaller and larger denominators by $b,d$. If $b<Q/2$, keep the endpoint of denominator $b$ and insert

$$
T_b=\left\lceil (Q/b)^{3/2}\right\rceil
$$

successive mediants toward it. Thus the other denominators are $d+jb$ for $0\le j\le T_b$. Call the one terminal interval still incident to the $b$ endpoint a **tip**. Its other denominator $D$ satisfies

$$
Q^{3/2}/\sqrt b\le D=d+T_b b\le 3Q^{3/2}/\sqrt b .
$$

At most $2b$ initial intervals have smaller denominator $b<Q/2$ (including the two boundary ends for $b=1$). The number of added intervals is at most $4Q^{3/2}\sum_{b\le Q}b^{-1/2}\le8Q^2$. Use the periodic law at the **left** endpoint of every terminal interval, assigning shared boundaries to the interval on the right. This proves the size and period assertions.

Each terminal interval has endpoint denominators $q,r$ in left-to-right order and length $1/(qr)$. For slopes there the first two terms of (9) cost at most $3/q+6/r\le9/\min(q,r)$. Except for tips, both denominators are at least $Q/2$, so the total contribution off the tips is at most $18/Q$. For the tips the infinite-time area estimate (5) gives a total at most

$$
\sum_{b<Q/2} 2b\cdot\frac{9}{b}\cdot\frac{1}{bD_{\min}(b)}
\le \frac{18}{Q^{3/2}}\sum_{b\le Q}\frac{1}{\sqrt b}
\le 36/Q,
\qquad D_{\min}(b)=Q^{3/2}/\sqrt b .
$$

This proves (1). The extra splits matter because using the unrefined short denominators directly in this sum would give a logarithmic loss.

For $M_L$ the first estimate in (5) instead gives at most $108/Q+27Q/L$ on the tips for the first two terms of (9). Indeed the length contribution triples and the additive $3/L$ contributes at most $(54/L)\#\{b\ge1:b<Q/2\}$. For the last term integrate $q$ over the **initial** intervals. Unrefined intervals contribute at most $Q$. In a refined interval $q\le3Q^{3/2}/\sqrt b$, the original length is at most $2/(bQ)$, and therefore

$$
\int_{M_L}q(\alpha_L)\,dm
\le Q+\sum_{b<Q/2}2b\cdot\frac{3Q^{3/2}}{\sqrt b}
\cdot 3\left(\frac{2}{bQ}+\frac1L\right)
\le Q+72Q+18Q^3/L\le91Q .
$$

Combining gives $18/Q+108/Q+27Q/L+637Q/L\le790/Q$ when $L\ge Q^2$, proving (2).

## 6. Lower bound with arbitrary centers

For almost every $z\in M$, $\mu_z$ is a $W_1$ limit of the rational periodic laws. Indeed $\alpha$ is irrational by (5), so the pigeonhole principle supplies reduced approximants with $q\to\infty$ and $q|\alpha-p/q|\to0$, and (9) applies. Each periodic law is supported on a closed polygonal curve of length at most three. Join the ordered states in Section 2 in their indicated lifts, including the wrap to the state displaced by $(1,0)$. The sum of position increments is one and the sum of absolute changes of $u_j-u_{j-p}$ is at most two.

For an arbitrary list of $n$ centers, denote its cost over $M$ by $C$. On each non-null nearest-center cell, choose a typical law whose distance to that center is within $\eta>0$ of or below the cell average. Replace it in turn by a periodic law within $\eta$. The triangle inequality gives a list of at most $n$ periodic laws of cost at most $2C+2\eta s$.

Let $K$ be the union of their supporting curves. Transport to any of those laws costs at least the integral of distance to $K$. Averaged over $M$ this is $\int_M \operatorname{dist}(z,K)\,dm(z)$, by invariance of $M$ and bounded convergence of empirical averages. For $0<r\le1$ each curve is covered by at most $\lceil3/r\rceil\le4/r$ balls of radius $r$ by arclength subdivision, so the $r$-neighborhood of $K$ has area at most $16\pi nr$. If $s>0$, choose $r=s/(32\pi n)$. The integral is at least $rs/2$. Let $\eta\downarrow0$ and take the infimum over the original list. This proves (3), trivially true also for $s=0$.

## 7. How much of the original torus is covered?

Every continuous periodic invariant graph $y=h(x)$ on the cylinder belongs to $M$ upon projection. Write $G(x)=x+h(x)+k\sin(2\pi x)$. The graph dynamics is an increasing degree-one homeomorphism in the base, with inverse $G^{-1}(v)=v-h(v)$. Let $H'=h$ on the line. Then

$$
\partial_v\bigl[S(u,v)-H(v)+H(u)\bigr]=G^{-1}(v)-u,
$$

so the minimum in $v$ is at $G(u)$. Its value is independent of $u$, since the partial derivative in $u$ there is $u-G(u)+k\sin(2\pi u)+h(u)=0$. For continuous $h$ this differentiation of the minimum follows by bounding its difference between two nearby inputs using the old and new minimizers as test values, then using continuity of $G$. Summing the resulting inequality telescopes, giving minimality at fixed endpoints.

For the positive-area assertion we invoke the classical measure conclusion of [Golé, Chapter 6, Theorem 34.1](https://www.science.smith.edu/~cgole/OLD/KOBO/NEW/chapter6.pdf). Here is one way to handle boundaries when applying the compact-annulus formulation. On $\mathbb T\times[-2,2]$ use the time-one flow of the Hamiltonian $k\cos(2\pi x)\chi(y)/(2\pi)$, followed by the free shear $(x,y)\mapsto(x+y,y)$. Take a smooth cutoff equal to one on $[-1,1]$ and zero near the boundary, using $\dot y=-\partial_x H$. The composition is exact symplectic, tends smoothly to the integrable twist of frequency $y$ with derivative one, and equals the given cylinder map for initial $|y|\le1/2$ when $|k|<1/2$.

The KAM theorem gives invariant graphs filling all but vanishing area of the annulus. To ensure that the graphs used remain entirely in the unmodified region, first fix two Diophantine heights strictly inside $(-1/2,1/2)$ arbitrarily close to its ends. Their persistent graphs converge smoothly to the horizontal circles. Every KAM graph meeting the open strip between them lies wholly there, since intersecting graphs with minimal rotation dynamics coincide by density of orbits. Hence in this strip the graphs are invariant under the original map. Projection preserves their union's area because the strip lies in a unit vertical interval. Taking the two heights arbitrarily close to the ends proves $s\to1$.

**A strict complement.** For $k\ne0$ put $h=\sqrt{2\pi|k|}$ and take $c=1/2$ for $k>0$, $c=0$ for $k<0$. At the constant orbit $X_i=c$ the action Hessian in the interior variables of $[0,L]$ is the Dirichlet discrete Laplacian minus $h^2$ times the identity. Testing on $\sin(\pi i/L)$ gives Rayleigh quotient $2-2\cos(\pi/L)-h^2<0$ for $L>\pi/h$, $L\ge2$. This strict failure of minimality persists on an open set.

In fact for $0<h\le1/10$ one has

$$
1-s\ \ge\ \pi h/1024 .
\tag{10}
$$

In lifted coordinates $u=x-c$, $w=y/h$, one step is $w'=w-h\sin(2\pi u)/(2\pi)$, $u'=u+hw'$. While $\|(u,w)\|_2\le1/10$, the difference from $(u+hw,w-hu)$ has norm at most $(h^2+h/15)\|(u,w)\|_2$, by $|\sin t-t|\le |t|^3/6$. The comparison map has norm $\sqrt{1+h^2}$. Thus a step increases the norm by a factor at most $1+h/4$. For $L=\lceil4/h\rceil$, this factor to the power $L$ is at most $\exp(4.1/4)<3$. By induction the disk of radius $1/32$ stays within radius $1/10$ up to time $L$. On these segments the diagonal potential term is $-h^2\cos(2\pi u)\le-4h^2/5$. The same sine test gives a quotient at most $(\pi^2/16-4/5)h^2<0$. The disk projects injectively with original area $\pi h/1024$, proving (10). This area estimate alone says nothing about the complexity inside the complement.

The cutoff is solely a device for invoking the stated KAM theorem. All centers and all estimates (1)–(4) use the unmodified standard map. Smooth KAM regions alone already have simple parametrizations, as discussed by [Berger and Turaev](https://arxiv.org/html/2507.11375v1). The estimates here cover the entire variationally defined set without such a parametrization. The existence question in [Berger, Problem 3.5](https://arxiv.org/html/2609.28264v1) remains open on the complementary part.
