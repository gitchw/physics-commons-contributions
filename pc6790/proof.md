# Boundary contacts and interior nodal area on differences of convex graphs

## 1. Result

Use the assumptions of [PC-6790](https://openrsi.foundation/openrsi-physics/commons/p/PC-006790/). Write $n=d-1$, $\Lambda^{-1}I\le A\le\Lambda I$ and $\operatorname{Lip} A\le\Gamma$. Work locally on a Dirichlet patch of a connected domain. In rigid coordinates it lies above the graph of $f$,

$$
\Omega=\{(a,t):t>f(a)\},\qquad p_a=(a,f(a)),\qquad \operatorname{Lip} f\le L.
$$

All chart identities are local. The real solution $u$ is nontrivial, continuous up to this patch and vanishes on it. Let $Z=\{u=0\}\cap\Omega$ and $S=\overline Z\cap\Sigma$.

**Theorem.** Suppose locally

$$
 f=g-h+b,\qquad g,h\ \text{convex},\quad
 \operatorname{Lip}g,\operatorname{Lip}h\le M,\quad
 \operatorname{Lip}b\le b_*(d,\Lambda,M)
 \tag{1}
$$

with $b_*>0$. There is no smallness restriction on $M$. A locally difference-of-convex (DC) graph has this form with $b=0$ on smaller charts.

1. On every compact subpatch $K$, $\overline{\dim}_{\rm M}(S\cap K)\le n-\epsilon$ with a uniform $\epsilon>0$. For $b=0$ the bound improves to **$n-1=d-2$**.
2. For each $x\in\Sigma$ and $0<r<r_x$, with $R=S_0r$ and $y=x+R e_d/(2\sqrt\Lambda)$ in its chart,

$$
 \mathcal H^n(Z\cap B(x,r))\le C r^n[1+N(y,R)]^\beta . \tag{2}
$$

Here $N$ is exactly the normalized surface frequency defined below. Both $|y-x|$ and $\operatorname{dist}(y,\partial\Omega)$ are comparable to $r$. The exponent can be taken to be the interior polynomial exponent for Lipschitz coefficients, and **$\beta=1$ for the Laplacian**. The constants and the cutoff are independent of $u$. The constants depend only on dimension, ellipticity, coefficient bounds and chart data (including $M$).

The proof gives a uniform chart-scale alternative. With fixed $D,\lambda$ specified below, set $\ell_0=4(1+L)r$, $s_0=D\ell_0$ and

$$
 G(x,r)=1+\log\frac{\int_{B(x,2\sqrt\Lambda\,\lambda s_0)}u^2}
                         {\int_{B(x,s_0/(2\sqrt\Lambda))}u^2}. \tag{3}
$$

Use zero extension in these integrals. At **all** sufficiently small chart scales, uniformly on smaller charts,

$$
 \mathcal H^n(Z\cap B(x,r))\le C r^n G(x,r)^\beta . \tag{4}
$$

At each center, only a bounded number of dyadic scale intervals can require the use of (4) in place of (2). In particular $r_x$ in (2) may depend on $x$ and the graph. We also give a sufficient condition for a uniform cutoff. We do not claim the two conclusions on every Lipschitz graph.

The proof of the dimension gap and area estimate uses a pointwise count of exceptional scales. The sharp assertion for DC graphs additionally uses a curvature estimate and Qingyun Qian's finite-scale argument for [PC-6788, #13447](https://github.com/OpenRSI-Foundation/physics-commons/issues/13447). Section 8 specifies the input and the localization needed here.

## 2. A one-sided geometric estimate

Define

$$
 \Delta(a,t)=\frac1t\operatorname*{ess\,sup}_{|z-a|<t}
 [f(z)-f(a)-\nabla f(z)\cdot(z-a)]_+ . \tag{5}
$$

Use a smaller chart and radii with the requisite larger disks inside the original chart. The numerator $t\Delta(a,t)$ is nondecreasing. At a differentiability point of the graph the unnormalized outward normal is $(\nabla f(z),-1)$. Its scalar product with $p_z-p_a$ is bounded below by $-t\Delta(a,t)$. Moving the center vertically up by $v$ adds $v$ to this product.

**Scale count.** For any $\eta>0$, if $\operatorname{Lip}b\le\eta/4$, on every sequence $t_j=2^{-j}t_0$, starting sufficiently far inside the chart, the number of $j\ge0$ with $\Delta(a,t_j)>\eta$ is at most $B(\eta,M,n)$, uniformly in $a,t_0$.

Indeed the $g$ term in (5) is nonpositive and the $b$ term is at most $2\operatorname{Lip}(b)t$. A bad scale therefore supplies a differentiability point $z$ of $h$ with

$$
 h(a)-h(z)+\nabla h(z)\cdot(z-a)>\eta t/2 .
$$

Put $v=(z-a)/t$ and $q_t(v)=(h(a+tv)-h(a))/t$. The tangent inequality at $z$ applied to $a+2tv$ gives $q_{2t}(v)-q_t(v)>\eta/4$. Each $q_t$ is $M$-Lipschitz in the unit ball. On a fixed $\eta/(32(1+M))$-net some net point therefore has increment at least $\eta/8$. For each net point $q_t$ is nondecreasing in $t$ and lies in $[-M,M]$. Summing the increments gives the count, for example $16M/\eta$ times the size of the net, rounded up. This uses no uniform modulus of a derivative. Also, if any $t\in[t_j/2,t_j]$ has defect greater than $2\eta$, then $t_j$ has defect greater than $\eta$.

## 3. Frequency and a fixed-center growth index

Write $T_p=A(p)^{1/2}$, $E_p(t)=p+T_p B(0,t)$, $U_p(z)=u(p+T_pz)$ and $A_p(z)=T_p^{-1}A(p+T_pz)T_p^{-1}$. Set

$$
 \mu_p(z)=\frac{z\cdot A_p(z)z}{|z|^2},\quad
 J_p(t)=\int_{B_t}\mu_p U_p^2,\qquad
 N(p,t)=\frac{t\int_{B_t\cap T_p^{-1}(\Omega-p)}
        A_p\nabla U_p\cdot\nabla U_p}{\int_{\partial B_t}\mu_p U_p^2}.
$$

The balls in normalized variables are centered at zero. The weight is needed only inside the domain. The unscaled masses $J_p(t)$ are comparable to the physical squared mass on $E_p(t)$ by ellipticity. Locally $u$ extended by zero belongs to $H^1$ across the patch by Caccioppoli applied to $(\pm u-\delta)_+$ and passage to the limit. The same truncations show the extended $u^\pm$ are subsolutions for an elliptic extension of $A$ (extend entries and project onto the closed convex ellipticity interval of symmetric matrices). This also applies to nonnegative solutions continuous and zero on the patch. Interior unique continuation gives $J_p(t)>0$ for the centers used. Zero surface norm would force zero energy inside by testing the homogeneous equation with the zero-trace solution, and is excluded.

We use [Zhu–Zhuge](https://arxiv.org/pdf/2303.02046), Proposition 3.1, (3.3)–(3.9) and Appendix A.2. For an interior center $w$ their sufficient condition through radius $T$ is

$$
 \nu(P)\cdot A(P)A(w)^{-1}(P-w)\ge0
 \quad\text{a.e. on }\partial\Omega\cap E_w(T). \tag{6}
$$

Under (6), $e^{C\Gamma t}N(w,t)$ is nondecreasing and the derivative of $\log(t^{1-d}J_w'(t))$ is $2N(w,t)/t+O(\Gamma)$, with constants allowing for ellipticity. In particular for $0<a<b<c\le T$,

$$
 \log\frac{J_w(b)}{J_w(a)}
 \le \kappa\log\frac{J_w(c)}{J_w(b)}
       +d\left(\log(b/a)-\kappa\log(c/b)\right)+C'\Gamma T,
 \qquad \kappa=e^{C\Gamma T}\frac{\log(b/a)}{\log(c/b)}. \tag{7}
$$

Here and below we use fixed ratios in compact ranges separated from one. This follows by comparing the two average frequencies, integrating the surface inequality at radii multiplied by a common factor in $(0,1)$ and applying Hölder with weight $t^{d-1}dt$. In particular the same $\kappa$ works for the integration. It also gives interior three-ball interpolation. All radii are restricted to the zero patch and $\Gamma T$ will be small.

Take $L=2M+1$ as an allowed bound, $D=100(1+L)\sqrt{d\Lambda}$ and $\lambda=2^m\ge 10^4\Lambda(1+L)^2$ the first such dyadic power. Write $H=4\sqrt\Lambda\,\lambda$. At the graph point $p=p_a$ define

$$
 F(p,s)=1+\log\frac{J_p(\lambda s)}{J_p(s)}\ge1.
$$

**Accurate step.** For any $\delta>0$ there is $\eta>0$, depending only on $\delta,d,L,\Lambda$, such that

$$
 \Delta(a,Hs)\le\eta\quad\Longrightarrow\quad
 F(p,s/2)\le(1+\delta)F(p,s) . \tag{8}
$$

We take $\Gamma Hs$ sufficiently small depending on these parameters. Indeed move to $w=p+v e_d$ with $v=Hs(\eta+C_{L,\Lambda}\Gamma Hs)$. The error replacing $A(P)A(w)^{-1}$ by $I$ in the unnormalized scalar product is at most $C_{L,\Lambda}\Gamma(Hs)^2$ for $P\in E_w(2\lambda s)$. Thus (6) holds there and $v/s$ can be arbitrarily small. For $s/2\le t\le\lambda s$, we have

$$
 e^{-\xi}J_w(t-\xi s)\le J_p(t)\le e^\xi J_w(t+\xi s)
$$

where $\xi\to0$ with $\eta+\Gamma Hs$. This follows from ellipsoid inclusion using Lipschitz continuity of the matrix square root on this ellipticity range, the Jacobian factors and $\mu=1+O(\Gamma Hs)$ in both coordinate systems. To bound $F(p,s/2)-F(p,s)$ compare $\log[J_p(s)/J_p(s/2)]$ with $\log[J_p(\lambda s)/J_p(\lambda s/2)]$. At $w$ enlarge the first interval and shrink the second by $\xi s$ at each end. Apply (7) twice across the gap between these intervals. The intermediate log-length cancels, the product of factors tends to one and the additive error tends to zero. Returning to $p$ proves (8) since the later increment is bounded by $F(p,s)$, uniformly even for unbounded growth.

## 4. Crossing an exceptional scale

A coarse bound independent of the tolerance in (8) is essential. We prove

$$
 F(p,s/2)\le C_0 F(p,s) . \tag{9}
$$

Fix the *coarse* tolerance $\eta_c=1/(256\Lambda)$ and suppose $\operatorname{Lip}b\le\eta_c/4$, with $b$ as in (1). Only the count for $\eta_c$ enters the constants in this section.

Translate $p$ to zero, divide lengths by $s$, and multiply the solution by a constant so that $J_p(\lambda)=1$ in rescaled variables. Thus $J_p(1)=\exp(1-F(p,s))$ with $F$ on the original scale. We will use the stronger consequence

$$
 \int_V u^2\ \ge\ \exp(-C_\rho F(p,s)) \tag{10}
$$

for every interior ball $V$ of radius $\rho$ in $B(0,2\sqrt\Lambda)$ with distance at least $\rho$ from the boundary. Here $\rho$ is fixed and sufficiently small. We keep the entire larger chart needed below. In rescaled coordinates the coefficient Lipschitz bound is $\Gamma s$.

Here are details of the propagation up to the graph. For every graph point $q$ in $B(0,3\sqrt\Lambda)$ take a radius $t$ among $2^{-3-j}$, $0\le j\le B(\eta_c,M,n)$, having defect at most $\eta_c$ there. Such a radius is bounded below by a fixed positive number. Move from $q$ to $w=q+t e_d/(64\Lambda)$. Condition (6) holds for $T=t/(2\sqrt\Lambda)$ since the shift dominates $t\eta_c+C_{L,\Lambda}\Gamma s t^2$. The middle ellipsoid $E_w(t/(8\sqrt\Lambda))$ contains $B(q,t/(32\Lambda))$. An inner ellipsoid of radius $t/(256\Lambda^{3/2}(1+L))$ has clearance comparable to $t$ with constants depending on $L,\Lambda$. By (7) the mass in the middle ellipsoid is at most $C$ times the mass in the inner one to a fixed positive power, since the outer mass is bounded.

For clarity, propagation between interior balls of fixed positive clearance in this construction takes a bounded number of steps. From each center rise vertically to height $10(1+L)\sqrt\Lambda$ above the origin and join horizontally. The vertical graph gaps along the paths have a positive lower bound, hence Euclidean clearance is at least that bound divided by $\sqrt{1+L^2}$. The paths and small surrounding balls are in $E_p(\lambda)$ by the choice of $\lambda$. Cover the inner ellipsoids by finitely many balls of uniform small radius. Use the same procedure on the part of $E_p(1)$ outside the boundary balls, which has uniform clearance when these balls cover a fixed-width strip. Such a finite cover of the strip follows by taking a net on the graph with mesh one quarter of the minimum boundary-ball radius. For each path use balls of radius $a_0$ smaller than $\rho$ and a sufficiently small fraction of the minimum clearance. With centers spaced by at most $a_0/2$, interpolate at the preceding center between ellipsoid radii $a_0/(2\sqrt\Lambda),\,2\sqrt\Lambda a_0,\,4\sqrt\Lambda a_0$. The first ellipsoid fits in the preceding ball and the middle contains the next ball. All outer masses are bounded. Starting in $V$ and iterating (7) gives

$$
 J_p(1)\le C_\rho\left(\int_V u^2\right)^{\theta_\rho},\qquad \theta_\rho>0.
$$

This proves (10). Taking $V$ inside $E_p(1/2)$ proves (9) by inclusion of the outer ellipsoids for the same center. This argument avoids a three-ball assertion at a center where (6) fails.

## 5. Subdivision above a boundary cube

Use closed horizontal cubes $Q$ of side $\ell$ and graph prisms

$$
 P(Q)=\{(a,t):a\in Q,\ 0<t-f(a)\le\ell\}.
$$

A cube is active if $P(Q)$ meets $Z$ or if its graph meets $S$. Activity passes to ancestors. The second test takes care of contacts approached from outside a face. Put $s=D\ell$ and $m_Q=\inf_{a\in Q} F(p_a,s)$. In this section we work at $\ell=1$ after rescaling, retaining the notation $s=D$. Take an anchor $p$ over $Q$ with $F(p,s)\le 2m_Q$ and normalize $J_p(\lambda s)=1$. The solution has uniformly bounded mass in each $E_q(s)$ for $q$ over $Q$, by inclusion in $E_p(\lambda s)$ and bounded weights. It is uniformly bounded in a fixed neighborhood of the unit prism by local boundedness of its extended positive and negative parts. By (10), any fixed interior ball there with a fixed clearance has squared mass at least $\exp(-C m_Q)$, allowing for the fixed rescaling by $D$.

We give two tests, inspired by the boundary-layer argument of [Zhu–Zhuge, Sections 4–5](https://arxiv.org/pdf/2303.02046). They require only the coarse hypothesis from Section 4.

**Large growth.** There are $m_0\ge 4$ and $k_0$ so that for $m_Q>m_0$, $k\ge k_0$, it is impossible to have in *every* generation-$k$ subcube a graph point $q$ satisfying

$$
 F(q,s2^{-i})\ge m_Q/4\qquad (0\le i\le k). \tag{11}
$$

Indeed, take $m_0\ge8$. Sum the logarithmic increments in (11) at $i=m,2m,\ldots,\lfloor k/m\rfloor m$ with $\lambda=2^m$. They telescope. Since $J_q(s)$ is bounded and $J_q$ is nondecreasing,

$$
 J_q(s2^{-k})\le C\exp(-c k m_Q)
$$

for $k\ge2m$. For $a_*=2^{-k}$ these ellipsoids cover the strip over $Q$ of vertical gap between 0 and $4a_*$. Indeed each covers its own subcube's strip by the choice of $D$. Summation costs at most $2^{nk}$, absorbed by increasing $m_0$. Caccioppoli with cutoffs on balls of radius comparable to $a_* /(1+L)$ bounds the $L^2$ norm of the gradient in the strip of gaps $[a_*,2a_*]$ over the middle half of $Q$ by $Ca_*^{-1}\exp(-c'k m_Q)$.

Here is the quantitative continuation step to make explicit what is needed of the boundary. Take a fixed small ball $B$ about the graph point over the center of $Q$, projecting inside its middle half. In $B$ multiply $u$ by a Lipschitz cutoff in the vertical gap, zero below $a_*$ and one above $2a_*$, of gradient at most $C_L/a_*$. Write the product as $v$, extended by zero. In $B$,

$$
 \|\operatorname{div}(A\nabla v)\|_{H^{-1}(B)}
       \le C a_*^{-2}\exp(-c' k m_Q).
$$

In fact testing the equation with the cutoff times the test function leaves the terms involving $u\nabla\text{cutoff}$ and $\nabla u\cdot A\nabla\text{cutoff}$. Solve for this residual with zero data on $\partial B$ by coercivity. Subtracting the correction gives a solution in the full ball with bounded mass and exponentially small $L^2$ norm in a fixed ball below the graph. Interior interpolation along a fixed chain in $B$ gives the same type of bound, with a smaller positive exponent, in a fixed ball above the graph where $v=u$. Both balls exist by the Lipschitz bound. Restoring the correction gives squared mass at most $C\exp(-c''k m_Q)$ there, after increasing $m_0$ to absorb powers of $2^k$. This contradicts (10) for sufficiently large $k$. All constants here precede the choice of the accuracy in (8).

**Bounded growth.** If $m_Q\le m_0$, for some fixed $k_1$ there is an inactive generation-$k_1$ subcube. We include the argument because compactness of zero extensions alone would not exclude zeros arbitrarily close to the graph.

Otherwise take a sequence with every child active at depths tending to infinity. Center the unit cubes horizontally and center the graph height there at zero. The graphs and elliptic extensions of the scaled coefficients subconverge locally uniformly by their Lipschitz bounds. The extended solutions converge along a subsequence locally uniformly and weakly in $H^1$ inside a fixed smaller neighborhood of the central graph point. These statements follow from Caccioppoli, interior Hölder estimates and the uniform exterior cone condition (the boundary oscillation decay also follows by applying [De Silva–Savin, Theorem 1.2](https://arxiv.org/pdf/1909.00062) to each extended sign part). The limit $u_\infty$ solves the limiting equation above the graph and is nonzero on any fixed interior ball there by (10).

In a small fixed graph cylinder about the center, with horizontal radius and vertical gap both bounded by the same fixed number, let $w$ solve the same equation with boundary values $|u|$, separately in each domain of the sequence. This variational Dirichlet solution is bounded, vanishes continuously on the bottom locally and dominates $|u|$ by comparison. It is positive inside by (10). It too has a local subsequential limit $w_\infty$. The quotients $u/w$ have a uniform oscillation bound $C t^\sigma$ on cylinders of size $t$ based in a smaller central patch. Indeed if $l,h$ are the infimum and supremum on one cylinder, apply [De Silva–Savin, Theorem 1.1](https://arxiv.org/pdf/1909.00062) to $u-lw$ and $hw-u$ relative to $w$. On the half-cylinder the two lower bounds sum to at least $c(h-l)$ after division by $w$, by evaluation at the common reference point. Constant quotients need no argument. Iterate starting with $[-1,1]$.

Every fixed small such cylinder contains an interior zero for large indices, by activity, the vanishing mesh and the definition of $S$. Passing to the limit gives $|u_\infty|\le C t^\sigma w_\infty$ at vertical gap $t$ on a smaller patch (use a cylinder of size $2t$). For every $e>0$ the functions $e w_\infty\pm u_\infty$ are therefore nonnegative in a sufficiently thin neighborhood of the patch inside the domain. Their zero extensions are subsolutions there. Writing $\mathcal L=\operatorname{div}(A_\infty\nabla)$, the distributions $\mathcal Lw_\infty,\mathcal Lu_\infty$ of the extensions are supported on the graph locally, so

$$
 -e\mathcal Lw_\infty\le\mathcal Lu_\infty\le e\mathcal Lw_\infty
$$

on a fixed smaller neighborhood. Indeed one can cut off any nonnegative test function to the thin neighborhood while preserving it near its intersection with the graph. Letting $e\downarrow0$ gives $\mathcal Lu_\infty=0$ across the patch. Interior unique continuation from below contradicts (10). This proves the test, including for arbitrary finite slope under the coarse growth bound.

## 6. Summation with pointwise scale counts

Choose $\beta\ge1$ as in the interior nodal bound [Zhu–Zhuge, Lemma 6.1 and Remark 6.2](https://arxiv.org/pdf/2303.02046), with $\beta=1$ for $A=I$. For the Lipschitz case see also [Georgiev–Roy-Fortin, Theorem 4.2](https://arxiv.org/pdf/1704.04484). In our setting this gives

$$
 \mathcal H^n\big(Z\cap P(Q)\cap\{t-f(a)\ge 2^{-k}\ell\}\big)
      \le C_k \ell^n m_Q^\beta . \tag{12}
$$

To check the inputs, return to the normalization of Section 5. The indicated layer has clearance at least $2^{-k}/\sqrt{1+L^2}$ at unit scale and is covered by a bounded number (depending on $k$) of small interior cubes with the required dilates inside. The outer masses used in the interior doubling indices are bounded by normalization. At radii comparable to the cube side the inner masses are at least $\exp(-C_k m_Q)$ by (10), using contained balls. The cubes can be made small enough for the interior theorem. Scaling gives (12).

If the interior index takes a supremum over smaller radii, here is also a direct comparison. For $a<b<c<e$ on concentric interior ellipsoids take $b/a$ and $e/c$ fixed, $c/b\ge2$, and the last two radii comparable to the cube size up to fixed factors. Apply (7) to $a,b,c$ and then to $b,c,e$. In this application the error in (7) is at most $C\Gamma e(1+\kappa)$ by integrating the two derivative errors, and the displayed dimensional correction is nonpositive. The first factor $\kappa$ is bounded and the product of the factors is bounded since the intermediate log-length cancels. This controls the first log ratio by $C_k m_Q$. The other radii are comparable to the cube size and covered by (10). Fixed enlargements and ellipsoid inclusions give the corresponding ordinary ball comparisons.

Fix $k\ge\max(k_0,k_1,2m)$ large enough for Section 5, and $J=2^{kn}$. Choose $\delta$ so small that

$$
 (1+\delta)^k\le2,\qquad
 \theta_*=\frac{(J-1)(1+\delta)^{k\beta}+2^{-\beta}}{J}<1 . \tag{13}
$$

Choose $\eta$ from (8) for this $\delta$ and take $b_*$ at most $\min(1,\eta_c/4,\eta/4,1/(128\Lambda))$. Restrict chart radii as in (8). This order of choices avoids dependence of $k$ on the fine scale count.

From a fixed root use dyadic scales $s_j=s_0 2^{-j}$. For **each point** $p=p_a$ over the root let $b_j(p)$ count indices $0\le i<j$ with $\Delta(a,Hs_i)>\eta$. Section 2 gives $b_j(p)\le B_*=B(\eta,M,n)$. For a cube at generation $j$ put

$$
 W_j(p)=P^{-b_j(p)}F(p,s_j),\qquad
 W(Q)=\sup_{a\in Q} W_j(p_a),\qquad P=4\max(1,C_0).
$$

At each good step the pointwise factor is at most $1+\delta$ by (8), and at each bad step at most $1/4$ by (9). Thus $W(Q')\le(1+\delta)^k W(Q)$ for every generation-$k$ descendant. There is at least one such descendant which is inactive or has $W(Q')\le W(Q)/2$. Otherwise the bounded-growth test excludes $m_Q\le m_0$. In each descendant select a point with $W_{j+k}(q)>W(Q)/2$. No step of that point in the block could be bad, since a bad step would give a factor at most $(1+\delta)^k/4\le 1/2$. Hence for every $i=0,\ldots,k$,

$$
 F(q,s_{j+i})\ge (1+\delta)^{-k}F(q,s_{j+k})
       > F(q,s_j)/4\ \ge m_Q/4 .
$$

This contradicts (11). In particular no count of the scales bad *somewhere* in a moving cube was needed. Such a count could fail at an edge.

At block generation $l$, sum over active cubes. By (13) and induction,

$$
 \sum_Q \ell(Q)^n W(Q)^\beta
 \le \theta_*^l\,\ell_0^n W(Q_0)^\beta . \tag{14}
$$

Since $P^{-B_*}\le W(Q)$ and $m_Q\le P^{B_*}W(Q)$, (14) bounds the number of active cubes by $C W(Q_0)^\beta 2^{kln}\theta_*^l$, giving the gap $\epsilon=-\log_2\theta_*/k$ by Lipschitz projection and interpolation between consecutive grid scales. The initial index is finite by compactness, continuity of the masses and interior unique continuation. Finitely many roots cover $K$.

Summing (12) using (14) covers all interior zeros of the root prism, since every positive gap belongs to some block layer. Closed faces cause only overcounting. For the root centered horizontally at $x$ of side $4(1+L)r$, this includes $Z\cap B(x,r)$. The inclusions

$$
 B(x,s_0/(2\sqrt\Lambda))\subset E_p(s_0),\qquad
 E_p(\lambda s_0)\subset B(x,2\sqrt\Lambda\,\lambda s_0)
$$

hold for every graph point over the root by the choice of $D$. We obtain $W(Q_0)\le C G(x,r)$, proving (4). The constants from the finite bad counts enter prefactors, independently of $u$.

## 7. Converting the root estimate to one frequency

Choose $R=8\Lambda\lambda s_0=S_0r$ and $y=x+R e_d/(2\sqrt\Lambda)$. The outer ball in (3) has radius $R/(4\sqrt\Lambda)$ and fits in $E_y(3R/4)$. Write $x=p_a$. A sufficient condition at this scale is

$$
 \Delta(a,2\sqrt\Lambda R)\le 1/(8\Lambda). \tag{15}
$$

The downward error in the unnormalized product is then at most $R/(4\sqrt\Lambda)$, half the vertical shift. For $\Gamma R$ sufficiently small this leaves the margin required by (6) at $y$ to radius $R$. The distance from $y$ to the boundary is at least $R/(2\sqrt{\Lambda(1+L^2)})$ within the chart. Integrating the normalized surface identity of Section 3 down from $R$, or comparing surface masses at $t$ and $ct$ and integrating in $t$, gives for any fixed $0<c<1$

$$
 J_y(cR)\ge e^{-C_c(1+N(y,R))}J_y(R).
$$

After normalizing $J_y(R)=1$, choose $c$ small enough to have $E_y(cR)$ well inside the domain. To bound the denominator of (3) below, take a small ball inside that denominator ball on the vertical through $x$, with height $s_0/(4\sqrt\Lambda)$ and radius a small fixed fraction of this height. Its mass controls that in $E_y(cR)$ from above by a constant times a positive power, by the interior chains of Section 4. Indeed the vertical segment to $y$ lies in $E_y(R/2)$ and has clearance at least the smaller height divided by $\sqrt{1+L^2}$. Reduce $c$ if necessary. All ratios to $R$ are fixed. It follows that $G(x,r)\le C(1+N(y,R))$, as required.

Apply Section 2 at tolerance $1/(16\Lambda)$ to the dyadic upper endpoints of the radii in (15). Only a bounded number of intervals can contain an exception to (15), proving the pointwise cutoff and (2). A uniform version holds whenever (15) holds uniformly. For example, directly in (6) the horizontal displacements are at most $\sqrt\Lambda R$, so the negative term is at most $2L\sqrt\Lambda R$ if the actual graph slope is $L$. This gives a uniform cutoff for slopes strictly below $1/(4\Lambda)$, allowing the cutoff to depend on the margin, under (1). This last observation uses the actual slope in place of the larger permitted bound in the construction.

For $f(a)=-L|a_1|$ and $a_1>0$, the defect at a scale $t>a_1$ is $2La_1/t$. Thus (15) need not hold uniformly as the center approaches an edge, even though at the edge itself the defect is zero. This calculation concerns a sufficient condition and does not disprove the estimate with a uniform cutoff.

## 8. Sharp dimension on DC graphs

Here $b=0$. We use the finite-scale part of Qingyun Qian's [pinned proof for PC-6788](https://github.com/QingyunQian/OpenProblemHunter/blob/3e1728d07ad49a3d3893c9c7da8fa3f5227407a1/problems/mathematical-physics/PC-006788-boundary-contacts/proof.md), Sections 1–6. We state the input with its dependence on initial growth, since a qualitative dimension bound on countably many pieces would be insufficient.

**Local input from #13447.** Fix $0<\zeta<1$. In coordinates with a graph of sufficiently small Lipschitz constant and $\|A-I\|_{W^{1,\infty}}$ sufficiently small at unit scale, on a sufficiently large fixed neighborhood of a unit base cube, the part of $S$ over it has covering number at radius $\rho\le1$ at most

$$
 C_\zeta M_0^{p_\zeta}\rho^{-(n-1+\zeta)},\qquad
 M_0=d+1+\sup_q\log_2\frac{H_q(2R_*)}{H_q(R_*)},\quad
 H_q(t)=\left(t^{-d}\int_{B(q,t)}u^2\right)^{1/2}. \tag{16}
$$

Here $q$ runs over the graph of the cube, and $R_*,p_\zeta$ and the tolerances depend on $\zeta,d$. This use of the cited result is local. The statement of PC-6788 assumes $C^1$ and is not itself a theorem on arbitrary small-slope graphs with the sharp exponent.

For precision, the following gives the deduction of (16) from the cited subdivision claim. In Sections 3–5, (3)–(4) of that proof, choose $0<\gamma<\zeta/2$ and a large subdivision factor $B$, with $R_*=B^4$. In its notation $M$ is $M_0$ with the measuring radius multiplied by the side of the cube. At most $B^{n-1+\gamma}$ contact children have $M'\ge(1-\delta_0)M$ for a fixed $\delta_0>0$. All children have $M'\le(1+\eta')M$ for arbitrarily small prescribed $\eta'$ after reducing chart tolerances. These finite assertions use just small slope and small scaled coefficient error. Specifically, the contradiction sequences in the cited proof have these two errors tending to zero on fixed enlarged charts. The log-slope comparisons of its Section 1 follow by the shift and (7) above on any fixed finite range, using $\Delta\le2\operatorname{Lip}f$. The bounded-growth limit uses zero-boundary compactness and exclusion of contacts for a linear limit. The latter also follows from the uniform quotient oscillation estimate in Section 5 here, comparing with a positive solution having fixed nonzero outer data, or from the cited sign argument. In the unbounded-growth case the cap estimate of its Section 2 is entirely interior. The domain convergence used in Section 5 there is to a half-space on a fixed annulus, which follows from vanishing slopes. Thus the only role of continuity of the normal in passing to a $C^1$ result there is to obtain arbitrarily small chart tolerances. For (16) one fixed tolerance suffices on the enlarged chart and is inherited by every descendant. In particular (16) uses the **subdivision claim** in the linked proof as a lemma, including its interior Carleman argument.

Take $p_\zeta$ so large that $B^n(1-\delta_0)^{p_\zeta}\le B^{n-1+\gamma}$, then take $(1+\eta')^{p_\zeta}\le 2$ and $3B^\gamma\le B^\zeta$, choosing $B$ large before fixing $\delta_0$. The sum of $(M')^{p_\zeta}$ over contact children is at most $B^{n-1+\zeta}M^{p_\zeta}$. Since $M\ge1$, iteration and interpolation give (16). No bound uniform as $\zeta\downarrow0$ is needed.

### Verification of the finite subdivision input

We record the key estimates of the cited proof to clarify the dependence on slope and to make this application checkable without a global $C^1$ hypothesis. Fix $B$ first. If the assertion on the number of children fails for every tolerance and every loss, take a sequence with slopes, coefficient errors and losses tending to zero. Scale the parent to side one, put $R_*=B^4$, $R_1=R_*/B$, and write $N_*=M-d-1$. For each of the more than $B^{n-1+\gamma}$ children in question choose a maximizing graph point. By (7) and the vanishing shift, earlier secant slopes of $\log H$ as a function of log radius are at most $(1+o(1))$ times later ones plus $o(1)$ at fixed separated radii. This also gives the all-child assertion. At each selected point the slopes on $[R_1,2R_1]$ and $[R_*,2R_*]$ thus differ from $N_*$ by $o(1+|N_*|)$.

The projections contain the vertices of an $n$-simplex with inradius at least $h=c_d B^{-1+\gamma}$. Indeed a slab of width $w$ meets at most $C_d B^n(w+B^{-1})$ children. For a maximum-volume simplex each altitude must be at least a constant times $B^{-1+\gamma}$, since replacing its vertex by any selected point cannot increase that altitude. Use the reciprocal sum of inverse altitudes for the inradius. Translate the graph point over the incenter to zero and pass to a subsequence of vertices with limiting positions $y_i$ in the horizontal plane. All positions have norm at most a fixed $D_1$.

If $N_*$ stays bounded, normalize $H_0(R_*)=1$. The bound at the parent gives compactness locally inside radius $2R_*$ as in Section 5. The limit is nonzero and harmonic in the upper half-ball, and zero on the plane. At each limiting vertex the inner secant slope equals the one on $[R_*/2,R_*]$ by squeezing. Odd reflection about the plane gives a harmonic function whose squared ball mean at the vertex is a sum of nonnegative multiples of even powers of the radius, by homogeneous expansion and orthogonality. Equality forces homogeneity at every vertex with the same degree. Subtracting the Euler identities gives all horizontal derivatives zero. Thus the limit is a nonzero multiple of the vertical coordinate. But contacts in the parent are impossible along this sequence. On a cylinder around a limiting contact, use the functions $w$ and the quotient oscillation estimate of Section 5. The limiting bounded positive majorant vanishes on the plane and is at most a constant times the height on a smaller cylinder by odd reflection. Approaching the limiting contact vertically would make the limiting ratio tend to zero by uniform oscillation and interior zeros approaching that contact, contradicting the linear limit.

Otherwise pass to $N_*\to\infty$. Put $t=R_* B^{-1+\gamma/2}$ and normalize $H_0(t)=1$. At each selected vertex $y_{i,j}$ in the sequence and each fixed $2R_1<s<R_*$,

$$
 \limsup_j N_*^{-1}\log H_{y_{i,j}}(s)
       \le \log(s/t)+C_d/R_* .
$$

Indeed the slope bound at zero on $[R_*,2R_*]$ controls growth from $t$ to $R_*+D_1$ by secant comparison and interpolation. Inclusion controls the vertex mass at $R_*$, and the inner slope at the vertex gives the lower bound on growth from $s$ to $R_*$. In coordinates $z$ scaled by $t$, write $r=|z|$ and $\theta=\angle(z,e_d)$, $v_j(z)=u_j(tz)$ in the translated coordinates. On compact sets $K'$ in a fixed narrow annulus about $r=1$, for any continuous weight $\psi$,

$$
 \limsup_j N_*^{-1}\log\|e^{N_*\psi}v_j\|_{L^2(K')}
 \le\sup_{K'}\left(\psi+\log r-\frac{h\sin\theta}{rt}\right)
                         +C_d(R_*^{-1}+t^{-2}). \tag{19}
$$

To see this cover by small balls using radii $s$ just larger than $\min_i|tz-y_i|$ in the preceding estimate. Use a finite subcover and let its tolerances tend to zero. In expanding the squared distances, $\max_i z\cdot y_i\ge rh\sin\theta$ gives (19). Interior gradient norms obey the same bound by Caccioppoli and shrinking the auxiliary neighborhoods. Write $\lambda_*=h/t$. The error in (19) is $o_B(\lambda_*)$.

For completeness the interior cap estimate of #13447 uses, for small fixed $s_*,\vartheta$, $|\log r|<s_*$, $\theta<\vartheta$,

$$
 \Phi=-\log r+c(1-\cos\theta)-c(\log r)^2/4,\qquad
 \tau^{3/2}\|e^{\tau\Phi}v\|_2
 \le C_c\|e^{\tau\Phi}\operatorname{div}(A\nabla v)\|_2 .
$$

It applies to compactly supported $H^2$ functions for $c>0$ small and fixed, $\tau$ sufficiently large and $A$ sufficiently close to identity in $W^{1,\infty}$. One verification is to put $b_0=r^{-2}(1+c\log r/2-3c/4)$. The tangential, radial and mixed Hessian entries of $\Phi$, after multiplication by $r^2$, are $-1-c\log r/2+c\cos\theta$, $1+c\log r/2-c/2$ and $O(c\sin\theta)$. Hence $\nabla^2\Phi+b_0 I$ and $\nabla^2\Phi(\nabla\Phi,\nabla\Phi)-b_0|\nabla\Phi|^2$ have lower bounds by positive constants times $c$ on this cap. For $w=e^{\tau\Phi}v$, split the conjugated operator into

$$
 Sw=\operatorname{div}(A\nabla w)+\tau^2 A(\nabla\Phi,\nabla\Phi)w,\qquad
 Tw=-2\tau A\nabla\Phi\cdot\nabla w-\tau(\Delta\Phi+2b_0)w
$$

and a multiplier of size $O(\tau)$. Integration by parts in $2\langle Sw,Tw\rangle$ gives the two positive forms just displayed integrated against $4\tau$ times the gradient pair and $4\tau^3w^2$, respectively. The error is bounded by

$$
 C\|A-I\|_{W^{1,\infty}}(\tau\|\nabla w\|_2^2+\tau^3\|w\|_2^2)
      +C\tau\int|w||\nabla w|.
$$

In the term with second derivatives use $2(A\nabla w)_i\partial_{ij}w=\partial_j(A\nabla w\cdot\nabla w)-(\partial_j A)(\nabla w,\nabla w)$ with summation in $i$. No second derivatives of $A$ occur. Absorbing these errors and the squared multiplier proves the estimate.

Choose the angle so small that $1-\cos\vartheta<s_*^2/32$ and take $c=c_2\lambda_*$ with $c_2$ a sufficiently small constant. Apply the estimate to a cutoff times $v_j$ with $\tau=N_*$, the cutoff equal to one on the half-sized cap and log interval. Its support is interior for all large $j$. On its derivative support, (19) with $\psi=\Phi$ gives a negative rate at most $-c_3\lambda_*$ before the error, from the negative log square at radial ends and the sine loss on angular sides. Choose $B$ sufficiently large to absorb the error. The weighted norm on the inner cap has rate at most $-c_3\lambda_*/2$.

This contradicts the normalization. For fixed sufficiently small $s'>0$ the mass inside $r\le e^{-s'}$ is exponentially small by the vertex bound with radius $te^{-s'}+2D_1$ for large $B$. The shell $e^{-s'}\le r\le1$ outside the half-angle has exponentially small mass by (19) with zero weight, since the domains in this shell lie in $\theta\le 2\pi/3$ eventually. The remaining region carries mass tending to one and there $\Phi\ge-c(s')^2/4$. Take $s'<s_*/2$ with $c_2(s')^2/4<c_3/4$ before increasing $B$. This proves the local input with the cited argument. The limiting procedure fixes $B$ before sending chart errors to zero.

### Passing from local estimates to DC graphs

**Growth on the initial balls of small charts.** On a fixed compact portion of the graph, for every $\sigma>0$,

$$
 F(p,t)\le C_{\sigma,u} t^{-\sigma}\qquad(0<t<t_*). \tag{17}
$$

Indeed use (8) with $1+\delta\le2^\sigma$ and (9) at the bounded number of other steps from Section 2. With $b=0$ every positive tolerance is available. To handle all $t$, double up to a fixed compact interval $[t_*/2,t_*]$ below the relevant cutoff. Initial growth is bounded uniformly by continuity and positivity. A ratio of masses centered at the same graph point at any two fixed multiples of $t$ has logarithm bounded above by $C_{\sigma,u}t^{-\sigma}$, by ellipsoid inclusions and a bounded number of $F$ increments. This covers the ratios in (16) after affine changes of bounded distortion.

**Packing the exceptional cubes.** Work over a small fixed base cube, scaled to side one, with room for enlarged charts. Fix $\zeta$. For a dyadic cube of side $l$, test whether the subgradients of each of $g,h$ in the concentric disk of radius $A_* l$ have diameter at most $\tau$. Here $A_*$ is a large fixed constant, and $\tau>0$ is small. On passing this test the graph differs from an affine function by a function of Lipschitz constant at most $2\tau$ there. This follows by integrating along lines, or by the two supporting inequalities for each convex function.

For a failing cube one has, with the distributional Laplacians in the base variables,

$$
 (\Delta_{\!a}g+\Delta_{\!a}h)(B(a_Q,2 A_*l))\ \ge c(M,\tau,n)(A_*l)^{n-1}. \tag{18}
$$

Indeed, if this failed for one offending function, rescale to the disk of radius two with height divided by $A_*l$ and subtract its center value. A subsequence converges locally uniformly to a convex function with zero distributional Laplacian. It is affine, since its Hessian is positive semidefinite with zero trace. Two separated subgradients in the closed unit disk have convergent subsequences and remain supporting slopes of the limit by the defining inequalities, a contradiction. The Laplacians are positive locally finite measures by convexity (equivalently, mollify and use positivity of the distributional Laplacian). At each scale the enlarged disks have bounded overlap. Hence at depth $j$ the number of failing cubes is $O_\zeta(2^{j(n-1)})$.

**Localization and summation.** Stop at the first passing cube on each branch. At depth $j$ the number stopping is also $O_\zeta(2^{j(n-1)})$, by counting children of failures and allowing the root. On each passing cube apply (16) at scale comparable to $l$. Here are details of the chart choice. Freeze $A$ at the graph center using $T_p^{-1}$ on physical displacements and rotate the image of the approximating plane to horizontal. The projection of that affine graph onto the new horizontal plane is an invertible affine map with inverse norm bounded by a constant depending only on $\Lambda,L,M$. The perturbation has Lipschitz norm at most $C\tau$. Thus horizontal projection stays bi-Lipschitz, and covers a disk of radius $c A_*l$ around the image center. For the latter assertion solve the affine equation with the perturbation moved to the right by contraction on the closed base disk, taking $c$ small. The new slope is at most $C\tau$. The orientation is chosen with the domain above. A cube of side $C_1 l$ covers the projected part in question, with $C_1$ fixed independent of $\tau$ small. Choose $A_*$ to accommodate the enlargement required in (16), then $\tau$ small and the original root small enough for the scaled coefficient errors and the chart margins. These choices may depend on $\zeta$. By (17) the initial $M_0$ in each rescaled application is bounded by $C_{\zeta,\sigma,u} l^{-\sigma}$.

To cover at radius $2^{-J_0}$, use these estimates on the stopped cubes and the trivial bounded cost per remaining failure at depth $J_0$. Up to a constant the total is at most

$$
 2^{J_0(n-1)}+
 \sum_{j=0}^{J_0}2^{j(n-1)}2^{j\sigma p_\zeta}
                    2^{(J_0-j)(n-1+\zeta)} .
$$

Taking $\sigma p_\zeta<\zeta$ makes this $O_{\zeta,u}(2^{J_0(n-1+\zeta)})$. Finite local covers and then $\zeta\downarrow0$ give the claimed upper Minkowski dimension $d-2$. Sections 2–7 do not depend on (16).

## 9. Examples and limits

In a planar sector of angle $\omega\in(\pi,2\pi)$ times $\mathbb R^{d-2}$ the bisecting nodal sheet of

$$
 u(\rho,\theta,z)=\rho^{2\pi/\omega}\sin(2\pi\theta/\omega)
$$

reaches the whole edge. This harmonic function is continuous at the edge and vanishes on the two faces. The graph is a negative multiple of $|a_1|$ in suitable coordinates. Thus $d-2$ is attained on DC patches, including ones with arbitrarily steep reentrant corners. Using the first angular mode instead gives no interior zeros. Neither the zero boundary values nor the size of the gradient alone identifies contacts.

The graph $-M|a_1|-\sum_{j\ge1}2^{-j}|a_1-t_j|$ with distinct $t_j$ dense in $(-1,1)$ gives a nonpolyhedral example. The series defines a concave Lipschitz function locally, with a downward slope jump at each $t_j$. Rescaling at a jump gives a reentrant wedge, which cannot fit on one side of a plane through its edge, so even the vanishing flatness error required by quasiconvexity fails there. Small arbitrary Lipschitz perturbations as in (1) still have (2) and the gap. The sharp bound is restricted to the DC assertion. Compare the small-slope counterexample [#10717](https://github.com/OpenRSI-Foundation/physics-commons/issues/10717) and the obstruction to sigma-finite critical length [#10718](https://github.com/OpenRSI-Foundation/physics-commons/issues/10718).

Finally $f(a)=a_1\sin(\log a_1)$ for $a_1>0$ and zero otherwise is Lipschitz. At $a=0$ the numerator in (5) samples $[-z_1\cos(\log z_1)]_+$ for $z_1>0$. Taking phases with cosine $-1$ within a factor $e^{2\pi}$ of any radius shows $\Delta(0,t)\ge e^{-2\pi}$. Continuity at the sampling points justifies the essential supremum. Thus a bounded count for arbitrarily small tolerances does not follow from a finite Lipschitz constant. This is a limitation of the proof, not a counterexample to PC-6790.
