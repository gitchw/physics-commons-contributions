# Convexity of the entrance value for a length-limited magnetic lens

## Result and division of credit

**Theorem (PC-91416).** In the axial model of [Physics Commons PC-91416](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91416), for every fixed $\lambda>\frac12 e^{-\pi/2}$,

$$
\lim_{\theta\to\infty} I_\lambda(\theta)
=\lim_{\theta\to\infty} I_\lambda^{\rm sym}(\theta)
=f(\log(2\lambda)).
$$

Here $f$ is the finite-entrance infimum of Xinglang Zhang and Zhiqing Cui, [proposal #14029](https://github.com/OpenRSI-Foundation/physics-commons/issues/14029), [fixed note](https://github.com/DelicateNorman/long-rotation-lens/blob/6661d58ff0283b354d31a6a241e613743ae1e718/proof.md), equation (24). In particular the difference in the question tends to zero. We prove that $f$ is convex throughout $(-\pi/2,\infty)$.

Zhang and Cui obtained the two limit formulas in their (27) and identified convexity as the missing step. They already gave equality at $\lambda\ge D/2$ in their notation. Our contribution is the convexity proof, which covers the interval between the geometric threshold and $D/2$ as well. We give a direct lower bound and a symmetric construction using their identities and terminal family. This avoids any need to assume a theorem about matching unequal entrances, the expansion for unconstrained length or numerical values of its constants.

The proof works with **infima**. The monotonicity arguments below select minimizers of a relaxed one-sided problem. They make no assertion about symmetry or attainment at finite rotation.

The key is to parametrize two minimizing entrances by the same ray ratio. Their weights then obey scalar differential equations with a common coefficient. Averaging the weights makes the energy comparison local. For length, it gives an inequality on every initial interval, which suffices because the remaining multiplier is decreasing. Sections 2–3 justify that change of variable and the preservation of the field cap.

## 1. The two sides and the entrance cost

We keep $0\le b\le1$, $b\in H^1_0(0,L)$, $\int b\,dz=\theta$ with unwrapped angle, and $L\le\lambda e^\theta$ including drifts. The ray is positive in the interior, with $h''=-b^2h$, initial data $(0,1)$ and final data $(0,-1)$ for $(h,h')$. Write $q=bh$. On any segment let

$$
J=\int [2q^4+h^2(q')^2+q^2(h')^2]\,dz .
$$

Thus $C$ is half the sum of the two side costs $J$. These are the classical rotating-frame conventions of Khan and Jagannathan, [arXiv:2009.13943v2](https://arxiv.org/pdf/2009.13943v2), (71), (79), (81), p. 28 and (146), with their $\alpha$ playing the role of the rate.

Following Zhang and Cui, §§3–4, split at a maximum of the concave ray and orient each side from the outside in. Both start at $(0,1)$. A plateau can be divided anywhere and is field free. While $v=h'>0$, put

$$
x=h/v,\quad r=bx=q/v,\quad a=r^2,\quad H=xv^4,\quad
\ell=\log x,\quad d\tau=dz/x .
$$

A dot denotes $d/d\tau$. If $t$ denotes accumulated angle on this side, then

$$
\frac{dx}{dz}=1+a,\qquad
\dot\ell=1+a,\qquad \dot v=-av,\qquad
\dot H=(1-3a)H,\qquad \dot t=r .
\tag{1}
$$

These follow directly from the ray equation, including at zeros of the field. Since $x\to\infty$ at the first zero of $v$ in finite distance, $r$ must hit 1, or else $dx/dz\le2$. Denote its first hit by $z=Z$, $x=X\ge1$, $v=v_*$, $t=t_*$. Set

$$
s=\log X-2t_*,\qquad J_0=J_{[0,Z]}+2Xv_*^4 .
$$

The function $f(y)$ is the infimum of $J_0$ for such finite entrances with $s\le y$, including $b(0)=0$, the cap, $H^1$ regularity and $v>0$ through the first hit. No zero field is imposed at the hit.

The density of $J$ per $d\tau$ is $\mathcal L=H[(\dot r-r^3)^2+2a^2+a]$. Expanding gives the square identity of Zhang and Cui (9),

$$
\mathcal L+\frac{d}{d\tau}[H(1+a)]
=H[(\dot r+r(1-a))^2+(1-a)^2].
\tag{2}
$$

At the outer plane $H(1+a)\to0$, and at the first zero of $v$ it also tends to zero since it equals $hv(v^2+q^2)$. Thus the full side has $J\ge J_0$ and the integral of the right side up to the hit equals $J_0$. A flat remainder adds no cost.

**Removing the mixed term.** In (2) the cross term inside the brackets is the derivative of $-(1-a)^2/2$. Integrating by parts up to the hit gives no boundary term since $H\to0$ at the start and $a=1$ at the hit. The resulting potential per $H\,d\tau$ is $(1+a)(1-a)^2+(1-3a)(1-a)^2/2$. Define

$$
\begin{aligned}
\Phi(r)&=\int_0^r\sqrt{1+w^2}\,dw,\qquad u=\Phi(r),\\
P(r)&=\frac{1-3r^2}{1+r^2},\qquad
V(r)=\frac{(3-r^2)(1-r^2)^2}{2(1+r^2)},\qquad
B(r)=\frac{(1-r)^2}{1+r^2}.
\end{aligned}
$$

Extend $r$ by 1 for $\ell\ge\log X$. From now on a subscript $\ell$ denotes a log-distance derivative. Equations (1)–(2) give

$$
\begin{aligned}
H(\ell)&=\exp\left(\ell-\int_{-\infty}^\ell
              \frac{4r(w)^2}{1+r(w)^2}\,dw\right),\quad H_\ell=P(r)H,\\
J_0&=\mathcal E(r):=\int_{\mathbb R} H\,[u_\ell^2+V(r)]\,d\ell,\\
s&=\mathcal S(r):=y_0+\int_{\mathbb R}[B(r)-B(m)]\,d\ell,\qquad
m(\ell)=\min(e^\ell,1),\quad y_0=-\pi/2 .
\end{aligned}
\tag{3}
$$

Indeed $dt/d\ell=r/(1+r^2)$ and $\int_{-\infty}^0 2e^\ell/(1+e^{2\ell})\,d\ell=\pi/2$. All integrations at singular ends follow by truncation. The cap gives $r\le m$ before the hit and $b(0)=0$ forces $s>y_0$.

## 2. A relaxation with a monotone minimizer

For $y\ge y_0$ let $F(y)$ be the infimum of $\mathcal E$ over locally $H^1$ functions $0\le r\le m$ on $\mathbb R$ with $\mathcal S\le y$. No finite hit or field trace at the outer plane is required here. We have $0\le F\le f$ on the latter's domain. The trial $m$ gives $\mathcal S=y_0$, $\mathcal E=\pi/4$ by the saturated ray $h=\sin z$ up to $z=\pi/4$, with the hit term included. Thus $F$ is finite and nonincreasing.

Both $V$ and $B$ decrease on $[0,1]$, with $V_r<0$ on $(0,1)$. Replacing $r$ by its running maximum from $-\infty$ preserves the cap and can only decrease $H$, $V$ and the budget. The derivative of the running maximum of $u$ agrees with $u_\ell$ almost everywhere on the contact set and is zero off it. Indeed the running maximum is locally absolutely continuous, since its increment on any interval is bounded by the integral of $|u_\ell|$ there. The two derivatives agree almost everywhere on their equality set. Consequently the replacement cannot increase $\mathcal E$.

A nondecreasing minimizer exists. Take such a minimizing sequence using the replacement above. On compact intervals the weights are uniformly bounded below by $e^\ell/(1+e^{2\ell})^2$ from $r\le e^\ell$. Hence the profiles are bounded in local $H^1$. A subsequence converges locally uniformly and weakly in $H^1$ on compact intervals. The weights converge locally uniformly by (3), using the integrable bound $4e^{2\ell}$ at the left end. Lower semicontinuity on compact intervals and exhaustion give the energy inequality. Fatou's lemma gives the budget inequality. The limit is nondecreasing, tends to zero at the left, and tends to 1 at the right by finiteness of the budget.

We choose this minimizer in the **full** relaxed class, so variations need not preserve monotonicity.

## 3. The cap is active at least up to $c=1/\sqrt3$

We prove two facts about the chosen minimizer. It follows $r=e^\ell$ at least up to $\ell=\log c$. Up to its first attainment of 1 (possibly at infinity), it is strictly increasing and satisfies $r_\ell\le r$ almost everywhere.

**Free intervals.** On a component of $\{r<m\}$, raise $u$ to $u+\epsilon\varphi$ for $\varphi\ge0$ smooth and compactly supported there. For small positive $\epsilon$ this respects the obstacle and improves or preserves the budget. The new weight is no larger anywhere. Using the old weight in the new energy therefore gives an upper bound, still at least the minimum. Differentiating this fixed-weight comparison at $0^+$ yields

$$
\int H(2u_\ell\varphi_\ell+V_u\varphi)\,d\ell\ge0,\qquad
(Hu_\ell)_\ell\le HV_u/2\le0,
\tag{4}
$$

where $V_u=V_r/\Phi_r$. In particular $Hu_\ell$ has a nonnegative nonincreasing representative there. A free component cannot begin at $-\infty$. Indeed any positive value would imply $u_\ell\gtrsim e^{-\ell}$ to its left by $H\le e^\ell$, contradicting boundedness. If it vanishes throughout, $r$ would be zero on this component and could neither meet $m$ at a finite right endpoint nor tend to 1.

Let $a_0$ be the finite left endpoint of a free component. Then $r(a_0)=e^{a_0}<1$ by monotonicity. Throughout the component $0<r<1$, so $V_u<0$ and (4) implies a positive lower bound for $u_\ell$ on each compact subinterval, by integrating towards an interior point further right. Put $d(r)=r\sqrt{1+r^2}$. The right trace of $u_\ell$ at $a_0$ exists by (4) and continuity of $H$, initially allowing an infinite limit. The obstacle bounds it by $d(r(a_0))$, as seen by taking right difference quotients at the contact. In the sense of distributions on the component,

$$
(u_\ell-d(r))_\ell
\le V_u/2-(P+d_u)u_\ell<0,\qquad
P+d_u=\frac{2-r^2}{1+r^2}>0 .
\tag{5}
$$

This follows by the product rule for the locally bounded variation representative in (4). Thus $u_\ell\le d(r)$, equivalently $r_\ell\le r$, strictly almost everywhere on the free component. In particular $r e^{-\ell}$ decreases there, so it cannot rejoin the obstacle at or before $\ell=0$. Its only possible finite right contact is with 1 after $\ell=0$, where monotonicity forces a constant continuation. Thus either $r=m$ or there is just one free interval following an initial saturated arc.

**Location of departure.** Suppose the free interval started before $\log c$. Choose a smooth nondecreasing step $\eta$ from 0 to 1 whose derivative is supported in a compact subinterval of this free interval where $r<c$. Define a compressed profile by moving the value at $w$ to

$$
\ell=w-\epsilon\eta(w),\qquad \widetilde r(\ell)=r(w).
$$

For small $\epsilon>0$ this is an increasing diffeomorphism of the line. The cap holds because $r(w)e^{-w}$ has a uniform margin below 1 from the beginning of the transition onwards, by (5) and the constant continuation if present. The budget cannot increase since $\widetilde r(\ell)\ge r(\ell)$. By the normalization at the left and $H_\ell=PH$,

$$
\widetilde H(w-\epsilon\eta(w))
=H(w)\exp\left(-\epsilon\int_{-\infty}^w P(r(s))\eta'(s)\,ds\right)
\le H(w).
$$

Here $P\ge0$ on the support of $\eta'$. The new energy is therefore at most

$$
\int H(w)\left[\frac{u_w^2}{1-\epsilon\eta'}+
                         V(r)(1-\epsilon\eta')\right]dw .
$$

The derivative at zero of this upper bound is $\int H\eta'(u_w^2-V)\,dw<0$, since $u_w^2\le d^2$ and

$$
V(r)-d(r)^2=\frac{(1-3r^2)(r^4+3)}{2(1+r^2)}>0
\quad(0<r<c).
\tag{6}
$$

This contradicts minimality. It proves both facts, including the crucial common initial arc. The proof used one-sided comparisons only.

## 4. Interpolation in the ray ratio

Take two such minimizers $r_i$ for budgets $y_i$, and weights $\alpha_i>0$ summing to 1. They agree up to $\ell_c=\log c$. Use $\rho=r_i(\ell)$ as independent variable for $c\le\rho<1$, and let

$$
\ell_i(\rho)=r_i^{-1}(\rho),\qquad
k_i=\frac{d\ell_i}{d\rho}\ge\frac1\rho,\qquad
H_i(\rho)=H[r_i]\bigl(\ell_i(\rho)\bigr).
$$

The inverses are locally absolutely continuous up to $c$ on every $[c,b]$, $b<1$. Indeed (4) bounds $Hu_\ell$ away from zero on the free portion up to any fixed level below 1 by comparison with a later free point. The saturated arc has $r_\ell=r$. Together with (5) this gives local bi-Lipschitz bounds across departure as well. Any constant part at 1 has zero energy and zero $B$.

Use the arithmetic mean of the **weights at equal ratio**, then define the inverse speed by

$$
H_*=\sum_i\alpha_i H_i,\qquad
k_*=\frac{\sum_i\alpha_i H_i k_i}{H_*},\qquad
\ell_*(\rho)=\ell_c+\int_c^\rho k_*(w)\,dw .
\tag{7}
$$

By $k_*\ge1/\rho$, we have $\ell_*(\rho)\ge\log\rho$. Invert this profile above $\ell_c$, keep the common initial arc, and continue by 1 if the right endpoint is finite. The resulting $r_*$ satisfies $0\le r_*\le m$ and is locally Lipschitz, even at a finite endpoint since its slope is at most 1. Its actual weight in the new coordinate is exactly $H_*$, because all initial weights agree and

$$
\frac{dH_*}{d\rho}=\sum_i\alpha_i P(\rho)H_i k_i
=P(\rho)H_* k_* .
$$

**Energy.** After the common arc the contribution in (3) is

$$
\int_c^1 H\left[\frac{1+\rho^2}{k}+V(\rho)k\right]\,d\rho .
$$

The second term is linear in $Hk$. For the first, Jensen's inequality for $1/k$ with weights $\alpha_i H_i/H_*$ gives $H_*/k_*\le\sum_i\alpha_i H_i/k_i$. Thus $\mathcal E(r_*)\le\sum_i\alpha_i\mathcal E(r_i)$.

**Budget.** On the same part, the variable contribution is $\int_c^1 B(\rho)k\,d\rho$. Indeed the subtracted integral of $B(m)$ from $\ell_c$ to infinity is fixed, and continuation at 1 adds zero. Let $g=-P$ on $[c,1]$. Then $g\ge0$ and, for $c<b<1$,

$$
\int_c^b g k_*\,d\rho
=\log H_*(c)-\log H_*(b)
\le\sum_i\alpha_i\int_c^b g k_i\,d\rho .
\tag{8}
$$

Here $\log H_*(b)\ge\sum_i\alpha_i\log H_i(b)$ by concavity of the logarithm, while the initial weights coincide. The function

$$
W(\rho)=\frac{B(\rho)}{g(\rho)}
=\frac{(1-\rho)^2}{3\rho^2-1}
$$

is positive and decreasing on $(c,1)$. Every superlevel set $\{W>t\}$ for $t>0$ is an initial interval. Integrating (8) over these intervals in the layer-cake formula $W=\int_0^\infty \mathbf{1}_{\{W>t\}}\,dt$ proves

$$
\int_c^1 B k_*\,d\rho\le
\sum_i\alpha_i\int_c^1 B k_i\,d\rho .
$$

Tonelli's theorem applies to each nonnegative integral separately, so no boundedness of $W$ at $c$ or of the inverse times at 1 is required.

We conclude $\mathcal S(r_*)\le\sum_i\alpha_i y_i$ and hence

$$
F\left(\sum_i\alpha_i y_i\right)\le\sum_i\alpha_i F(y_i).
\tag{9}
$$

In particular $F$ is continuous on $(y_0,\infty)$ by finiteness and convexity.

## 5. Returning to admissible entrances

Fix $y>y_0$ and $y_0<y'<y$. Use a minimizer of $F(y')$ selected above. If it never reaches 1, cut it at $\ell=R>0$ and join $r(R)$ linearly to 1 over one unit of $\ell$, continuing by 1. The budget can increase by at most $B(r(R))\to0$. The cost on the join is bounded by a constant times $H(R)[(1-r(R))^2+V(r(R))]$, since $P\le1$. This goes to zero as $P(r)\to-1$ and hence $H(R)\to0$. In the finite-hit case simply keep the original first hit.

In the common saturated arc write $r$ as a function of $x=e^\ell$. For $0<x<\delta<c$ replace $r=x$ by $r=x^2/\delta$, as in Zhang and Cui §8. This imposes $b(0)=0$. The budget changes by $O(\delta)$ since $B$ is Lipschitz and $\int_{-\infty}^{\log\delta}e^\ell\,d\ell=\delta$. The energy of this small arc is $O(\delta)$ in (3) since $H\le x$, $|r_\ell|\le 2x$ and $V$ is bounded. All subsequent weights are multiplied by the same $\exp(O(\delta^2))$ by the first line of (3). These edits preserve the cap and introduce no earlier hit.

Recover physical variables by

$$
z(x)=\int_0^x\frac{dp}{1+r(p)^2},\quad
v(x)=\exp\left(-\int_0^x\frac{r(p)^2}{1+r(p)^2}\frac{dp}{p}\right),
\quad h=xv,\quad b=r/x .
$$

They satisfy $h'=v$, $v'=-b^2h$ in $z$, with $v(0)=1$ and $v>0$ up to the finite hit. The field is Lipschitz near zero and $H^1$ on the rest since the $x$ and $z$ coordinates are bi-Lipschitz and the remaining log interval is compact. Thus for each $\epsilon>0$ there is a genuine finite entrance with $s<y$ and $J_0\le F(y')+\epsilon$. Since $F(y)\le f(y)\le\inf_{s<y}J_0$, continuity as $y'\uparrow y$ gives

$$
F(y)=f(y)=\inf_{s<y} J_0 .
\tag{10}
$$

This also proves convexity for the original entrance problem despite both relaxations.

## 6. Bounds for the actual column

For completeness we give the two estimates from Zhang and Cui §§3–4, 9 and 12 needed to transfer (9) to the lens.

**Lower bound for every feasible lens.** After the first hit, use units $z-Z=X\hat z$, $h=Xv_*\hat h$, $\hat b=Xb$. The initial normalized height, speed and field are all 1. Denote the normalized remaining length by $S$ and remaining angle by $T$. In these units $x$ runs from 1 to infinity before any last plateau. For $\gamma>0$, pointwise maximization in $r\ge0$ gives

$$
\begin{aligned}
T-\gamma S
&\le\int_1^\infty \sup_{r\ge0}\frac{r/x-\gamma}{1+r^2}\,dx\\
&=\frac12\int_1^\infty(\sqrt{x^{-2}+\gamma^2}-\gamma)\,dx\\
&=\frac12(\gamma-\sqrt{1+\gamma^2}+\operatorname{arsinh}(1/\gamma))\\
&\le\frac12(\gamma-1+\log(2/\gamma)).
\end{aligned}
$$

For the supremum write $M=(\sqrt{x^{-2}+\gamma^2}-\gamma)/2$. The difference $M(1+r^2)-(r/x-\gamma)$ is $M(r-1/(2Mx))^2$. A primitive of $2M$ is $\sqrt{1+\gamma^2x^2}-\operatorname{arsinh}(1/(\gamma x))-\gamma x$, tending to zero at infinity. A last plateau only subtracts length penalty. The last inequality follows from $\log((1+w)/2)\le w-1$ at $w=\sqrt{1+\gamma^2}$. Setting $\gamma=1/(2S+1)$ gives $S+1/2\ge e^{2T}/4$. Since $dx/dz\le2$ before the hit, $Z\ge X/2$. Each side with total angle $\beta=t_*+T$ therefore has length at least $X(S+1/2)\ge e^{s+2\beta}/4$. Summing with $\beta_1+\beta_2=\theta$ gives

$$
\lambda\ge Le^{-\theta}\ge\tfrac12 e^{(s_1+s_2)/2}.
$$

In particular feasibility requires $\lambda>\frac12e^{y_0}$. Put $y=\log(2\lambda)$. Equations (2), (9) and (10) imply

$$
C\ge\tfrac12(J_{0,1}+J_{0,2})
\ge\tfrac12(f(s_1)+f(s_2))
\ge f((s_1+s_2)/2)\ge f(y).
\tag{11}
$$

This bound includes nonsymmetric lenses at every feasible rotation.

**Symmetric upper bound.** Fix any finite entrance with $s<y$. In normalized units after its hit, suppress hats and use the terminal family of Zhang and Cui (22). For $0<p<1$, $\eta=1-p$ and decreasing speed $v$ from 1 to 0 take

$$
Q=\eta+pv^2,\qquad q=\sqrt Q,\qquad h=Q^{-1/(2p)},\qquad
dz=-h\,dv/Q,\qquad b=q/h .
$$

Then $dh/dz=v$, $dv/dz=-Q/h$, with $0<b\le1$. The angle and length are

$$
T=\int_0^1 Q^{-1/2}\,dv=\frac{\operatorname{artanh}\sqrt p}{\sqrt p},
\qquad S=\int_0^1 h/Q\,dv .
$$

The angle increases continuously from 1 to infinity, so for every sufficiently large $\theta$ take $T=\theta/2-t_*$ exactly. As $p\uparrow1$, $e^{2T}\sim4/\eta$ and $h/Q^{-1/2}=1+o(1)$ uniformly because $\eta|\log\eta|\to0$. Since $\frac{d}{dv}(v/\sqrt Q)=\eta Q^{-3/2}$, we have $S\sim1/\eta$ and $Se^{-2T}\to1/4$.

By (2) the normalized terminal cost is $2+E$ where

$$
\begin{aligned}
E&=\int [(h q'+v q)^2+(q^2-v^2)^2]\,dz\\
&=\eta^2\int_0^1 h\left[v^2+\frac{(1-v^2)^2}{Q}\right]dv
\le 2\eta^2 S\to0 .
\end{aligned}
$$

Here $q'$ is an axial derivative. The identities follow from $h q'=-pvq$ and $Q-v^2=\eta(1-v^2)$.

Rescale back and reflect at $v=0$. The joining field is $1/X$ at the hit, the terminal cap holds since $X\ge1$, and reflection preserves continuity and piecewise $H^1$ regularity. The complete field belongs to $H^1_0$ and the ray remains positive inside, returning to height zero with slope $-1$. Its angle is exactly $\theta$ and

$$
Le^{-\theta}=2(Z+XS)e^{-\theta}\longrightarrow \tfrac12 e^s<\lambda,
\qquad C=J_0+Xv_*^4 E\longrightarrow J_0 .
$$

Taking the infimum over strict entrances in (10) gives $\limsup I_\lambda^{\rm sym}\le f(y)$. Together with (11) and $I_\lambda\le I_\lambda^{\rm sym}$, this proves the theorem. No convergence rate for the symmetry gap is asserted.
