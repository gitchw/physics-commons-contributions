# Finite scalar entropy bounds for cubic jump cost

## 1. Operation, quantifiers and result

For the fields and universally normalized smooth circle fluxes of [the main proof](proof.md), let $L=(\Phi_1,\ldots,\Phi_N)\in\mathcal E^N$ and

$$
 E_L=\bigvee_{j=1}^N|\operatorname{div}\Phi_j(m)|.
$$

This is the least dominating measure, obtained by taking the maximum of densities relative to the sum of the variations. The fluxes are fixed throughout the domain. The maximizing index may vary from point to point. No new linear combinations or rotations are taken after the list is selected. The distinction matters because two signed Jin–Kohn productions taken together with **Euclidean vector variation** already give the full jump cost on the jump set.

Write $b(L,m)=\sup\{b\in[0,1]: E_L\ge bJ_m\}$, with the inequality taken on every Borel set. Consider admissible infinite-variation fields having $0<J_m(\Omega)<\infty$. Define

$$
 \begin{aligned}
 P_N&=\sup_L\inf_m b(L,m),\\
 Q_N&=\inf_m\sup_L b(L,m),\\
 T_N&=\inf_m\sup_L E_L(\Omega)/J_m(\Omega).
 \end{aligned} \tag{F1}
$$

Thus $P_N$ uses one list for all fields. For $Q_N$ and $T_N$ one may choose the list after seeing the field. The last criterion only compares total masses. The same definitions may use the smaller class on $B_2(0)$ with $u=2-|x|$ for $1<|x|<2$ and sharp recovery preserving $u=0$, $\partial_\nu u=-1$ at the outer boundary.

**Finite-list theorem.** For either field class, for $N\ge 2$ and $d=\pi/(2N)$,

$$
 \cos d\ \le P_N\le Q_N\le 1-\tfrac12\sin^2 d, \tag{F2}
$$

$$
 \frac{\sin d}{d}\ \le T_N\le
 \frac34+\frac{\sin(2d)}{8d}. \tag{F3}
$$

Moreover $P_1=Q_1=0$. In particular, as $N\to\infty$,

$$
 \begin{aligned}
 1-P_N&=\frac{\pi^2}{8N^2}+O(N^{-4}),\\
 1-Q_N&=\frac{\pi^2}{8N^2}+O(N^{-4}),\\
 1-T_N&=\frac{\pi^2}{24N^2}+O(N^{-4}).
 \end{aligned} \tag{F4}
$$

If the list is restricted to rotated calibrations (4) of the main proof, the lower endpoints in (F2) and (F3) are exact for every $N\ge1$. For arbitrary normalized fluxes the estimates determine the sharp leading losses. The gaps between the displayed upper and lower bounds are of order $N^{-4}$ as $N\to\infty$.

**Inputs.** For comparison to $J_m$ all the estimates below use only the jump trace theorem, the calibration bound, the necessity of the chord inequality and the [disk lemma](DISK.md). In particular they do not use TWW Theorem A. With that theorem, $J_m$ is also the unrestricted entropy envelope. The bounds still hold if $C^{1,1}$ circle entropies are allowed. The construction and covering arguments are independent of any finite-dimensional parametrization of the fluxes.

## 2. Achievable lower bounds

Use the $N$ calibrations with $2\alpha_j=\gamma+j\pi/N$, $0\le j<N$. At a jump with normal angle $\theta$, (7) of the main proof gives the fraction

$$
 \max_j|\cos(2\theta-\gamma-j\pi/N)|=\cos r,
$$

where $r$ is the distance from $2\theta$ to the nearest phase on the circle of circumference $\pi$. Since $r\le d$, this gives $P_N\ge\cos d$. The elementary minimax inequality gives $P_N\le Q_N$.

If $\gamma$ is uniform over one spacing, $r$ is uniform on $[0,d]$ for each fixed $\theta$. Integrating the jump contribution first in $\gamma$ and then against the finite measure $J_m$ gives a mean fraction $\sin d/d$. The contribution outside the jump set is nonnegative. This proves the lower bound for $T_N$. Averaging here permits a **single** suitable phase shift for the entire field.

## 3. A constraint from four states

The following estimate controls every normalized flux, beyond the span of the calibrations. Set

$$
 G(z)=\tfrac12(\Phi(z)-\Phi(-z)),\qquad
 f(\theta)=\tfrac34 e_\theta\cdot G(t_\theta).
$$

Applying the necessary chord inequality to $z,w$ and $-z,-w$ with the same normal gives $C(G)\le1$ by the triangle inequality. This requires no assumption that a newly chosen flux is on the list. The signed ratio for the ordered antipodal pair $t_\theta,-t_\theta$ is $f(\theta)$. It has period $\pi$ and $|f|\le1$.

Take two angles at circular distance $\Delta\in[0,\pi/2]$ modulo $\pi$. Lift them to $\theta_\pm=\theta_0\pm h$, $2h=\Delta$. Write $n=e_{\theta_0}$, $t=t_{\theta_0}$ and $G_\pm=G(t_{\theta_\pm})$. Then

$$
 e_{\theta_\pm}=n\cos h\pm t\sin h,\qquad
 t_{\theta_\pm}=t\cos h\mp n\sin h.
$$

The chord from $-t_{\theta_-}$ to $t_{\theta_+}$ has length $2\cos h$ and normal $n$. The chord from $t_{\theta_-}$ to $t_{\theta_+}$ has length $2\sin h$ and normal $t$. The zero-length case follows by continuity. Oddness of $G$ gives

$$
 |n\cdot(G_++G_-)|\le\tfrac83\cos^3h,\qquad
 |t\cdot(G_+-G_-)|\le\tfrac83\sin^3h .
$$

The **sum** of the two signed responses is

$$
 f(\theta_+)+f(\theta_-)=\tfrac34\big(
  \cos h\, n\cdot(G_++G_-)+\sin h\, t\cdot(G_+-G_-)\big).
$$

Using both bounds yields

$$
 \boxed{|f(\theta_+)+f(\theta_-)|\le
 2(\cos^4 h+\sin^4 h)=2-\sin^2\Delta.} \tag{F5}
$$

The same-sign restriction in the next step is essential. For example the response $\cos(2\theta)$ has opposite extrema at distance $\pi/2$.

## 4. Covering and integrated bound

Give $\mathbb R/\pi\mathbb Z$ its usual length. For $0<v\le\pi/4$ put $q(v)=1-\tfrac12\sin^2 v$. Each of $\{f>q(v)\}$ and $\{f<-q(v)\}$ has pairwise distances less than $v$ by (F5). Each set has length at most $v$. Indeed, choose a point in the set if nonempty, and lift all the others to within $v$ of it. Differences in this lift are at most $2v\le\pi/2$, hence equal in absolute value to their circular distances. The lift therefore has span at most $v$.

For a list write $H(\theta)=\max_j|f_j(\theta)|$ and let $\mathbb P$ denote uniform probability on this circle. By the union bound, for $0<v\le d\le\pi/4$,

$$
 \mathbb P\{H>q(v)\}\le\frac{2Nv}{\pi}=\frac vd . \tag{F6}
$$

For each $v<d$ a positive-length set sees $H\le q(v)$. On the circular wall $\Gamma$ of **each** disk witness, the ratio of the density of $E_L$ to that of $J_m$ is exactly $H$, and the angle modulo $\pi$ is uniform under the normalized jump measure of that wall. Thus $b(L,m_a)\le q(v)$ even if $L$ is chosen after $m_a$. Let $v\uparrow d$ to obtain the upper bound for $Q_N$.

The mean of $H$ is bounded by integrating its distribution. Above $q(d)$ use (F6) with $t=q(v)$, and below $q(d)$ bound the probability by one. Integration by parts gives

$$
 \begin{aligned}
 \mathbb E H
 &\le q(d)+\int_0^d\frac vd(-q'(v))\,dv\\
 &=\frac1d\int_0^d q(v)\,dv
 =\frac34+\frac{\sin(2d)}{8d}.
 \end{aligned} \tag{F7}
$$

Let $A=16\pi/3$ and $B_a=J_{m_a}(\Omega\setminus\Gamma)=O(a)$. On the complement of the wall, sharp recovery gives $E_L\le J_{m_a}$ by (D7) of the disk lemma and regularity. Thus the total ratio is bounded by $(A\,\mathbb E H+B_a)/(A+B_a)$. The bound (F7) is uniform over lists. Taking the supremum in $L$ and then letting $a\downarrow0$ proves (F3). This last order of operations allows field-dependent lists. Expanding the four endpoints at zero gives (F4).

For $N=1$, the mean of $f$ vanishes. To see this, differentiate the $\pi$-periodic function $t_\theta\cdot G(t_\theta)$. The derivative of $G(t_\theta)$ is parallel to $e_\theta$ by the circle entropy condition, so the resulting derivative is $-e_\theta\cdot G(t_\theta)=-4f(\theta)/3$. Continuity gives a zero and arbitrarily small absolute response on sets of positive length, proving $Q_1=P_1=0$ on the disk witness.

## 5. Exact restricted optima

For any list of $N$ rotated calibrations, the ratio on $\Gamma$ is the cosine of the distance of $2\theta$ to the nearest of $N$ phases modulo $\pi$. The doubled angle remains uniform. For $0<v\le d$ the union of the phase neighborhoods of radius $v$ has probability at most $v/d$. This proves the analogue of (F6) with $q(v)=\cos v$, valid all the way to $d=\pi/2$ when $N=1$. Repeating the local and total arguments gives upper bounds $\cos d$ and $\sin d/d$, respectively, which Section 2 attains in the minimax sense.

Thus finitely many scalar variations with the lattice operation lose a quantitatively unavoidable amount, even on the specified disk class. The theorem places no limitation on reconstructing the Euclidean variation from two signed productions.
