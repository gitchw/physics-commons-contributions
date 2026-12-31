# Joint stability of five Kerr widths under unknown gain, noise and finite thickness

## 1. Results and prior scope

Use the ideal Kerr critical curve of [PC-91426](https://openrsi.foundation/openrsi-physics/commons/p/PC-091426/) at infinity in units $G=c=M=1$. Write $p=b^2=a^2\sin^2 i$, $d=a^2\cos^2 i$, $0<p<1-d$, $0\le d<1$ and $\beta=2\psi$ for the doubled horizontal angle. With $\theta_j=j\pi/5$, $\phi_j=2\theta_j$ and $j=0,\ldots,4$, put

$$
 x_j=p(1+\cos(\phi_j-\beta))/2,\qquad
 w_d(t)=\frac{h_d(\sqrt t)+h_d(-\sqrt t)}{2h_d(0)},\quad
 \mu=\langle w_d(x)\rangle,\qquad Y=w_d(x)/\mu .
$$

Brackets always average the five **labelled** entries and $\|u\|^2=\langle |u|^2\rangle$. The support $h_d$ is recalled in Section 7. Each model uses its own mean. No unmeasured projection is used for calibration.

Compare $(p,d,\beta)$ with $(q,e,\gamma)$ where $d\ge e$, and use primes on the second data vector. Set

$$
 E=\|Y-Y'\|,\quad \Delta=d-e,\quad Z=p\exp(i\beta),\quad Z'=q\exp(i\gamma),\quad
 k=7/(13122\sqrt2).
$$

Let $R$ be the root in $(1+\sqrt2,3]$ of $d=R^2(3-R)/(R+1)$ and set $C_d=(R+1)/(2R(R-1)(R^2-3))$.

**Prior results.** [Zhang and Cui](https://github.com/DelicateNorman/kerr-five-diameters/blob/c682a678155b89e2e2f3b35845405de6db55d426/proof.md) obtained the support, expansion, small-projection theorem and sharpness. [Denis Titov, PCR-15501](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15501/) answered the original question globally, proving $E\ge k\min(p,q)^2\Delta$. The [review by u9lyfish](https://github.com/OpenRSI-Foundation/physics-commons/issues/15501#issuecomment-8231309637) strengthens this to

$$
 E\ge k p^2(1+p/24)\Delta . \tag{1}
$$

The [maintainers' assessment](https://github.com/OpenRSI-Foundation/physics-commons/issues/15596#issuecomment-8244834311) confirms (1) for these five directions. [Zequn Xie](https://github.com/zqxie77/physics-commons/blob/b158adf946cac70d1206707225f68ef7dfa21b24/solutions/zqxie77/PC-91426/submission/proof.md) gives a different correction on restricted ranges and uses squared prefixes in an angular comparison. I use (1) as a cited result for the bounds involving $\Delta$. The central estimate (2) below is proved independently of (1).

**Theorem 1.** Throughout the physical domain, including equal $d$,

$$
 \boxed{|C_d Z-C_e Z'|\le 37E.} \tag{2}
$$

Consequently

$$
\begin{aligned}
 |\sin((\beta-\gamma)/2)| &\le \frac{37E}{2\sqrt{C_d C_e p q}}
 \le \frac{333 E}{\sqrt{pq}},\\
 |Z-Z'| &\le 666E+\tfrac52 p\Delta,\\
 |Z-Z'| &\le 18(2\sqrt2+\sqrt3)E+
 (\sqrt2+1/4)\min\{\Delta,(\exp(9/4)-1)p\Delta\}. \tag{3}
\end{aligned}
$$

This yields uniform Lipschitz control of the weighted complex amplitude and a global $1/2$-Hölder bound for the unweighted one, since $p\Delta\le\sqrt{E/k}$ by (1). The exponents at the axis are optimal in the senses proved in Section 6. The constants in (2)–(3) are sufficient constants. No optimality of those numbers is asserted.

Sections 4–5 give data-dependent bounds even when the angular scale is unknown and the widths are extracted from thick, contaminated images under stated coverage assumptions. Section 6 gives indistinguishable pairs. The proof uses exact polynomial signs in Sections 7–8 and the five-node calculation below.

## 2. Two angular inequalities

For any real vector $f$ define

$$
 T(f)=4\langle f\exp(i\phi)\rangle,\qquad
 L_\xi(f)=\langle(1-2\cos(\phi-\xi))f\rangle,\qquad
 W_\xi(f)=\langle\cos(2\phi-2\xi)f\rangle .
$$

Their operator norms into the complex plane or the reals are $2\sqrt2,\sqrt3,1/\sqrt2$. For $T$ take the supremum of real projections. By discrete orthogonality $T(x)=Z$, $L_\xi(x)=p(1-\cos(\beta-\xi))/2$ and $W_\xi(x)=0$. Also $L_\xi(f)=\langle f\rangle-\operatorname{Re}(\exp(-i\xi)T(f))/2$.

Put $v_j=(1+\cos(\phi_j-\beta))/2$. We need the following two inequalities for these nodes, uniformly in $\beta$. They also apply with the other orientation.

**Squared prefixes.** If $V_j=v_j^2 h(v_j)$ with $h\ge0$ nondecreasing, put $P=W_\beta(V)$. Then, for any $\xi$,

$$
 P\ge0,\qquad -L_\xi(V)\le 13P/4,\qquad
 |T(V)|-L_\xi(V)\le19P. \tag{4}
$$

**Scale corrections.** If $U_j=u(v_j)$ with $u$ nonnegative, decreasing in the weak sense and concave on $[0,1]$, then, for any $\xi$,

$$
 L_\beta(U)\ge0,\quad |T(U)|\le L_\beta(U),\quad
 |W_\xi(U)|\le L_\beta(U)/6,\quad W_\beta(U)\le0. \tag{5}
$$

The last sign follows by subtracting the chord of $u$ at the two roots of $8v^2-8v+1=\cos(2\phi-2\beta)$. The residual times that polynomial is nonpositive, and the chord is annihilated. We will also use $L_\beta(f(x))\le0$ for convex $f$ with $f(0)=0$. Subtract the line through the values at $0,3p/4$ and use the sign of $3-4x/p$. These secant arguments are from [Titov, Section 3](https://github.com/DTitovAI/physics-commons-research/blob/66c8bf9bd9c7f98449fcd637a251c76892a76db0/pc-91426/proof.md).

### Exact verification of (4) and (5)

For (4), decompose $V$ into nonnegative multiples of $v^2$ restricted to the first $n$ nodes in descending order of $v$, $1\le n\le5$, by taking successive differences of $h$. This adapts the prefix method of Xie, Section 3. For (5), linearly interpolate $u$ at the nodes and endpoints. It is a nonnegative sum of a constant, $1-v$, and functions $1-\max(v,t)$ for interior knots $t$, with coefficients the initial negative slope magnitude and the successive drops in slope. A knot at the highest sample gives a constant on the samples. Triangle inequalities allow checking each generator separately.

Rotate and reflect labels so $\beta\in[0,\pi/5]$, giving order $0,1,4,2,3$. Set $z=\tan(\beta/2)/\tan(\pi/10)$ and $D=1+(1-2/\sqrt5)z^2$. Then $c_j=D\cos(\phi_j-\beta)$ and $h_j=D+c_j=2Dv_j$ are polynomials over $\mathbb Q(\sqrt5)$. In fact $c_j=(2-D)\cos\phi_j+2z\sin\phi_j\tan(\pi/10)$. With unnormalized sums put

$$
 N_k(f)=\sum_{i,j} f_i f_j\cos(k(\phi_i-\phi_j))
       =\left|\sum_j f_j\exp(ik\phi_j)\right|^2 .
$$

For the first family use $f=h^2$ on a prefix and zero elsewhere, $s=D^2\sum f_j$, $w=\sum(2c_j^2-D^2)f_j$, $m=D^4 N_1(f)$. The three checks are

$$
 w\ge0,\qquad (4s+13w)^2\ge64m,\qquad(s+19w)^2\ge36m .
$$

These imply (4) by bounding the real projection by the complex modulus. For the second use $f=2D-\max(h,h_{(n+1)})$ in descending order for $1\le n<5$, and $f=2D-h$ for $n=5$. With $g=\sum(D-2c_j)f_j$, check

$$
 g\ge0,\qquad g^2\ge16D^2 N_1(f),\qquad g^2\ge36D^2 N_2(f).
$$

These imply (5). [angular.py](angular.py) verifies every sign by clearing denominators after $z=(j+(j+1)X)/(m(1+X))$ for $X\ge0$, $j=0,\ldots,m-1$, with $m=4$ for the squared comparisons and $m=1$ otherwise. All coefficients are nonnegative, with signs of $a+b\sqrt5$ decided by rational comparisons and squaring only after checking signs. Closed endpoints follow by continuity. Ties are covered, and this argument uses no angular sampling.

## 3. Proof of the joint comparison

Use primes on scalar profiles for $t$ derivatives. Define

$$
 B_d=-w_d/w_d',\qquad H_d=(\partial_d w_d)/w_d' .
$$

The scalar facts established in Sections 7–8 are

$$
\begin{gathered}
 w_d(0)=1,\quad w_d'(0)=-C_d,\quad B_d(0)=1/C_d,\quad
 4\sqrt2\le 1/C_d\le18,\quad -13\le\partial_d(1/C_d)<0,\\
 B_d>0,\quad B_d'<-1,\quad B_d''<0,\qquad
 H_d(0)=0,\quad H_d'>0,\quad H_d''\ge0,\quad H_d'''\ge0,\\
 0\le H_d(t)\le\min(1,9t/4).
\end{gathered} \tag{6}
$$

Here $H$ is Titov's $A$ in Section 2 of his proof. The third derivative sign is important for passing from convexity to (4).

**Transport.** Only in Section 3, $a$ denotes a ratio of slopes and $b$ a logarithmic scale shift. Use the zero scale-rate case of Titov's flow. With $D_s=d-s$, let $\dot g_s=H_{D_s}(g_s)$, $g_0(t)=t$ on $0\le t\le p$, $0\le s\le\Delta$. Then $t\le g_s(t)\le t+s<1-D_s$, so the flow exists with a positive gap to the boundary. Differentiation in $s$ gives $w_{D_s}(g_s(t))=w_d(t)$. In particular $g_s(0)=0$ and $g_s'(0)=C_d/C_{D_s}$. For $g=g_\Delta$ put $a=C_d/C_e$. We have $g_s'\ge1$, $g_s''\ge0$ and $g_s'''\ge0$. Indeed the last two variational equations, suppressing evaluation at $g_s$, are

$$
 \dot g_s''=H'g_s''+H''(g_s')^2,\qquad
 \dot g_s'''=H'g_s'''+3H''g_s'g_s''+H'''(g_s')^3 .
$$

Both start at zero. Thus

$$
 V=g(x)-a x,\qquad
 \frac{g(t)-at}{t^2}=\int_0^1(1-r)g''(rt)\,dr
$$

give a vector of type (4), including the continuous extension at zero. Write $P=W_\beta(V)$.

**Removing the unknown relative mean.** The identity $w_e''=w_e(1+B_e')/B_e^2<0$ implies the inverse $I_e$ is $1/C_e$-Lipschitz. Continue $w_e$ to negative inputs by $1-C_e t$. This extends the inverse to larger widths and preserves this Lipschitz bound. Define $f_b(t)=I_e(\exp(b)w_e(t))$ for $b\ge0$. Then $t-f_b(t)$ is nonnegative, nonincreasing and concave. To see this, $f_b$ flows in $b$ with velocity $-B_e$, continued at negative $t$ by $t-B_e(0)$. The velocity is negative, increasing and convex, including at the join by (6). Order is preserved and distances between ordered trajectories do not decrease. A convex combination of solutions is a supersolution for the combined initial point, so the flow map is convex. The negative linear extension permits every finite $b$.

Apply $I_e$ to both vectors after multiplication by $\max(\mu,\mu')\le1$. Let $S$ be the first transformed vector minus the second. Its norm is at most $\delta=E/C_e$. The following cases cover all ratios without clipping.

* If $\mu\ge\mu'$, put $b=\log(\mu/\mu')$. We have $S=g(x)-x'+U$ with $U=x'-f_b(x')$ of type (5) at $\gamma$. Write $M=L_\gamma(U)$. Since $L_\gamma(x')=0$, $L_\gamma(ax)\ge0$, (4) gives $M\le L_\gamma(S)-L_\gamma(V)$. By (5),

$$
 P\le W_\beta(S)+M/6,\qquad
 (1-13/24)P\le (W_\beta+L_\gamma/6)(S)
 \le\sqrt{7/12}\,\delta .
$$

The last norm uses orthogonality of the two tests. Consequently

$$
\begin{aligned}
 |a Z-Z'|&\le |T(S)|+|T(V)|+M\\
 &\le (2\sqrt2+\sqrt3)\delta+19P
 \le \left(2\sqrt2+\sqrt3+\frac{456}{11}\sqrt{7/12}\right)\delta <37\delta
\end{aligned}
$$

for $\delta>0$, and the weak bound holds at zero.

* If $\mu<\mu'$, put $b=\log(\mu'/\mu)$. Now $S=g(x)-x'-U$ where $U=g(x)-f_b(g(x))$. This is of type (5) at $\beta$, since a nonincreasing concave function composed with a convex function is concave and $g$ increases. We have $L_\beta(g(x))\le0$, $L_\beta(x')\ge0$, so $L_\beta(U)\le-L_\beta(S)\le\sqrt3\delta$. Further $P\le W_\beta(S)\le\delta/\sqrt2$ by (5). From $L_\beta(V)\le0$ and (4), $|T(V)|\le19P$. This proves the same weak bound.

Multiplying by $C_e$ proves (2), with no division by $p$, $q$ or $\Delta$. The sine estimate uses $|A e^{i\beta}-B e^{i\gamma}|^2=(A-B)^2+4AB\sin^2((\beta-\gamma)/2)$. The first unweighted estimate follows from $a-1\le 13\Delta/(4\sqrt2)<(5/2)\Delta$ for $\Delta>0$ by (6).

For the last bound of (3), replace $V$ by $V_0=g(x)-x$ and $a$ by one. By (6), $0\le V_0\le D_*=\min(\Delta,(\exp(9/4)-1)p\Delta)$ by Grönwall and convexity of the exponential on $[0,1]$. Thus $|T(V_0)|\le\sqrt2 D_*$ by subtracting $D_*/2$. The mean negative part of the $L_\gamma$ weight is below $1/4$ as in Titov's Section 3. At most two cosines exceed $1/2$, and two must be neighbors with sum at most $2\cos(\pi/5)$. Hence $L_\gamma(V_0)\ge-D_*/4$. In the first scale case $M\le\sqrt3\delta+D_*/4$, and the second case still gives $L_\beta(U)\le\sqrt3\delta$. Applying (5) proves the claim.

## 4. Data-only error certificate

A model is feasible for five measured widths $X$ with $\bar X=\langle X\rangle>0$ if for some unknown $m>0$

$$
 X=mY+\eta,\qquad \|\eta\|\le r_0+r_1 m,\qquad r_0\ge0,\quad 0\le r_1<1 .
$$

The scale $m$ is the ideal mean width in measurement units. Define

$$
 \widehat Y=X/\bar X,\quad s=\|\widehat Y-1\|,\quad
 r=\frac{r_0+r_1\bar X}{1-r_1},\qquad
 \rho=\frac{2r}{\sqrt3\,\bar X},\qquad \epsilon=2\rho .
$$

Taking means gives $m\le(\bar X+r_0)/(1-r_1)$, so $\|\eta\|\le r$. We use

$$
 \sqrt3/2\le w_d(t)\le1,\qquad
 \frac{p}{36\sqrt2}\le\|Y-1\|\le\frac{p}{4\sqrt3}. \tag{7}
$$

The profile bounds are proved in Section 8. In particular $\|Y\|\le2/\sqrt3$. Since $\widehat Y-Y=(\eta-\bar\eta Y)/\bar X$, splitting $\eta$ into its mean and centered part gives

$$
 \|\eta-\bar\eta Y\|\le\sqrt{1+\|Y-1\|^2}\|\eta\|=\|Y\|\,\|\eta\|.
$$

Thus $\|\widehat Y-Y\|\le\rho$. Every feasible squared projected spin is in

$$
 P_- = 4\sqrt3(s-\rho)_+\ \le p\le
 P_+ = \min(1,36\sqrt2(s+\rho)).
$$

An empty interval rules out feasibility. A nonempty interval is only a necessary condition.

**Theorem 2.** Any two feasible models, with possibly different gains, satisfy $E\le\epsilon$. Put

$$
 D=\min\left\{1,\frac{\epsilon}{kP_-^2(1+P_-/24)}\right\},\quad
 J=\min\left\{P_+D,\sqrt{\epsilon/k},\frac{\epsilon}{kP_-(1+P_-/24)}\right\}
$$

with terms dividing by zero omitted. By (1), $\Delta\le D$ and $p\Delta\le J$ for the larger-$d$ model. Consequently

$$
\begin{aligned}
 |C_dZ-C_eZ'| &\le37\epsilon,\qquad
 |\sin(\psi-\psi')|\le\min(1,333\epsilon/P_-),\\
 |p-q|\le |Z-Z'| &\le \min\{2P_+,666\epsilon+5J/2,\\
 &\qquad 18(2\sqrt2+\sqrt3)\epsilon+(\sqrt2+1/4)\min(D,(\exp(9/4)-1)J)\}.
\end{aligned} \tag{8}
$$

These are bounds on the diameter of a feasible set. Any feasible fit may serve as the reference if the true model satisfies the same budget. No assumption on which model has larger $d$ is needed to use (8). A bound $B$ on $|Z-Z'|$ also gives $|a^2-a'^2|\le B+D$ and $|b-b'|\le\min(\sqrt B,B/(2\sqrt{P_-}))$. When $P_->0$, $|\sin^2 i-\sin^2 i'|\le(B+D)/P_-$ by differentiating $p/(p+d)$ along a segment. For $P_-=0$ the direction and $d$ bounds can be vacuous. The joint amplitude still has a global modulus.

**Using a candidate fit.** The unknown gain can be eliminated exactly for any proposed $Y$. Put $A=\|Y\|^2-r_1^2>0$, $B=\langle XY\rangle+r_0r_1$ and $F=\|X\|^2-r_0^2$. Squaring the nonnegative sides gives $A m^2-2Bm+F\le0$. For $B>0$, feasibility is equivalent to $AF\le B^2$ and $m=B/A$ works. For $B\le0$, it is equivalent to $F<0$ because $m=0$ is excluded. This describes the set-valued inverse in the width model without any scale search. For a direct numerical localization, take a verified feasible fit and intersect the bounds above with the physical domain. For instance the true $d$ lies within $D$ of that fit's $d$ and its unweighted complex parameter lies in the disk in (8) about the fit. Section 5 supplies sufficient hypotheses for the physical model to belong to this set. Membership alone does not certify those hypotheses.

## 5. From a finite-width image to the budget

Here is one concrete measurement model. It concerns projected distributions of light in a resolved image, with no claim about recovering them from sparse visibility amplitudes. A fitted interferometric diameter can differ from a geometric width, as discussed by [Jia et al.](https://arxiv.org/abs/2405.08804).

Let $\Gamma$ be the ideal translated and rotated Kerr critical curve with unknown angular scale $\ell>0$ per unit mass. Its mean projected length is $m$. Assume the clean image is a probability law of a point $B$ coupled to a point $A$ of $\Gamma$ with

1. $|B-A|\le h$ almost surely, for a known thickness budget in image units,
2. $\Pr(A\in I)\ge\kappa |I|/\mathcal L$ for every arc $I$, where $\mathcal L$ is perimeter, $|I|$ is arclength, and $0<\kappa\le1$ is a certified coverage floor.

This allows direction-dependent broadening and nonuniform brightness. The observed projected CDF on each line is within $\nu$ in supremum norm of its clean counterpart. For example, replacing a fraction at most $\nu$ of the flux arbitrarily obeys that budget. Choose $\nu<\alpha<1/2$ and $\lambda\le1$ with $\kappa\lambda>\alpha+\nu$. Measure the difference of upper and lower quantiles $Q(1-\alpha)-Q(\alpha)$ with $Q(t)=\inf\{z:F(z)\ge t\}$. Allow another RMS width error at most $r_{\rm inst}$.

**Theorem 3.** The data satisfy the raw width error inequality in Section 4 with

$$
 r_0=2h+r_{\rm inst},\qquad r_1=\frac{81\pi^2}{64}\lambda^2 . \tag{9}
$$

Use (8) when $r_1<1$ and the observed mean is positive. Thus if $\alpha$ and $\nu$ are small at fixed coverage, the term charged for projection trimming is quadratic in $(\alpha+\nu)/\kappa$, by choosing $\lambda$ just above the threshold. If using the full support width of a clean image, only $2h+r_{\rm inst}$ is needed under the same coupling and coverage, with $r_1=0$.

**Proof.** The normal-angle parametrization in [Zhang and Cui, Section 2](https://github.com/DelicateNorman/kerr-five-diameters/blob/c682a678155b89e2e2f3b35845405de6db55d426/proof.md) gives the curvature radius at the supporting orbit of radius $r$ as

$$
 \mathcal R=\ell\frac{8[r(r^2-d)]^{3/2}}{3r^4-6dr^2-d^2}
 \frac{(r-1)^3+1-a^2}{(r-1)^3}\ge 8\ell/3 .
$$

Indeed multiply their $bX_r$ by $1/U'(r)$ from Section 7. The positive denominator is at most $3(r^2-d)^2$, and $r^{3/2}/\sqrt{r^2-d}\ge1$. All widths are at most $6\sqrt3\ell$ since $h_d(0)\le h_0(0)=3\sqrt3$. The perimeter of a smooth convex curve is the integral of its widths over $[0,\pi]$ (integrate the support plus its second derivative), so $\mathcal L\le 6\pi\sqrt3\ell$. Moreover $m\ge8\ell$ by (7) and $h_d(0)\ge2(1+\sqrt2)$ from Section 8.

For either support point take the arc of length $\lambda\mathcal L$ centered there. Projected loss at arclength $s$ from tangency is at most $s^2/(2\inf\mathcal R)$ by integrating the curvature bound twice. Every point of that arc is therefore within

$$
 \frac{3\lambda^2\mathcal L^2}{64\ell}\le\frac{81\pi^2}{128}\lambda^2 m
$$

of the extreme projection. Call the last quantity $u$. More than $\alpha+\nu$ clean mass lies within $h+u$ of each ideal extreme, and nothing lies beyond the $h$ extension on either side. Thus the lower quantile lies between the ideal lower endpoint minus $h$ and that endpoint plus $h+u$. The upper one lies between the upper endpoint minus $h+u$ and that endpoint plus $h$. For the upper-tail argument one may take left limits of CDFs at atoms. The width error is between $-2h-2u$ and $2h$ before instrument error, proving (9). For clean support widths, take arbitrarily short arcs. Thickness alone without coverage would allow a single bright patch and gives no such guarantee.

## 6. Optimal powers and indistinguishable observations

These are worst-case lower bounds for five width measurements, not for all the information in a full image. All examples allow unknown angular scale, so choose each ideal mean equal to one.

For fixed $d$ as $p\downarrow0$ the normalized expansion from Zhang and Cui reads

$$
 Y_j=1-\tfrac12 C_d p\cos(\phi_j-\beta)+O(p^2).
$$

* Fix distinct $d>e$ and take $q=p C_d/C_e$ at the same orientation. Then $E=O(p^2)$ and (1) gives $E=\Theta(p^2)$. Yet $\Delta$ is constant and $|Z-Z'|=\Theta(p)$ since $C_d>C_e$. No uniform Hölder exponent above $1/2$ for $Z$ is possible. Even locally, if $e$ stays fixed and $d=e+\Delta$ with $\Delta\downarrow0$, the same matching gives $E=\Theta(p^2\Delta)$ and $|Z-Z'|=\Theta(p\Delta)$. Indeed for small $p$ the normalized expansion in $C_d p$ is analytic with bounded parameter derivatives on a compact neighborhood of $e<1$. Its linear term is independent of $d$ at fixed $C_d p$. Apply the mean value theorem to the remaining terms and use (1).
* At common $d$ and $p=q$, vary the angle by $\delta=\beta-\gamma$ with $0<|\delta|\le1$. The cosine difference has RMS $\sqrt2|\sin(\delta/2)|$, and the angular derivative of the remainder is $O(p^2)$. Thus $E=\Theta(p|\sin(\delta/2)|)$, whereas $|C_d Z-C_e Z'|=2C_d p|\sin(\delta/2)|$.

Taking the midpoint of either pair as the observation produces identical data at RMS noise $E/2$ for two candidate truths. By the triangle inequality at least one estimation error is at least half their parameter distance, also for the angle metric $|\sin(\psi-\psi')|$ (half the unit-circle chord). Hence factors of orders $p^{-2}$ for $d$ and $p^{-1}$ for $Z$ and the direction cannot be improved in general. For these midpoint observations take $r_0=E/2,r_1=0$. The cutoff $P_-$ is of order $p$ for matched pairs, and also for the rotated pairs if $|\delta|$ is sufficiently small. This follows from (7) since $s-\rho\ge p/(36\sqrt2)-2\rho$. At $p=0$ the five normalized entries are all one.

### Indistinguishable thick images without instrument error

For either sequence let $Y^1,Y^2$ be its two ideal vectors and $E>0$ their distance. Set $X_j=\max(Y_j^1,Y_j^2)+E$. For each candidate build a clean image as follows. At each of its ten support points, one for each signed normal, place a uniform disk of radius $E/10$ centered a distance $(X_j-Y_j^i)/2$ outward along the normal. This distance lies between $E/2$ and $(1+\sqrt5)E/2$. Give each disk mass $2\alpha$ with $\alpha=E$ for sufficiently small $E$. Distribute the remaining mass uniformly along the ideal curve and convolve this part with a uniform disk of radius $E/10$.

Assign each disk to its support point and the remaining light to the underlying arclength points. This is a coupling with $h=2E$ and $\kappa=1/2$ once $20E\le1/2$. In the direction of each signed normal the corresponding disk lies beyond the entire projected background. All other disks lie below it for sufficiently small $E$. Indeed the loss at a support point with normal separated by $\omega\in[0,\pi]$ is at least $(8\ell/3)(1-\cos\omega)$ by integrating the curvature radius times $\sin\omega$ along the shorter normal arc. Here distinct signed normals are separated by at least $\pi/5$ and $\ell\ge1/(6\sqrt3)$ at unit mean. Hence the gap before the $O(E)$ shifts is uniformly positive.

In each tail the $\alpha$ trim cuts the extreme disk precisely at its projected center by symmetry and continuity. Both images therefore give the **same five trimmed widths** $X$. Take $\nu=r_{\rm inst}=0$ and $\lambda=3E$, giving $r_0=4E$, $r_1=O(E^2)$. The same powers are necessary even for diffuse emission when the trim is allowed to decrease with thickness. The construction makes no lower-bound claim for a fixed positive trim independent of $E$. This construction concerns allowed brightness distributions, without assuming an astrophysical emission mechanism.

## 7. Scalar certificate in rational coordinates

Here the local symbols $v,y,S,P,A$ are scalar chart variables, unrelated to angular tests or light distributions. In the notation of the problem, put

$$
 T=\sqrt{r(r^2-d)},\qquad
 U(r)=(r^3-3r^2+d(r+1))/(2T),\qquad
 h_d(u)=r(r^2+d)/T\quad\text{at }U(r)=u .
$$

Fix $d$ and $0<u=\sqrt t<\sqrt{1-d}$. The endpoint values of $U$ at 1 and 4 bracket both signs strictly, and

$$
 U'(r)=\frac{(r-1)(3r^4-6dr^2-d^2)}{4r(r^2-d)T}.
$$

The quartic is increasing for $r>1$. Hence both roots are simple on the increasing branch. At a root,

$$
 h_d(u)=\frac{2(T+ru)}{r-1},\qquad
 \partial_u h_d=\frac{2r}{r-1},\qquad
 \partial_d h_d=-\frac{r}{(r-1)T}.
$$

Indeed the first expression is stationary in $r$ at fixed $u,d$ by the root equation. These identities use the support construction in the [proposers' note, Sections 2–3](https://github.com/DelicateNorman/kerr-five-diameters/blob/c682a678155b89e2e2f3b35845405de6db55d426/proof.md).

Let $m=r_d(-u)$, $n=r_d(u)$, $R=r_d(0)$, $S=m+n$, $P=mn$, $s_r=T/r=\sqrt{r-d/r}$, and set

$$
 v=d/P,\qquad q=s_m s_n,\qquad y=q/S,\qquad
 \lambda=\frac{1}{(R-1)(R^2+d)}.
$$

In this section $P$ is the product of the two radii. Since $w_d'=-(n-m)/(2u(m-1)(n-1)h_d(0))<0$, direct differentiation gives $H=A-\lambda B$ with

$$
 A=\frac{u}{n-m}\left(\frac{n-1}{s_m}+\frac{m-1}{s_n}\right),\qquad
 B=\frac{u(m-1)(n-1)}{n-m}\left(h_d(-u)+h_d(u)\right).
$$

To eliminate the radicals put $E=s_m+s_n$. Then $E^2=S(1-v)+2q$, $s_n-s_m=(n-m)(1+v)/E$, $q^2=P(1+v)^2-vS^2$. At $r=m,n$ the root equations become

$$
 (S-3-v)r+vS-P(1-v)=\mp 2u s_r
$$

with minus for $m$. Subtracting gives $2uE=(n-m)(S-3-v)$, and adding gives $P(1-v^2)=vS(S-2)+(S-3-v)q$. Consequently

$$
\begin{aligned}
 N&=vy+2v+3y,\quad D=2v^2+(v-1)y^2+(1+v)y,\\
 S&=(1+v)N/D,\qquad P=(v+y^2)N^2/D^2,\\
 t&=(S-3-v)^2 S(1-v-2y)/(4(1+v)^2),\\
 A&=\frac{S-3-v}{2q}\left(\frac{S-q}{1+v}-1\right),\\
 B&=(S-3-v)\left(P-\frac{S-q}{1+v}\right)-2t .
\end{aligned}
$$

For the last identity use $h_d(\pm u)=2r(s_r\pm u)/(r-1)$ with the matching radius. Define

$$
\begin{aligned}
 F&=2v-4v^2-2v^3+(3-2v-v^2)y^2,\quad L=1-v+2y,\\
 J&=-F+(2v^2+8v-2)y+8y^2,\qquad Q=(1-v)y-2v.
\end{aligned}
$$

Here $F=D(S-3-v)>0$, $0<y\le(1-v)/2$, $0\le v<1$, and $D>0$. Simplification gives

$$
\begin{aligned}
 d&=v(v+y^2)N^2/D^2,\qquad
 t=(1-v-2y)NF^2/[4(1+v)D^3],\\
 A&=1-\frac{vLJ}{y(1+v)ND},\qquad
 B=\frac{LNFJ}{2(1+v)D^3},\\
 (m-1)(n-1)&=yLJ/D^2,\qquad
 1-d-t=\frac{QLJ^2}{4(1+v)D^3}.
\end{aligned} \tag{10}
$$

Thus $J,Q>0$, $v<1/5$ (use $y\le1/2$), $A\le1$, $B>0$. All formulae have continuous values at $t=0$.

### A third derivative test

[verify.py](verify.py) constructs the following polynomials directly from (10) with integer arithmetic. The rational change of variables is different from the two interval charts used by Titov. We need a global third derivative sign for the squared prefixes.

For rational functions in $(v,y)$ write $[a,b]=a_v b_y-a_y b_v$. Then

$$
 [d,t]=-\frac{N^2 FJW}{4(1+v)^2D^6},
$$

where

$$
\begin{aligned}
 W={}&4v^6+8v^5y^2+v^4y^4+24v^4-12v^3y^4+72v^3y^2\\
 &+30v^2y^4+48v^2y^2-12v^2+36vy^4+9y^4 .
\end{aligned}
$$

Put $G=FJW$. The derivative in $t$ at fixed $d$ is $\mathcal D f=[d,f]/[d,t]$. Write $d=d_n/d_d$ using (10). The certificate checks the Jacobian identity and forms integer polynomials by exact divisions,

$$
 B_2=NG^3\mathcal D^2 B,\qquad B_3=N^2G^5\mathcal D^3 B,\qquad A_3=N^4G^5\mathcal D^3 A .
$$

Its three sign tests on the domain are

$$
 W>0,\qquad -B_3\ge0,\qquad
 Z_3=\left(18(18d_d-7d_n)A_3-7d_n B_3 N^2\right)/v\ge0.
$$

The last polynomial division is exact, so the multiplied identity holds even at $v=0$. Since $G>0$, these give $B'''\le0$ and $A'''\ge(1/(18-7d)-1/18)B'''$. With $\lambda\ge1/(18-7d)$ from Section 8 it follows that $H'''\ge-B'''/18\ge0$. The second derivatives at zero are checked in Section 8.

### Domain and boundary junction

Let $v_*$ be the root of $\Phi(v)=v^4-6v^2+24v-3$ in $[0,1/5]$. The polynomial increases there and the root is between $1291/10000$ and $1292/10000$. Set $y_*=2v_* /(1-v_*)$. Then $296/1000<y_*<298/1000$. Substituting $y=2v/(1-v)$ in $J$ gives $2v\Phi(v)/(1-v)^2$. We claim $y>y_*$ throughout the physical set.

* For $v\ge v_*$ this follows from $Q>0$.
* For $v<v_*$ we have $J(v,y_*)<0$ since $J_v(v,y_*)>0$ on this interval (already $2y_*^2+8y_*-2>0$). The quadratic $J$ in $y$ is convex with $J(v,0)\le0$, so $J>0$ requires $y>y_*$.

In the rest of this section rectangle endpoints are **in thousandths**. On $[128,130]\times[296,298]$ the certificate checks $J_y>0$ and $5J_v-3J_y>0$. Thus physical points there have $y-y_*>(3/5)(v_*-v)$ for $v<v_*$ by integrating along the segment from the junction. For $v\ge v_*$ we have $y-y_*>2(v-v_*)$ by $Q>0$.

For each tested polynomial $Z=W,-B_3,Z_3$ substitute $y=2v/(1-v)$ and multiply by $(1-v)^{\deg_y Z}$. Divisibility by $\Phi$ proves $Z(v_*,y_*)=0$. The cone above is spanned by $u=(-5,3)$ and $w=(1,2)$. On the junction rectangle both directional derivatives of $W$ along these rays are strictly positive. For each of the other two polynomials the first derivatives along both rays vanish at the junction by the same divisibility test. Each of the four ordered second derivatives along these two rays is strictly positive on the rectangle. Integrating once for $W$ and twice for the others along the segment from the junction proves strict positivity at all physical points of the rectangle, since the segment direction is a nonzero nonnegative combination of the rays.

### Remaining rectangles and sign rule

The remaining rectangles are $[0,128]\times[296,298]$, $[130,200]\times[296,298]$ and $[0,200]\times[298,500]$. For a polynomial of bidegree $(n,m)$ on $[a,b]\times[c,h]$ check the coefficients after the substitution

$$
 v=\frac{a+bX}{1000(1+X)},\qquad y=\frac{c+hY}{1000(1+Y)}
$$

and multiplication by $[1000(1+X)]^n[1000(1+Y)]^m$. Nonnegative coefficients suffice for nonnegativity, including endpoints by continuity. Strictly positive coefficients suffice for strict positivity also on the boundary by the corresponding leading coefficients. The same rule in one variable is used below.

Discard a box only if $-J$ or $-Q$ passes the nonnegative test. Otherwise test $Z$ (strictly for $W$). On failure bisect the longer side at the integer floor of its midpoint, taking the first dimension on ties. The verifier fails if any required sign is unresolved. Its leaf counts outside the junction are

| Polynomial | Bidegree | Certified boxes | Excluded boxes |
|---|---|---:|---:|
| $W$ | $(6,4)$ | 11 | 5 |
| $-B_3$ | $(58,42)$ | 6 | 3 |
| $Z_3$ | $(63,48)$ | 6 | 3 |

## 8. Initial and endpoint inequalities

At zero projection $R$ runs from $3$ down to $1+\sqrt2$ as $d$ increases to one. Write

$$
\begin{aligned}
 d(R)&=R^2(3-R)/(R+1), &\lambda&=(R+1)/(4R^2(R-1)),\\
 B_0^*&=2R(R-1)(R^2-3)/(R+1),&
 \ell&=-(d B_0^*/dR)/(B_0^*\,d'(R)),\\
 K&=-\frac{11R^6-28R^5+5R^4+40R^3-15R^2-12R-9}{2(R^2-3)^3},&
 B_d'(0)&=2K-1.
\end{aligned}
$$

The expressions for $1/B_0^*$ and $K$ agree with Zhang and Cui's expansion. They are also checked directly in (10) and $\mathcal D B$ with $(v,y)=((3-R)/(R+1),(R-1)/(R+1))$. The formula for $\ell$ follows by differentiating $w_d'(0)=-1/B_0^*$ in $d$ since $w_d(0)=1$.

For reproducibility, these are the first seven base-point sign tests. Cancel removable factors first and apply the coefficient rule of Section 7 to the numerator and denominator, oriented with denominator positive at the left endpoint. Use four equal subintervals of $[2414/1000,3]$. Each of the following is strictly positive there after cancellation.

$$
\begin{gathered}
 \frac{\lambda-1/(18-7d)}{3-R},\quad
 \frac19-\frac{d\lambda/dR}{d'(R)},\quad
 \frac{18-B_0^*}{3-R},\quad -K,\quad \ell,\quad
 13+\frac{d B_0^*/dR}{d'(R)},\quad-\frac{dK/dR}{d'(R)} .
\end{gathered}
$$

Here $\ell$ denotes the initial derivative of $H$, not the physical scale in Section 5. Thus $1/C_d=B_0^*$ decreases from $18$ to $4\sqrt2$ with parameter derivative bounded below by $-13$. For the eighth base test, substitute $y=(1-v)/2$ into $-B_2$ and clear powers of two. Its coefficient test is strictly positive on $[0,172/1000]$, which contains $0\le v\le(3-(1+\sqrt2))/(2+\sqrt2)$. This gives $B''(0)<0$. Since $B'''\le0$ and $B'(0)=2K-1<-1$, the required signs follow throughout. Also $H(0)=0$ and the expansion $w_d(t)=1-C_d t+K C_d^2 t^2+O(t^3)$ gives $H''(0)=-2C_d\,\partial_d K>0$. This expansion follows from the displayed values of $B(0),B'(0)$ and $w'=-w/B$. Smoothness in $d,t$ at zero follows by the simple root and evenness. So $H''\ge0$ and $H'>0$.

Since $H=A-\lambda B\le1$, convexity gives $H(t)\le 9t/4$ if we verify

$$
 H(1-d)\le (1-d)(2+d^4/4) \tag{11}
$$

using the one-sided limit. The limit exists by convexity and the upper bound one. For $d\le1/2$ that upper bound suffices. For $d>1/2$, the quartic in $U'$ is negative at $r=1$. The increasing root branch therefore stays uniformly above one at this fixed $d$, even as $t\uparrow1-d$. Both radii have limits by monotonicity and boundedness. Thus $J$ stays positive and $Q=0$ at the limit. Substitution of $v=y/(y+2)$ into (10) gives

$$
 d=y^2(y+2)^2,\quad A=-\frac{(y+1)(y^3+3y^2+y-3)}{2y(y+2)^2},
 \quad B=2(y+1)(y^4+6y^3+12y^2+6y-3).
$$

Now $3/10<y<\sqrt2-1$. Since $d\lambda/dd\le1/9$ and $\lambda(1)=(\sqrt2-1)/4$ by continuity, we have

$$
 \lambda\ge y/4-7(1-d)/100.
$$

Indeed $(\sqrt2-1-y)/(1-d)=1/[(\sqrt2+1+y)(1+y)^2]\ge1/(4\sqrt2)$, and $1/9-1/(16\sqrt2)<7/100$. The final one-variable test checks positivity of

$$
 2+d^4/4-\frac{A-(y/4-7(1-d)/100)B}{1-d}
$$

after cancellation, on four equal subintervals of $[300/1000,415/1000]$. This proves (11) and finishes (6).

### Proof of (7)

Transporting to $e=0$ gives $w_d(t)=w_0(g_d(t))\ge w_0(1^-)=\sqrt3/2$, since the two limiting roots at $d=0$ are 1 and 4. We claim also $1-w_d(t)\le t/4$. By concavity it suffices to check the limiting endpoint $t=1-d$. For $d\le 2\sqrt3-3$ this follows already from $\sqrt3/2$.

For larger $d$, put $s=\sqrt{1-d}$. The limiting roots are $1\pm s+\sqrt{2(1\pm s)}$ with matching signs. Indeed, as in Titov's Section 6, squaring the endpoint equation gives $(r-1)^2$ times the two quadratic factors $(r-1\mp s)^2-2(1\pm s)$. The increasing crossing on the negative side stays above one because the quartic in $U'$ is negative at one. Both positive-branch quadratic roots just displayed are above one, while the other roots of the quadratics are below one. Order fixes the signs. At either displayed radius $h_d(\pm s)$ in the limit equals $z(z+2)$ with $z=\sqrt{2(1\pm s)}$ by substitution. Thus the limiting half-width is $2(1+\sqrt{1+\sqrt d})$.

Now $h_d(0)^2=8R^3/(R^2-1)$ decreases with $d$ and $\partial_d\log h_d(0)=-\lambda$. The endpoint at $d=1$ is $h_1(0)=2(1+\sqrt2)$. Since $\lambda=(R+1)/(4R^2(R-1))\le(\sqrt2-1)/4<1/9$,

$$
 \frac{h_1(0)}{h_d(0)}\ge1-(1-d)/9,\qquad
 \frac{1+\sqrt{1+\sqrt d}}{1+\sqrt2}\ge1-(1-d)/9 .
$$

The second follows by rationalizing the difference from one. The denominator multiplying $1-d$ in that rationalization is $(1+\sqrt2)(\sqrt2+\sqrt{1+\sqrt d})(1+\sqrt d)>9$ since $d>2\sqrt3-3>4/9$. Multiplying gives the claimed endpoint bound. Finally the range of the five $w_d$ values is at most $p/4$, their standard deviation at most $p/8$, and their mean at least $\sqrt3/2$. In the other direction $|w_d'|\ge C_d\ge1/18$ expands pair differences by at least that factor. The pairwise variance formula and $\operatorname{sd}(x)=p/(2\sqrt2)$ give the other side of (7) after division by $\mu\le1$.
