# Which bending directions realize the planar Aviles–Giga cost?

## 1. Statement

Let $\Omega$ be a bounded planar $C^2$ domain. Use the energy in [PC-10307](https://openrsi.foundation/openrsi-physics/commons/p/PC-010307/), with free traces,

$$
 F_\varepsilon(v)=\int_\Omega e_\varepsilon(v)\,dx,\qquad
 e_\varepsilon(v)=\varepsilon|D^2v|^2+\varepsilon^{-1}(1-|\nabla v|^2)^2
$$

for $v\in H^2(\Omega)$, and $+\infty$ otherwise. Unless a different norm is specified, convergence of potentials is strong in $W^{1,3}$. Let $u$ be a limit of a bounded-energy sequence. Write $p=\nabla u$. Then $|p|=1$ a.e. On its approximate half-ball jump set $S$, choose a measurable unit normal $n$ from the minus side to the plus side and let $t=n^\perp$ be its positive quarter turn. All statements on $S$ are understood up to length-null sets. The traces have the form

$$
 p^\pm=\pm\sigma a n+c t,\qquad
 \sigma\in\{-1,1\},\quad a>0,\qquad a^2+c^2=1 .
$$

Indeed, rescaling the curl equation gives equal tangential components. Define

$$
 j=\tfrac83 a^3,\qquad \lambda=j\,\mathcal H^1\!\llcorner S,\qquad
 P=\{x\in S:c=0\},\quad N=n\otimes n,\quad T=t\otimes t.
$$

Thus $P$ is the antipodal part, and $\lambda(\Omega)=J(u)$ in the question. For symmetric matrices write $A^{\otimes2}=A\otimes A$, the rank-one operator $B\mapsto(A:B)A$ with the Frobenius inner product. We observe the original bending term through its matrix of second moments

$$
 \mathcal B_\varepsilon(v)=\varepsilon (D^2v)^{\otimes2}\,dx.
$$

Its trace is exactly the bending measure. We impose no extra constraint on competitors.

**Theorem.**

1. Every finite subsequential energy measure limit $\mu$ on $\overline\Omega$ dominates $\lambda$ (extended by zero on the boundary). Sections 2–3 give a stronger lower bound. For example, if $y$ is the density relative to $\lambda$ of the limiting tangential bending obtained from $\mathcal B_\varepsilon$ in the sense specified below, then on $S\setminus P$

   $$
   \frac{d\mu}{d\lambda}\ \ge
   1+\frac{\sqrt{1+4y^2/C(c)^2}-1}{2}. \tag{1}
   $$

   Here and below derivatives mean densities of absolutely continuous parts. The finite constant $C(c)$ is locally bounded for $c\ne0$. One may use $C(c)=1+C_*|c|^{-3}$ with an absolute constant. There is also a bound for bending in the mixed entry and for the gradient values carrying the energy.

2. For any sequence with $F_\varepsilon(v_\varepsilon)\to J(u)$, every weak limit of $\mathcal B_\varepsilon$ on the closure is of the form

   $$
   \frac{\lambda}{2}
   \left(\theta N^{\otimes2}+(1-\theta)T^{\otimes2}\right),
   \qquad 0\le\theta\le1,\qquad
   \theta=1\quad\lambda\text{-a.e. on }S\setminus P. \tag{2}
   $$

   At non-antipodal jumps there is also a unique distribution of the gradient sampled by the energy. Conditionally at $x$ its probability law is

   $$
    r n+c t,\qquad
    \frac{2}{j}(a^2-r^2)\,\mathbf 1_{[-a,a]}(r)\,dr. \tag{3}
   $$

3. **Converse.** Given any one family realizing $J(u)$, every measurable choice in (2) is realized by another family at exactly that limiting cost. The same holds along a prescribed null sequence of parameters if the input is only available along it. The new potentials may be smooth in $\Omega$ and in $H^2(\Omega)$. No regularity of $S$ beyond the finite-energy structure theorem is assumed.

Sections 2–6 prove these assertions without using recent general recovery or entropy-concentration preprints. Section 7 supplies an explicit $p\notin BV_{\rm loc}$ with $\lambda(P)>0$ where the entire result applies unconditionally. For **every** state in PC-10307, the existence input in part 3 is supplied by [Peng–Wu (PW), Theorem 1](https://hexagonmath.org/pdf/2612.10003v1), subject to that preprint's validity. Their scalar result already gives the answer $J(u)$. Our additional conclusions concern the sharp lower bound with a defect and precisely which Hessian measures can attain the scalar cost. We make no claim that the spatial profiles themselves converge after rescaling.

## 2. Local limits and the classical square

Work along any bounded-energy subsequence $\varepsilon\downarrow0$, abbreviating

$$
 H=\sqrt\varepsilon D^2v_\varepsilon,\qquad
 B=(1-|\nabla v_\varepsilon|^2)/\sqrt\varepsilon,\qquad
 g=\nabla v_\varepsilon .
$$

Set $F_\varepsilon(v;A)=\int_A e_\varepsilon(v)\,dx$. We describe a precise convention for quadratic expressions at a jump. In fixed Cartesian coordinates take the vector $V=(H_{11},\sqrt2 H_{12},H_{22},B)$. Pass to a weakly convergent subsequence of the positive matrix measures

$$
 (x\mapsto(x,g(x)))_\#(V\otimes V\,dx)
 \quad\text{on}\quad \overline\Omega\times(\mathbb R^2\cup\{\infty\}),
$$

using the one-point compactification. Their projected trace converges to $\mu$. Disintegrate the limit with respect to $\mu$ (take the matrix density with respect to its trace, then disintegrate the trace). On the part absolutely continuous relative to $\lambda$, multiply by $d\mu/d\lambda$. Write $\langle\cdot\rangle$ for integration of quadratic expressions in $H,B$ against this matrix at $x$, allowing continuous coefficients in the gradient variable. In particular

$$
 X=n^THn,\quad Y=t^THt,\quad Z=n^THt,\quad
 y=\langle Y^2\rangle,\qquad
 m=\langle X^2+Y^2+2Z^2+B^2\rangle=\frac{d\mu}{d\lambda}.
$$

Rotations here are made **after** passage to measures. This defines $y$ even when $t$ is defined only on $S$. Positivity gives Cauchy–Schwarz and permits a component of zero squared norm to be dropped from products with bounded continuous coefficients. No trace of an approximating Hessian on $S$ is used.

For clarity we recall the inputs identifying the jump terms. In the notation of [De Lellis–Otto (DLO), Definition 1 and Theorem 1](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/JEMS.pdf), apply the theorem to the divergence-free field $p^\perp$. A smooth circle entropy $\Phi$ has angular derivative $b(\varphi)e_\varphi^\perp$ at $e_\varphi=(\cos\varphi,\sin\varphi)$, as seen by testing a smooth vortex away from its center. Extend it near the circle by $\Phi(e_\varphi)+(r-1)b(\varphi)e_\varphi$ and cut off inside and outside an annulus. Its derivative on the circle is $bI$. Since $D(g^\perp)$ is trace free, the divergence is bounded in modulus by $C\big|1-|g|^2\big|\,|D^2v_\varepsilon|$. This gives finite production in the limit for every such entropy. DLO gives rectifiability and the normal flux difference times length on $S$. The set $S$ is countably rectifiable up to a length-null set. Its vanishing mean oscillation conclusion off the rectifiable set excludes further jumps up to a length-null set, and equal traces give zero. In gradient variables we can therefore use any smooth flux whose divergence vanishes on smooth unit gradients, cutting it off away from the circle for the DLO statement. Only its values on the circle enter the jump formula.

In any fixed orthonormal positive frame write the components of $g$ as $(r,q)$. The classical Jin–Kohn flux, in the normalization of this problem, is

$$
 \Sigma(r,q)=\big(2r(1-q^2-r^2/3),-2q(1-r^2-q^2/3)\big).
$$

Its divergence is $2B(H_{11}-H_{22})$ in this frame. The polynomial passes to the distributional limit by strong $L^3$ convergence. Also $\det H\to0$ in distributions in $\Omega$, since in fixed coordinates

$$
 \det H=\varepsilon\big(\partial_1(v_1v_{22})-\partial_2(v_1v_{12})\big)
$$

with $v=v_\varepsilon$, and both primitives including the factor $\varepsilon$ are $O(\sqrt\varepsilon)$ in $L^1$. These identities follow by local smooth approximation. Thus the limiting interior measure of $|H|^2+B^2$ equals that of $(H_{11}-H_{22})^2+4H_{12}^2+B^2$, which dominates the absolute flux production. In the jump frame the signed flux difference is $\sigma j$. Taking a countable dense set of frames and passing by continuity in the pointwise densities proves $\mu\ge\lambda$ and finiteness of $\lambda$. Equivalently one may first compare densities with respect to length on each of countably many rectifiable pieces. These are the classical steps also used in [PC-10308, Sections 2–3](https://github.com/gitchw/physics-commons-contributions/blob/e77e6c5d853caa72e766f081ebeeec68346abefd/pc10308/proof.md).

In particular $\langle XY-Z^2\rangle=0$ and $2\langle B(X-Y)\rangle=\sigma$. Hence

$$
 d:=m-1=\langle(X-Y-\sigma B)^2+4Z^2\rangle . \tag{4}
$$

If the total energy tends to $\lambda(\Omega)$, there is no singular remainder or boundary mass. Then $d=0$, $Z=0$ and $X-Y=\sigma B$ in squared norm, $\langle XY\rangle=0$, and $\langle X^2+Y^2\rangle=\langle B^2\rangle=1/2$. This already yields the two possible axes in (2). The square alone cannot distinguish them.

## 3. Odd tests and the strict bound

Use a smooth compactly supported function $f(r,q)$ odd in $q$, vanishing near $q=0$. Write $W=1-r^2-q^2$. In a fixed frame define a flux by

$$
 \begin{aligned}
 A(r,q)&=2\int_0^r(1-z^2-q^2)f(z,q)\,dz,\\
 G'(r)&=
 \begin{cases}
 -A_q(r,\sqrt{1-r^2}) & |r|<1,\\
 0 & |r|\ge1 ,
 \end{cases}
 \qquad G(0)=0,\qquad
 D_f=\frac{A_q+G'}{W}.
 \end{aligned} \tag{5}
$$

Because $f$ vanishes on a strip about $q=0$, the definition makes $G'$ smooth across the endpoints. Evenness of $A_q$ makes the numerator vanish on **both** semicircles. Division in a smooth coordinate transverse to the circle extends $D_f$ smoothly. The numerator is bounded globally, so $D_f$ tends to zero at infinity. The flux $(A,G)$ is bounded with bounded derivatives. Its divergence on $g$ is

$$
 2 f(g) B H_{11}+D_f(g) B H_{12}.
$$

This is an entropy on unit gradients and both terms have limits in the preceding measure convention. The DLO formula in the jump frame gives

$$
 \frac{2}{j}\int_{-a}^a(a^2-r^2)f(r,c)\,dr
 =\sigma\langle 2 f B X+D_f B Z\rangle . \tag{6}
$$

Here the arguments of $f,D_f$ in brackets are the gradient coordinates in the chosen frame. To justify the frame and test choices simultaneously, take a countable dense set of rotations and countably many smooth tests dense in $C^2$ with supports in exhausting compact rectangles away from $q=0$ and their reflections. The jump formula before rotating uses the full normal flux difference. On each fixed support class the construction is continuous into the uniform norm for $f,D_f$ by (5), the transverse division estimate and the uniform tail bound. Rotations act continuously on the compactified coefficient space. This gives (6) off a common null set.

For $c\ne0$ choose $|f|\le1$ with $f(r,c)=1$ on $[-1,1]$. For example take a smooth compactly supported cutoff $0\le\chi\le1$ equal to one on $[-1,1]$, and put

$$
 f(r,q)=\chi(r)\,[\psi((q-c)/|c|)-\psi((q+c)/|c|)]
$$

for an even smooth bump $0\le\psi\le1$ supported in $(-1/2,1/2)$ with $\psi(0)=1$. Write $K(c)=\|D_f\|_\infty$ and $C(c)=1+K(c)/2$. In fact $K(c)\le 2C_*|c|^{-3}$ for fixed cutoffs. Differentiating twice in $q$ in (5) gives $|A_{qq}|\le C |c|^{-2}$, and this derivative vanishes for $|q|<|c|/2$. Hence $A_q$ as a function of $q^2$ is Lipschitz with constant at most $C|c|^{-3}$. Compare its value at $q^2$ to that at $1-r^2$ when $|r|\le1$, and to its zero value at $0$ when $|r|>1$, where $|W|\ge q^2$. This proves the bound. Now (6) has left side one. Expanding a square and using (4) gives

$$
 \begin{aligned}
 R&=\langle Y^2+2Z^2+(X-\sigma f B)^2+(1-f^2)B^2\rangle\\
  &=d+\sigma\langle D_f B Z\rangle
  \le d+\tfrac12 K(c)\sqrt{(1+d)d}
  \le C(c)\sqrt{(1+d)d}.
 \end{aligned} \tag{7}
$$

Since $R\ge y$, inversion gives (1), also with $R$ in place of $y$. In particular, along a subsequence realizing the finite liminf and giving the measures above, write $\mu=m\lambda+\mu_s$, $\mu_s\perp\lambda$. Then

$$
 \liminf_{\varepsilon\downarrow0}F_\varepsilon(v_\varepsilon)
 \ge J(u)+\mu_s(\overline\Omega)
 +\int_{S\setminus P}\frac{\sqrt{1+4y^2/C(c)^2}-1}{2}\,d\lambda .
$$

The same argument works locally by restriction of the limiting measure. This improvement depends on the sequence. A strict increase depending on the limit alone would contradict sharp recovery.

When $d=0$, $Y=Z=0$ in squared norm and $X=\sigma B$. Thus (2) has $\theta=1$ here. In particular, for any continuous gradient weight $h$, the integral of $h$ against the conditional trace can be computed by replacing $X$ with $\sigma B$ and dropping $Y,Z$ by positivity. The conditional energy law is now the probability measure $\nu$ acting by $h\mapsto2\langle hB^2\rangle$. Equation (6) for all odd tests shows that its odd part under $q\mapsto-q$ equals that of the probability in (3). In detail, on the open half-plane containing the chord the difference between $\nu$ and its reflection is the full law (3), by testing compact smooth functions there extended oddly. That law has mass one. Positivity forces all mass of $\nu$ onto that half-plane, with none on the axis or at infinity, proving (3).

## 4. A local replacement at an antipodal jump

Here is the construction needed for the converse. The elementary equal-cost cross-tie mechanism is known (see [Kohn, Section 3.1](https://math.nyu.edu/~kohn/papers/kohn-icm.pdf) and [Ignat–Monteil, Appendix C](https://people.maths.bris.ac.uk/~pi19745/Articles/symmetry_Bloch_wall.pdf)). We need to insert either direction into an arbitrary approximating potential, with a small total joining cost. A vertical shift of a flat fold alone need not switch back to the old field at the sides. A weak sawtooth gives the required switch.

Work in $Q=(-1,1)^2$ with coordinates $(x,y)$, normal first, after changing the overall sign if necessary. Write $\eta$ for the rescaled energy parameter. Suppose the old smooth potentials $U_\eta$ converge uniformly and strongly in $W^{1,4}(Q)$ to $U$, with bounded energy and

$$
 \|U-|x|\|_\infty\le s/4,\qquad
 \int_Q |\nabla U-p_0|^4\le s\alpha^2 . \tag{8}
$$

Here $p_0=(\operatorname{sgn}x,0)$ is the gradient of the flat fold. Use the following fixed parameters, sending $\eta$ to zero first,

$$
 0<\alpha<1/10,\quad w=\alpha^4,\quad
 \gamma=\sqrt{1-\alpha^2},\quad b=1-\gamma,\quad
 s=bw/16,\quad h=s/\alpha .
$$

We will modify only inside $Q$ and leave $U_\eta$ unchanged on a collar. The central rectangle is

$$
 D=\{|x|<w/16,\ |y|<1-4w\}.
$$

Use either of these core potentials, and the same taper and two end planes,

$$
 \begin{aligned}
 C_{\rm n}(x,y)&=|x|,\qquad
 C_{\rm t}(x,y)=\sqrt{x^2+\operatorname{dist}(y,s\mathbb Z)^2},\\
 M(x,y)&=\gamma|x|+\alpha\operatorname{dist}(y,h\mathbb Z),\\
 L_\pm(x,y)&=1-w\pm y .
 \end{aligned} \tag{9}
$$

All have unit gradient a.e. Let $C_\eta,M_\eta$ be smooth sharp approximations on the radius-two disk. For $C_{\rm n}$ use $\eta\log\cosh(x/\eta)$ directly. For $C_{\rm t}$ and $M$ apply [Conti–De Lellis, Theorem 1](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/Glim_MathAnn.pdf). At fixed scales, only finitely many cells meet the disk. The point cones have integrable inverse-radius Hessian and all interfaces have finite length. Thus the gradients are BV. These approximations converge uniformly on $\overline Q$ and strongly in $W^{1,4}(Q)$. Their energy measures tend to their own cubic measures on the disk by Section 2 and equality of masses.

The following estimates use absolute constants independent of $\alpha$.

* The normal core has cost $16/3$ in $Q$, and bending mass $8/3$ there in the normal direction. This follows by integrating $\operatorname{sech}^4$ on the rescaled line.
* For the other core, the walls $y=(k+1/2)s$ have jump size $s/\sqrt{x^2+s^2/4}$. Each costs over the entire line

$$
 \frac13\int_{\mathbb R}\frac{s^3}{(x^2+s^2/4)^{3/2}}\,dx=\frac83s. \tag{10}
$$

  The part with $|x|>w/16$ costs $O(s^3/w^2)$ per wall. Except for one point per wall the traces are non-antipodal, so Sections 2–3 force bending in the $y$ direction there. There are $2/s+O(1)$ walls through $\overline Q$ and $(2-8w)/s+O(1)$ through $D$. Thus either core has limiting upper energy at most $16/3+O(s)$ on $\overline Q$, and limiting lower bending in the selected direction at least $8/3-O(w+s+(s/w)^2)$ in $D$. Closed-set upper and open-set lower bounds suffice if an edge coincides with a wall.
* In $\overline Q\cap\{|x|\ge w/16\}$ the taper costs $O(\alpha^3(1+1/h))=O(\alpha^4/s)$ over the whole square. We will only use it for $|x|\le w/2$, so the actual bound is $O(w\alpha^4/s)=O(\alpha^2)$. Indeed the only walls there have jump size $2\alpha$ and length at most $w$. The large fold at $x=0$ must be excluded.

### Smooth joining and its error

For the maximum of two scalars use $v+\rho_\eta(u-v)$, where $\rho_\eta$ is the convolution of the positive part with an even smooth probability kernel supported on $[-\eta,\eta]$, obtained by scaling a fixed kernel positive in the interior. Use negation for the minimum. Each operation agrees with the exact one for gaps exceeding $\eta$, has error at most $\eta$, and differentiates to convex weights. Its second derivative in the difference is bounded by a constant times $\eta^{-1}$.

Shift the four leaves $C_\eta,M_\eta,L_+,L_-$ independently by constants uniform respectively on $[s,2s],[4s,5s],[0,s],[0,s]$. Take the smooth minimum of the four, combining the core and taper first, then the planes one by one. Finally take the smooth maximum with $U_\eta$, unshifted. Call the result $V_\eta$.

For sufficiently small $\eta$, uniformly in the shifts, the following properties hold with strict margins before smoothing.

* If $|x|\ge w/2$, the shifted taper is at most $|x|-8s+s/2+5s$ up to a vanishing error. If $|y|\ge1-w/2$, an end plane is at most $-w/2+s$. Consequently the old field is unchanged there.
* If $|x|\le w/16$, the shifted taper is at least $|x|+3s$ up to vanishing error, whereas the shifted core is at most $|x|+5s/2$. In $D$ both end planes are at least $3w$. The core is strictly above the old field throughout $Q$ by (8). Hence in $D$ the result is exactly the shifted smooth core.
* Any new leaf contributing to the result lies in $|x|\le w/2$. A contributing plane also requires $|y|\ge1-4w$, since for $|y|<1-4w$ both planes are well above the core in this strip. The taper contributes only in the closed band $w/16\le |x|\le w/2$.

To track join errors, let $v_i$ be the five leaves including $U_\eta$, with their shifts. There are nonnegative derivative weights $\omega_i$ summing to one. For $0<\tau<1$,

$$
 e_\eta(V_\eta)
 \le (1+\tau)\sum_i\omega_i e_\eta(v_i)
 +\frac{C_0}{\tau\eta}
 \sum_{i<k}\mathbf 1_{E_{ik}}\,\mathbf 1_{\{|v_i-v_k|\le C_0\eta\}}
          |\nabla v_i-\nabla v_k|^4. \tag{11}
$$

Here $E_{ik}$ may be taken to be the strip $|x|\le w/2$ intersected with $|y|\ge1-4w$ for pairs involving a plane, and the taper band for other pairs. The old–core pair can be omitted. To see this, use a kernel positive inside its support. At each binary operation there is one extra Hessian term, the second derivative of the smoothing times the tensor square of the child gradient difference. It propagates with a product of ancestor weights. A nonzero such term requires the two children to have values within $\eta$ and both to have positive weights. Each contributing descendant leaf differs in value from its child root by at most a fixed multiple of $\eta$ (the tree has fixed depth). Jensen bounds the squared gradient difference by a convex average of the pairwise squared differences between their contributing leaves. The same estimate for the potential follows from

$$
 1-\left|\sum_i\omega_i\nabla v_i\right|^2
 =\sum_i\omega_i(1-|\nabla v_i|^2)
  +\sum_{i<k}\omega_i\omega_k|\nabla v_i-\nabla v_k|^2.
$$

Two leaves with positive weights in the final output are close in value by the same tree argument. Squaring with Young's inequality gives (11) and the support restrictions just proved.

For each pair one can condition on all but one of its independent shifts. The contact probability is at most $2C_0\eta/s$. The leaves' gradients do not depend on the shifts. Thus the integrated error in (11), averaged over shifts, has upper limit at most

$$
 \frac{C}{\tau s}\big(w^2+w\alpha^4+s\alpha^2\big)
 \le \frac{C\alpha^2}{\tau}. \tag{12}
$$

Indeed the planes interact on area $O(w^2)$ with bounded limiting gradients. In the taper band the limiting core gradients are within $O(s/w)$ of $p_0$, the taper gradient within $O(\alpha)$, and (8) controls the old gradient. Strong $L^4$ convergence permits these estimates before division by the fixed $s$. Finally $\alpha^2/2\le b\le\alpha^2$ and $w=\alpha^4$. Choose shifts with error at most its average and take $\tau=\alpha$.

The old field has zero weight on $D$, and the taper term is small by the band estimate. With $e$ the selected coordinate unit vector, we have proved

$$
 \begin{aligned}
 \limsup_{\eta\to0} F_\eta(V_\eta;Q)
 &\le (1+\alpha)\limsup_{\eta\to0} F_\eta(U_\eta;Q\setminus D)
       +16/3+O(\alpha),\\
 \liminf_{\eta\to0}\int_D \eta\,|e^TD^2 V_\eta e|^2\,dx\,dy
 &\ge 8/3-O(\alpha).
 \end{aligned} \tag{13}
$$

The same lower estimate as in the second line holds for the integral of the well term on $D$, by the equal split of each core in Section 2. The first line counts the old energy only where it may survive. The modification has uniformly bounded value change on $Q$. The support, scale order and estimates hold for either sign of the physical fold by negating before and after the construction.

## 5. Covering the antipodal part

Suppose a family $u_\varepsilon\to u$ with energy tending to $\lambda(\Omega)$ is available. By smooth density in $H^2$ on the given domain we may smooth each member with changes tending to zero in $W^{1,3}$ and in the $L^2$ norms of the changes of $H,B$. At each fixed parameter this follows by the planar Sobolev embedding for the gradient. The family converges uniformly by Morrey's inequality. Its gradients converge strongly in $L^4$ because

$$
 \int_\Omega(1-|\nabla u_\varepsilon|^2)^2=O(\varepsilon),
$$

so the fourth-power norms converge to the norm of the weak limit. Energy measures converge to $\lambda$ on the closure by Section 2.

First prescribe one of the two axes on each part of a measurable partition $P=P_{\rm n}\cup P_{\rm t}$. Write $E(x)=N(x)$ on $P_{\rm n}$ and $E(x)=T(x)$ on $P_{\rm t}$. At $\lambda$-a.e. center $z$ in either set, take the square $Q_R=z+R(n,t)Q$ in its jump frame. Normalize by subtracting $u(z)$, dividing by $R$ and multiplying by $\sigma$. The normalized limiting potential converges as $R\downarrow0$ to $|x|$ in $W^{1,4}(Q)$ and uniformly. This follows from the approximate half-ball traces, bounded gradients and equicontinuity with value zero at the center. For fixed $R$, the normalized old family converges to that normalized limit in the same senses as $\varepsilon\downarrow0$. Energy and bending integrals on the physical square are $R$ times their normalized versions with $\eta=\varepsilon/R$.

Let $D_R$ be the image of $D$. For fixed $\alpha$ we may choose arbitrarily small $R<\alpha$ with $\overline Q_R\subset\Omega$, (8) valid and

$$
 \begin{aligned}
 |\lambda(Q_R)-(16/3)R|&\le\alpha R,\qquad
 \lambda(Q_R\setminus D_R)\le C\alpha R,\\
 \lambda(Q_R\setminus P_i)&\le\alpha R,\qquad
 \int_{Q_R\cap P_i}|E(x')-E(z)|\,d\lambda(x')\le\alpha R ,
 \end{aligned} \tag{14}
$$

where $z\in P_i$. To justify these choices, use rectifiable differentiation of $\lambda$ at the center. Its tangent measure under $R^{-1}$ mass scaling is $8/3$ times length on the tangent line, since on $P$ the jump size is two. Both rectangle boundaries meet this line in a length-null set and the omitted length in normalized coordinates is $8w$. Differentiation of the measurable label and of $E$ gives the last line (compare squares to enclosing balls). Radii where the actual boundaries have positive mass can be avoided since each family of dilated boundaries is disjoint. We can also require $\lambda(B_{10R}(z))\le C\lambda(Q_R)$ by the same tangent limit.

Choose finitely many of these squares with disjoint closures leaving $\lambda$-mass at most $\alpha$ of $P$ uncovered. For example, at each stage use enclosing balls of radius $2R$ avoiding all previous squares. By the $5r$ covering lemma a disjoint subfamily has fivefold balls covering the remaining eligible centers. The last doubling estimate gives a sum of square masses at least a fixed fraction of the remaining mass. Take a finite portion retaining half that bound and iterate. Infinite repetition with a positive uncovered mass would exceed $\lambda(\Omega)$. The sum of the chosen radii is bounded by $C\lambda(\Omega)$, and their total area by $C\alpha\lambda(\Omega)$.

In each square apply Section 4 with the chosen label. Use the old family elsewhere. All modifications agree with it on collars, so the result $v_{\varepsilon,\alpha}$ is a single smooth potential. For each fixed collection use (13), convergence of old energy on the selected sets, and (14). Writing $R_k$ for the radii gives

$$
 \limsup_{\varepsilon\to0}F_\varepsilon(v_{\varepsilon,\alpha})
 \le\lambda(\Omega)+C\alpha\sum_k R_k. \tag{15}
$$

In particular, one may choose for each $\alpha$ a threshold below which each square has energy at most $(16/3+C\alpha)R_k$ and at least $(8/3-C\alpha)R_k$ of bending along $E(z_k)$, by including a further error $\alpha R_k$. The value change is $O(\max_k R_k)$ by scaling. The gradient change tends to zero in $L^3$ in the diagonal limit by Hölder on the modified area and the uniform $L^4$ bounds from the energy. Empty collections require no change.

## 6. Identifying the prescribed weak limit

To see that the directional lower bounds suffice, first allow only binary labels. For a fixed square in the construction consider the positive matrix $B_k$ obtained by integrating $\mathcal B_\varepsilon(v_{\varepsilon,\alpha})$ over it. The trace upper bound needed here is **half** the leading energy. It follows directly from the core and the rest of the square. On $D_R$ the core is unaltered up to a constant, with bending and well masses each at least $(8/3-C\alpha)R$ by Section 4 and the scalar equal split for both cores. Hence the upper energy estimate implies

$$
 E(z_k):B_k E(z_k)\ge(8/3-C\alpha)R_k,\qquad
 \operatorname{tr} B_k\le(8/3+C\alpha)R_k.
$$

Here $B_k$ acts on symmetric matrices. Shrink the finite collection's threshold if needed. In an orthonormal basis starting with $E(z_k)$, the complementary diagonal sum is $O(\alpha R_k)$. Cauchy–Schwarz on the off-diagonal entries then gives

$$
 \left|B_k-\tfrac83 R_k E(z_k)^{\otimes2}\right|
 \le C\sqrt\alpha R_k . \tag{16}
$$

Test against a continuous tensor field on the closure, replacing it on each square by its center value at an error controlled by its modulus of continuity times the total mass. By (14), (16) and the uncovered mass bound, the contribution of all squares tends to $\frac12 E^{\otimes2}\lambda\llcorner P$ in the weak sense as $\alpha\downarrow0$. The estimates are uniform in the binary labeling. Along the diagonal the full bending measures have trace tending weakly to $\lambda/2$ by (15), the scalar lower bound and Section 2. The residual positive measures from outside the squares therefore have no limiting mass on $P$. On $S\setminus P$ the full limit is fixed by Section 3.

For a general measurable $\theta$, partition the closure into finitely many Borel sets of diameter at most $\alpha$. In each cell $L$ choose a measurable subset of $P\cap L$ of $\lambda$-mass $\int_{P\cap L}\theta\,d\lambda$. This is possible because $\lambda$ is atomless. Label this subset normal and the rest tangential. The resulting indicators converge weak-star in $L^\infty(\lambda\llcorner P)$ to $\theta$, first testing continuous functions by the cell diameters, then using their density in $L^1$. Thus the tensor targets converge to (2), including the measurable factors $N,T$. Use these binary labels at successive stages $\alpha\downarrow0$, with strictly decreasing parameter thresholds tending to zero and the above finite-stage errors. The estimates show convergence for the entire resulting family. This proves the converse.

## 7. An independent non-BV family with a positive-length antipodal set

In $B_2(0)$ put $u=\operatorname{dist}(\cdot,K\times\{0\})$. Construct $K$ starting from $[-1/2,1/2]$ and removing at stage $k\ge1$ the centered open gap of length

$$
 d_k=\frac{1}{4 k(k+1)2^{k-1}}
$$

from each of the $2^{k-1}$ remaining equal intervals. Denote the compact set after stage $M$ by $K_M$. The removed lengths sum to $1/4$, so $|K|=3/4$. The nested intervals shrink to zero length and each removal fits.

Write $(x,y)$ for the standard coordinates in this section. The potential is $\sqrt{y^2+\operatorname{dist}(x,K)^2}$. It has unit gradient a.e. On each complementary gap of length $d$ with midpoint $m_0$, one sees two cones meeting along $x=m_0$, with jump size $d/\sqrt{y^2+d^2/4}$. Off the axis and these bisectors the gradient is approximately continuous. Indeed at $x\in K$, $y\ne0$ the horizontal component tends uniformly to zero in essential supremum on shrinking balls and the vertical one to $\operatorname{sgn} y$. Outside the original interval the nearest point is an endpoint. On the axis at length-a.e. $x\in K$ the upper and lower traces are opposite vertical vectors, since the complement of $K$ occupies $o(r)$ of the horizontal interval of radius $r$ at density points. Off $K$ the axis is smooth except for the midpoints. Thus, up to null sets, $P=K\times\{0\}$ and $\lambda(P)=2$. By (10) the total bisector cost is at most $(8/3)(1/4)=2/3$.

On the segments $|y|<1/2$ the **linear** jump integrals equal $2d\operatorname{arsinh}(1/d)$. Their sum diverges since $2^{k-1}d_k=1/(4k(k+1))$ and $\log(1/d_k)\ge(k-1)\log 2$. Any finite collection of these segments admits disjoint narrow rectangles inside the gaps and inside a fixed compact subdisk. Integration by parts there bounds the variation below by the finite jump sum. This proves $\nabla u\notin BV_{\rm loc}$.

For $K_M$ the distance has BV gradient, by the finite cones and straight regions, and its cubic cost is $8|K_M|/3$ plus exactly the bisector costs of the retained gaps. The missing tail is bounded by $8/3$ times the tail of removed lengths. These costs converge to $J(u)$. The potentials converge uniformly by Hausdorff convergence and strongly in $W^{1,3}$ by stabilization of the nearest-point gradient a.e. Apply Conti–De Lellis to each finite stage and diagonalize, making the energy upper error and $W^{1,3}$ error at most $1/M$ at stage $M$. Section 2 gives the matching lower bound. Now Sections 4–6 realize every measurable mixture on $K\times\{0\}$, while Section 3 forces normal bending and the law (3) almost everywhere on the accumulating bisectors. Neither recent preprint is needed for this example.

## 8. General existence and scope

For the states in the problem, the two polynomial productions defining PW's class are finite by Section 2 using two frames at angles $0,\pi/4$. By the **density assertion** of [PW, Theorem 1](https://hexagonmath.org/pdf/2612.10003v1), there are unit-gradient potentials with BV gradients on neighborhoods of the closure converging uniformly and strongly in $W^{1,1}$, with cubic measures on the closure converging to $\lambda$. Unit lengths upgrade gradient convergence to $L^3$. Restrict to $\Omega$, apply the BV upper bound of Conti–De Lellis and diagonalize as in Section 7. The closed-domain masses bound the interior costs from above. This supplies the existence input for every state, conditional only on that density assertion beyond the classical inputs. PW also state the scalar conclusion directly. Their density proof is not verified here.

The lower bound and the transfer from one sharp recovery to all the measures in (2) do not assume PW or Tan–Wang–Wu. The result classifies second moments of the **full** Hessian at equality. It does not classify all gradient laws on $P$, nor assert uniqueness of microscopic wall shapes.
