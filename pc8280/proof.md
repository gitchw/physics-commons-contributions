# First trough contact at fixed vorticity

## 1. Results and conventions

Let $k=2\pi/L$, let $H$ be the **conformal** mean depth, let $g>0$, and use the vorticity convention $\gamma=V_X-U_Y<0$. Measure lengths in $1/k$, velocities in $|\gamma|/k$, and relative mass flux in $|\gamma|/k^2$. Write

$$
h=kH,\qquad \nu=gk/\gamma^2,\qquad q=e^{-2h}.
$$

The dimensionless stream function has $\Delta\Psi=1$, $(U,V)=(\Psi_Y,-\Psi_X)$ in the moving frame, $\Psi=0$ at the bed $Y=0$ and $\Psi=m$ at the surface. Thus the sign in [CSV](README.md#references) is $\Upsilon=+1$. We take their $K_{+}^{>}$, the period-$2\pi$ branch with a crest at zero and **positive** laminar surface velocity

$$
\lambda=\frac{T+\sqrt{T^2+4T\nu}}2,\qquad T=\tanh h,\qquad
m_0=h\lambda-h^2/2 .
$$

This is the plus root of $\lambda^2\coth h=\lambda+\nu$. In both ranges below $0<\lambda<h$, so $U=Y-h+\lambda$ changes sign in the interior at bifurcation. Simultaneous reversal of the velocities and vorticity gives the reflected sign convention.

The parameter $b>0$ is defined by $b^2=Q-2\nu h$, where $U^2+V^2=Q-2\nu Y$ on the surface. To give a speed a definite meaning, choose the laboratory frame with zero spatial mean horizontal velocity on the bed. Then $c=-\langle U(\cdot,0)\rangle_X$. A change of uniform current adds the same constant to the laboratory fluid and wave speeds. All contact and stagnation tests use relative velocities.

**Theorem A (large finite depths).** There exist $h_0<\infty$ and $\nu_0>0$ such that for **every** $h>h_0$ and $0<\nu<\nu_0$, with $h,\nu$ fixed throughout continuation, the branch reaches alternative (A2) of CSV Theorem 5 at its first physical endpoint.

**Geometry.** $b$ and $c$ increase strictly and $m$ decreases strictly from bifurcation to first contact. There is one onset of overhang at $b_O$, followed by one first contact at $b_T$. At $b_T$ exactly one reflected pair per period touches above the trough, with quadratic tangency. Immediately beyond it there are two transverse double points per period on the continued conformal profiles. The entire arc has a uniform positive surface speed bound.

**Limiting speed.** Put

$$
 f(y)=2\sin(y)/y-\cos y,\quad M=\max_{[0,\pi]} f,\qquad B_{\ast}=\frac M{\sqrt{M^2-1}},
$$

with $f(0)=1$. Uniformly as $(\nu,q)\to(0,0)$,

$$
\begin{aligned}
 b_O&=\sqrt 2+O(\nu+q), & b_T&=B_{\ast}+O(\nu+q),\\
 c_T&=h-2+B_{\ast}+O(\nu+q), & c_T-c_0&=B_{\ast}-1+O(\nu+q),\\
 m_0-m_T&=(h-2)(B_{\ast}-1)+O(h(\nu+q)).
\end{aligned}
$$

Here $1.5211932<B_{\ast}<1.5211933$. In particular the speed has a finite limit at contact for each such fixed pair. The asymptotic expression describes the dependence of that limit on the pair.

**Interior flow.** Every nonflat physical wave through first contact has exactly two **interior** stagnation points per period, a nondegenerate center under the crest and a nondegenerate saddle under the trough.

**Critical layers.** In the conformal half-strip between the symmetry axes the zero set of horizontal velocity undergoes a reconnection at a unique $b_R$ between onset and contact. Its separation from onset is

$$
 b_R-b_O=\left(\frac{1}{8\sqrt 2}+o(1)\right)\nu^2 .
$$

The speed increment $c_R-c_O$ has the same leading term. At reconnection the vertical velocity is nonzero. Section 5 describes the arcs before and after reconnection.

**Theorem B (a neighborhood of depth two).** Using the validated estimates of [CH v2](README.md#references), there exists $\delta>0$ such that

$$
 |h-2|<\delta,\qquad 0<\nu<1/6+\delta
$$

imply the same first physical alternative (A2), with a strictly overhanging embedded wave before contact. With $s=m_0-m$ the first contact satisfies $1/10<s_T<1/5$. Throughout the arc the squared relative surface speed exceeds $0.66$ and the bed flow is strictly negative. Each nonflat wave through contact has a unique nondegenerate saddle on the interior trough axis, at least one center on the interior crest axis, and no interior stagnation off these axes. In the specified frame $1/(10h)<c_T-c_0<(1/5+\pi^2/6)/h$. No assertion of uniqueness of the touching pair or of monotone speed in Theorem B is needed.

These are sufficient regions. The neighborhood sizes are existential. Theorems A and B do not locate a phase boundary, prove the crest-corner alternative elsewhere or rule out later physical arcs after loss of injectivity.

## 2. A formulation with fixed shear

Write $Z=X+iY$ for the conformal map, with $X$ odd in $x$ and $Z(x+2\pi,\beta)=Z(x,\beta)+2\pi$. Use strip coordinates $(x,\beta)$ with $-h<\beta<0$, top height $\eta=h+w(x)$ and top abscissa $\xi=x+\mathcal H_h w$. Here $w$ is even of mean zero, the mean is denoted by brackets, and $\mathcal H_h$ maps $\cos nx$ to $\coth(nh)\sin nx$ for $n\ge1$ and kills constants. Put $D_q=\mathcal H_h\partial_x$ and

$$
 J=(1+D_q w)^2+w_x^2,\qquad
 R_q(w)=w+wD_q w-\tfrac12 D_q(w^2),\qquad
 p=m/h+h/2-[w^2]/(2h).
$$

The harmonic function $\zeta=\Psi-Y^2/2$ pulled back to the strip has bottom value zero and top value $m-\eta^2/2$. Its top normal derivative is the mean of that datum divided by $h$ plus $D_q$ applied to the datum. Since $Y_\beta=1+D_qw$ on top, $\Psi_\beta=p+R_q(w)$ there, in pullback notation. Thus the boundary equation is

$$
 F(w,p;b,\nu,q):=\frac{(p+R_q(w))^2}{2J}+\nu w-\frac{b^2}{2}=0. \tag{1}
$$

On the positive branch the top velocity is $\sqrt{b^2-2\nu w}\,(\xi_x,w_x)/\sqrt J$. The numerator $p+R_q$ keeps its initial sign wherever $J$ and the gap are positive. At the bed $\zeta_\beta=U X_x$, because $Y=0$ there and $X_x=Y_\beta$. Integrating and using the constant mean derivative of a harmonic function gives

$$
 c=h-p,\qquad m=hp-h^2/2+[w^2]/2,\qquad
 c-c_0=(m_0-m)/h+[w^2]/(2h). \tag{2}
$$

The speed mean uses the **physical** bed coordinate, whereas $[w^2]$ is the mean in $x$. There is a useful bound up to contact. In the right half-strip $X-x$ is harmonic, vanishes on both sides, has zero normal derivative on the bed and has positive outward derivative $-w'$ on the open top for a nonflat wave. The minimum principle and Hopf's lemma give $X-x>0$ in the interior and on the open top, with bottom corners already on the zero sides. Since $\xi\le\pi$, Parseval and $\coth(nh)>1$ give

$$
 [w^2]<[\left(\mathcal H_h w\right)^2]
 \le\frac1\pi\int_0^\pi(\pi-x)^2\,dx=\frac{\pi^2}{3}.
$$

For $q=0$ take $D_0=|\partial_x|$. The nonzero multiplier is $|n|(1+q^{|n|})/(1-q^{|n|})$. Its difference from $|n|$ is smoothing and analytic in $q$ near zero by absolute convergence with arbitrarily many polynomial weights on smaller disks. This removes all algebraic depth dependence from (1). The depth terms in (2) still matter.

We record how to recognize the CSV branch in what follows. Positive height, nonzero top derivative and continuation from flat water give a nonzero conformal derivative throughout the closed strip. Indeed the bed derivative is positive by Hopf's lemma, and the top winding number stays zero. Apply the argument principle over a period with vertical sides cancelling, or first move the contours slightly inward. CSV Theorem 1 then gives equivalence with their system. For $w_x<0$ on $(0,\pi)$, CSV Lemma 2 reduces embedding to $0<\xi<\pi$ there. Before first contact the conformal map is univalent (equivalently use the boundary degree on the periodic cylinder). At contact we take limits from embedded profiles. The interior remains univalent by the locally uniform limit theorem for univalent maps, and boundary velocities at the double point refer to separate regular traces.

In both proofs the constructed arc starts with the positive first cosine mode, is locally unique at fixed continuation parameter off the flat state, and that parameter strictly orders the arc. CSV Theorem 3(iii) identifies the initial germ. To see that the global continuation follows it all the way, first note that $C^{2,\alpha}$ proximity implies proximity in the once-weighted Fourier $\ell^1$ norm by Cauchy–Schwarz on second derivatives. The following regularity observation upgrades this to proximity in $C^{3,\alpha}$ for nearby CSV solutions. Thus local uniqueness applies to the CSV curve. It cannot leave the arc at an interior point, or reverse there by local injectivity of the analytic continuation (CSV Theorem 4, Remark 3 and the continuation described in their Figure 2). It cannot stay forever in a compact subarc with positive gap by the escape alternative of their Theorem 5. The arcs up to and including first contact are compact in the CSV topology as shown below. This identifies the first exit for the analytically continued branch, without a claim about other components of the solution set.

**Regularity observation.** Write $W^j$ for the Fourier algebra with weight $(1+|n|)^j$. On regular arcs as above, continuity of solutions in $W^1$ implies continuity in every $W^j$ locally at finite $h$. Here are details, following the bootstrap of CH Lemma 4.12. Write $N=p+R_q(w)$. For $w\in W^j$, $j\ge1$, one has $N'\in W^{j-1}$ continuously. Indeed the symmetrized product in $R_q$ has symbol $(d_l+d_n-d_{l+n})/2$ with $d_n=|n|\coth(|n|h)$ for $n\ne0$ and $d_0=0$. This symbol is bounded by $C(1+\min(|l|,|n|))$ by the triangle inequality and exponential tail. Multiplication by $(1+|l+n|)^j$ is therefore absorbed by the two input weights of order $j$. All constants are locally uniform in $h$.

Choose the periodic logarithm of the conformal derivative that is real on the bed. On the surface its real part $a$ satisfies

$$
 a'=N'/N+\nu w'/(b^2-2\nu w).
$$

This belongs continuously to $W^{j-1}$ by inversion in the Wiener algebra (higher integer weights follow by differentiation). The derivative of the imaginary part is obtained from $a'$ by the bounded multiplier $i\tanh(nh)$, by harmonic extension with zero normal derivative of the real part at the bed. Hence

$$
 w''=a'w'+(1+D_qw)\,\mathcal T_h a',\qquad
 (\mathcal T_h)_n=i\tanh(nh).
$$

The calculation first holds in distributions by taking interior limits of the logarithm. It gives continuity in $W^{j+1}$ and proves the claim by iteration. Nearby solutions have nonzero conformal derivative by the same winding argument. In particular the continuation and compactness tests just used apply even when the initial implicit function argument is in $W^1$.

## 3. Proof of Theorem A, continuation and geometry

### 3.1. Invertibility in the required variables

Use even real $C^{3,\alpha}$ functions of zero mean for $w$ and a real scalar $p$, with even $C^{2,\alpha}$ target, $0<\alpha<1$. Equation (1) is real analytic where $J>0$. At $\nu=q=0$, set $0\le A<1/2$ and take

$$
 Z_A(x)=x+\frac{4iAe^{-ix}}{1-Ae^{-ix}},\quad
 w_A=4\sum_{n\ge1} A^n\cos(nx),\quad
 b_A=\frac{1+A^2}{1-A^2},\quad p_A=2-b_A .
$$

These solve (1) by HW (5), (6), (19), (21), with the crest translated by $\pi$. We use the factor $1/2$ of HW (19) and §4. Before translation their shear parameter is $\Omega_A=1/p_A$ and their Bernoulli number is $\Omega_A^2 b_A^2/2$. Dividing their residual by $\Omega_A^2$ gives precisely (1) at this base point. Reversal and scaling of the velocity account for the positive branch.

For each $0<A<1/2$ the derivative **in $(w,p)$ at fixed $b$** is invertible. To check the change of variables, HW's holomorphic perturbations identify with arbitrary real even heights $v$ by the imaginary boundary trace. The real part is the Hilbert conjugate fixed by symmetry, so this is a bounded isomorphism including the imaginary constant mode. Translation by $\pi$ preserves parity. Now $R_0(w+d)=R_0(w)+d$ for every constant $d$, and $J$ is unchanged. Thus at zero gravity the derivative in $(\dot w,\dot p)$ is HW's full height derivative applied to $v=\dot w+\dot p$, up to the fixed positive factor above and translation. It is an isomorphism by HW (28), Lemma 6 and the conclusion following that lemma. This step retains the constant mode while fixing the physical shear. It does not continue a family at fixed $G=g/(kc_{\rm HW}^2)$ with changing $\Omega$.

### 3.2. The flat end and joining the arc

At flat water $p=b$. Linearizing (1) gives the constant $b\dot p$ and cosine multipliers

$$
 b+\nu-b^2 n\coth(nh)\quad(n\ge1).
$$

Near $(b,\nu,q)=(1,0,0)$ the complement of the first cosine is invertible. At the base point its nonconstant multipliers are $1-n$ for $n\ge2$. Their inverses gain one Hölder derivative, since after differentiation one has a Hilbert transform and a remainder with square-summable multiplier, hence an integrable convolution kernel. Nearby invertibility follows by openness.

Write $w=t\cos x+z$ with no first mode in $z$. Solve the complementary equations analytically for $(z,p)$ at fixed $(t,b,\nu,q)$. At $t=0$ this gives $(0,b)$ and the first $t$ derivatives vanish by diagonality. Divide the remaining first-mode equation by $t$ analytically. At zero it is $b+\nu-b^2\coth h=0$, with $b$ derivative $-1$ at the base point. This gives $b(t,\nu,q)$, starting at $\lambda$. Translation by $\pi$ makes $b,p,[w^2]$ even in $t$. For the exact solutions $t=4A$ and $b=1+t^2/8+O(t^4)$. Hence $b$ increases for small $t>0$ uniformly, and $p,[w^2]$ are analytic functions of $(b,\nu,q)$ right down to the bifurcation edge by solving for $t^2$.

Take a fixed $A_1$ strictly between the first contact amplitude below and $1/2$. On the remaining compact interval of positive amplitudes through $A_1$ apply §3.1 and the implicit function theorem with parameters $(b,\nu,q)$. The charts agree on overlaps after shrinking the parameter neighborhood. Explicitly, the compact graph of base zeros has a uniform uniqueness tube at fixed parameters, since two distinct zeros arbitrarily close to the graph over the same parameters would converge along a subsequence to the same base zero and violate its local uniqueness. A finite cover gives existence in this tube. A positive-amplitude overlap with the flat chart identifies the two families by the same argument.

On the base arc $p_b=-1$ and $[w_A^2]=8A^2/(1-A^2)=4(b_A-1)$. Therefore $p_b<-1/2$ and $|[w^2]_b|<5$ uniformly after shrinking. Equations (2) give $c_b>0$ and $m_b<0$ for $h>5$, including one-sided derivatives at bifurcation. These facts also show why retaining the mean correction in the flux is important.

### 3.3. The two surface events

The base top derivative is $((1+Ae^{-ix})/(1-Ae^{-ix}))^2$, never zero. In $0<x<\pi$,

$$
 \xi_A=x+\frac{4A\sin x}{1-2A\cos x+A^2},\qquad
 w_A'=\frac{-4A(1-A^2)\sin x}{(1-2A\cos x+A^2)^2}.
$$

Thus $w'<0$ in the open half-period with strict endpoint second derivatives throughout the perturbed nonflat arc. Use compact $C^2$ persistence away from flat water and $w/t\to\cos x$ in $C^2$ near it. Similarly $\xi>0$ on $(0,\pi]$ and $\xi_x>0$ in fixed collars of both axes. Height is positive for large $h$. Both $J$ and $b^2-2\nu w$ stay uniformly positive by compactness.

The sign of $\xi_A'$ is that of $(1-A^2)^2-4A^2\sin^2 x$. Its first zero is a quadratic minimum at $x=\pi/2$, $A=\sqrt2-1$, $b=\sqrt2$, with strictly negative $b$ derivative. Above this value there are exactly two simple zeros on the half-period. Applying the implicit function theorem to $(\xi_x,\xi_{xx})$ at onset gives the perturbed onset $b_O$. Strict convexity locally and compactness away from the double zero preserve the counts on the full arc.

Write $y=\pi-x$. Then

$$
 \pi-\xi_A(\pi-y)
 =\frac{2Ay}{1+2A\cos y+A^2}\left(\frac{1+A^2}{2A}-f(y)\right).
$$

The numerator of $f'$ after multiplication by $y^2$ is $N_f=(y^2-2)\sin y+2y\cos y$ with $N_f'=y^2\cos y$. Thus there is a unique interior maximizer $y_{\ast}$, in $(\pi/2,\pi)$, and $f''(y_{\ast})<0$. The contact amplitude is $A_{\ast}=M-\sqrt{M^2-1}$, strictly between $\sqrt2-1$ and $1/2$ (bounds in [check.py](check.py)). Its $b$ value is $B_{\ast}$. At the contact zero of $\pi-\xi$, the second $x$ derivative is positive and the $b$ derivative negative.

Apply the implicit function theorem to $(\pi-\xi,-\xi_x)$ there. The strict local minimum crosses zero with negative derivative. Outside this neighborhood no earlier contact can appear, by compactness and the positive endpoint derivatives, including the fixed zero at the trough itself. Consequently the first contact is unique up to symmetry and period, is quadratic since $w'\ne0$, and splits into two transverse intersections upon further continuation. To count the intersections, vertical monotonicity leaves only reflected pairs. For amplitudes close to contact $\xi$ remains below $2\pi$ on the half-period by compactness. Thus only the level $\xi=\pi$ can give such a pair. At each of the two new zeros both $\xi_x$ and $w_x$ are nonzero, so the reflected tangents are transverse. Negative $\xi_x$ alone only tests overhang.

Both event parameters are $C^1$ in $(\nu,q)$ at zero, giving the asserted error bounds. Evaluating (2) there proves the speed and flux formulas. This completes the geometric part of Theorem A without using a numerical continuation.

## 4. Interior stagnation on the deep branch

Write $u=U\circ Z$, $v=V\circ Z$ for the conformal pullbacks. Both are harmonic since the vorticity is constant. In the open right half-strip $v<0$ by the maximum principle. Its trace is negative on the open top and zero at both axes and the bed. On the axes $X_x=Y_\beta>0$ by nondegeneracy and continuity, $Y_x=X_\beta=0$. Hopf's lemma therefore gives $V_X<0$ on the interior crest axis and $V_X>0$ on the interior trough axis.

We need a uniform description of $u$ on a domain that grows with $h$. The function $u-(Y-h)$ has zero $\beta$ derivative on the bed, because $U_Y=1+V_X=1$ there. Thus, if $u_s$ denotes the top trace, then

$$
 u=\beta+E_D w+E_N(u_s-w), \tag{3}
$$

where $E_D$ and $E_N$ have the prescribed top traces and homogeneous Dirichlet and Neumann bottom conditions, respectively. The two extension terms are uniformly bounded by the maximum principle and even reflection for $E_N$. There is a fixed $K>0$ such that $u<0$ below and on $\beta=-K$, taking $h>K$.

On $[-K,0]$ the fields depend continuously in $C^2$ on the branch parameters including $q=0$, also after one $b$ differentiation away from the flat edge. Indeed for $n\ge1$ the respective extension multipliers are

$$
 \frac{e^{n\beta}-q^n e^{-n\beta}}{1-q^n},
 \qquad \frac{e^{n\beta}+q^n e^{-n\beta}}{1+q^n}.
$$

The Dirichlet datum has zero mean and the Neumann extension retains the constant. The differences from the half-plane multipliers, summed against bounded coefficients, tend to zero with all spatial derivatives by geometric decay, taking $|q|e^{2K}<1/2$. For the half-plane terms use the Poisson extension of $C^{2,\alpha}$ traces, whose mixed derivatives through order two extend continuously by the boundedness of the Hölder Hilbert transform. Near flat water one can use $t$ in place of $b$.

At $\nu=q=0$ the top horizontal velocity is $b_A\operatorname{Re}(Z_A')/|Z_A'|$. Simplifying the quotient and using the Poisson kernel gives the full limiting field

$$
 u_A(x,\beta)=\beta-b_A+2\frac{1-r^2}{1-2r\cos(2x)+r^2},
 \qquad r=A^2 e^{2\beta}. \tag{4}
$$

In particular on either axis this is $\beta+p_A+4r/(1-r)$, with $\beta$ derivative $1+8r/(1-r)^2\ge1$. By persistence on the compact collar both axes have positive $u_\beta$ there. Their top values are positive. Each has exactly one zero and there are no other interior stagnation points since $v<0$ in the half-strip.

At the zeros $\Psi_{XY}=0$ by reflection, $\Psi_{YY}=u_\beta/Y_\beta>0$ and $\Psi_{XX}=-V_X$ has the signs already proved. The strict minimum gives a center surrounded by small closed streamlines and the indefinite Hessian a saddle. This remains true at first contact. At the touching preimages $u=0$ but the two vertical traces have opposite nonzero signs.

## 5. Reconnection before contact

Here a critical layer is the zero set of the relative horizontal velocity $u$. A streamline is a level set of $\Psi$. Work on $0\le x\le\pi$, $-K\le\beta\le0$.

For $A$ bounded away from zero, (4) has exactly one horizontal minimum at each height, at $x=\pi/2$, with strict maxima at the axes. Indeed $u_{A,x}$ has the sign of $-\sin(2x)$ in the two open subintervals and all three critical points in $x$ are simple. On this compact range the same structure persists, with minimum location $x=l(\beta,b,\nu,q)$. Let $d(\beta)=u(l(\beta),\beta)$, suppressing parameters. At the base

$$
 d(\beta)=\beta-b_A+2\frac{1-r}{1+r},\quad
 d'=1-\frac{8r}{(1+r)^2},\quad
 d''=-\frac{16r(1-r)}{(1+r)^3}<0. \tag{5}
$$

The strict concavity persists by compactness since $d''=u_{\beta\beta}-u_{x\beta}^2/u_{xx}$ at the minimum. For the excluded small-amplitude interval, $u_\beta>0$ everywhere in the collar by proximity to flat flow, so there is a single regular arc joining the axes there.

Below onset $d(0)>0$ and $d(-K)<0$, giving one simple zero in height. Above onset $d(0)<0$. At base parameters and $b>\sqrt 2$ the maximum in height is strictly negative. In fact at $A=\sqrt2-1$ the maximum is zero at the top and (5) decreases strictly with $A$ at every fixed height. Compactness handles all $b$ exceeding the limiting onset by at least a fixed positive amount. It remains to examine a small neighborhood of onset.

At $b=b_O$ the top minimum is zero. At its vertical tangent $(U,V)=(0,-S)$ with $S=\sqrt{b^2-2\nu w}$. Differentiating Bernoulli tangentially gives $V V_Y=-\nu$ there, hence $U_X=-\nu/S$. Since $X_\beta=-w'=|Z'|$ and $Y_\beta=0$,

$$
 d'(0)=-\nu |Z'|/S . \tag{6}
$$

This identity holds at every nearby finite depth, even when $\nu$ is much smaller than $q$. At the limiting onset $|Z'|=1$, $S=\sqrt2$, $d''(0)=-\sqrt2$ and $d_b(0)=-2$ by $d(0)=2/b-b$ at the base.

Thus at the perturbed onset $d$ has a unique interior maximum at $\beta_m=-\nu/2+o(\nu)$ with value $\nu^2/(4\sqrt2)+o(\nu^2)$, by Taylor expansion of (6) and (5) at the top. For precision, the remainders here are joint as $(\nu,q)\to(0,0)$ with $\nu>0$. They use continuity of the curvature and the **exact factor $\nu$** in (6). For $0\le b-b_O\le\nu^2$ the maximum stays interior, since $d'(0)$ changes by $O(\nu^2)$ with bounded mixed derivative. The maximum value has derivative $d_b(\beta_m)=-2+o(1)$ on that interval. There is consequently exactly one zero of the maximum there and

$$
 b_R-b_O=\frac{\nu^2}{8\sqrt2}+o(\nu^2).
$$

Since $c_b=-p_b\to1$ uniformly near the limiting onset, the mean value theorem gives the same asymptotic for $c_R-c_O$. There is no second zero farther along. In a fixed small onset neighborhood all maximizing heights are close to zero by compactness at the limiting strict maximum, and $d_b$ is strictly negative there. Taking maxima preserves strict decrease with this uniform slope bound. Outside that neighborhood the strict base signs apply.

To see the resulting connections, at each strip height with $d<0$ there is one zero on each side of the minimum whose respective axial value is positive, and none on a side with negative axial value. Each axial value crosses zero just once going upward. At a simple zero of $d$ the two sides join. Thus below onset the arc connects the axes. At onset there is also an isolated top zero by (6). Between $b_O$ and $b_R$, two simple zeros of $d$ separate an axis-to-axis arc and a top-to-top arc. At $b_R$ they meet at a saddle of $u$ since $u_{xx}>0$ and $d''<0$, while $v<0$. Thereafter each axis connects to a top zero, through first contact in strip coordinates. This establishes Theorem A.

## 6. Proof of Theorem B

### 6.1. Extending a compact verified family

This proof uses CH v2 as a theorem with its proved intermediate estimates. It does not require any uniform nonzero derivative of the **contact time** with respect to flux. We specify all the input because uniformity as $\nu\downarrow0$ matters.

Use the CH normalization $\hat\gamma=-1$, $\hat g=\nu$, $\hat m=m$ in our units. At $h=2$, their Theorem 9.5, its proof, Lemmas 8.2–8.6 and Tables 1, 3 and 6 give the following compact rectangles in $(\nu,s)$, $s=m_0-m$.

| $\nu$ | embedded overhang witness $O$ | strict crossing witness $C$ |
|---|---:|---:|
| $[0,1/25]$ | $4/25$ | $1/5$ |
| $[1/25,1/10]$ | $3/20$ | $19/100$ |
| $[1/10,13/100]$ | $27/200$ | $17/100$ |
| $[13/100,3/20]$ | $117/1000$ | $3/20$ |
| $[3/20,1/6]$ | $1/10$ | $13/100$ |

Each rectangle runs from $s=0$ to $C$. The edge $\nu=0$ is covered by the **rescaled** cells in §8 and the proof of §9.3. It does not denote a physical wave at infinite vorticity. The ordinary derivative at fixed mass is invertible for $s>0$ in the CH spaces $\mathbb R\times W^1_{\rm even}\to\mathbb R\times W^0_{\rm even}$. This includes the reconstructed positive part of the local cells by (8.9). The profiles are nonflat for $s>0$, strictly vertically monotone with strict curvature signs at the axes, and satisfy $\xi>0$ on $(0,\pi]$ up to $C$. They are embedded through $O$, with $\min\xi_x<0$ there and $\max\xi>\pi$ at $C$. On all rectangles CH Table 6 yields

$$
 \eta\ge0.7294130,\qquad Q-2\nu\eta\ge0.6663537,\qquad J\ge0.001884480.
$$

We explain the perturbation at $s=0$ separately. In the $W^1$ setting take (1) multiplied by $2J$ with $p$ eliminated by (2), solving for $(Q,w)$ with the mean already fixed. This just eliminates the mean constraint of CH (3.10). At finite $h$ near two the operator depends analytically on $h$ by the multiplier formula. The flat branch has $Q=2\nu h+(m/h+h/2)^2$. As in §3.2 project away the first cosine, now using the constant equation to solve for $Q$ and the higher modes for the remainder of $w$. The higher multipliers at bifurcation are

$$
 2\lambda^2(\coth h-n\coth(nh)),\quad n\ge2,
$$

bounded away from zero with linear growth since $x\coth x$ increases strictly on $x>0$. The constant coefficient of the $Q$ derivative is $-1$. After division by the first cosine amplitude $t$ the mass derivative at bifurcation is $2(1-2\lambda\coth h)/h\ne0$. Thus $s=s(t,h,\nu)$ is analytic and even, and the local positive branch is unique. This argument works also at the auxiliary edge $\nu=0$.

In CH (8.8), $\epsilon=\sqrt{s}$ and the first cosine amplitude is $t=2\epsilon\widetilde V_1$. Their Table 3 gives $\widetilde V_1>0$ at $\epsilon=0$. By local uniqueness the coefficient of $t^2$ in $s$ at $h=2$ is therefore $1/(4\widetilde V_1(0)^2)>0$. It stays strictly positive in a neighborhood by continuity and compactness. This gives the common local parameter $\sqrt{s}$ and an overlap at positive $s$ with the ordinary implicit charts. In particular the flat-state singularity has not been passed over using ordinary invertibility.

For each rectangle apply the implicit function theorem on a compact part bounded away from $s=0$, matching the local positive arc on that overlap. The same compact graph uniqueness argument as in §3.2 gives an open neighborhood of the whole rectangle in $(h,\nu)$, maintaining the **given** closed $s$ interval. Equivalently take a finite cover of the graph, shrink to uniform uniqueness radii by compactness, and restrict the parameter perturbation so the local solutions on intersections are inside those radii. Adjacent rows give the same curve on common mass intervals wherever needed, by uniqueness near the flat state followed by ordinary local uniqueness. There are only five rows. Their neighborhoods cover a strip of the form in Theorem B, extending above $1/6$ via the last row.

### 6.2. Persistence of first contact and of interior stagnation

Shrink the strip so that $\eta>0.72$, $Q-2\nu\eta>0.66$ and $J>0$ throughout each perturbed rectangle. The regularity observation gives $C^2$ persistence and compactness in the CSV space. Near flat water the local expansion $w=t\cos x+O(t^2)$ also holds in $C^2$. For example, the bootstrap formula in §2 is analytic as a formula in $W^1$ for $w''$ and so upgrades the expansion by differentiating at $t=0$. Thus vertical monotonicity with strict endpoint curvatures persists by compactness off that edge and the expansion near it. The strict sign of $\xi$ away from zero and the two endpoint derivative signs persist in the same way. Embedding through $O$ is open here, using the endpoint derivative signs in collars and a positive gap from both symmetry lines on the remaining compact subinterval. The strict overhang and crossing witnesses persist.

On $O\le s\le C$ take the minimum of $\pi-\xi$ outside small fixed endpoint collars. The collars contain no interior zeros by symmetry and the strict endpoint signs. The minimum is continuous, positive at $O$ and negative at $C$. At its first zero there is an interior point with $\xi=\pi$, $\xi_x=0$, $w_x<0$ and hence a reflected second arc with the same vertical tangent. All earlier profiles are embedded. This proves $O<s_T<C$ without assuming that this minimizing point is unique or that the minimum varies monotonically. Both speed increment bounds follow from (2) and the variance bound in §2.

Finally, at $h=2$ we have

$$
 m_0=T+\sqrt{T^2+4T\nu}-2<0.22
$$

through $1/6$, using $\tanh 2<0.965$. Hence after shrinking the strip, $m\le m_0<0.23<0.72^2/2$. On the top $\zeta=m-\eta^2/2<0$ while $\zeta=0$ on the bed. The maximum principle and Hopf's lemma give $U<0$ everywhere on the bed. This works even for **positive** contact flux, where a negative-flux argument would not apply.

At both the crest and the trough $U>0$. Section 4's harmonic sign argument for $v$ gives absence of off-axis stagnation and $U_Y=1+V_X>1$ on the open trough axis. There is exactly one trough zero, a nondegenerate saddle. On the crest axis $U$ goes from negative to positive and is real analytic in the interior, so there is at least one isolated negative-to-positive crossing. There $\Psi$ has a strict minimum along the axis and $\Psi_{XX}=-V_X>0$. By reflection and local strict convexity in $X$ it is a strict planar minimum. It is isolated as a critical point because off-axis stagnation is excluded and axial zeros are isolated. Small regular surrounding level curves are closed (take the component around the minimum inside a disk with higher boundary values). This yields a center even without asserting a positive second vertical derivative there. The arguments hold through the first contact in strip coordinates and finish Theorem B.
