# A logarithmic shell and its jump profile in a connected three-dimensional double well

## 1. Statement and normalization

Write $h=\hbar$, take the mass to be one, and put $K=-h^2\Delta/2$, $H=K+v$, $P={\bf1}_{(-\infty,\mu)}(H)$. All traces below are spatial, with spin already accounted for by the factor two. Our vector and its Thomas–Fermi coefficient are

$$
 X=(N,\mathcal E,T_s)=2\,\mathrm{Tr}\,(1,H,K)P,\qquad
 X_0=\frac{2}{(2\pi)^3}\int_{q<\mu}(1,q,|\xi|^2/2)\,dx\,dy\,dz\,d^3\xi,
 \qquad q=|\xi|^2/2+v.
$$

Here $\mathcal E$ is the sum of the occupied one-particle energies, including potential energy. There are no interaction or double-counting terms. All states strictly below $\mu$ are filled, even in an exactly degenerate multiplet. The entire eigenspace at $\mu$ is excluded. The kinetic trace is basis independent within each eigenspace. The limit is $h\downarrow0$ with $v$ and $\mu$ fixed, so $h^3 N\to N_0$ and $\mathcal E/N\to\mathcal E_0/N_0$. No inversion at fixed particle number is used.

Take any real $p>0$, relatively prime positive integers $a,b$, and $\mu>1$. Use

$$
 v=W(x)+(a^2 y^2+b^2 z^2)/2.
$$

The following inverse branches specify $W$ completely. Choose a smooth nondecreasing cutoff $\chi$ equal to zero up to $1/2$ and one from $3/4$ onwards. For example take $\chi(u)=s(4u-2)$ with $s(t)=g(t)/(g(t)+g(1-t))$, $g(t)=\exp(-1/t)$ for $t>0$ and zero otherwise. Define

$$
 D(u)=(1-\chi(u))e^{-1/u^p}
      +\chi(u)\left(\frac{2}{\sqrt{1-u}}-\frac{1}{\sqrt{2u}}\right),\quad
 F(u)=\sqrt{2u}+\int_0^u D(t)\,dt,\quad c=F(1).
$$

On $x\ge0$, set $W(c-F(u))=u$ for $0\le u\le1$, $W(c+\sqrt{2u})=u$ for $u\ge0$, and reflect evenly. The minima are at $\pm c$. The first branch has $x=4\sqrt{1-u}$ near zero in space, so $W=1-x^2/16$ there. At either minimum the deviation from the unit-frequency quadratic potential is flat to all orders, since the added integral in $F$ is flat at zero and the signed square-root coordinate has derivative one there. Thus $v$ is smooth, varies in all directions and has two centers. The allowed set at $\mu$ is connected and contains trajectories passing between the centers. The confining realization has escape threshold $+\infty$. Section 8 also gives a realization with finite escape threshold.

Let $A(E)$ be the action divided by $2\pi$ in **one** well for $0<E<1$,

$$
 A(E)=\frac1\pi\int_{W<E,\ x>0}\sqrt{2(E-W)}\,dx=E+f(E),\qquad
 f(E)=\frac{\sqrt 2}{\pi}\int_0^E \sqrt{E-u}\,D(u)\,du.
$$

Use $r=\mu-E$, $k(E)=A(E)/(2A'(E))$ and the strict sawtooth
$B(t)=\lceil t\rceil-t-1/2$. Put

$$
 \theta=\left\{\mu/h-(1+a+b)/2\right\},\qquad
 U(E)=2r\,(1,\mu,k(E)+r/2).
$$

Braces denote fractional part in $[0,1)$. Fix $e_*=1/4$. The following estimate is pointwise, uniform in the phase including all ties. Constants may depend on the fixed well, frequencies and a compact interval of $\mu$ in $(1,\infty)$.

**Theorem.** For some $\eta>0$,

$$
 X=h^{-3}X_0+\frac{2}{ab\,h^2}
 \int_0^{e_*} U(E)\,A'(E)\,B\big(\theta+f(E)/h\big)\,dE
 +O(h^{-2+\eta}). \tag{1}
$$

In particular the error is $O_M(h^{-2}L^{-M})$ for **every** fixed $M$, $L=\log(1/h)$. Section 6 proves existence of a power saving without optimizing its exponent. Changing $e_*$ to any fixed point of $(0,1/2)$ makes an $O(h^{-1})$ change on the right.

**Explicit profile.** Put $w=L^{-1/p}$, $u_\theta=(L+\log(1/(1-\theta)))^{-1/p}$ and $G(t)=\mu t-t^2/2$. Then

$$
 X=h^{-3}X_0+\frac{(4,4\mu,2\mu)}{ab\,h^2}
 \left[(1/2-\theta)G(w)+G(w)-G(u_\theta)\right]
 +O\left(h^{-2}w\,\frac{\log L}{L}\right). \tag{2}
$$

Thus the first shell scale in $T_s$ is $h^{-2}L^{-1/p}$ in the sense of a uniform upper bound attained in both signs along sequences. For fixed $\theta=t<1$, $h=\mu/(n+(1+a+b)/2+t)$ gives

$$
 \lim_{n\to\infty}\frac{h^2}{w}(T_s-h^{-3}T_{s,0})
 =\frac{2\mu^2}{ab}(1/2-t).
$$

The two choices $1/4,3/4$ suffice to exhibit opposite signs. For $1-\theta=h^\beta$ with $\beta>0$, the factor $1/2-t$ is replaced by $1/2-(1+\beta)^{-1/p}$. Such sequences exist by continuity on each period of $\mu/h$. A single discontinuous leading sawtooth would fail uniformly. The shell is $o(h^{-2})$ but exceeds the gradient scale $h^{-1}$ along the two fixed-phase sequences. Varying $p$ changes the logarithmic power while keeping the dimensions of the periodic families described below.

### Smooth reference

For precision about the convention, take the smooth part through the gradient term to be $h^{-3}X_0+h^{-1}X_2$. With $\delta$ the Dirac distribution, define

$$
 Q(\mu)=\frac{2}{24(2\pi)^3}\int \Delta v\,\delta(\mu-q)\,d^3x\,d^3\xi,
 \qquad X_2=(-Q',Q-\mu Q',-Q/2).
$$

This is the local smooth trace convention. Indeed for a fixed smooth spectral test the second integrated coefficient is $-\Delta v$ times the second test derivative divided by 24 [GW, (1.5)]. Applied distributionally in $\mu$ to $2\,\mathrm{Tr}(\mu-H)_+$, this gives $-Q$ at order $h^{-1}$. The coefficients are smooth at the regular energy considered here. Differentiate in $\mu$ for $N$ and use $\mathcal E=\mu N-2\,\mathrm{Tr}(\mu-H)_+$. Replacing $K$ by $\lambda K$ scales the two smooth Riesz coefficients by $\lambda^{-3/2}$ and $\lambda^{-1/2}$. Taking minus the derivative at one gives the stated kinetic coefficient. Equivalently these operations can first be made against smooth compactly supported tests of $\mu$, via the smooth symbol expansion. No sharp trace error has been differentiated. The residual after this smooth subtraction has the same estimates (1)–(2) with the TF term removed. The errors here do **not** isolate all smaller terms down to $h^{-1}$.

## 2. Geometry and elementary estimates

For $E>1$ write $J(E)$ for the action on the whole crossing orbit, with the same normalization. Inverting the two outer and two inner branches gives

$$
 J(E)=E+\frac{2\sqrt2}{\pi}\int_0^1
 \sqrt{E-u}\left((2u)^{-1/2}+D(u)\right)\,du.
$$

Consequently $J(1+)=2A(1-)$, $J'>0$, $J''<0$. Below the saddle $D'>0$ (the second cutoff branch is increasing and exceeds one throughout the transition). Thus

$$
 f''(E)=\frac1{\pi\sqrt2}\int_0^E D'(u)(E-u)^{-1/2}\,du>0.
$$

On either regular branch denote the action by $I$ and its inverse by $P_I$. The longitudinal frequency is $1/I'$. A trajectory on either regular branch with nontrivial transverse and longitudinal motions is periodic precisely at rational longitudinal frequency, since $a,b$ are integers. Each regular resonant split with both transverse actions positive has three angles and one free transverse action split on the five-dimensional energy surface. Its four-dimensional family includes the time direction. There are only countably many resonant longitudinal energies, by strict twist on each branch. Zero actions and the separatrix have measure zero too. In particular periodic points have Liouville measure zero. At $E=0$ the transverse family at each center has dimension three, and the longitudinal frequency meets 1 to infinite order. This is a degeneracy in the variation of frequency, distinct from spin and from the multiplicity of any individual transverse level.

For $E$ small, $F_0(E)=e^{-1/E^p}$ satisfies

$$
 C^{-1} E^{3(p+1)/2} F_0(E)\le f(E)\le C F_0(E),
 \qquad f''(E)\ge C^{-1} F_0(E).
 \tag{3}
$$

For the lower bounds integrate on $E-u$ between $E^{p+1}/4$ and $E^{p+1}/2$, where the exponential loses at most a constant factor. All fixed derivatives of $f$ are bounded by $F_0(E)$ times inverse powers of $E$, by moving derivatives onto $D$ in the convolution. Also $f'/f\ge1/E$ by convexity. Near 1 the only singularity in $I'$ is at most logarithmic, by integrating the inverse square root near the quadratic saddle. In particular each transition interval $|E-1|\le d$ has action width $O(d\log(2/d))$, using both branches with their respective multiplicities.

In the proof write $O_*(1)$ for a bound $C d^{-C'}$ with finite exponents independent of $h,d$, allowing different constants at different occurrences. We only use finitely many such estimates. Consider energies in

$$
 [d,1-d]\quad\text{or}\quad [1+d,\mu+\epsilon]
$$

for small $d$, with fixed small $\epsilon>0$. All estimates are allowed on slightly larger bands with $d/2$ in place of $d$. All needed fixed derivatives of $I,P_I$ and $I/(2I')$ are $O_*(1)$, since $I'$ is bounded below and the above integrals can be differentiated away from the critical energies. Polynomial losses will be absorbed by choosing $d$ a sufficiently small positive power of $h$.

## 3. Longitudinal spectrum with relative control at the bottom

Let $e_j$ be the exact longitudinal energies in increasing order from index 0, and $k_j$ the corresponding kinetic expectations. Below 1 group indices $2n,2n+1$ with $I=A$, above 1 use index $n$ with $I=J$. Set $t_n=h(n+1/2)$. On the regular bands we will use

$$
 |I(e_j)-t_n|=O_*(h^2),\qquad
 k_j=\frac{I(e_j)}{2I'(e_j)}+O_*(h^2).
 \tag{4}
$$

Crucially, on $d\le e_j\le e_*$ we have the stronger bound

$$
 |A(e_j)-t_n|\le h^2 O_*(1) f(e_j).
 \tag{5}
$$

Here and below $O_*(h^\nu)=h^\nu O_*(1)$. We will use the same convention for other positive factors. We prove these statements to keep track of the small displacement, including both members of each doublet.

### 3.1. Comparing negative indices

At a fixed regular energy $E$, use each allowed interval together with a short forbidden collar on either side. The ends of the allowed interval are simple turns. On these enlarged intervals make the increasing change $x=X(s)$ defined by matching the integrals of $\sqrt{2|W-E|}\,dx$ with those of $\sqrt{2|s^2/2-I(E)|}\,ds$ starting at the corresponding left turn. In the right collar use the right turn. The two allowed integrals agree across the whole interval by definition of $I$. In particular

$$
 (W(X)-E)X'^2=s^2/2-I(E).
$$

For Dirichlet endpoints the substitution $\psi(X(s))=\sqrt{X'(s)}\,z(s)$ in the quadratic form of $H_x-E$, $H_x=-h^2\partial_x^2/2+W$, gives exactly

$$
 \int\left(\tfrac{h^2}2 |z'|^2+
 (s^2/2-I(E)+h^2 R(s))|z|^2\right)ds,\qquad
 R=\tfrac12(\ell^2-\ell'),\quad \ell=X''/(2X').
 \tag{6}
$$

This invertible map preserves the number of negative directions. We give the uniformity details for the estimates
$\|R\|_\infty=O_*(1)$ and, at low energy, $\|R\|_\infty=O_*(1) f(E)$.

* On the physical side take collars of length $\rho=d^m$ with any sufficiently large fixed integer $m>p+5$. Turn slopes are bounded below by a constant times $\sqrt d$, and the turning points have at least comparable separation from one another. This follows at the minima and at the saddle from their nonzero quadratic terms and elsewhere from monotonicity. In a patch of radius $2\rho$ at a turn $x_0$, write $|W(x_0+t)-E|=|t|\,b(t)$ with $b$ smooth positive, using the integral of the signed derivative. The signed two-thirds power of the absolute integral from the turn is
  $t(\int_0^1 \sqrt{2u b(ut)}\,du)^{2/3}$. Its derivatives to any fixed order and the reciprocal of its first derivative have polynomial bounds in $1/d$ by $b\gtrsim\sqrt d$. For the latter bound one may differentiate the original integral before taking the limit at zero. The same calculation applies to the oscillator. Matched coordinates therefore extend smoothly across both turns. The images of the collars have lengths bounded below by powers of $d$, since their actions have such lower bounds and oscillator momenta are bounded. For the interior outside the patches, the distances in action from either turn are bounded below by powers of $d$, and the two momenta there are bounded below by powers of $d$ as well (including the crossing orbit over the saddle). Implicit differentiation gives the polynomial bounds for $X',1/X',X'',X'''$ throughout.
* To see the extra factor near a minimum, use the coordinate $r_0$ of signed square root of twice the potential, increasing through the right minimum. The physical coordinate is
  $x=c+r_0-\mathbf{1}_{r_0<0}\int_0^{r_0^2/2}D(u)\,du$.
  On the enlarged interval $r_0^2/2\le E+C\rho$. The last term and any of its fixed derivatives are $O_*(F_0(E))$ since $\rho E^{-p-1}=O(1)$. This estimate holds also at $r_0=0$ by flatness. For clarity, scale $r_0=\sqrt{2E}\,v_1$ and $s=\sqrt{2A(E)}\,v_2$. In these variables the matching uses the primitive of $\sqrt{|1-v^2|}$ with weight $dx/dr_0$ on the first side and constant weight $A(E)/E$ on the second. Both weights differ from one in $C^5$ by $O_*(F_0(E))$, using (3). Near either fixed turn $\pm1$ use the signed two-thirds power just displayed, and off the turns use the ordinary primitive. These maps depend Lipschitz continuously in $C^3$ on the weights on the respective patches, by the integral formula and inverse differentiation with derivatives bounded away from zero. Equivalently one can interpolate the weights linearly from one, preserving equality of total integrals. The weights stay uniformly positive and have bounded scaled derivatives on this low band. Thus $X(s)-(c+s)$ and its first three derivatives are $O_*(F_0(E))$, after undoing the scalings. Reflection gives the other well. Now (3) and (6) give the relative estimate.

Here are details justifying passage between enlarged intervals and whole-line counts. Outside the allowed intervals at distance at least $\rho/4$ the potential gap is bounded below by a power of $d$. For a crossing orbit this statement only concerns the exterior. The corresponding oscillator has the same property in its own collars, also for spectral thresholds shifted by $O_*(h^2)$ when $h$ is sufficiently small relative to $d$. In either case restriction to the enlarged Dirichlet intervals changes the counting inequalities by at most an **energy** tolerance

$$
 \varepsilon=\exp(-c_1 d^{C_1}/h)
$$

with fixed positive constants (which can be weakened). To verify this, multiply an eigenfunction of energy at most the threshold by an exponential weight $e^{\phi/h}$, with $\phi$ zero up to the first quarter of the forbidden collars, increasing through the next quarter with slope half the square root of a common lower bound on the gap, then constant. Integration by parts gives the weighted form identity with potential $W-e_j-|\phi'|^2/2$. Its negative part is bounded on the unweighted region. This bounds the tail norm and scaled derivative beyond half the collar by a polynomial loss times an exponentially small factor. Cut off in the last half. There are $O(1/h)$ eigenfunctions under consideration by comparison to a shifted quadratic lower bound. Cauchy–Schwarz therefore gives the same exponential estimate, after weakening constants, on their span for the norm and form errors. The min–max principle and extension by zero give both inequalities. The oscillator argument is identical. The gap and collar bounds also hold if the starting physical threshold is changed by $\varepsilon$ while the intervals are kept fixed.

More explicitly, for the lower bound on the physical count below $E$ use oscillator trial spaces below $I(E)-h^2\|R\|_\infty-2\varepsilon$, cut off and use (6). For the upper bound cut off the physical space below $E$ and apply (6) in reverse. A polynomial loss from the norm change is absorbed by enlarging $\varepsilon$. Thus this count lies between

$$
 m_I\,\#\{n\ge0:t_n<I(E)\pm(h^2\|R\|_\infty+C\varepsilon)\},
 \qquad m_A=2,\quad m_J=1,
$$

where the minus sign gives the lower bound. At the eigenvalue of index $j$, the strict count is $j$ and the count just above it is at least $j+1$. The lower inequality at the level and the upper inequality in the right limit trap $t_{\lfloor j/m_I\rfloor}$ within the indicated tolerance of $I(e_j)$. This proves the first estimate in (4). In the low band, $f(E)\gtrsim d^{3(p+1)/2}e^{-d^{-p}}$, so $\varepsilon$ is smaller than $h^2 f(E)$ for the choice of $d$ made below. This proves (5). The same count inequalities show that replacing exact by action-grid endpoints in a regular band costs $O(1)$ indices per endpoint. They also bound the total number discarded at $E<d$ or $|E-1|<d$ by $O(1+d\log(2/d)/h)$, by taking differences at the regular endpoints and using Section 2. No separate quantization rule at the separatrix is assumed.

### 3.2. Kinetic weights

At a regular energy $E=e_j$ let $P_x=\sqrt{2(E-W)}$ in an allowed interval. The time average of $E-W$ is $\kappa=I/(2I')$, since the time measure is proportional to $dx/P_x$. Solve

$$
 2(E-W)g'-W'g=E-W-\kappa
$$

by taking $g=P_x^{-1}\int_{x_-}^x(E-W-\kappa)\,dx/P_x$, with $x_-$ the left turn. The numerator vanishes also at the right turn. The two wells give the same average. At each end substitution of the factorization $|t|b(t)$ from Section 3.1 cancels the square root between numerator and denominator. In detail, writing the integral locally from the turn gives up to orientation the quotient of $\int_0^1 (E-W(x_0+ut)-\kappa)(2u b(ut))^{-1/2}du$ by $\sqrt{2 b(t)}$. This smooth expression extends into the collar and solves the equation there by differentiation, with the same orientation sign. Cut it off beyond half the collar. All derivatives through order three cost only powers of $1/d$.

The expectation of the commutator with the symmetrized generator $(g(-ih\partial_x)+(-ih\partial_x)g)/2$ gives, by integration by parts,

$$
 0=\left\langle 2(E-W)g'-W'g+\tfrac{h^2}4 g'''\right\rangle_j.
$$

The cutoff error is exponentially small by the weighted estimate, which also controls the potential energy in the exterior. Since $k_j=\langle E-W\rangle_j$, this proves the rest of (4).

## 4. Exact transverse filling and the smooth term

For one longitudinal state put $r_j=\mu-e_j>0$, $s_0=(a+b)/2$, $x_j=r_j/h-s_0$. The transverse excitation $m=a n_y+b n_z$ has multiplicity $d_m$ with generating function $1/((1-z^a)(1-z^b))$. Its pole at 1 gives

$$
 d_m=(m+s_0)/(ab)+\gamma_m,
$$

where $\gamma_m$ is periodic of mean zero because all other poles are simple nontrivial roots of unity by coprimality. Thus its partial sums are bounded and the sums weighted by $m+s_0$ are $O(1+m)$ up to index $m$. Each transverse energy $h(m+s_0)$ contributes half that value in transverse kinetic energy. For $m<x_j$ summation up to $\lceil x_j\rceil-1$ gives, including spin,

$$
 \begin{aligned}
 C_j&=2\sum d_m=\frac1{ab}\left(\frac{r_j^2}{h^2}+\frac{2r_j}{h}B(x_j)\right)+O(1),\\
 D_j&=2h\sum (m+s_0)d_m=\frac1{ab}\left(\frac{2r_j^3}{3h^2}+\frac{2r_j^2}{h}B(x_j)\right)+O(1).
 \end{aligned}
$$

These follow from summing the linear and quadratic polynomials, and are still valid for an empty sum since then $r_j=O(h)$. The exact vector contribution is $(C_j,e_j C_j+D_j,k_j C_j+D_j/2)$. Hence

$$
 X=\frac1{ab\,h^2}\sum_{e_j<\mu}
 (r_j^2,e_j r_j^2+2r_j^3/3,k_j r_j^2+r_j^3/3)
 +\frac1{ab\,h}\sum_{e_j<\mu} 2r_j(1,\mu,k_j+r_j/2)B(x_j)+O(h^{-1}).
 \tag{7}
$$

The first sum including its prefactor equals $h^{-3}X_0+O(h^{-1})$. We give the accuracy argument because a raw longitudinal counting bound here could mask the effect of interest.

Split the weights by a fixed smooth partition near $\mu$, supported for that piece strictly above the saddle. For the interior piece, the one-dimensional fixed smooth trace formula [GW, Theorem 2.1 and (1.3)–(1.5)] gives the phase integral with measure $dx\,d\xi_x/(2\pi h)$ and $O(h)$ error in the unscaled sum. For the kinetic insertion, write $k_j$ as $e_j-\langle W\rangle_j$. Multiplication on the left by $W$ multiplies the left symbol by $W(x)$ and the order-one-in-$h$ symbol of the smooth test is odd in $\xi_x$ by [GW, (2.8)–(2.10)]. One can cut off $W$ outside a fixed forbidden region by the weighted estimate. The hypotheses hold since $W$ is smooth with quadratic tails and the test is compactly supported after a harmless cutoff below zero.

On the piece at $\mu$, (4) holds with fixed constants. The weights with $r_+^2,r_+^3$ are $C^{1,1}$ in the whole-orbit action, extended by zero above the endpoint. Replacing the exact grid and kinetic averages costs $O(h)$ in the sum by (4). The midpoint rule gives another $O(h)$ in the sum, since the integral error per cell is $O(h^3)$. The classical measure in action is $dJ/h$ and its conditional kinetic average is $J/(2J')$, so the two pieces give precisely the same phase integral. Finally the transverse action triangle has area $r^2/(2ab)$ and integral of transverse energy $r^3/(3ab)$, verifying the normalization in (7).

## 5. The part away from the flat resonance

It remains to evaluate the second sum of (7). Normalize it for this section and the next by multiplying the sum itself by $h$ (its contribution to $X$ then has prefactor $1/(ab h^2)$). The discarded low and saddle windows cost $O(h+d\log(2/d))$, since $0\le k_j\le e_j$.

Set $b_h=(L/2)^{-1/p}$. On $[b_h,1-d]$ and $[1+d,\mu]$ replace $e_j$ by $P_I(t_n)$, initially keeping the jumps in mind. The ideal phase as a function of a continuous index $n$ is

$$
 Y(n)=\frac{\mu-P_I(h(n+1/2))}{h}-s_0.
$$

It has monotone derivative on each band. Equations (3) and Section 2 give
$|Y'|=O_*(1)$ and $|Y''|=h|I''|/(I')^3\ge c_2 d^{C_2}h^{3/2}$. Indeed $F_0(b_h)=h^{1/2}$ and $|J''|$ is bounded below up to the fixed upper endpoint. Here is a direct discrepancy argument for the unsmoothed cutoff.

For any subinterval of the indices and integer $1\le l\le H_0=\lfloor h^{-1/8}\rfloor$, remove the intervals where $(lY)'$ is within $\lambda=h^{3/4}$ of an integer. There are $O_*(l)$ such intervals and each has length at most $O_*(\lambda/(l h^{3/2}))$. The number of integers removed, including a unit margin, is $O_*(l+h^{-3/4})$. On each remaining interval the exponential sum of $\exp(2\pi i lY)$ is $O(1/\lambda)$. Indeed the phase increments $\Delta_n=lY(n+1)-lY(n)$ are monotone in one interval $[j+\lambda,j+1-\lambda]$. Telescope consecutive differences of the exponentials with multiplier $(e^{2\pi i\Delta_n}-1)^{-1}$, whose supremum and total variation there are $O(1/\lambda)$. Therefore

$$
 h\left|\sum_n e^{2\pi i lY(n)}\right|=O_*(h^{1/8})
$$

uniformly on all subintervals.

For completeness, convolve the indicator of a circular interval enlarged by $\tau=H_0^{-1/2}$ on both sides with the unit-mass Fejér kernel
$H_0^{-1}(\sin(\pi H_0 t)/\sin(\pi t))^2$. Its mass outside distance $\tau$ is $O(1/(H_0\tau))$ by integration. Thus on the original interval the convolution is at least $1-O(\tau)$. The nonconstant Fourier coefficients are bounded by $C/l$ at frequencies $1\le l<H_0$. Using the preceding sum bound, and the complement for the reverse inequality, gives

$$
 \left|h\,\#\{n:Y(n)\bmod1\in B_0\}-h\,\#\{n\}\,|B_0|\right|
 =O_*(h^{1/16})
$$

for any arc $B_0$, with any endpoint convention. This includes the estimate for atoms. Integrating interval indicators gives the same estimate for the mean-zero sawtooth. By (4), the actual phase differs by $O_*(h)$, which only costs $O_*(h^{1/16})$ more, using the arc estimate around the jump. The weight can be replaced by the smooth weight with $k_j=I/(2I')$ evaluated at the ideal energy, up to $O_*(h^2)$. Its supremum and total variation are $O_*(1)$, so partial summation yields $O_*(h^{1/16})$ for this entire normalized part, including both copies below the saddle.

## 6. Coherent low energies

For $d\le E_n=P_A(t_n)\le b_h$ we have
$Y(n)\equiv\theta+f(E_n)/h\pmod{1}$ since $E_n=h(n+1/2)-f(E_n)$. By (4)–(5), the exact phase for either member equals this modulo one with an error at most

$$
 O_*(h^2)\,f(E_n)/h.
$$

Indeed $e_j-E_n=O_*(h^2)f(e_j)$ by the inverse mean-value theorem and the two $f$ values are comparable by the derivative bound. This is the step at which absolute $O(h^2)$ quantization alone would be insufficient.

Write $z=f(E_n)/h$, so $0<z\le C h^{-1/2}$ on this band. Off jumps the replacement costs $O_*(h^{3/2})$ in the normalized sum. A jump can be crossed only if $|z-(j_0-\theta)|\le O_*(h^2)z$ for a **positive** integer $j_0$. For each such target, even an arbitrarily small positive one, the possible $E_n$ lie in an interval of length $O_*(h^2)$ since $(\log f)'\ge1/E$. The normalized grid mass in it is $O_*(h^2)+O(h)$. There are $O(h^{-1/2})$ targets. This proves a total $O_*(h^{1/2})$ bound for the jump errors, including equality.

After (4) the resulting normalized sum is a midpoint sum in $A$ with weight $U$. Its integrand has variation $O_*(h^{-1/2})$ since $z$ is monotone and traverses at most that many periods. The quadrature error is therefore $O_*(h^{1/2})$. Both copies give

$$
 2\int_d^{b_h} U(E) A'(E) B(\theta+f(E)/h)\,dE .
$$

Extending the lower end to zero costs $O(d)$. At the upper end, $f'$ is a positive constant times the integral of $D(u)/\sqrt{E-u}$, giving $f'(b_h)\gtrsim b_h^{(p+1)/2} h^{1/2}$. Integrate by parts with a bounded periodic primitive of $B$ and decreasing $1/f'$. The integral from $b_h$ to $e_*$ costs $O(h/f'(b_h))=O_*(h^{1/2})$, uniformly in $\theta$. The same argument bounds the integral between any two fixed positive low cutoffs by $O(h)$.

To spell out the choice of exponents, all normalized errors just proved are bounded by

$$
 C\left(d\log(2/d)+ h^{1/16} d^{-C_3}\right)
$$

for a finite $C_3$, provided $h d^{-C_4}$ is small for a finite $C_4$. To include the exponential estimates in this proviso, take $C_4>C_1+p+1$ and enlarge it for the finitely many collar, cutoff, norm and small-error comparisons. No unbounded derivative order is used. Choose $d=h^\alpha$ with $0<\alpha<1/[64(1+C_3+C_4)]$. For each fixed $p>0$ we have $d/b_h=e^{-\alpha L}(L/2)^{1/p}\to0$. Also $h d^{-C_4}\to0$ and $1/16-\alpha C_3>\alpha/2$. Thus $\eta=\alpha/2$ works, proving (1). The bound for every fixed $M>0$ follows from $h^\eta L^M\to0$.

## 7. Evaluating the transition

Fix a sufficiently large constant $K_0$ depending only on $p$ and split the integral of (1) at

$$
 w_-=(L+K_0\log L)^{-1/p},\qquad
 w_+=(L-K_0\log L)^{-1/p}.
$$

The part between these points costs $O(w\log L/L)$. Above $w_+$ the primitive argument of Section 6 gives $O(h/f'(w_+))$ which is $O(w/L)$ by the lower bound $f'(E)\gtrsim E^{(p+1)/2}e^{-1/E^p}$. Below $w_-$ we have $0<f/h=O(L^{-K_0})$ except at zero. There $A'=1+O(h L^C)$ and $k(E)=E/2+O(h L^C)$ by Section 2. Thus the integrand may use

$$
 U(E)A'(E)=(\mu-E)(2,2\mu,\mu)+O(h L^C),\qquad
 B(\theta+f/h)=1/2-\theta+{\bf1}_{f/h>1-\theta}+O(L^{-K_0})
$$

almost everywhere. Equality at the positive threshold affects a null set of the integral. Replacing the upper limit for this bounded expression (the step and constant only) by $w$ costs $O(w\log L/L)$.

Write $q_0=L+\log(1/(1-\theta))$. By (3) the unique crossing $f(E)=e^{-q_0}$ occurs at
$E=q_0^{-1/p}(1+O(\log q_0/q_0))$. Indeed $\log(1/f(E))=E^{-p}+O(\log(1/E))$ first gives comparability and then the displayed estimate. This is within $O(w\log L/L)$ of $u_\theta$ even when $\theta$ is arbitrarily close to one, because $q_0\ge L$. Clipping at $w$ does not increase the error. Integrating now gives (2).

## 8. A finite escape threshold

For a fixed upper bound $M>\mu$ choose a smooth nondecreasing $\Phi$ equal to the identity up to $M+1$ and constant $V_\infty>M+1$ beyond $M+3$, for example by integrating $1-s((t-M-1)/2)$ from zero to the argument. Put $\widetilde v=\Phi(v)$. This is constant outside a compact set, has essential spectrum starting at $V_\infty$ by compactness of the localized resolvent perturbation, and has precisely the same classical sublevel region up to $M$. The following comparison transfers (1)–(2) without assuming a gap at $\mu$.

Let $H_1,H_2$ be the two operators in either order. For energies up to $M$, their normalized eigenfunctions have exponentially small norm and scaled gradient in a fixed forbidden collar inside the common region and beyond it, by the weighted identity in Section 3.1 in three dimensions. Their number is $O(h^{-3})$ by Neumann bracketing with a large box and the elementary box count. Multiply by a smooth cutoff $\zeta$ supported in the common region and equal to one through the inner portion of the collar. For $H_1\psi=e\psi$, $e<\mu$, we have

$$
 \|(H_2-e)\zeta\psi\|\le C e^{-c_3/h}.
$$

Take $\delta_h=e^{-c_3/(3h)}$ and let $P_2^+$ be the spectral projection of $H_2$ below $\mu+\delta_h$. The spectral theorem gives an exponentially small bound on $(1-P_2^+)\zeta\psi$ both in norm and in the $H_2^{1/2}$ norm, since $(1+\sqrt t)/(t-e)\le C/\delta_h$ on the omitted spectrum. The map $\psi\mapsto P_2^+\zeta\psi$ takes the occupied basis to vectors with Gram matrix exponentially close to the identity in norm, even after the polynomial dimension factor. Their kinetic and total energy forms agree with the original ones up to exponentially small errors, by the common support of the cutoff, positivity $K\le H_i$, and the same estimates. Orthonormalizing by the inverse square root of the Gram matrix changes these sums only exponentially little. All three forms are nonnegative. Thus componentwise $X_1(\mu)\le X_2(\mu+\delta_h)+O(e^{-c_4/h})$ for some $c_4>0$. Interchange roles with lower threshold $\mu-\delta_h$ to sandwich the capped answer by the confining ones.

Here is why even exponentially close levels do not spoil this comparison. The TF coefficient is locally Lipschitz in $\mu$. In (1) a phase perturbation $\pm\delta_h/h$ changes the integrand away from jumps by $O(\delta_h/h)$, in addition to a smooth weight change. Ignore $[0,d]$ at cost $O(d)$. On $[d,e_*]$ the derivative $f'$ is bounded below by a power of $d$ times $\exp(-1/d^p)$. There are $O(1/h)$ possible jumps and the preimage length per jump is at most $2\delta_h/f'(d)$. Their total cost is smaller than any power of $h$ for the preceding choice of $\alpha$ (shrink it so $\alpha p<1$). The use of $\theta$ modulo one is harmless by periodicity. This proves the transfer. The cap does not change the smooth coefficients either. All statements about transverse quantum labels refer to the confining model. No exact separability of the capped operator is assumed.

## 9. Relation to prior work and scope

* [Physics Commons PC-7709](https://openrsi.foundation/openrsi-physics/commons/p/PC-007709/) asks for a sharp kinetic sum at fixed chemical potential. [Burke, p. 4](https://arxiv.org/pdf/2202.05361) emphasizes multiple indices and degeneracies. [Okun, Cancio and Burke, Sec. II](https://arxiv.org/pdf/2304.11115) treat free transverse directions in the slab. Here discrete transverse multiplicities produce a strict sawtooth and there is a crossing orbit over an internal saddle.
* (GW) [Guillemin and Wang](https://arxiv.org/pdf/0905.0919), (1.3)–(1.5) and Theorem 2.1, supply the smooth test input. The sharp part in this proof uses a separate sum estimate. For context on one-dimensional averages and quantization see [Yafaev](https://arxiv.org/pdf/1009.1378) and [the multiwell discussion](https://arxiv.org/pdf/1611.04107). Sections 3–6 prove the estimates used here, including the relative shift at the minimum.
* Separation and lattice estimates have precedents such as [Lapointe on Liouville tori](https://arxiv.org/abs/0903.2518). [Taylor, Theorem A and Appendix B](https://ems.press/journals/jst/articles/14297847) already shows that an infinitely flat perturbation can preclude any power improvement of a little-oh Weyl remainder on compact manifolds. The no-power phenomenon alone is therefore not claimed as new. The contribution here is the uniform action integral and resolved logarithmic profile for the sharp, kinetically weighted three-dimensional Schrödinger problem, including the two-well and finite-threshold estimates.
* These wells have integrable dynamics in the occupied region. The result does not give a general rule for finite-type resonances, mixed or chaotic motion, or general bifurcations. The profile can vanish at special phases. No claim of a pointwise lower bound at every $h$, or a full expansion through all smaller gradient-scale terms, is made.
