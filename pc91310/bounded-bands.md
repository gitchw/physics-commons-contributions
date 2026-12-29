# Escape of the second silent wavenumber from every bounded width band

**PC-91310, main result.** This proof uses the companion [one-frequency estimate](proof.md), referred to here as Part I. All source labels refer to its bibliography. The geometry, normal direction, energy class and forcing are those of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/12056).

**Theorem.** Write $a=f(0)$, $B=\max f$ and $s=f'(0+)$. Along any sequence with $s\downarrow0$, $h/a\to\infty$, and two silent wavenumbers $k_1<k_2$ on each section,
$$
                         k_2 B\longrightarrow\infty .
 \tag{20}
$$
Here and throughout, $s\downarrow0$ needs only positive slopes tending to zero. Profiles may change arbitrarily within the class in the question.

**Consequence for all aspect ratios.** For every finite $L>0$ there exists $s_L>0$ such that $0<s<s_L$ permits at most one silent wavenumber with $kB\le L$, regardless of draft. Indeed, in a countersequence either $h/a$ has a bounded subsequence or $h/a\to\infty$. On the bounded subsequence the bounded-draft proposition of Zhang and Cui [Z2, §10] already forces $k_1a\to\infty$, which contradicts $k_1 a\le k_2 B\le L$. The unbounded-draft assertion (20) proved below is independent of that proposition.

For example, for horizontal contractions $\epsilon f$ of a fixed admissible positive-slope profile, **for each fixed $L>0$** there is exactly one silent wavenumber in $0<k\le L/\epsilon$ for all sufficiently small $\epsilon$. Existence follows from Part I since $k_0$ is unchanged and the maximum half-width is $\epsilon\max f$. The thresholds are not effective. Frequencies with $k_2 B\to\infty$ are still possible as far as these results show.

## 1. The deep limit with bounded width

Suppose (20) fails and take a subsequence with $k_2B$ bounded. Since $B/h\le a/h+s\to0$, Part I excludes $k_2B\to0$, and indeed gives $k_2B>c_*$. Scale lengths and potentials by $K=k_2$. In the notation of Part I write $b=KB$, $h$ for the rescaled draft, $a$ for the rescaled waterline half-width, and $q=k/K$ for a rescaled frequency. Now
$$
 c_*\le b\le L,\qquad h\to\infty,\qquad s\to0.
 \tag{21}
$$
In §§2–5 allow any true silent frequencies $q$ in a fixed compact interval $[m,M]\subset(0,\infty)$, initially just $q=1$. Constants may depend on $L,m,M$. Small errors tend to zero along (21). No inverse for the restricted problem at this width is assumed.

Use $G,F,\Gamma,\mathcal B_q,\|\cdot\|,X_q,\Pi_q$ as in Part I, denoting its bilinear form $A_q$ here by $\mathcal B_q$ and taking a fixed cut $D>L+2$. For every true field the moment vanishes beyond $D$. Equation (5) of Part I is **necessary** at every such frequency by the same horizontally cut-off wave test. No division by $\cos(q(D-a))$ is needed. Write $U_q(y)=u_q(f(y),y)$ for the true field on the extended side.

## 2. A compactness estimate including close frequencies

Use the mixed field $u^0$ and its stream $\psi$ of Part I, §4.1. They are independent of $q$. Write $w_q=u_q-u^0$. We will need
$$
 \|w_q\|=o(1),\qquad
 \|w_q-w_r\|=o(1)|q-r|
 \tag{22}
$$
for true frequencies in the compact interval. The second estimate is along sequences of distinct pairs, even if their separation tends to zero.

### 2.1. The mixed stream is locally constant in the limit

On every bounded range of depths,
$$
 -b/(h-y)\le f'(y)\le s\quad\text{a.e.}
$$
by concavity. Thus after taking $a\to a_\infty\in[0,L]$ the domains converge locally to the quadrant $x>a_\infty,\ y>0$. Indeed on compact boxes the map $(X,y)\mapsto(X+f(y),y)$ from $X>0$ has derivative tending uniformly in essential supremum to the identity.

We have $0\le\psi\le b$ and bounded energy on every fixed-size box along the side by the cutoff argument in (7) of Part I, now with a constant depending on $L$. In the local coordinates just given, Rellich compactness yields a subsequential weak $H^1$ and strong local $L^2$ limit, including on boxes meeting the boundary. Its side trace is $a_\infty$ and its free condition is homogeneous Neumann. This follows from the variational equation with compact tests vanishing on $X=0$, since the pulled-back coefficients tend to the identity. The limit is constant by even reflection across the free edge and odd reflection of the difference from $a_\infty$ across the side, followed by Liouville's theorem. Reflections are weak across the corner as well, by the zero-side-trace test formulation.

The gradient converges strongly to zero on compact boxes. In the pulled-back equation test by $\chi^2(\psi_{\rm pull}-f(y))$ with a compact cutoff, using the vanishing side trace of this difference. The resulting energy estimate tends to zero by strong local $L^2$ convergence and the local derivative bound for $f$. Consequently $\nabla u^0\to0$ locally in $L^2$. These arguments apply along every subsequence after extracting a limit of $a$.

As in Part I, put $T(v)=L_{\rm load}(v)-\int_G\nabla u^0\cdot\nabla v$, where $L_{\rm load}$ is the heave functional. Then
$$
 \|T\|_{\rm dual}=o(1),\qquad
 \|\Pi_q u^0\|+\|(\partial_q\Pi_q)u^0\|=o(1).
 \tag{23}
$$
Indeed use a cutoff equal to one near the free interval up to $D$ in the proof of Part I, §4.2. The local load norm tends to zero by the local slope bound, and the local gradient tends to zero as just proved. Beyond $D$ the free flux converges pointwise to zero by reflection and interior estimates and is dominated by $CL/(x-L)$. The same bound dominates the moment expressions and their derivatives there, by integrating the gradient against $C(1+y)e^{-my}$, using the zero free trace. Pointwise convergence follows by interior estimates for each fixed depth and dominated convergence in depth. This gives (23) by square integration in $x$ and the $H^1$ endpoint bound. The projection and its derivative on general energy fields are bounded uniformly with this fixed cut.

### 2.2. Stability on true fields

Here is the compactness assertion used twice. If fields $v$ along (21) satisfy
$$
 \|\mathcal B_q(v,\cdot)\|_{\rm dual}=o(1),\qquad \|\Pi_q v\|=o(1),
 \tag{24}
$$
then $\|v\|=o(1)$. Otherwise take a subsequence with norms bounded below, divide by these norms and assume $\|v\|=1$. Take $q\to q_\infty>0$ and $a\to a_\infty$. Local trace Poincaré and the same coordinate maps yield a weak local limit, with strong $L^2$ convergence of free traces on compact intervals in $X$, including the contact. The limit has finite energy and free trace norm by exhaustion. Testing (24) on pulled-back compact tests gives the homogeneous weak equation on the limiting quadrant with Neumann side, first locally and then by energy density. The vertical moment argument applies on the whole quadrant, starting at $X=0$, so the free term is at most half the gradient energy. Testing with the limit itself proves it is zero.

Thus the free norm to the left of $D$ tends to zero. On the tail apply the moment inequality to $v-\Pi_q v$ and use (24) to obtain
$$
 q\int_D^\infty v(x,0)^2\,dx\le\tfrac12\int_G|\nabla v|^2+o(1).
$$
But $\mathcal B_q(v,v)=o(1)$, contrary to the unit norm. This proves the assertion.

For $w_q$ the two expressions in (24) are controlled by (23), since $\mathcal B_q(w_q,\cdot)=T$ on **all** tests and $\Pi_q w_q=-\Pi_q u^0$. For $v=(w_r-w_q)/(r-q)$ we have
$$
 \mathcal B_r(v,\varphi)=\int_F w_q\varphi,\qquad
 \Pi_r v=-\frac{\Pi_r-\Pi_q}{r-q}(u^0+w_q).
$$
The first application, (23) and the projection derivative bound give (24) with parameter $r$. This proves (22).

### 2.3. Trace consequences

On any depth interval of length at most two write $\operatorname{osc}$ for the oscillation of the trace on the corresponding part of $\Gamma$. Uniformly under translations of these intervals,
$$
 \operatorname{osc}u^0=O(1),\quad
 \operatorname{osc}w_q=o(1),\quad
 \operatorname{osc}(w_q-w_r)=o(1)|q-r|.
 \tag{25}
$$
On each fixed bounded depth range also $\operatorname{osc}u^0=o(1)$. To see this, away from the free edge use the local boundary estimate of Part I, §4.3. The mixed field has bounded energy on fixed-size boxes and Neumann data bounded by one, locally tending to zero on fixed depth ranges. The corrections have zero side flux, and (22) controls their gradients. Near the contact reflect $u^0$ oddly across $F$, using its zero Dirichlet trace. The reflected side is $x=f(|y|)$ locally with slopes tending to zero. The reflected weak equation has the odd reflection of the side flux, seen by subtracting reflected tests to obtain a zero-free-trace test. Thus the same local estimate applies to $u^0$ there. For $u_q$ use the side load and free flux $q w_q$ with (22) and the local gradient convergence. For the difference $u_q-u_r$ use zero side load and free flux $q(w_q-w_r)+(q-r)w_r$. This proves (25), since every two-depth-unit arc has bounded length and admits a uniformly bounded chain of patches.

## 3. Replace the entire inward part by a positive transform

Choose a depth $d$ at which $f=b$, and let $z>d$ be the unique return depth at which $f(z)=a$. Thus $g=f-a$ is positive on $(0,z)$ and is negative past $z$, with $f=0$ past $h$. For $y>z$ set
$$
 W(y)=a-\psi(a,y).
$$
The function $x-\psi$ is nonnegative in $G$. Indeed it is zero on $\Gamma$ and has zero normal derivative on $F$. Its negative part is bounded by $b$ and vanishes for $x>b$. Testing the mixed equation for $x-\psi$ by its cut-off negative part gives the estimate $\int_{G\cap\{y<R\}}|\nabla[(x-\psi)_-]|^2\le C b^3/R$, using a cutoff to zero between depths $R$ and $2R$ and a horizontal cutoff beyond $b+1$. Let $R\to\infty$. In particular $W\ge0$.

A useful pointwise lower bound is
$$
 W(y)\ge c_L(a-f(y-1)),\qquad y\ge z+1 .
 \tag{26}
$$
Use the rectangle $f(y-1)<x<b+1,\ |Y-y|<1$, contained in the water since $f$ is nonincreasing here. Write $x_0=f(y-1)$. On the right edge $x-\psi\ge1$ and elsewhere on the boundary it is nonnegative. Compare it with
$$
 \frac{\sinh(\pi(x-x_0)/2)}{\sinh(\pi(b+1-x_0)/2)}
       \cos(\pi(Y-y)/2).
$$
Evaluation at $(a,y)$ gives (26). The comparison is valid in traces, including when the left edge meets the axis.

For the lower piece $y>z$ of (5), **with the mixed potential** used in its second term, Green's identity gives exactly
$$
 \int_z^h e^{-qy} f'\cos(qg)\,dy
 +\int_z^\infty u^0(f(y),y) S_q'(y)\,dy
    =-q\int_z^\infty e^{-qy} W(y)\,dy.
 \tag{27}
$$
Apply the identity to $u^0$ and the plane wave on $f(y)<x<a,\ y>z$. On $x=a$ its wave normal derivative vanishes and $u^0_x=-\psi_y$. Thus the left side is $\int_z^\infty e^{-qy}\partial_y\psi(a,y)\,dy$, in the tangential trace sense. Subtract $a$ and integrate by parts to obtain (27). At $z$, the side trace equals $a$ and the stream is continuous there by local Dirichlet regularity with continuous data on a Lipschitz graph. Equivalently use the weak tangential identity on the whole boundary with the continuous matching trace at that point. The side enters strictly inwards at the return by concavity, so the strip is locally Lipschitz even there. At infinity use a depth cutoff and exponential decay of the test, as in Part I. This identity retains any effect of a rapidly turning keel.

Write, for $m\le t\le M$,
$$
 \begin{aligned}
 P_t&=\int_0^d e^{-ty} f'\,dy,& N_t&=\int_z^h e^{-ty}|f'|\,dy,\\
 A_t&=\int_0^z e^{-ty}g\,dy,& C_t&=\int_z^\infty e^{-ty}W\,dy .
 \end{aligned}
$$
Here $N_t$ counts only the variation **after the return**. We have
$$
 cN_t\le C_t\le C N_t,\qquad
 \int_z^\infty (y-z)e^{-ty}W\,dy
   \ge c\int_z^h(1+y-z)e^{-ty}|f'|\,dy.
 \tag{28}
$$
For the two lower bounds substitute $a-f(y-1)=\int_z^{y-1}|f'|$ in (26) with the extended profile, and interchange positive integrals. Each source depth $v$ contributes from $v+1$ onwards. For the upper bound use (27) and (25). Specifically $|g(y)|\le\int_z^y|f'|$ on this part. Subtract the means of $u^0$ on unit pieces starting at $z$ as in Part I, (14), using $S_t(z)=S_t(\infty)=0$. The integral of $|S_t'|$ and the sum of $|S_t|$ at the interior division points are at most $C N_t$ by exponential summation. This proves (28).


## 4. Errors at true endpoints and between them

Divide (5) by $q$. On $(0,z)$ integration of $S_q'$ gives
$$
 \frac1q\int_0^z e^{-qy} f'\cos(qg)\,dy
    =\int_0^z e^{-qy}\frac{\sin(qg)}q\,dy .
$$
With (27) we obtain, at a true frequency,
$$
 0=A_q-C_q+E_q^++E_q^- ,
 \tag{29}
$$
where
$$
 \begin{aligned}
 E_t^+&=\int_0^z e^{-ty}\left(\frac{\sin(tg)}t-g\right)\,dy
       +\int_0^z U_t(y)\,(S_t/t)'(y)\,dy,\\
 E_t^-&=\int_z^\infty w_t(f(y),y)\,(S_t/t)'(y)\,dy .
 \end{aligned}
$$
For a pair $q<r$ of true frequencies, use *linear interpolation of the two traces* for $q<t<r$, with $U_t=u^0|_\Gamma+w_t|_\Gamma$ in depth parametrization. This defines the errors between the endpoints solely for comparing them. We assert (29) only at the endpoints. For a single true frequency use its own trace.

The required bounds, uniform on the interpolated interval, are
$$
 |E_t^+|=o(1)P_t,\qquad |E_t^-|=o(1)N_t ,
 \tag{30}
$$
and, for a pair,
$$
 \begin{aligned}
 |(e^{tz}E_t^+)'_t|&\le o(1)(1+z)e^{tz} P_t,\\
 |(e^{tz}E_t^-)'_t|&\le o(1)e^{tz}\int_z^h(1+y-z)e^{-ty}|f'|\,dy .
 \end{aligned}
 \tag{31}
$$
Here the prime with subscript $t$ denotes parameter differentiation. We give details because the unweighted rise $b-a$ may itself be exponentially small.

For the lower interval the mean subtraction in (28) applies to the correction and its interpolated derivative with oscillations $o(1)$ by (25). The kernels $e^{tz}S_t/t$ and their depth derivatives are bounded by $Ce^{-t(y-z)}|g|$ and $Ce^{-t(y-z)}(|g|+|f'|)$ respectively. A parameter derivative adds at most the factor $C(1+|y-z|)$, since $|g|\le L$ and $t\ge m$. Integrating and summing as for (13) of Part I gives the lower estimates in (30)–(31).

For the upper interval, $|g(y)|\le\int_0^y(f')_+$. Also
$$
 \int_0^z e^{-ty}|f'|\,dy\le2P_t,\qquad P_{t/2}\le2P_t .
 \tag{32}
$$
The first inequality uses equal unweighted rising and falling masses before the return, with the rise earlier. The second follows by substituting $y=2v$ and using the nonincreasing positive derivative on $[0,d]$. Consequently the contribution to
$$
 \int_0^z e^{-ty}(|g|+|f'|)\,dy
      +\sum_{0<n<z,\ n\ \mathrm{integer}}e^{-tn}|g(n)|
$$
from depths at least $R$ is bounded by $C e^{-mR/2} P_t$. Indeed take out $e^{-mR/2}$ and bound the remaining integral and sum at half rate using (32) and exponential summation from each source depth. This proves tightness even relative to a vanishing $P_t$.

Divide $[0,z]$ into unit pieces from zero and a possible last shorter piece. In the trace term subtract a mean on each piece as in Part I, (14). There is no endpoint term at $z$. Means on adjacent pieces differ by at most the oscillation on their union, irrespective of the length of the final piece. The oscillations of $U_t$ are bounded uniformly and tend to zero on each fixed range by (25). Those of the interpolated parameter derivative are uniformly $o(1)$. The preceding tail bound now gives $o(P_t)$ for the trace term, by first fixing $R$ and then making it large. In the centered derivative one incurs at most $C(1+z)e^{tz}$ times the uncentered majorant since $0\le y\le z$. For the sine error the same proof applies directly, using $g\to0$ on fixed depth ranges and
$$
 \left|\frac{\sin(tg)}t-g\right|
   +\left|\partial_t\left(\frac{\sin(tg)}t-g\right)\right|
   \le C |g|^3 .
$$
This proves (30)–(31). All series estimates are absolutely summable after the mean subtraction, and the same bounds on any compact parameter interval justify differentiation for each fixed hull.

## 5. Comparability and strict increase

First consider just one true endpoint. From $A_t\le P_t/t$ (integrate $g$ by parts), (28)–(30) imply $N_q\le C P_q$. This forces $z\ge z_0>0$ uniformly at such endpoints. Indeed if $z<1$, the average inward slope magnitude on $[d,z]$ is $(b-a)/(z-d)$. Concavity bounds $|f'|$ below by this average on $[z,z+1]$, which is inside the draft eventually. Thus $N_q\ge c(b-a)/z\ge cP_q/z$.

Once $z\ge z_0$, we have throughout the compact frequency interval
$$
 A_t\ge cP_t,\qquad
 \int_0^z(z-y)e^{-ty}g(y)\,dy\ge c(1+z)P_t .
 \tag{33}
$$
Indeed $tA_t=P_t-\int_d^z e^{-ty}|f'|\,dy$. The rising weighted average $P_t/(b-a)$ is at least the uniform average of $e^{-ty}$ on $[0,d]$, hence at least $e^{-td/2}$. The corresponding falling average is at most its uniform average on $[d,z]$, since $|f'|$ is nondecreasing there. The falling-to-rising ratio is therefore at most
$$
 e^{-td/2}\frac{1-e^{-t(z-d)}}{t(z-d)}\le\rho<1 .
$$
For the last inequality use $d\ge z_0/2$ or $z-d\ge z_0/2$ and $t\ge m$. This gives the first bound. For the second, $g(y/2)\ge g(y)/2$ by concavity, so at least one fourth of $A_t$ comes from the first half of $[0,z]$. There $z-y\ge z/2$, and $z$ is bounded below.

It follows at each true endpoint from (28)–(30) and (33) that $P_q$ and $N_q$ are comparable. The **full** negative mass in Part I is $N_q$ plus the falling mass up to the return, which is at most $P_q$. Thus the ratio of the two full masses is bounded above and below by positive constants.

Now suppose two distinct true endpoints lie in the compact interval. The derivative of the centered main term is
$$
 \frac{d}{dt}\{e^{tz}(A_t-C_t)\}
 =e^{tz}\left[
 \int_0^z(z-y)e^{-ty}g\,dy+
 \int_z^\infty(y-z)e^{-ty}W\,dy\right].
$$
By (28), (31) and (33) the absolute value of the centered error derivative is at most $o(1)$ times this strictly positive derivative on the entire interpolated interval. For all sufficiently large sequence indices, the centered sum in (29) therefore increases strictly, contradicting its two endpoint zeros. **This rules out pairs at comparable frequencies**, with no lower bound on their separation.

## 6. Excluding widely separated scales

Recall that $q=1$ is the upper true frequency under (21). The full mass ratio just proved is bounded there. In scaled units let $q_0$ denote the zero of the leading transform. By Part I, (3), $q_0$ stays bounded away from zero. Indeed if $q_0\to0$, integrating the logarithmic derivative between $\max(q_0,1/h)$ and $1$ gives a lower bound tending to infinity for the log ratio at $1$, since $h\to\infty$ and the log ratio at $q_0$ is zero.

If $k_1/k_2\to0$ along a subsequence, then $k_1B\to0$. Part I, (1), gives $|\log(k_1/k_0)|\to0$ in original units since also $B/h\to0$ there. This would force $q_0=k_0/k_2\to0$, a contradiction. Hence after extraction both frequencies lie in a common compact subinterval of $(0,\infty)$ in scaled units, already excluded in §5. This proves (20).

## 7. A shape restriction even for one zero

The one-endpoint argument has a separate consequence. In original units suppose $s\to0$, $h/a\to\infty$ and **one** silent $k$ satisfies $0<\lambda\le kB\le L$ for fixed $\lambda,L$. Write $z_{\rm phys}$ for the return depth. Then eventually
$$
 \frac{B-a}{a}\le C_{\lambda,L}(1+kz_{\rm phys})e^{-kz_{\rm phys}},
 \qquad
 \frac{B-a}{a}=O_{\lambda,L}\big(s\log(1/s)\big).
 \tag{34}
$$
Indeed scale by $k$, so the rescaled draft tends to infinity, $q=1$ and $z=kz_{\rm phys}$. The estimates in §§2–5 for one endpoint use only (21) with a positive lower bound $\lambda$ in place of $c_*$. In scaled lengths,
$$
 \frac{b-a}{1+d}\le (b-a)\frac{1-e^{-d}}{d}\le P_1
      \le C N_1\le C a e^{-z}.
$$
Here we used the monotonicity of the rising slope, $e^d\ge1+d$, and the total drop $a$ after the return. Since $d\le z$ this proves the first bound and gives $a\ge c_{\lambda,L}>0$ on this scale. If $z\le\log(1/s)$ use $b-a\le s z$. Otherwise use the first bound and monotonicity of $(1+z)e^{-z}$. This proves (34).

## 8. What remains

Combining the two parts with the previously established bounded-draft result rules out a pair anywhere in a fixed $kB$ band as the waterline slope tends to zero. It does not give a uniform bound when $kB$ itself diverges. In particular the rectangle comparison in (26) deteriorates as the scaled maximum width grows. The argument provides neither a double-zero construction nor a positive slope threshold valid at all frequencies.

The [sources listed in Part I](proof.md#sources-and-scope) give the problem and the earlier results. Part I identifies the preceding mixed-boundary stream and fixed-obstacle moment arguments. The deep-limit comparison, splitting at the return, and control of the interpolated scalar errors are the additional arguments in this part.
