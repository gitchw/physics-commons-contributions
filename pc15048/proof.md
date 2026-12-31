# Heat transport and the singular limit of steady rolls

## 1. Results and scope

Consider the exact infinite-Prandtl equations of [PC-15048](https://openrsi.foundation/openrsi-physics/commons/p/PC-015048/). Fix both periods at 2. Take planar fields independent of the second horizontal variable, with zero transverse velocity. Use a reflection cell $Q=(0,1)^2$ with coordinates $(x,z)$. Write

$$
J(a,b)=(-b,a),\qquad u=A J\nabla f,\qquad w=A f_x,\qquad A>0.
$$

Extend $f$ oddly and temperature $T$ evenly across $x=0,1$. On the cell impose $f=\Delta f=0$ on the four edges, with $T=1,0$ at bottom and top, respectively, and $T_x=0$ on the vertical sides. These symmetries give impermeability and stress-free plates. The planar velocity is listed in $(x,z)$ order. All cell integrals use Lebesgue measure, so they are also averages. Set

$$
\mathcal H=H^2(Q)\cap H^1_0(Q),\quad
(f,g)_{\mathcal H}=\int_Q\Delta f\,\Delta g,\quad
X=\min(x,1-x),\quad Z=\min(z,1-z).
$$

For exact nonconducting rolls normalize $\|f\|_{\mathcal H}=1$. Thus $A=\|\nabla u\|_2$, since $\|D^2 f\|_2=\|\Delta f\|_2$ by the sine expansion. Use classical steady fields throughout the theorems. A half-turn means $f(1-x,1-z)=f(x,z)$. Constants may depend on fixed margins in the hypotheses. All large-parameter constants are uniform over the indicated fields.

**Theorem 1 (a one-mode test on actual solutions).** For any fixed $\epsilon>0$, if the $(1,1)$ double sine mode accounts for at least $3/4+\epsilon$ of $\|\Delta f\|_2^2$, then for all sufficiently large $Ra$,

$$
Nu\ge c_\epsilon Ra^{1/3}.
$$

No half-turn assumption is needed. Section 3 gives a more general slice test. These are sufficient tests. There is no assertion that the mode threshold is attained asymptotically.

**Theorem 2 (conditional two-sided law and rigidity).** For exact half-turn rolls assume only the following uniform shape inequality, after choosing the upflow side,

$$
f(x,z)\ge b XZ \qquad (b>0\text{ fixed}).
\tag{1}
$$

Then as $Ra$ becomes large,

$$
 Nu\asymp Ra^{1/3},\qquad
 \|f-f_*\|_{\mathcal H}\le C A^{-1/144},\qquad
 \int_Q |\nabla u/A|^4\ge c\log Ra .
\tag{2}
$$

Section 5.3 also gives a fixed finite-mode test for the lower bound. The same universal $f_*$ applies to all such families. It is the unique positive-trace variational core in Section 5. Its inward slopes on the vertical sides are comparable to $\sqrt Z$. In particular, a smooth family with uniformly bounded normalized velocity gradients and (1) cannot persist to arbitrarily large $Ra$. Condition (1) allows extra critical points and places no upper bound on curvature.

**Theorem 3 (approximate fixed points with exact low modes).** For every sufficiently large real $A$ there are smooth reflected, half-turn roll fields with all the stated boundary conditions, solving the full steady temperature equation, with $\|f\|_{\mathcal H}=1+O(A^{-1/48})$. Define

$$
 N=1+A\int_Q f_x T,\qquad Ra=A^2/(N-1).
$$

They satisfy $N\asymp \sqrt A\asymp Ra^{1/3}$. Let $u_S$ be the exact mean-zero Stokes response to this $T$ at this $Ra$. Then

$$
 A^{-1}\|\nabla(u-u_S)\|_2\le C A^{-1/48}.
\tag{3}
$$

Moreover the streamfunction coefficients of $u$ and $u_S$ agree exactly for $1\le m,n\le\lfloor A^{1/60}\rfloor$ in the double sine basis. There is no temperature truncation. All exponents on errors and cutoffs are conservative.

**Unresolved step.** Theorem 3 gives no exact steady solution of the coupled equations. The estimates do not permit taking the mode cutoff to infinity at a fixed $A$. Neither the existence of exact families meeting either sufficient condition nor a bound on the effect of the residual on arbitrarily long trajectories is proved. Thus the unconditional existence or nonexistence requested by PC-15048 remains open.

## 2. Normalization and feedback

For any smooth cell input $f$ as above solve

$$
 A J\nabla f\cdot\nabla T=\Delta T .
\tag{4}
$$

Existence and uniqueness follow on subtracting $1-z$ and using the coercive diffusion form with skew advection on functions vanishing at the plates. Reflection and elliptic regularity give smooth solutions for smooth reflected data (use odd reflection of $T-(1-z)$ at the plates for the sine-polynomial inputs below). The maximum principle gives $0\le T\le1$. For half-turn inputs uniqueness gives $\theta=T-1/2$ odd under the half-turn. Write $\tau=T-(1-z)$. Testing with $\tau$, and using zero horizontal mean of $f_x$ on each slice, gives

$$
 N=1+A\int_Q f_x\theta=\int_Q|\nabla T|^2
   =1+\int_Q|\nabla\tau|^2,\qquad
 \int_0^1(Af_x\theta-T_z)\,dx=N .
\tag{5}
$$

The last identity follows by conservation and the side conditions. $N>1$ for nonzero $f$, as $\tau=0$ in (4) would give $f_x=0$. For actual steady solutions $N$ equals the limsup definition of $Nu$.

Define the normalized Stokes map $F_A$ by

$$
 (F_A(f),g)_{\mathcal H}=\int_Q M g_x,\qquad
 M=\frac{A\theta}{N-1},\qquad g\in\mathcal H.
\tag{6}
$$

Indeed the Stokes weak form tested against $J\nabla g$ has left side $A(f,g)_{\mathcal H}$ and right side $Ra\int_Q T g_x$. For exact rolls testing with the velocity gives $A^2=Ra(N-1)$ when normalized. Conversely at $Ra=A^2/(N-1)$ equation (6) gives the streamfunction of $u_S$ divided by $A$, with the simply supported conditions on the streamfunction from the sine expansion. Reflections give the periodic Stokes solution by symmetry and uniqueness with zero mean horizontal velocity. Equivalently one may take the curl and recover the pressure, including its hydrostatic part. Thus the remaining equation is precisely $f=F_A(f)$, and $(F_A(f),f)_{\mathcal H}=1$ for every nonzero input.

For exact normalized solutions with $\|f_x\|_2$ bounded below, $Ra\to\infty$ forces $A\to\infty$. Indeed test $-\Delta\tau+A J\nabla f\cdot\nabla\tau=A f_x$ with $f_x$ (zero on the plates). By the $H^1$ to $L^4$ embedding and (5),

$$
 A\|f_x\|_2^2\le C(1+A)\sqrt{N-1}
       = C(1+A)A/\sqrt{Ra}.
\tag{7}
$$

Both hypotheses in Theorems 1 and 2 give this lower bound on $\|f_x\|_2$, the second by Poincaré in $x$.

## 3. A slice estimate stable under unresolved modes

Let $\delta=A^{-1/2}$ and $\|f\|_{\mathcal H}\le C_0$. Suppose a measurable set $E\subset(0,1)$ of length at least $\eta>0$ satisfies, for each $x\in E$,

$$
 f(x,z)\ge b_0 Z \quad\text{whenever } Z\ge K\delta .
\tag{8}
$$

All constants are fixed. Reversing the sign of the input in this hypothesis also works by using $-f$ in the cutoff. We claim $N\ge c/\delta$.

Take $\chi(0)=0$, $\chi'=\mathbf1_E/|E|$, and a smooth nonnegative $h$ supported in $(0,1)$ with integral one. Test (4) with $\phi=\chi h(f/\delta)$, which vanishes on the plates. The bound

$$
 \int_{0<f<\delta}|\nabla f|^2\le \delta\|\Delta f\|_1
$$

follows from testing $-\Delta f$ with $f$ clipped to $[0,\delta]$. Hence $\|\nabla\phi\|_2\le C\delta^{-1/2}$. Put $H(s)=\int_0^s h(t)\,dt$. The advective contribution in absolute value after integration by parts is

$$
 A\delta\left|\int_Q \chi'(x) T\,\partial_z H(f/\delta)\right|.
$$

On the support of $\chi'$ the function $H(f/\delta)$ equals one outside two strips of thickness $C\delta$, and is zero on the plates. Integrating in $z$ gives the expression inside the absolute value as $1+O(\sqrt{\delta N})$ by Cauchy–Schwarz and (5). Comparing with $\|\nabla T\|_2\|\nabla\phi\|_2$ proves $1\le C\sqrt{\delta N}$.

To see Theorem 1 write $f=\sum_{n\ge1} b_n(x)\sin(n\pi z)$, and let $p$ be the fraction of squared $\mathcal H$ norm in mode $(1,1)$. Let $D(x)=\sum_{n\ge2}n|b_n(x)|$. Then

$$
 \|b_1\|_2^2\ge\frac{p}{2\pi^4},\qquad
 \|D\|_2^2\le
 \left(\sum_{n\ge2} n^{-2}\right)\frac{2(1-p)}{\pi^4}
 \le \frac{3(1-p)}{2\pi^4}.
$$

Here the first bound keeps just the first horizontal coefficient. The second uses $\|f_{zz}\|_2$ on the vertical tail and $\sum_{n\ge2}n^{-2}\le1/4+\int_2^\infty t^{-2}dt$. Consequently $\|(|b_1|-D)_+\|_2$ is bounded below in terms of $\epsilon$. Since $\|b_1\|_\infty\le C$ by one-dimensional Sobolev embedding, there is a set of uniformly positive length on which $|b_1|-D$ is uniformly positive, with one common sign of $b_1$ after discarding at most half that set. Use $|\sin(nt)|\le n\sin t$ for $0\le t\le\pi$ to get (8) up to sign. Hypothesis (1) itself gives (8) on the middle half of the cell. Finally (7), $N\gtrsim\sqrt A$ and $A^2=Ra(N-1)$ imply $N^3\gtrsim Ra$ for sufficiently large $Ra$.


## 4. Heat localization with no assumptions on interior critical points

In Sections 4 and 6 suppose $\|f\|_{\mathcal H}\le C_0$, half-turn symmetry, and

$$
 f\ge bP\ \text{where }P\ge K\delta,\qquad
 P=XZ\quad\text{or}\quad P=\rho:=\frac{XZ}{\sqrt{X+Z}} .
\tag{9}
$$

Both choices imply (8) for large $A$. The superlevel sets of $P$ are connected to the center by moving each coordinate toward $1/2$. We prove

$$
 N\asymp\delta^{-1},\qquad
 |M|\le C\delta^{-1}\min\{1,(\delta/P)^{3/2}\}.
\tag{10}
$$

The oscillation estimate below is related to [Novikov, Papanicolaou and Ryzhik, Section 3](https://math.stanford.edu/~ryzhik/eff-diff.pdf). We give the argument for the varying flows and mixed data needed here.

The divergence-free current $A\theta J\nabla f-\nabla\theta$ has a single-valued streamfunction $B$ in the square. Thus $\nabla B=A\theta\nabla f+J\nabla\theta$. Choose $B$ zero at the center, so that $B$ is half-turn odd. For $t>0$ let

$$
 G_t=B-A(f-t)\theta,\qquad
 \nabla G_t=J\nabla\theta-A(f-t)\nabla\theta .
$$

For a regular value $t$ below the central value of $f$, let $D_t$ be the component of $\{f>t\}$ containing the center. Its compact smooth boundary may have several curves. On it $G_t=B$ and the absolute tangential derivative is at most $|\nabla\theta|$. We claim

$$
 \sup_{D_t}|G_t|\le L(t):=\int_{\{f=t\}}|\nabla\theta|\,d\ell .
\tag{11}
$$

Indeed every regular value of $G_t$ taken in $D_t$ must also occur on its boundary. Otherwise the level set inside would contain a smooth closed curve. In the tangent direction $J\nabla G_t$, the derivative of $\theta$ is $-|\nabla\theta|^2<0$ at regular points, impossible around a closed curve. By Sard's theorem the range interval on $D_t$ therefore has length at most the sum of the lengths of the image intervals on its boundary curves. These lengths sum to at most $L(t)$. The value at the center is zero. This also covers a constant range.

For a point with $P\ge K\delta$ and $P>0$ put $q=bP/2$ evaluated there. The point belongs to all the above central components for regular $t\in(0,q)$. By coarea, the clipped test in Section 3 and (5),

$$
 \int_0^q L(t)\,dt\le C\sqrt{Nq}.
$$

Choose one regular level in each of $(0,q/4)$ and $(3q/4,q)$ with $L(t)\le C\sqrt{N/q}$. Subtracting the two $G_t$ at the point proves

$$
 |\theta|\le C\sqrt{N}/(A P^{3/2}).
\tag{12}
$$

On $1/4\le z\le3/4$, $P\gtrsim X$. Integrating (12) capped by $1/2$, allowing width $C\delta$ where (9) gives no information, bounds $\int_0^1|\theta|\,dx$ by $C[\delta+(\sqrt N/A)^{2/3}]$. Also $\int_0^1\|f_x(\cdot,z)\|_\infty dz\le C$ by one-dimensional embedding. Average the last identity of (5) across that middle strip, integrating $T_z$ by endpoints. It gives

$$
 N\le C(1+\sqrt A+A^{1/3}N^{1/3}) .
$$

This proves the upper bound in (10), and Section 3 gives the lower bound. Substitution in (12) and the maximum principle finish (10).

## 5. The universal variational core

Let $a_i(g)$ denote the inward derivative of $g$ on side $i=0,1$ in the $x$ direction, so $a_0(g)=g_x(0,\cdot)$ and $a_1(g)=-g_x(1,\cdot)$. A useful trace estimate is

$$
 \sum_i\int_0^1 |a_i(g)|^2\,\frac{dz}{Z}\le C\|g\|_{\mathcal H}^2 .
\tag{13}
$$

For example, in a quarter disk at the lower left corner, integrate the angular derivative of $g_x$ from the horizontal plate where $g_x=0$ to the vertical side, apply Cauchy–Schwarz, then integrate in radius with weight $1/r$. The other corners give the rest. Smooth sine sums are dense in $\mathcal H$ by the Dirichlet spectral expansion.

Minimize over $\mathcal H$ the functional

$$
 \mathcal J(g)=\tfrac12\|g\|_{\mathcal H}^2
       -\tfrac12\sum_i\int_0^1\log a_i(g)\,dz ,
\tag{14}
$$

assigning $+\infty$ for nonpositive trace on a set of positive measure or nonintegrable negative log. The first sine product is admissible. The linear upper bound on $\log$ and the trace bound give coercivity. The trace is compact into $L^2$ by the Sobolev trace theorem and compact embedding in one dimension. Fatou applied to $t-\log t$ gives weak lower semicontinuity of the boundary term along a minimizing subsequence. Strict convexity gives a unique minimizer $f_*$, invariant under both coordinate reflections about the midlines. Scaling by a positive constant yields $\|f_*\|_{\mathcal H}=1$.

Write $W=-\Delta f_*$. Replacing $W$ by $|W|$ and solving the zero-Dirichlet Poisson equation preserves the norm and increases both inward derivatives weakly, by positivity of the inverse and the trace of nonnegative zero-boundary functions. Uniqueness gives $W\ge0$. Since $W$ is nonzero, $f_*\ge c XZ$. To justify the latter bound, retain a nonzero nonnegative part of the source in a compact interior square. The Dirichlet heat kernel at sufficiently large times bounded away from infinity is bounded below by a positive multiple of the product of the first eigenfunctions at the two arguments. This follows directly from the two interval sine expansions using $|\sin(nt)|\le n\sin t$. Integrate that time interval in the positive Poisson inverse. Taking side traces gives $a_i(f_*)\ge c Z$ almost everywhere.

By symmetry write $a=a_0(f_*)=a_1(f_*)$, and $d=1/a$. Variations by smooth sine sums have slopes bounded by $C Z$. Thus both signs of small variations are allowed, and dominated differentiation gives

$$
 (f_*,g)_{\mathcal H}=\tfrac12\sum_i\int_0^1 d\,a_i(g)\,dz .
\tag{15}
$$

We next prove
$$
 a(z)\asymp\sqrt Z,\qquad f_*\ge c\rho,\qquad f_*\in C^{1,1/3}(\overline Q).
\tag{16}
$$

In particular (15) then holds for every $g\in\mathcal H$ by (13). In smooth portions this is the biharmonic core with zero plate vorticity and $(-\Delta f_*)a=1/2$ on vertical sides. The nonlinear side condition already appears in the matched asymptotics of [Jiménez and Zufiria, equations (10)–(13)](https://torroja.dmt.upm.es/pubs/1900s/jim_zufi_87.pdf).

### 5.1. Side kernel

Let $\mathcal P h$ be the harmonic extension from identical data $h$ on both vertical sides, zero on the plates. For $e_n(z)=\sqrt2\sin(n\pi z)$ and $k=n\pi$ it sends $e_n$ to $B_n(x)e_n(z)$ with

$$
 B_n(x)=\frac{\cosh(k(x-1/2))}{\cosh(k/2)} .
$$

For bounded data and $g$ a sine sum, Green's formula gives $\int_Q(\mathcal P h)(-\Delta g)=\sum_i\int h a_i(g)$. The formula follows as well by separation of variables. For $d_j=\min(d,j)$, the nonnegative functions $\mathcal P d_j/2$ increase to $W$ in $L^2$. Here are details to handle the initially singular data. Testing against the positive first sine product using (15) and monotone convergence gives a finite weighted integral of their pointwise limit. Every double sine is dominated in absolute value by a constant times this weight. Thus all its sine moments agree with those of $W$ by (15), using for $g$ the sine divided by its Laplace eigenvalue. These moments determine a function integrable against the first sine product because the ratios of sines to first sines span polynomials in $\cos(\pi x),\cos(\pi z)$, dense in continuous functions on the closed square. Hence the limit is $W$ almost everywhere, and domination by $W$ gives the $L^2$ convergence.

Using the adjoint formula just proved, $2a=\mathcal P^* W$, so

$$
 a(z)=\tfrac14\int_0^1 K(z,s)d(s)\,ds,\qquad
 K(z,s)=\sum_{n\ge1}c_n e_n(z)e_n(s),
$$

$$
 c_n=\int_0^1 B_n(x)^2dx
     =\frac{\tanh(k/2)}{k}+\tfrac12\operatorname{sech}^2(k/2).
\tag{17}
$$

The kernel of $\mathcal P^*\mathcal P$ is nonnegative almost everywhere by positivity on nonnegative pairs of data. The square-summable coefficients give an $L^2$ kernel, so the integral formula follows by monotone truncation. Since $c_n-1/(n\pi)=O(e^{-n\pi})$, summing the log series gives, for $S=\min(s,1-s)$,

$$
 K(z,s)=\frac1\pi\log\frac{\sin(\pi(z+s)/2)}{\sin(\pi|z-s|/2)}+O(ZS).
\tag{18}
$$

The error follows from the sine bound. Equivalently the square of the ratio inside the log is $1+\sin(\pi z)\sin(\pi s)/\sin^2(\pi(z-s)/2)$.

### 5.2. Endpoint control

On $I=[r,2r]$ for sufficiently small $r$, the kernel has a positive uniform lower bound on $I\times I$ by (18). Put $D_I=\int_I d$. Then $a\ge cD_I$ there, so $D_I\le C\sqrt r$ and $d\le C/D_I$. The same estimates hold on enlarged intervals $[r/2,4r]$ with their own masses. For $z\in I$ integrate first over such an enlarged interval with mass $D$. The logarithmic upper bound $C(1+\log_+(r/|z-s|))$ contributes at most

$$
 C D\left(1+\log_+(C r/D^2)\right)\le C'\sqrt r ,
$$

since the mass within distance $r e^{-t}$ is bounded by $\min(D,Cr e^{-t}/D)$. On the remaining same-end dyadic intervals of scale $v$ the kernel is at most $C\min(r/v,v/r)$ by (18). Summing against $C\sqrt v$ gives $O(\sqrt r)$. The portion bounded away from this endpoint contributes $O(r)$ by (18) and $d\le C/S$. Thus $a\le C\sqrt r$ and then $D_I\ge c\sqrt r$, giving the reverse estimate. Reflect at the other endpoint. Away from both endpoints use $a\ge cZ$, (18) and local integrability of the log for the upper bound.

To deduce the interior estimates, $W=\mathcal P d/2$ is bounded above by a constant times the sum over vertices of $r^{-1/2}\cos(\varphi/2)$ in polar coordinates about each vertex, $0\le\varphi\le\pi/2$. These positive harmonic barriers dominate the boundary data after multiplication by a uniform constant. Apply comparison first to bounded truncations, removing small disks at the vertices, then take limits. In particular $W\in L^3$. Odd extension of the Dirichlet Poisson problem across the edges gives $W^{2,3}$ regularity of $f_*$ by interior elliptic estimates on the extended square, hence $C^{1,1/3}$.

At each corner, in a square of side $2r$ for small $r$, $W$ is bounded below by $c r^{-1/2}$ on its central sub-square of side $r/2$. Indeed, compare with the harmonic extension in that square of a smooth nonzero bump of height $c r^{-1/2}$ supported on the middle half of the vertical edge, zero elsewhere. This comparison follows first for sufficiently large truncations and then for the limit. Rescale the Poisson lower estimate used after (14) to this square. For $r=\max(X,Z)$ it gives $f_*\ge c r^{3/2}(X/r)(Z/r)$. Together with $f_*\ge cXZ$ elsewhere this proves (16).


### 5.3. A fixed finite set of coefficients suffices near the core

There are a fixed integer $j$ and $\eta>0$ such that **any exact normalized roll** whose projection onto modes $m,n\le j$ is within $\eta$ of that of $f_*$ in $\mathcal H$ has $Nu\gtrsim Ra^{1/3}$ at large $Ra$. No pointwise envelope or half-turn is required in this test.

Indeed, by unit normalization and density, fixing $j$ large and then $\eta$ small makes $\|f-f_*\|_{\mathcal H}$ as small as a prescribed fixed constant. To see this, take the inner product against the projection of $f_*$ and bound the remaining inner product by the norm of its tail. Now on $x\in[1/4,3/4]$ the core is at least $c Z$ by (16), and
$$
 |(f-f_*)(x,z)|\le Z\|\partial_z(f-f_*)(x,\cdot)\|_\infty .
$$
The squared supremum on the right, without $Z$, has integral in $x$ bounded by $C\|f-f_*\|_{\mathcal H}^2$ by one-dimensional embedding. Thus (8) holds on a set of length at least $1/4$ with $K=0$. This also ensures the nonvanishing required in (7). Apply Section 3. Unlike a condition on the full corner structure, this test tolerates arbitrary unresolved modes subject to the normalization. Theorem 3 meets the shape test after normalization, but its fields still have a Stokes residual.

## 6. Recovering the side forces from the heat equation

Take a smooth partition $\chi_0(x)+\chi_1(x)=1$, $\chi_1(x)=\chi_0(1-x)$, with $\chi_0=1$ on $[0,1/3]$ and zero on $[2/3,1]$, both nonnegative. Write $\sigma_0=1,\sigma_1=-1$, $x_0=x,x_1=1-x$. Set

$$
 m_i(z)=\sigma_i\int_0^1\chi_i M\,dx,\qquad
 I_i(z)=\int_0^1\chi_i M f_x\,dx,\qquad
 s=\delta^{1/12},\quad D=[s,1-s].
$$

Under (9) we have, uniformly,

$$
 \|a_i(f)m_i-1/2\|_{L^2(D)}\le C\delta^{1/4}s^{-5/4},
 \qquad \|m_i\|_{L^\infty(D)}\le C/s .
\tag{19}
$$

First, on the support of $\chi_i$ for $z\in D$, both choices of $P$ are at least $c s x_i$. Thus (10) gives
$$
 \int_0^1\chi_i |M|\,dx\le C/s,\qquad
 \int_0^1\chi_i x_i^{1/2}|M|\,dx\le C\delta^{1/4}s^{-5/4}.
\tag{20}
$$

For the latter use $x_i^{1/2}\le x_i^{1/4}$ and scale by $\delta/s$. In particular, for any $g\in\mathcal H$ the $L^2(D)$ error in replacing $\int\chi_i M g_x\,dx$ with $a_i(g)m_i$ is at most $C\delta^{1/4}s^{-5/4}\|g\|_{\mathcal H}$, by integrating $g_{xx}$ from the side.

Next define the current divided by the excess flux,

$$
 V=M J\nabla f-\nabla T/(N-1).
$$

It is divergence free with zero normal component on the vertical sides. Its diffusive part has $L^2$ norm $O(\delta^{1/2})$. On the support of $\chi_i'$ in the middle band $z\in D$, (10) gives $|M|\le C\delta^{1/2}s^{-3/2}$. Hence

$$
 \partial_z\int\chi_i V_z\,dx=\int\chi_i' V_x\,dx,\qquad
 \left\|\partial_z\int\chi_i V_z\,dx\right\|_{L^2(D)}
 \le C\delta^{1/2}s^{-3/2}.
$$

Here $V_z,V_x$ denote components. The sum of the two vertical integrals is $N/(N-1)$ by (5), and the two integrals are exchanged by $z\mapsto1-z$. Their means on $D$ therefore coincide. Poincaré on $D$ and the diffusive bound imply $\|I_i-1/2\|_{L^2(D)}\le C\delta^{1/2}s^{-3/2}$. Combining with (20) proves (19). In particular we did not assume a fraction of the flux carried by either plume.

We use the following tail estimates for $Z<s$.

* On $X\ge s$, both choices give $P\ge c s Z$. Integrate $g_{xz}$ from the nearer plate, using $g_x=0$ there. As in (20) the integral of $|M g_x|$ in this region is at most $C\delta^{1/4}s^{-5/4}\|g\|_{\mathcal H}$.
* In each of the four corner squares $X,Z<s$, split into shells $r/2<\max(X,Z)\le r$ for $r=s, s/2,\ldots$. In the triangle $Z\ge X$ integrate in $X$ first, and in the opposite triangle in $Z$ first. For $P=XZ$, (10) gives an integral of $|M|$ in the short coordinate at most $C/r$. Hence the mass on the shell is at most $C$. Testing with $g=f_*$ costs at most $C r^{1/3}$ by (16) and the vanishing gradient at the corner.
* For $P=\rho$, the integral in the short coordinate is at most $C/\sqrt r$. In either orientation the integral over the long coordinate of the supremum of $|g_x|$ in the short coordinate is bounded by $C r\|g\|_{\mathcal H}$. Indeed on the corner square of side $r$ the one-dimensional supremum estimate followed by Cauchy–Schwarz bounds that integral by $C(\|g_x\|_2+r\|D^2g\|_2)$ using local norms. Apply plate Poincaré to the first term. Each shell therefore costs at most $C\sqrt r\|g\|_{\mathcal H}$.

Summing gives corner bounds $Cs^{1/3}$ for the first test and $C\sqrt s\|g\|_{\mathcal H}$ for the second.

## 7. Proof of Theorem 2

Under (1), $a_i(f)\ge bZ$. Equations (7)–(10) give $N\asymp\sqrt A$, hence $A\asymp Ra^{2/3}$. Test (6) at the exact fixed point against $f_*$. By (19), (20) and the first corner estimate,

$$
 (f,f_*)_{\mathcal H}
 =\tfrac12\sum_i\int_D\frac{a}{a_i(f)}\,dz
      +O(s^{1/3}+\delta^{1/4}s^{-9/4}).
\tag{21}
$$

Here division on $D$ costs at most $C/s$. Conversely (15) gives
$$
 (f_*,f)_{\mathcal H}\ge \tfrac12\sum_i\int_D\frac{a_i(f)}a\,dz .
$$

Add these bounds and use $t+t^{-1}\ge2$ on the two sides. Since both norms equal one,

$$
 \|f-f_*\|_{\mathcal H}^2
 \le C(s+s^{1/3}+\delta^{1/4}s^{-9/4})\le C\delta^{1/36}.
$$

This proves the rate in (2). For the fourth moment, (13) and (16) give $\|a_0(f)\|_{L^2([r,2r])}\ge c r$ for all small dyadic $r\ge A^{-1/288}$ once $A$ is large. The trace inequality on the square $(0,2r)^2$ applied to $f_x$, with plate Poincaré or the angular proof of (13), gives

$$
 c r^2\le C r\int_{(0,2r)^2}|D^2 f|^2 .
$$

To sum without overlap, use the angular proof itself. For each radius in $[r,2r]$ the arc joining the plate to the side stays in the corresponding quarter annulus. It gives the same inequality with the square replaced by that quarter annulus. Cauchy–Schwarz thus gives a positive constant lower bound on the integral of $|D^2 f|^4$ on each such annulus. There are at least $c\log A$ disjoint annuli up to null sets, proving (2).

## 8. Proof of Theorem 3

This construction also checks consistency of the nonlinear core with the full temperature equation. It uses the stronger envelope $\rho$ only outside the thermal region.

Choose a finite double sine sum $p_A$ invariant under the half-turn with $\|p_A-f_*\|_{\mathcal H}\le\delta^2$ by density. This is possible even though the limiting core need not satisfy the reflected derivative conditions of a smooth input. Set $k=\lfloor A^{1/60}\rfloor$. Let $E_k$ be the span of the half-turn invariant sine modes with both indices at most $k$, and take $h\in E_k$ with $\|h\|_{\mathcal H}\le R=L\delta^{1/24}$ for a fixed constant $L$ to be chosen. Write

$$
 f=p_A+h,\qquad b_i=a_i(f_*+h).
$$

For these modes $\|h_{xz}\|_\infty\le C k\|h\|_{\mathcal H}$ by Cauchy–Schwarz in the sine coefficients, since $mn/(m^2+n^2)\le1/2$. Thus $|h|\le CkR XZ$ and $|a_i(h)|\le CkR Z$. Here $kR\to0$ for any fixed $L$. By (16), $b_i\asymp\sqrt Z$, and $f$ satisfies (9) with $P=\rho$, say $K=1$, since $H^2$ controls the uniform norm and the smoothing error is $O(\delta^2)$. The constants are independent of $L$ once $A$ is sufficiently large depending on $L$.

For such traces let $\mathcal L(b)$ denote the Riesz representative of
$$
 g\longmapsto \tfrac12\sum_i\int_0^1\frac{a_i(g)}{b_i}\,dz .
$$

Equations (13), (15) give $\mathcal L((a,a))=f_*$. We claim uniformly on the ball that

$$
 \|F_A(f)-\mathcal L(b)\|_{\mathcal H}\le C\delta^{1/24}.
\tag{22}
$$

In (19) replacing $a_i(f)$ by $b_i$ costs at most $C\delta^2/s$ in $L^2(D)$ by (13) and (20). Divide by $b_i$ on $D$ at cost at most $C/s$. Pair with an arbitrary test $g$ of unit norm and use (20) to restore $g_x$. In the tails $Z<s$ the integral defining $\mathcal L$ costs at most $C\sqrt s$ by (13), while (6) is controlled by the $\rho$ estimates of Section 6. This gives
$$
 C(\sqrt s+\delta^{1/4}s^{-9/4}+\delta^2/s^2)\le C'\delta^{1/24},
$$
as claimed. Also
$$
 (\mathcal L(b)-f_*,h)_{\mathcal H}
 =-\tfrac12\sum_i\int_0^1\frac{|a_i(h)|^2}{a b_i}\,dz\le0,
 \qquad
 \|\mathcal L(b)-f_*\|_{\mathcal H}\le C\|h\|_{\mathcal H}.
$$

The norm estimate follows by (13) applied to both factors. On the boundary of the ball,

$$
 (p_A+h-F_A(p_A+h),h)_{\mathcal H}
 \ge R^2-(\delta^2+C\delta^{1/24})R>0
$$

for $L$ large enough. The $\mathcal H$ projection of this vector field onto $E_k$ is continuous in $h$ by coercivity for (4) and continuous dependence at fixed $A$ (subtract the equations and test by the temperature difference). It has a zero by Brouwer's theorem. Indeed, otherwise its negative radial normalization to length $R$ would have a fixed point on the sphere, contradicting the sign.

At that zero the projected equations hold exactly, and the modes odd under half-turn vanish in both streamfunctions by symmetry of (6). The full discrepancy is bounded by $C\delta^{1/24}$ by (22) and the norm estimate. This is (3), since the Hessian norm of the streamfunction difference is the gradient norm of the velocity difference after dividing by $A$. The norm assertion follows from $\|f_*\|_{\mathcal H}=1$ and the ball size. Equation (10) gives the claimed transport and parameter scales.

In particular the construction keeps the periods fixed and imposes the actual temperature boundary data. The loss in the mode estimate $kR$ prevents this argument from proving an infinite-dimensional zero. A small relative Stokes residual can still produce large absolute advection errors.

## 9. Relation to earlier work

[Ding, Jin, Li and Wen, v2](https://arxiv.org/pdf/2612.03184) give the general $O(Ra^{2/5})$ upper bound and discuss the missing lower bound. The conditional upper estimate in (2) is restricted to the indicated steady rolls. [Jiménez and Zufiria](https://torroja.dmt.upm.es/pubs/1900s/jim_zufi_87.pdf) derived the formal core condition and the corner exponent. [Vynnycky and Masuda](https://pure.ul.ie/en/publications/rayleigh-b%C3%A9nard-convection-at-high-rayleigh-number-and-infinite-p/) report further asymptotic and numerical comparisons. The contribution here is a rigorous criterion on the coupled fields, convergence with an error estimate under (1), the forced fourth-moment divergence and the quantitative approximate fixed points. The core prediction itself is prior work.

The heat estimates draw on the cellular-flow question treated by [Novikov, Papanicolaou and Ryzhik](https://math.stanford.edu/~ryzhik/eff-diff.pdf). [Doering and Tobasco](https://arxiv.org/abs/1712.08945) optimize transport under prescribed velocity budgets. These are useful comparisons for (4). A lower bound with [additive stochastic forcing](https://arxiv.org/pdf/2611.32984) addresses another evolution. Neither class of results supplies the missing deterministic fixed point.
