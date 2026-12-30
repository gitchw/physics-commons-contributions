# Correction to PC-16066, issue #14394

## Small full-state tails in the finite-depth Euler problem

This text supersedes the theorem and proof in both copies at [708a093](https://github.com/gitchw/physics-commons-contributions/tree/708a09321c278c21f32a4a8802bf06c84713209c/pc16066). It gives a direct comparison proof on a half-strip. The original appeal to a centre-stable foliation did not justify the half-line conclusion. The flat alternative is convergence to a laminar state. The identification of the limiting orbits uses the actual horizontal force, with its surface term. No canonical normalization by the Morse lemma is used.

### 1. Precise statement and gauges

Use the reference depth $h$, speed unit $\sqrt{gh}$ and pressure unit $\rho gh$, with the bed at height zero and atmospheric pressure subtracted. Write $b=\mathrm{Bo}\in(0,1/3)$ and $m=\mathrm{Fr}>1$. We use the mean-flow convention of Dutykh, Clamond and Durán, (2.2) [1]. With this convention the relative volume flux per unit span has magnitude $ch$, hence dimensionless magnitude $m$. Orient the relative potential so that the velocity used below has positive horizontal component near the reference flow. Reversing the relative velocity preserves the steady equations and the force.

Consider a classical steady, irrotational, incompressible two-dimensional Euler wave in a connected layer with a flat bed and a regular graph surface. On the end in question use regular complex-potential coordinates

$$
s+it=(\phi+i\psi)/m,\qquad 0\le t\le1,
$$

with $\psi=0$ at the bed and $\psi=m$ at the surface. Here $(\phi_X,\phi_Y)=(\psi_Y,-\psi_X)$. The additive constant in $\phi$ just translates $s$. Assume this chart covers a full end, say $s\ge s_0$, with inverse $X+iY$ and

$$
(X+iY)_s=e^{-\beta^0+i\alpha},\qquad \alpha(s,0)=0.
$$

Thus $\beta^0$ is $\log(|\nabla\phi|/m)$. The end has no stagnation. For instance, on a bounded-depth graph end with uniformly near-reference velocities the stream function increases vertically and along fixed $t$ the potential increases with $X$ at rate $|\nabla\phi|^2/\phi_X$, bounded below. Trimming the end then gives the required half-strip. There is no use of this chart through the core.

A subscript 1 on a strip field denotes its trace at $t=1$. Use the rescaled Levi-Civita domain [2]

$$
D=\{(a,\alpha,\beta)\in\mathbb R\times W^{1,1}(0,1)^2:
\alpha(0)=0,\ \alpha(1)=a\}
$$

with the sum norm. In particular the top angle is a component and is tied to the trace. Derivatives in $D$ are transverse. The interval here is the stream interval scaled to unit length. Fixed affine rescaling from [2] preserves equivalence of the norms. Classical regularity here means the equations are satisfied pointwise with continuous first derivatives of the angle and log speed on compact closed substrips, and the classical momentum balance through the core. No small derivative bound at the core is required.

**Corrected partial theorem.** For each fixed $(b,m)$ as above there exists $\epsilon>0$ with the following property. Suppose on the right end

$$
\sup_{s\ge s_0}\|(\alpha_1,\alpha,\beta^0)(s)\|_D<\epsilon.
$$

Then the state approaches exponentially in $D$ either a laminar flow or a nonconstant exact periodic Euler wave with a fixed phase in $s$. More precisely there is a single state function $U_*$, constant or periodic, such that $\|U^0(s)-U_*(s)\|_D\le C_* e^{-\gamma(s-s_0)}$ for some $C_*,\gamma>0$, where $U^0=(\alpha_1,\alpha,\beta^0)$ and both states are in the same gauge. In physical horizontal distance the surface, its slope, velocity and pressure also converge exponentially with a fixed horizontal translation (compare the fluid fields at equal normalized stream level). The left-end version holds separately. If both ends satisfy the hypothesis, they have the same limiting wave up to translation, including the possibility of two laminar limits. Persistent oscillation excludes the laminar alternative.

Here and below exponential convergence allows constants depending on the wave and the starting section. It suffices in the comparison itself to have the two centred fields uniformly small in sup norm. The stated $D$ assumption supplies that bound. The smallness threshold need not be uniform as $m\downarrow1$ or $b\downarrow0$. We prove an implication for existing solutions. There is no assumption of a small core, symmetry, prescribed period or flat-flow Bernoulli constant. This leaves large tails and the existence of pulses with specified tails open.

### 2. Exact boundary equation and the constant mode

Let $Q$ be the common Bernoulli constant, so pressure is $p=Q-Y-|\nabla\phi|^2/2$. Put $R=|(X+iY)_s|$. With graph curvature $\kappa=\partial_s\alpha_1/R_1$ the surface pressure is $-b\kappa$ [3]. The metric and curvature give

$$
Y_1=\int_0^1 R\cos\alpha\,dt,\qquad
b\,\partial_s\alpha_1=\frac{m^2}{2R_1}+(Y_1-Q)R_1. \tag{1}
$$

In particular $Q$ is within $O(\epsilon)$ of $1+m^2/2$. Indeed the two metric quantities are within $O(\epsilon)$ of 1 by the one-dimensional embedding into continuous functions. Integrate (1) over an interval of length one, use the endpoint bound for $\alpha_1$ and divide by the integral of $R_1$. This also works on the left.

There is consequently a unique **nearby** $d$ satisfying

$$
Q=d+m^2/(2d^2),\qquad d=1+O(\epsilon),\qquad m^2>d^3.
$$

The derivative at 1 is $1-m^2\ne0$. We only use this branch. Define $\beta=\beta^0+\log d$, so $R=d e^{-\beta}$. In these centred variables the laminar state is zero. Both ends use the same $d$. If the reference depth is prescribed as a one-sided spatial mean, convergence implies that the corresponding limiting wave has that mean. For a symmetric two-sided average the same follows when both ends satisfy the hypothesis and have been matched. The nearby laminar comparison depth need not be imposed as that mean.

The Cauchy–Riemann equations for the complex logarithm give $\alpha_s=\beta_t,\ \beta_s=-\alpha_t$. Set

$$
A=\frac{m^2}{bd},\qquad C=\frac{d^2}{b},\qquad
\mu=1/A,\qquad \nu=C/A=d^3/m^2<1 .
$$

Writing $I=\int_0^1(e^{-\beta}\cos\alpha-1)\,dt$, equation (1) becomes

$$
\partial_s\alpha_1=F(\alpha,\beta)
=A\sinh\beta_1+C e^{-\beta_1}I
=A\beta_1-C\int_0^1\beta\,dt+N(\alpha,\beta). \tag{2}
$$

The nonlinear part of the vector field is $(N,0,0)$ from $D$ into $\mathcal X=\mathbb R\times L^1(0,1)^2$. It is real analytic by the trace and product bounds and vanishes to second order. More precisely for two states bounded in sup norm by $\delta$,

$$
|\Delta N|\le c\delta\bigl(|\Delta\beta_1|+
\|\Delta\beta\|_2+\|\Delta\alpha\|_2\bigr), \tag{3}
$$

by the mean value formula on the scalar exponentials, trigonometric functions and integral. Here $\Delta$ denotes a difference and $\|\cdot\|_2$ refers to $t$. Constants written $c$ may increase and can be chosen uniformly for $d$ in a small closed interval around 1.

Introduce the exact linear change of field

$$
v(s,t)=-\int_0^t\beta(s,u)\,du.
$$

Then $v_s=\alpha$, $v_t=-\beta$, $v(s,0)=0$, $v_{ss}+v_{tt}=0$ and

$$
v_{ss}(s,1)=-A v_t(s,1)+C v(s,1)+N. \tag{4}
$$

For example $v_s=-\int_0^t\beta_s=\alpha(s,t)-\alpha(s,0)$, which explains the use of the bed condition here. This primitive is generally different from the surface displacement. Conversely such a harmonic $v$ with (4) gives the fields in (2). Integrating the holomorphic derivative $d e^{-\beta+i\alpha}$ on the strip reconstructs a flow with (1) and constant stream levels on both boundaries. For small states its real part is positive, so on the convex strip integration along the straight segment between any two points proves injectivity. For periodic small states the primitive map advances by a positive real increment per period, as seen at the bed. This gives actual periodic Euler waves.

### 3. The linear splitting used in the comparison

For $V=\{f\in H^1(0,1): f(0)=0\}$ put

$$
K(f,g)=\int f_t g_t-\nu f_1g_1,\qquad
M(f,g)=\int fg-\mu f_1g_1, \tag{5}
$$

where unmarked integrals are over $0<t<1$. We use real forms and their Hermitian versions for spectral arguments. The mass form $M$ also acts on $L^2\oplus\mathbb R$ with a separate top component. Integration by parts gives

$$
M(v_{ss},g)=K(v,g)-\mu N g_1. \tag{6}
$$

Indeed the boundary term $-v_t(1)g_1$ from the bulk cancels the derivative term from (4). We have $K(f,f)\ge(1-\nu)\|f_t\|_2^2$. The form $M$ has exactly one negative direction in the sense of index, since it is positive on zero-trace functions and is negative on a sufficiently narrow triangular function with unit top value.

The compact self-adjoint operator $T$ on $(V,K)$ defined by $K(Tf,g)=M(f,g)$ is injective (test first against interior functions). Compactness follows from the compact embedding into $L^2$ and the finite-dimensional trace. The spectral theorem gives one simple negative eigenvalue $-1/k^2$ and otherwise positive eigenvalues tending to zero. The negative eigenfunction with unit top value is

$$
e(t)=\sinh(kt)/\sinh k,\qquad
K(e,g)=-k^2 M(e,g),\qquad
D_*(k)=0,\quad D_*(q)=Aq\coth q-C-q^2. \tag{7}
$$

In fact each positive zero would yield an eigenfunction of $T$ for a negative eigenvalue. With $q\coth q$ extended at zero, $D_*(0)=A-C>0$. Differentiating the normalized solution $e_q$ of $e_q''=q^2e_q$ and using its fixed endpoint values gives $(q\coth q)'=2q\int e_q^2$, whence $D_*'(k)=2Ak M(e,e)<0$. For $d=1$, (7) is precisely the original physical dispersion relation. The wave number here is in $s$, and $d$ has been determined at the actual $Q$.

For clarity the linear operator on $\mathcal X$ with domain $D$ is

$$
L(a,\alpha,\beta)=(A\beta_1-C\int\beta,\ \beta_t,\ -\alpha_t).
$$

It is closed with equivalent graph norm by the transverse derivative components and trace bounds. The domain is dense by smooth approximation and narrow endpoint corrections. In fact the last two components of $L$ control both derivatives in $L^1$ and the first component is bounded in the domain norm. For any spectral parameter $\lambda$, the last two resolvent equations are a constant-coefficient first-order transverse system with $L^1$ data, bottom angle zero and one free initial value $\beta(0)$. The first equation with $a=\alpha_1$ determines that value unless the homogeneous problem has a nonzero solution. Variation of constants thus gives a bounded inverse into $D$ whenever the scalar coefficient is nonzero. This inverse is compact into $\mathcal X$. At zero the homogeneous problem has constant $\beta$, zero angle and $(A-C)\beta=0$. For $\lambda\ne0$ the eigenproblem is $K(v,g)=\lambda^2 M(v,g)$ by (6), with the converse by the transverse ODE (the weak equation gives $v_{tt}=-\lambda^2v$ and the top equation, and $\alpha=\lambda v,\ \beta=-v_t$). Hence only $\pm ik$ lie on the imaginary axis, and the remaining spectrum is real with $|\lambda|\ge\|T\|^{-1/2}$. For $\beta(0)=1$ with zero interior right-hand sides one has $\beta(t)=\cos(\lambda t)$ and $\alpha(t)=-\sin(\lambda t)$. The top residual of $\lambda I-L$ is

$$
-\lambda\sin\lambda-A\cos\lambda+C\sin\lambda/\lambda.
$$

At $\lambda=iq$ this is $-(\sinh q/q)D_*(q)$, so the two poles are simple, with one-dimensional eigenspaces. The flux and Bernoulli value are fixed, the potential offset is absent and the spatial mean is retained in (4). No gauge or constant mode has been discarded by dividing by a wave number.

The estimate we need on the complement is particularly simple. If $M(f,e)=0$, then $f_1=\mu^{-1}\int fe$. Consequently

$$
M(f,f)\ge(1-\|e\|_2^2/\mu)\|f\|_2^2
\ \ge c_0(\|f\|_2^2+|f_1|^2),\qquad c_0>0. \tag{8}
$$

Here $1-\|e\|_2^2/\mu>0$ follows from $M(e,e)<0$. This works also for a pair of bulk and top values. All strict margins persist locally in $d$ by (7).

### 4. An exact periodic disk with two section coordinates

We construct only the comparators needed below. For $\theta=\omega s$, $\omega$ near $k$, prescribe top value $f(\theta)$ for $v$. Its bottom-zero harmonic extension $E_\omega f$ multiplies the $n$-th Fourier mode by

$$
h_n(t)=\frac{\sinh(|n|\omega t)}{\sinh(|n|\omega)}\quad(n\ne0),\qquad h_0(t)=t.
$$

Let $P_\omega f=(E_\omega f)_t|_{t=1}$. Equation (4) is

$$
G(f,\omega)=\omega^2 f''+A P_\omega f-C f
-N(\omega\partial_\theta E_\omega f,-\partial_t E_\omega f)=0. \tag{9}
$$

Use real periodic functions with norm $\sum_n e^{|n|}(1+|n|)^j|\widehat f_n|$ for $j=2$ in the input and $j=0$ in the output. These are Banach algebras by convolution, also with continuous coefficient functions of $t$ and sup norms. The extension and its first derivatives cost at most one power of $1+|n|$, uniformly in a small complex neighborhood of $k$. This follows by writing the ratio using $e^{-|n|\omega(1-t)}$ and denominator $1-e^{-2|n|\omega}$. Cauchy estimates there give analytic dependence on $\omega$ in these operator bounds. Thus (9) is analytic, including the integral and trace in (2). Each fixed finite order of differentiation of the fields costs at most a polynomial in $|n|$, absorbed by the exponential weight when passing to unweighted sup norms.

The linear multipliers at zero are $D_*(|n|\omega)$. Away from $n=\pm1$ they are invertible at $k$, with inverse bounded by $c/(1+|n|)^2$, by (7) and the large-mode quadratic term. In particular the mean is solved for. Prescribe first harmonic $u\cos\theta+w\sin\theta$ and solve the complementary projection of (9) by the analytic implicit function theorem. The correction has zero first harmonic and is $O(u^2+w^2)$, since the linearization is diagonal for every nearby $\omega$.

The residual first harmonic is equivariant under translations and reflection of $\theta$ (the angle changes sign under reflection and occurs through its cosine in (2)). By local uniqueness of the complement, for $(u,w)=(r,0)$ the residual is a pure cosine with odd analytic coefficient in $r$ (translate by $\pi$). For general $z=(u,w)$ it is therefore $z\,g(|z|^2,\omega)$ with $g(0,\omega)=D_*(\omega)$. By (7) solve $g=0$ for $\omega=\omega(|z|^2)>0$, with $\omega(0)=k$. All neighborhoods can be chosen uniformly for $d$ near 1 by including $d$ as a parameter.

Let $\mathcal P(z)$ denote the resulting state at $s=0$ and use the same parametrization for its primitive. Translation advances the parameter by

$$
\Phi_\tau(z)=
\begin{pmatrix}\cos l&\sin l\\-\sin l&\cos l\end{pmatrix}z,
\qquad l=\omega(|z|^2)\tau. \tag{10}
$$

In particular $\Phi$ is a group on a small disk and
$\operatorname{Lip}(\Phi_\tau)\le c(1+|\tau|)$ there by differentiation. Each nonzero member has nonzero first harmonic in $v_1$. The physical surface also has nonzero first harmonic for small nonzero $z$ in its own period coordinate. Indeed $Y_1=d+d v_1+O(|z|^2)$ and $X_s(s,1)=d+O(|z|)$, so after rescaling a physical period to $2\pi$ the change of angle from $\theta$ is $O(|z|)$ on that period.

Use the section observation

$$
\Pi(v,\alpha)=
\left(\frac{M(v,e)}{M(e,e)},\frac{M(\alpha,e)}{M(e,e)}\right).
$$

At $s=0$ the linear terms of $v,\alpha$ are $u e,k w e$. Thus $\Pi\mathcal P$ is a local diffeomorphism with derivative $\operatorname{diag}(1,k)$ and locally Lipschitz inverse. We have an invariant disk tangent to the oscillatory pair. The next estimate proves its completeness for small entire solutions and its tracking property on an end.

### 5. The half-strip comparison estimate

Translate the end to $s\ge0$. Compare two exact solutions at the same $m,b,Q,d$, both with centred fields bounded pointwise by $\delta$ on this half-strip. For example one may be a small wave from Section 4. Write

$$
h=\Delta v,\quad P=h_s=\Delta\alpha,\quad B=-h_t=\Delta\beta,\quad f=\Delta N.
$$

Suppose the two observations $\Pi$ agree at a section $S\ge1$. We show for some fixed small $\lambda>0$ that

$$
\int_0^\infty W\left(\|h_t\|_2^2+\|h_s\|_2^2+|P_1|^2+|B_1|^2\right)ds
\le c\delta^2 e^{-2\lambda S},\qquad W=e^{-2\lambda|s-S|}. \tag{11}
$$

This is a comparison of solutions already defined on the end. No evolution of arbitrary elliptic Cauchy data is needed.

**Trace control.** Conjugacy gives
$\partial_t(B^2-P^2)=2\partial_s(BP)$.
Integrate after multiplication by $t W$. Integration in $t$ produces the top value and the bulk term, and integration in $s$ gives

$$
\int W(B_1^2-P_1^2)\,ds
=\iint W(B^2-P^2)\,dt\,ds
-2\iint t W' BP\,dt\,ds
-2W(0)\int t B(0,t)P(0,t)\,dt.
$$

The remote boundary term tends to zero by boundedness. For $0<\lambda\le1$, denoting by $E$ the left-hand side of (11) with $|B_1|^2$ omitted, and by $R_0=\delta^2W(0)$ the endpoint scale, we obtain

$$
\int W|B_1|^2\,ds\le c(E+R_0),\qquad
\int W|f|^2\,ds\le c\delta^2(E+R_0) \tag{12}
$$

by (3). This is needed because the bulk norm of $h_t$ alone does not control its trace.

**Oscillatory component.** Write $h=a e+y$ with $a=M(h,e)/M(e,e)$, so $M(y,e)=M(y_s,e)=0$. By (6) and (7),

$$
a''+k^2a=-\mu f/M(e,e),\qquad a(S)=a'(S)=0.
$$

In either direction from $S$ the sine and cosine kernels are bounded. After multiplication by $W^{1/2}$ the integration kernel is bounded by $c e^{-\lambda|s-r|}$ between $S$ and $s$. The $L^1$ kernel bound or Young's inequality gives

$$
\int W(a^2+|a'|^2)\,ds\le c\lambda^{-2}\int W |f|^2\,ds. \tag{13}
$$

**Complement.** In (6) for the difference take $g=y(s)$. All terms involving $a$ drop out. Integrating in $s$ gives

$$
\begin{aligned}
\int W\{M(y_s,y_s)+K(y,y)\}\,ds
&=[W M(y_s,y)]_0^\infty-\int W' M(y_s,y)\,ds\\
&\quad+\mu\int W f y_1\,ds .
\end{aligned} \tag{14}
$$

This calculation may first be made on a finite interval split at $S$, where the two interface terms cancel. The bracket is bounded in absolute value by $c R_0$ since $h,h_s,a,a'$ are uniformly $O(\delta)$. By (8) and positivity of $K$, the left controls

$$
E_y=\int W(\|y_t\|_2^2+\|y_s\|_2^2+|\partial_s y_1|^2)\,ds.
$$

Use $|y_1|+\|y\|_2\le 2\|y_t\|_2$ and $|W'|\le2\lambda W$ to bound the middle term by $c\lambda E_y$. Cauchy and Young inequalities absorb the last term up to $c\int W f^2$. First fix $\lambda$ small enough to obtain
$E_y\le c(R_0+\int W f^2)$. Then (13) and (12) give

$$
E\le c_\lambda R_0+c_\lambda\delta^2(E+R_0).
$$

Choosing $\delta$ sufficiently small proves (11). Indeed the decomposition gives $E\le c(E_y+\int W(a^2+|a'|^2)\,ds)$ and we need $c_\lambda\delta^2<1/2$ after fixing $\lambda$. On the entire line the same argument has no endpoint terms, giving $E=0$ whenever the observations agree at one section. In particular every sufficiently small entire solution is on the constructed disk, by matching it at that section.

### 6. One fixed phase, including a vanishing limit

Shrink the original $\epsilon$ so that the observed states are in a smaller inverse chart from Section 4 and all their periodic comparators satisfy the chosen $\delta$ bound for all $s$. This is possible because centring changes the field by $O(\epsilon)$, the observation is bounded by the sup norm and the disk is smooth. At each positive integer $n$ choose $z_n$ with the same observation as the solution at $s=n$. Compare it to $\mathcal P(\Phi_{s-n}z_n)$ using (11).

On $[n,n+1]$ the weighted estimate and (12) give $\|f\|_{L^2}\le c e^{-\lambda n}$. Integrating the oscillator equation with the two zero data at $n$ shows that the observation error at $n+1$ is at most $c e^{-\lambda n}$. The periodic solution at the next section has parameter $\Phi_1z_n$ in the same disk. The inverse chart gives

$$
|z_{n+1}-\Phi_1 z_n|\le c e^{-\lambda n}.
$$

The parameters transported to the same origin, $\zeta_n=\Phi_{-n}z_n$, satisfy

$$
|\zeta_{n+1}-\zeta_n|\le c(2+n)e^{-\lambda n}.
$$

Hence $\zeta_n\to\zeta_*$ inside the larger disk and
$|\zeta_n-\zeta_*|\le c(1+n)e^{-\lambda n}$. Using (10) again, on each $[n,n+1]$ the matched periodic solution differs from $\mathcal P(\Phi_s\zeta_*)$ by $O((1+n)^2e^{-\lambda n})$ in $D$ and in any fixed smooth field norm. This follows from bounded derivatives of the periodic family on the disk, including the fields obtained by spatial differentiation along (10). There is no division by a radius. The same proof covers $\zeta_*=0$.

Thus for the difference from this **one fixed wave**, with $P,B$ as above and any $0<\gamma<\lambda$, we have

$$
\|(P,B)\|_{L^2([n,n+1]\times[0,1])}
+\|(P_1,B_1)\|_{L^2([n,n+1])}\le c_\gamma e^{-\gamma n}. \tag{15}
$$

This proves more than convergence in distance to a periodic orbit. For instance $e^{i(s+\log(1+s))}$ stays on the unit circle without approaching any fixed translate of $e^{is}$. Its successive phase errors are not summable. The estimate above controls the accumulated phase even with amplitude-dependent periods.

### 7. Recovery of the transverse norm

Here is a local regularity argument for (15). All local estimates below use fixed nested $s$ intervals about $[n,n+1]$, starting, for example, with $[n-8,n+9]$ and shrinking by a unit when a cutoff is needed. A finite enlargement of (15) preserves the exponential bound for large $n$. Write $L_n=c_\gamma e^{-\gamma n}$, increasing the constant as needed.

1. Equation (2) gives $\|\partial_s P_1\|_{L^2}\le L_n$ by (15) and the bounded first derivatives of the scalar nonlinearities. Since $P$ is harmonic and vanishes at the bed, the local $L^2$ norm of $\nabla P$ is at most $L_n$ on a smaller interval. Explicitly use $\chi^2(P-tP_1)$ as a zero-boundary test against the harmonic equation with an $s$ cutoff $\chi$. Absorbing half of $\int\chi^2|\nabla P|^2$ bounds the remainder by a constant times the squared norms of $P,P_1,\partial_s P_1$ on the larger interval. Conjugacy gives the same gradient bound for $B$.
2. Apply the trace identity of Section 5 with a compact cutoff weight $\chi^2$ to the horizontal difference quotients of $B,P$. Their bulk $L^2$ norms and the top quotient of $P$ are bounded by Step 1 uniformly for sufficiently small shifts. The term with $(\chi^2)'$ uses just these bulk bounds. Thus $\|\partial_s B_1\|_{L^2}\le L_n$ locally by passage to the limit.
3. Differentiate the difference in (2) once. In the chain rule write the difference as the first derivative of $F$ at the given state acting on the derivative difference, plus the difference of first derivatives acting on the smooth comparator derivative. The first term uses Step 1 and the top trace from Step 2. For the second term the comparator derivatives are uniformly bounded, and the coefficient differences are bounded in $L^2$ by (15), using the explicit product and integral in (2). It follows that $\|\partial_s^2 P_1\|_{L^2}\le L_n$. Repeat the zero-boundary test of Step 1 on the horizontal difference quotients of $P$. This controls $\nabla\partial_s P$ and by conjugacy $\nabla\partial_s B$ in local $L^2$.
4. These bounds give $H^1$ in $s$ with values in $H^1(0,1)$ for both differences. The interval inequality $\sup_s\|u(s)\|\le c(\|u\|_{L^2_s}+\|u_s\|_{L^2_s})$ for Hilbert-valued functions now gives the uniform exponential bound in $H^1_t$, hence also in $D$. Difference quotients in these steps may be taken inside the larger intervals, so no end data for derivatives are needed.

**Regularity of the strip argument.** The same estimates work for strong strip solutions in $C^0_{\rm loc}(D)\cap C^1_{\rm loc}(\mathcal X)$ with the chart and classical force balance as above. Here are details to avoid assuming global higher norms. The embedding of $W^{1,1}$ gives joint continuity up to both edges. After trimming one more unit at the finite end, convolve horizontally with a smooth compactly supported approximate identity. Conjugacy then gives smooth transverse derivatives up to the edges, by replacing each transverse derivative with a horizontal derivative of the conjugate. In (4) and (6) convolve the given forcing $N$ as well. On each compact substrip the smoothed fields, their top values, and the convolved forcing converge uniformly. The trace identity and the integrated identity (14) on finite intervals therefore pass to the limit, since they involve just these fields and their primitives. The projected equation holds distributionally with continuous forcing, hence classically. The zero data in (13) are imposed on this limiting equation. In Section 7 the zero-boundary test can likewise be applied to the smoothed harmonic functions using their smoothed top values. Uniform bounds on the gradients pass by weak compactness in $L^2$. Horizontal difference quotients commute with this convolution, and the chain rule in Step 3 uses the resulting local first derivatives and bounded coefficients in (2). This justifies the argument in the graph domain without an assumed differentiable spatial flow.

### 8. Physical phase and matching across a large core

Let $(X_*,Y_*)$ be the reconstruction of the fixed comparator. The two complex derivatives with respect to $s$ differ uniformly by $O(e^{-\gamma s})$. Integrating along the bed gives $X(s,0)-X_*(s,0)\to L$ with exponential error. Integrating up each section gives the same horizontal offset $L$ at every $t$ and zero vertical offset, since both beds are at height zero. At fixed $t$, $X_s=R\cos\alpha$ and its comparator are bounded below by a positive constant and above by a finite one. Inversion therefore gives exponential convergence in physical $X$ after the one translation $L$, with a possibly smaller rate. Apply the smooth velocity formula $(m/R)(\cos\alpha,\sin\alpha)$, Bernoulli and the slope $\tan\alpha_1$ to obtain the claimed fields. The physical wavelength is the integral of $X_{*,s}(s,0)$ over one conformal period. It need not equal $2\pi/k$.

For $s$ tending to $-\infty$ use $(\alpha,\beta)(s,t)\mapsto(-\alpha(-s,t),\beta(-s,t))$. This preserves (2) and the strip equations. Reflection on the disk reverses the sign of the sine coefficient. Undoing it gives a wave on the same disk.

For any vertical cut with surface height $\eta(X)$ and tangent angle $\theta$, the dimensionless flow force is

$$
J=\int_0^\eta (p+u^2)\,dY-b\cos\theta, \tag{16}
$$

where $(u,v_{\rm vel})$ is the chosen velocity (here $u$ denotes horizontal velocity). Indeed $\partial_X(p+u^2)+\partial_Y(uv_{\rm vel})=0$ and the kinematic boundaries give derivative of the integral $p_{\rm surf}\eta_X=-b\kappa\eta_X=b(\cos\theta)_X$. This proof uses no change of variables across the core. In particular the limits at the two ends must have the same $J$.

For a conformal cut replace the integral by the integral of
$(p+u^2)dY-uv_{\rm vel}\,dX$ from bed to surface. This closed form has zero bed contribution, and on the surface its restriction is $b\,d\cos\theta$. Thus the corrected force is unchanged. Since $(X_t,Y_t)=R(-\sin\alpha,\cos\alpha)$, it equals

$$
J=QY_1-\tfrac12Y_1^2+\frac{m^2}{2d}\int e^\beta\cos\alpha\,dt-b\cos\alpha_1.
\tag{17}
$$

At the centred flat state the linear terms cancel by $Q-d=m^2/(2d^2)$. With $J_0$ its value there, Taylor expansion gives

$$
J-J_0=\frac{m^2}{2d}\{K(v,v)-M(\alpha,\alpha)\}
+O(\|(\alpha,\beta)\|_\infty^3),\tag{18}
$$

using $Y_1=d+d v_1+\tfrac d2\int(\beta^2-\alpha^2)+O(\|(\alpha,\beta)\|_\infty^3)$. In particular the angular surface term contributes $+b\alpha_1^2/2$.

On the disk $J=J_0+j(|z|^2)$ by conservation under all rotations (10) and analyticity. Equations (7) and (18) show

$$
j'(0)=\frac{m^2}{2d}K(e,e)>0.
$$

Hence for small radii equality of forces gives equal radii, including zero. Two such waves are translates by (10) and reconstruction. When the common radius is zero we conclude only exponential convergence to the same laminar state. Any fixed nondecaying Fourier component in physical distance must be a harmonic of the limiting train, since the decaying error has zero one-sided long-interval Fourier averages at every frequency.

### 9. Hamiltonian and symplectic check

The classification already follows from Sections 1–8. For clarity, the following verifies the geometry on the constructed disk without assuming a symplectic structure for an arbitrary Levi-Civita centre manifold.

For $s$ as time, the vector field in (10) is $Z=\omega(|z|^2)(w,-u)$ in the two coefficient coordinates $(u,w)$ of Section 4. The form

$$
\Omega_s=\frac{2j'(|z|^2)}{\omega(|z|^2)}\,du\wedge dw
$$

is smooth, closed and nondegenerate near zero, and $\iota_Z\Omega_s=dJ$. This is an intrinsic formula. There is also a check by restriction of the canonical form for **physical** $X$ as time.

Write $H(X,t)$ for the physical height at stream level $t$ and $U=H_X$. On these small waves $H_t>0$, the two velocity components are $m/H_t,mU/H_t$, and $H(X,0)=0$. The spatial Lagrangian is

$$
\mathscr L=\int\frac{m^2(1+U^2)}{2H_t}\,dt
+QH_1-H_1^2/2-b\sqrt{1+U_1^2}.
$$

Its bulk equation
$\partial_X(m^2 U/H_t)-\partial_t(m^2(1+U^2)/(2H_t^2))=0$
is irrotationality after the coordinate change. Its top equation is
$-m^2(1+U_1^2)/(2H_t(1)^2)+Q-H_1+b\partial_X(U_1/\sqrt{1+U_1^2})=0$,
which is (1) since $U_1=\tan\alpha_1$ and $H_t=R/\cos\alpha$ at fixed $X$. With momenta $p_H=m^2U/H_t$, $\pi=-bU_1/\sqrt{1+U_1^2}$, the Legendre energy $\int p_H U+\pi U_1-\mathscr L$ equals $-J$ by (16). Here the first integral uses $dt$. With $\mathrm d$ denoting variations, the canonical form is

$$
\Omega_X=\int\mathrm d H\wedge\mathrm d p_H\,dt
+\mathrm d H_1\wedge\mathrm d\pi .
$$

Indeed varying the energy cancels the $\mathrm d U$ terms, and integrating the $\mathrm d H_t$ term in $t$ using the two equations above gives $\iota_{\partial_X}\Omega_X=\mathrm d(-J)$ along this family, where the contraction is by the state velocity. More explicitly the energy variation is

$$
\int (U\,\mathrm d p_H-\partial_Xp_H\,\mathrm d H)\,dt+
U_1\,\mathrm d\pi-\partial_X\pi\,\mathrm d H_1.
$$

Parametrize a physical section by taking $X=0$ at the bed point $s=0$. At fixed $X=0$ the conformal sections used at other $t$ are shifted by $O(|z|)$, which does not alter linear variations because the reference fields and height at fixed $t$ are constant in $s$. The section variations are

$$
H=d\cdot t+d\,u e(t),\qquad U=k w e(t),\qquad
p_H=(m^2/d)k w e(t),\qquad \pi=-bk w,
$$

up to terms of order $|z|^2$. The pullback at the origin is $m^2 k M(e,e)\,\mathrm d u\wedge\mathrm d w\ne0$. It remains symplectic locally. Indeed advancing the physical cut moves the bed label at rate $ds/dX=1/R(s,0)$, so this disk is invariant in physical sections as well. The two descriptions have different time parameters and Hamiltonian signs. At zero the physical linear frequency is $k/d$, in agreement with (18) and this pullback. No unit-frequency rescaling in canonical coordinates is implicit.

### 10. Scope of the correction and source checks

- **Why the old argument fails.** The all-line inclusion does not show that a solution in a small set only on a half-line lies on, or is tracked by, the centre manifold. In an inhomogeneous equation even a bounded unstable component can be nonzero, as illustrated by $y'=y+e^{-s}$ with $y=-e^{-s}/2$. Sections 4–7 supply a new proof for this Euler problem. They use neither a general half-line foliation theorem nor a well-posed spatial Cauchy problem.
- **What is used from the literature.** The conventions and problem are checked against [1–3]. In [2] the finite-dimensional Theorem 1(ii) has an all-line premise, and the water-wave discussion in Section 2 after (11) concerns small bounded solutions on the line. Iooss and Kirchgässner [4] work with a different Hilbert formulation, $\mathbb R\times L^2(0,1)^2$ with an $H^1$ domain and trace restrictions, a resolvent estimate (2.11) and nonlinear regularity (2.13). Their Theorem 2.2(ii) explicitly requires smallness at all real sections. The near-critical reduction for weak tension retains four dimensions. The Hilbert theorem stated in [5], Theorem 4.1, also assumes a separated projection, a resolvent bound on the complement, graph-norm smoothness and compatible Hamiltonian and reversibility hypotheses. Part (ii) is for the whole line and (iv) concerns the restriction of the symplectic form. It cannot be applied to the $L^1$ formulation merely on the basis of a gap. The infinite-cylinder Theorem 1.1 of [6] assumes a simple zero transverse mode in (1.7), absent here. No reduction theorem from [2,4–6] is invoked in the proof. In particular (8) and (11) replace a possible appeal to abstract spatial evolution estimates.
- **Other wave regimes.** Theorem 5.1 of [4] already gives finite-depth quasiperiodic waves under rotation-number and frequency-map hypotheses in a near-critical regime. That theorem concerns waves on tori. It does not construct a pulse attached to a torus, or assert arbitrarily small tori at a fixed supercritical pair in the fixed-flux gauge here. Our estimates lose uniformity, for example through $1-\nu$ in (5). The travelling-wave calculations in [7] should be distinguished from that paper's separate bottom-forced evolution examples. The exact construction in [8] is at infinite depth. Neither addresses this half-strip comparison.
- **Limits of the earlier checks.** The original finite coefficient loop and a few sample values do not prove a spectral or tracking theorem. In particular the old coefficient test at index 2 contains no Bond parameter. Loss of a quadratic small-wave term at $b=1/3$ is not itself a breakdown of the present fixed-supercritical argument. At $m=1,d=1$ both the recentering derivative and the coercivity margin vanish. The old claim about insufficient surface-height control is here replaced by the more limited statement that this proof assumes small angle and log speed through the layer. The paper [1] leaves the tail class open after (2.4). This result addresses only the specified small-state case.

### References checked

1. D. Dutykh, D. Clamond and A. Durán, [Efficient computation of capillary-gravity generalized solitary waves](https://arxiv.org/pdf/1510.06605v2), Section 2, especially (2.1)–(2.4).
2. G. Iooss, [Travelling Water-Waves, as a Paradigm for Bifurcations in Reversible Infinite Dimensional “Dynamical” Systems](https://ems.press/content/book-chapter-files/27273), ICM 1998, pp. 612, 617–619, (9)–(11).
3. T. Gao, Z. Wang and J.-M. Vanden-Broeck, [On asymmetric generalized solitary gravity–capillary waves in finite depth](https://pmc.ncbi.nlm.nih.gov/articles/PMC5095445/), Section 2, (2.2)–(2.5).
4. G. Iooss and K. Kirchgässner, [Water waves for small surface tension: an approach via normal form](https://doi.org/10.1017/S0308210500021119), Proc. Roy. Soc. Edinburgh A 122 (1992), 267–299, [article text](https://math.univ-cotedazur.fr/u/iooss/publis1/Io-Ki92.pdf), Sections 2, 3 and 5, in particular pp. 275 and 293–294.
5. T.-Y. Hsiao, Z. Liang, G. To and Y. Zhang, [Existence of pure capillary solitary waves in constant vorticity flows](https://arxiv.org/pdf/2602.01431v1), Section 4.3, Theorem 4.1 (statement of the abstract result, different physical problem).
6. R. M. Chen, S. Walsh and M. H. Wheeler, [Center manifolds without a phase space for quasilinear problems in elasticity, biology, and hydrodynamics](https://arxiv.org/pdf/1907.04370v1), Section 1.1, Theorem 1.1.
7. J. Wilkening and X. Zhao, [Spatially quasi-periodic water waves of finite depth](https://arxiv.org/pdf/2301.01289v2), abstract and introduction.
8. B. He, H. Xiao and J. Cao, [Spatially quasiperiodic gravity–capillary travelling waves in infinite depth](https://arxiv.org/pdf/2612.10925v1), Theorem 1.1 and Section 1.1.
