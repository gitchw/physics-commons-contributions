# An interval proof for HHT row 5

## Result and scope

Use the numbering of Hristov, Hristova and Tanikawa (HHT), equation (3) and Section 5.3 of [arXiv:2510.22802v1](https://arxiv.org/pdf/2510.22802v1). Take $G=m_1=m_2=m_3=1$ and start the three bodies at $(-1,0),(0,0),(1,0)$, with velocities $u,-2u,u$ where $u=(x,y)$. Write $c=(X_0,Y_0,T_0/4)$ for the decimal center from [numbered row 5](https://db2.fmi.uni-sofia.bg/3bodystab971/ics_971_100_num.txt), as specified by `X0`, `Y0` and `T0` in [verify.py](verify.py).

**Claim.** In the closed max-norm cube of radius $10^{-85}$ about $c$ there is a unique solution $(x,y,\tau)$ of the three shooting equations below. It gives a collision-free orbit of least period $T=4\tau$. On its energy level at zero angular momentum the translation- and rotation-reduced full-period section map has two simple elliptic pairs, no resonance through order four and a negative definite Birkhoff twist in the convention of Section 6. In turns per action,

$$
\left|\det D-371.37320344864327\right|<10^{-12}.
$$

The tighter printed ball in [check_output.txt](check_output.txt) is $371.3732034486432706\pm3.88\times10^{-17}$. The determinant is computed before rounding the four matrix entries for display. This is a computer-assisted proof for one orbit. The numerical hypotheses are checked locally. The invariant-torus conclusion uses the classical KAM criterion as in [Kapela and Simó, Sections 4.6–4.7 and 5.2](https://arxiv.org/pdf/1105.3235v1).

## 1. State, shooting and symmetry

Denote the physical positions by $r_i$. The vectors actually evolved in [flow.cpp](flow.cpp) are

$$
X_1=r_2-r_1,\quad X_2=r_3-r_2,\quad X_3=r_1-r_3 .
$$

With $g(X)=X(X\cdot X)^{-3/2}$ their accelerations are $-2g(X_i)+g(X_j)+g(X_k)$ for the other two indices $j,k$. The equations preserve the sum-zero constraints on positions and velocities. In this notation `jacobi` constructs

$$
A=-X_3=r_3-r_1,\qquad
B=(X_1-X_2)/2=r_2-(r_1+r_3)/2,\qquad
V=\dot A,\quad W=\dot B.
$$

These formulas fix the ambiguity in the original description. At zero center of mass the kinetic energy is $|V|^2/4+|W|^2/3$. Conjugate momenta are $P=V/2$ and $Q=2W/3$. In particular $H=3(x^2+y^2)-5/2$ at the start and $A\times P+B\times Q=0$. The planar cross product is the signed scalar determinant.

Let $f(x,y,\tau)$ be the values at time $\tau$ of

$$
(A\cdot B,\ A\cdot V,\ A\times W).
$$

For a zero of $f$, let $L$ be the spatial reflection in the line parallel to $A(\tau)$ through the origin. The two time reversors on $(A,B,V,W)$ are

$$
I=(A,-B,-V,W),\qquad K=(LA,-LB,-LV,LW).
$$

Here $I$ combines central inversion, the swap $1\leftrightarrow3$ and velocity reversal. $K=LI$ uses the same reflection on all four vectors. Both reverse this flow by equal masses and orthogonal invariance. The initial state is fixed by $I$ and $f=0$ makes the quarter state fixed by $K$. Reversibility gives $z(2\tau)=Kz(0)=Lz(0)$ and hence $z(4\tau)=z(0)$ since $L^2=1$. This proves inertial closure, including the velocities. The isometries and relabelings extend the quarter-period clearance bound to the whole period.

## 2. Why the integrator encloses the jets

### Finite algebra and recurrence

For each individual starting jet represented by the input balls, work in the real polynomial algebra in the specified parameters modulo degrees above $d=0,1,3$. Use ordinary Taylor coefficients. Put

$$
\|p\|=\sum_\alpha |p_\alpha|\rho^{|\alpha|},\qquad
\|X\|=\sqrt{\|X_x\|^2+\|X_y\|^2}.
$$

Here $\rho=10^{-\mathrm{scale}}$ is positive. The scalar norm is submultiplicative by convolution, and Cauchy–Schwarz bounds the dot product by the product of vector norms. Use the maximum over the three pairs. These are norms on finite jets, with no assumption of convergence on an initial-data polydisc. On a collision-free time interval, differentiating the ODE or reducing its power series in the parameters gives this same jet ODE by uniqueness.

Scale time on each step to $s\in[0,1]$ with physical duration $h>0$. For a single pair write $X(s)$ for the degree $N+1$ position polynomial and $D(s)=X(s)\cdot X(s)$ for the **full** polynomial. Write $D_{<N}$ for its stored truncation, $F=[D^{-3/2}]_{<N}$ and $G=[XF]_{<N}$, with truncation here in time only. The recurrence integrates the force polynomials twice with factor $h^2$, starting at the input position and with scaled derivative $h$ times the input velocity. The lower coefficients needed at each step are already available.

In `PairFlow::force`, $\mathcal E$ counts total time plus parameter degree. The identity $2D\mathcal E F+3F\mathcal E D=0$ holds below time degree $N$. For total weight $w>0$, a product containing a nonconstant $D$ term of weight $j$ has factor $2(w-j)+3j=2w+j$. Thus the new $F$ coefficient is minus the convolution with factors $1+j/(2w)$ divided by the scalar constant of $D$. The code omits only the constant $D$ factor in those sums. Weight zero uses the positive square root. This proves the recurrence, including the parameter terms at time zero. All subsequent estimates apply to exact polynomial coefficients enclosed by these ball operations.

### Residual of the force polynomial

For time polynomials denote the sum of norms of all coefficients of degree at least $N$ by $[\,\cdot\,]_{\ge N}^{\rm norm}$. The code bounds this sum for a product by summing the products of coefficient norms with indices adding to at least $N$ (`weights`, `tail`, `omitted`). In particular `DT` bounds the discarded part of $D$ from the two coordinate squares. The quantity `rem` bounds the sum of $\|D_j\|\|F_k\|$ over $j+k\ge N$ by using the stored $D_{<N}$ and adding `DT` times the entire coefficient sum of $F$.

The following estimates are per pair. Let $a$ be the constant vector of $X(0)$ and $r=|a|$. The quantity `movement` bounds $\sup_s\|X(s)-a\|$ by summing all positive time degrees and all nonconstant parameter terms at time zero, separately by coordinate. The accepted tube test implies $\|X-a\|<r/5$. Hence

$$
\|D-r^2\|\le (2/5+1/25)r^2=11r^2/25.
$$

Put $\beta=14/25$. Binomial series about $r^2$ give $\|D^{-p}\|\le r^{-2p}\beta^{-p}$ for $p>0$ and $\|D^{1/2}\|\le r(2-\sqrt\beta)$, the latter by summing the absolute nonconstant coefficients of the square-root series.

For the **time** derivative define $R=2D F'+3D'F$. All coefficients below degree $N-1$ vanish by construction. Each remaining contribution has weight $2k+3j\le 8N+4$ since $j\le2N+2$, $k\le N-1$. Integration of $s^{j+k-1}$ supplies the factor $1/(j+k)\le1/N$. Since $D(0)^{3/2}F(0)=1$ in the jet algebra,

$$
F(s)-D(s)^{-3/2}
=\tfrac12 D(s)^{-3/2}\int_0^s D(t)^{1/2}R(t)\,dt .
$$

Thus its norm is at most

$$
\frac{2-\sqrt\beta}{2\beta^{3/2}}
\frac{(8N+4)\,\mathrm{rem}}{Nr^2}
< 2\frac{(8N+4)\,\mathrm{rem}}{Nr^2}
$$

when the majorant is positive, with equality at zero understood in the non-strict bound. The last expression is `ef`. The two omitted coordinate products give `ex` and `ey`. Since $\|X\|\le6r/5<2r$, `defect` bounds $\|G-g(X)\|$ on the entire step by $\sqrt{\mathrm{ex}^2+\mathrm{ey}^2}+2r\,\mathrm{ef}$. This argument uses a finite residual, without a conjecture about the ratio of successive Taylor coefficients.

### From defect to true solution

Let $e$ be the maximum of the three defects and $r_*$ the minimum of the three starting distances. The acceleration discrepancy is at most $4e$ by the row sums. In each tube $\|Y-a\|\le r/5$, differentiating $g$ gives the operator bound

$$
\|g'(Y)\|\le r^{-3}\left(\beta^{-3/2}
+3(6/5)^2\beta^{-5/2}\right)<22r^{-3}.
$$

The two numerical inequalities above follow already from $\sqrt{\beta}>37/50$. Thus the full acceleration has Lipschitz constant $C=88/r_*^3$ on this convex tube. The accepted tests are

$$
Ch^2<1,\qquad
5(\mathrm{movement}_i+4h^2e)<r_i
$$

where $r_i$ in this display denotes a starting **distance**. On the closed sup-norm ball of position paths about the computed polynomials of radius $b=4h^2e$, the twice-integrated ODE with the same initial data has Lipschitz constant $Ch^2/2<1/2$. Its displacement from the polynomial is at most $h^2(4e+Cb)/2\le b$. The fixed point therefore exists throughout the step and has physical velocity error at most $h(4e+Cb)\le8he$. This also covers $e=0$ directly. These are `pos` and `vel`. Dividing by $\rho^{|\alpha|}$ gives the individual coefficient error used at the endpoint. The constant position stays at distance at least $r_i-\mathrm{movement}_i-b$ from collision. The verifier checks a global lower bound above $0.004$.

The adaptive mesh uses a floating-point proposal only. Its value is converted to a ball, the last step covers the remaining time, and all acceptance tests use interval comparisons. In taking parameter derivatives each chosen step is a fixed time increment. The independent terminal-time parameter of the shooting problem is handled separately. Default Arb decimal strings include radii, and the Python driver also checks containment on input serialization. The proof assumes correct execution of the supplied programs and the [FLINT/Arb arithmetic and serialization contracts](https://github.com/flintlib/flint/blob/v3.6.0/doc/source/arb.rst).

## 3. Inclusion and least period

`certify_root` uses the point flow at $c$ and the first-order flow on the cube. The latter differentiates in $x,y$ at fixed time. The third column of $Df$ is the ordinary time derivative of the three constraints, evaluated by `slope`. The center residual has every component below $4\times10^{-99}$ in absolute value. The printed $-126.082234460884\pm3.70\times10^{-13}$ encloses the determinant of the **shooting Jacobian** $J=Df$ on the cube.

Take the fixed dyadic matrix $C_0$ obtained by taking midpoints of an interval inverse of the midpoint Jacobian. With $M=1-C_0J$ (identity minus the product), `inclusion` verifies for each row and $b_0=10^{-85}$,

$$
\sum_j |M_{ij}|<10^{-20},\qquad
|(C_0f(c))_i|+b_0\sum_j|M_{ij}|<b_0/10 .
$$

The first bound implies $C_0$ is nonsingular. The map $v\mapsto v-C_0 f(v)$ contracts the cube into its interior by the mean value bound. Its unique fixed point is the required zero. In particular $T$ lies in $20.74906500893344501968952686\pm3.76\times10^{-27}$ and $H$ in $-1.788535298463655141631980\pm2.07\times10^{-25}$.

`track` evaluates the area $X_1\times X_2$ and its physical time derivative on closed subintervals by Horner evaluation enlarged by the bounds from Section 2. A strict area sign excludes a crossing. Otherwise the derivative must have a strict sign or the cell is bisected. Except for the exact initial zero, the left sign is inherited from the preceding cell. A monotone cell requires a strict right sign. An interior change then counts one crossing, with the middle body identified by the positive dot product of its incident cyclic differences. Unresolved cells fail. The quarter interior labels are `12312321`. Prefix the initial `2` and append the reversed interior string with $1,3$ exchanged by $K$. The spatial reflection at half period leaves labels unchanged, giving the full word

`2123123213212312321231232132123123`.

All 34 zeros are transverse. An earlier period even modulo proper rotations would give a repeat count dividing 34. Each copy must have an even number of crossings since the area sign returns, leaving only 17 as a possible nontrivial repeat count. The word is not 17 copies of its first two letters. Thus the full map is taken at the least period. The orientation-reversing reflection at half period is not part of the rotation quotient.

## 4. The two canonical sections

In a moving frame write $A=(a,0)$ with $a>0$, $B=(b,c')$, $P=(p,\ell)$ and $Q=(q,s)$. The canonical one-form is $p\,da+q\,db+s\,dc'$ plus angular momentum times the frame-angle differential. Thus on the zero-angular-momentum quotient $\ell=(c'q-bs)/a$. Restricting to the energy surface and to the starting section $c'=0$ yields coordinates $(a,b,p,q)$ with symplectic pairs $(a,p),(b,q)$. At the root these are $(2,0,0,-2x)$. The negative branch in `lift` is

$$
s=-\sqrt{\frac{H+1/a+1/(a/2+b)+1/(a/2-b)-p^2-3q^2/4}
                    {b^2/a^2+3/4}},\qquad \ell=-bs/a .
$$

At the base point of the section $s=-2y$, and $\dot c'=-3y\ne0$. The variations are in all four canonical variables at fixed $H$ and angular momentum. In particular the shooting coordinates do not replace the four variables of the twist problem.

The end section is $b=0$, or $A\cdot B=0$. Its time derivative for the latter defining function is greater than 1 by the interval check. The coordinates there are $(a,c',p,s)$ with

$$
a=|A|,\quad c'=(A\times B)/a,\quad
p=(A\cdot V)/(2a),\quad s=2(A\times W)/(3a).
$$

The reduced Hamiltonian flow induces an analytic symplectic local passage $F$ between these sections. Time-shift terms in the pullback of the two-form pair the Hamiltonian vector field with tangent vectors to the energy level and vanish.

`quarter_map` expands the flow at fixed $\tau$ and solves for a shift $\delta$ with zero constant term. At degree $j=1,2,3$ subtract the degree-$j$ residual of $A\cdot B$ divided by its nonzero central time derivative. This cancels exactly that degree without changing lower ones. The velocity expansion uses the fourth time derivative of position, obtained by differentiating $g$ twice. Higher time powers of $\delta$ cannot affect the cubic jet. The constant term of the section map is removed in coordinates centered at the true image. Its location on the section follows from the inclusion proof, independently of the interval residual checks.

## 5. Recovering the full return

On the initial section $I$ induces $I_0=\operatorname{diag}(1,-1,-1,1)$. On the end section $K$ induces $K_1=\operatorname{diag}(1,1,-1,-1)$ since the frame reflection reverses the signed transverse coordinate and the exchange supplies the other sign. These formulas also hold in centered coordinates because the corresponding base points are fixed.

Reflecting the reversed quarter passage gives $K F^{-1} K_1$ from the end section to the reflected initial section. Identifying that final section by $L$ gives the symplectic map

$$
h=I_0 F^{-1}K_1 F .
$$

The other half is its reflection by $L$, so the full return is $h\circ h$. `inverse` starts with the inverse linear map and cancels the degree-two and degree-three composition errors successively. The two composition checks and the symplectic checks through derivative degree two test consistency. Exact symplecticity follows from the construction.

## 6. Spectrum, normal form and twist

For the symplectic linearization $M$ put $a=\mathrm{tr}(M)$ and $b=(a^2-\mathrm{tr}(M^2))/2$. Reciprocity gives the characteristic polynomial $t^4-at^3+bt^2-at+1$. The two cosines are $(a\pm\sqrt{a^2-4(b-2)})/4$. The discriminant is strictly positive and both cosines are strictly between $-1$ and $1$. The full-period values are enclosed by

    [0.4774742069287922885732 +/- 9.07e-24]
    [0.9999644666448957688555 +/- 4.27e-23]

Taking one multiplier from each pair, `nonres` evaluates all 40 chordal gaps $|\lambda_1^i\lambda_2^j-1|$ for $0<|i|+|j|\le4$. The full-period minimum exceeds **0.00843**. The longer printed lower endpoint itself has a rounding radius. Conjugating either choice permutes the tests.

For each eigenvalue the product of $M-\mu\,1$ over the other three eigenvalues applied to the first coordinate vector gives an eigenvector by Cayley–Hamilton. The nonzero symplectic pairing check rules out a zero vector. Conjugation if necessary and scaling give $v_j^t\Omega\bar v_j=i$, with $\Omega$ the standard real symplectic matrix. Distinct modes are orthogonal for this pairing since their eigenvalue product differs from one. In the basis $(v_1,v_2,\bar v_1,\bar v_2)$ the two-form is $i\sum dz_j\wedge d\bar z_j$, so $I_j=|z_j|^2$ and angles are $\arg z_j$ in radians before conversion to turns.

Write the transformed map as $S=\Lambda z+S_2+S_3+O(4)$ in the four formal variables including conjugates, with eigenvalue list $\lambda$. In $S\circ N=N\circ S_{\rm nf}$ take $N=z+Q+N_3+O(4)$ with quadratic $Q$. At degree two,

$$
Q_{i,k}=(S_2)_{i,k}/(\lambda^k-\lambda_i).
$$

At degree three the terms involving $N_3$ vanish on a resonant monomial. Thus its coefficient in the normal form is precisely the corresponding coefficient of $R=S_3+(DS_2)Q$.

For clarity, the quadratic solution can be completed symplectically. After factoring out $\Lambda$, the first nonlinear homogeneous vector field of a symplectic map has closed contraction with the symplectic form, hence a homogeneous Hamiltonian by radial integration. Conjugation by $\Lambda$ preserves these vector fields and is diagonal on monomials. At degree two there is no resonant kernel, so solving the homological equation within this invariant subspace gives the unique $Q$ above. Its Hamiltonian time-one map supplies a symplectic completion. After this step the same argument at degree three removes all nonresonant terms by a quartic Hamiltonian. The surviving real quartic Hamiltonian is a quadratic form in the actions by order-four nonresonance. Consequently the normalized resonant coefficients are imaginary and the twist is symmetric. Interval overlap of the off-diagonal entries is a check, not the reason for symmetry.

With multi-index unit vectors numbered $1,\dots,4$ the reported matrix is

$$
D_{ij}=\frac{1}{2\pi}\operatorname{Im}
 \left(R_{i,e_i+e_j+e_{j+2}}/\lambda_i\right),\qquad i,j=1,2 .
$$

The full-period output in turns per action is

    D11 = [-1.998273995187019   +/- 6.24e-17]
    D12 = [-0.3037542675188113  +/- 3.78e-17]
    D21 = [-0.3037542675188113  +/- 3.78e-17]
    D22 = [-185.8931612973893   +/- 4.80e-14]

The determinant ball above and $D_{11}<0$ imply negative definiteness. Iterating the reflected half map doubles its twist in matched modes. The code computes both normal forms and checks this relation. The rotated-axis replay changes the mesh and arithmetic parameters in the same implementation. Neither agreement test replaces the local enclosure proof.

By the cited KAM criterion, invariant two-tori of the reduced map accumulate at its fixed point. Their union has positive measure in every neighborhood of that point. No quantitative torus radius, stability of every nearby trajectory or statement about the remaining catalogue is inferred.
