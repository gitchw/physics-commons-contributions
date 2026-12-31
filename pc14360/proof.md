# Finite-radius action transport for the planar figure-eight

## 1. Statement

Use the equal masses, fixed energy, zero angular momentum and labeled, oriented section of [PC-14360](https://openrsi.foundation/openrsi-physics/commons/p/PC-014360/). Write $F=P^3$. Distances below are in the Euclidean norm of linear canonical coordinates $z=(x_1,x_2,y_1,y_2)$ centered at the fixed point. The action studied is $I_2=(x_2^2+y_2^2)/2$ in the ordering specified below. Let $N(r,\Delta)$ be the least number of iterations for which some initial point of norm less than $r$ has an action change of at least $\Delta$, or infinity if there is none.

**Theorem (computer-assisted, with the frame input in Section 2).** For every $r\ge 0.00870$,

$$
N(r,\Delta)\le
\begin{cases}
79 & 0<\Delta\le 0.061,\\
80 & \Delta>0.061.
\end{cases}
$$

More precisely, for each $\Delta>0$ there is an open set of initial conditions of canonical four-volume at least

$$
4\cdot 10^{-200}(1+\Delta)^{-1/2}
$$

inside the ball of radius $0.00870$ with the following properties.

* Each of the first 79 iterates increases $I_2$ by more than $2\cdot10^{-7}$ over the preceding iterate. The cumulative increase at 79 exceeds $0.061$. Throughout these 79 laps all three pair distances exceed $0.049$.
* The increase over the initial value at iterate 80 exceeds $\Delta$. The motion is collision-free through this iterate. The last lap brings bodies 1 and 3 very close together.

These are finite segments in the exact Newtonian problem. The large values on the last return use the linear section coordinates continued to a near-binary configuration. The first assertion gives transport even if one stops before that lap. No claim is made about later returns, asymptotic escape, or the existence of a diffusing orbit arbitrarily near the fixed point. In particular, this does **not** prove Lyapunov instability.

A bound depending on both arguments can be read from the 80 rows of [check_output.txt](check_output.txt). Denote the three entries after each row index $j$ by $R_j,L_j,U_j$, multiplying the first by $10^{-7}$ and the last two by $10^{-9}$. Then

$$
N(r,\Delta)\le
\min\big(\{j:R_j<r\}\cup
\{j-k:R_j<r,\ 1\le k<j\le80,\ L_k-U_j\ge\Delta\}\big).
$$

Use only indices from 1 to 80 and take the empty minimum as infinity. For example $r=0.010$ allows 73 laps for arbitrary $\Delta$, and $r=0.00870$ allows 70 laps for $\Delta=0.00065$. The lower endpoint of this certificate is positive.

## 2. Section and imported frame

Use complex notation for plane vectors, $a\times b=\operatorname{Im}(\bar a b)$. Denote positions by $q_i$ and momenta by $p_i$, with center of mass and total momentum zero. Put

$$
A=q_2-q_1,\qquad B=q_3-q_1,\qquad e=A/|A|,\qquad
X=(|A|,B\cdot e,p_2\cdot e,p_3\cdot e)=(Q_1,Q_2,P_1,P_2).
$$

The forward direction has decreasing $A\times B$ at the crossing. The section one-form is $P_1\,dQ_1+P_2\,dQ_2$ since the rotation term has total angular momentum as coefficient. Energy and the direction determine the transverse momenta once angular momentum is zero. Thus the same chart serves at every transverse crossing with this orientation, including all endpoints used here. A flight between such sections preserves the reduced symplectic form. Indeed differentiating the variable flight time adds flow-direction terms whose symplectic pairings with energy-tangent vectors vanish. Reversing the flight to the preceding oriented crossing gives the inverse. These facts also hold along the successive branches when the middle body changes.

We import the computer-assisted figure-eight identification and linear frame from [Luciano Lilloy, #15294](https://github.com/OpenRSI-Foundation/physics-commons/issues/15294), [fixed materials](https://github.com/PythonSwapCoin/figure-eight-stability/tree/819e316eec7e7185aafad97afed57c4b257641a6). We use no confinement time from that work. The following details specify the external numerical premise of this proof.

* At working energy $E=-2898386105950281/2251799813685248$ (the binary64 value printed as $-1.2871419956318602$), the section center $X_*$ and a symplectic rotation frame $T_*$ differ entrywise by less than $10^{-11}$ from the following rounded values, also given as integers divided by $10^{12}$ in the verifier.

$$
O=(2,1,0.347116888119,-0.694233776238),
$$

$$
T=\begin{pmatrix}
1.364987860415&0.052322180673&0&0.407917269621\\
0.682493930208&1.616275423449&0.483012836091&0\\
-0.534934378020&1.186136850446&1.111189620133&-0.629076163227\\
1.069868756040&0.120369190469&0&0.938429379112
\end{pmatrix}.
$$

* For provenance see the sections on setting and exact coordinates in [the paper source](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/paper/main.tex), the arrays `E`, `x`, `T`, `rot` in [section_eight.npz](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/results/section_eight.npz), and the final coordinate bounds in [nf_G_20.pkl](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/results/nf_G_20.pkl) as defined by [canon.py](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/src/canon.py). The listed scaled center correction is below $8\cdot10^{-22}$ and the frame multiplier differs from identity in maximum row sum by less than $5\cdot10^{-19}$. The scale is below one and the displayed frame has maximum row sum below four. Rounding dominates both allowances. The symmetry map $G$ in this source satisfies $G^6=F$. The second rotation of $G$ is about $0.33473712$ turns, giving about $0.00842272$ turns for $F$ modulo one. The distinct simple conjugate pairs make the two actions intrinsic up to ordering and phase for this choice of section coordinates. We take the cited enclosures as input. The new integrator verifies the transport independently of the earlier integrators.

At the exact normalization $|q_2-q_1|=2$ for the reference orbit, multiply lengths by $\lambda=2/(X_*)_1$, momenta by $\lambda^{-1/2}$ and time by $\lambda^{3/2}$. The induced linear action on section coordinates is conformally symplectic with factor $\lambda^{1/2}$. Dividing the transported frame by $\lambda^{1/4}$ gives a symplectic frame. Hence radii scale by $\lambda^{1/4}$, actions by $\lambda^{1/2}$ and section volume by $\lambda$. These factors and their inverses are below $1+10^{-10}$. All tabulated radii and actions already include this allowance.

## 3. An open family at the final crossing

Shoot **backward** from an ordinary syzygy close to a binary collision. In this and the next section the momenta and velocities used in the integration are backward ones. Define

$$
x=B,\quad y=q_2-(q_1+q_3)/2,\quad p=p_2,\quad
A=y+x/2,\quad D=y-x/2,\quad f(w)=w/|w|^3 .
$$

Then $\dot y=3p/2$, $\dot p=-f(A)-f(D)$ and $\ddot x=-2f(x)+f(D)-f(A)$. In these variables the energy and angular momentum are

$$
E=|\dot x|^2/4+3|p|^2/4-1/|x|-1/|A|-1/|D|,
\qquad J_{\rm ang}=x\times\dot x/2+y\times p .
$$

Put $x=u^2$, $dt=|u|^2 ds$ and use primes for $s$ derivatives. Write $r_u=|u|^2$. Since $\dot x=2u'/\bar u$, direct differentiation and the energy equation give

$$
\begin{aligned}
u''&=(E+1/|A|+1/|D|-3|p|^2/4)u+
(r_u/2)\bar u\,(f(D)-f(A)),\\
y'&=3r_u p/2,\qquad p'=-r_u(f(A)+f(D)).
\end{aligned}
$$

The right side is regular at $u=0$ away from the third body. For positive initial separation the Newtonian solution in these coordinates solves this system, so uniqueness gives the physical solution wherever no distance vanishes.

Use the exact decimals

$$
Y_0=1.6045226927958356,\quad p_0=0.007912769131696473,\quad
h_0=0.4742339622619320,\quad c_0=(1-h_0^2)/(1+h_0^2).
$$

Let $\delta=10^{-50}$. Vary $Y,P,c$ independently in open intervals of radius $\delta$ around $Y_0,p_0,c_0$, respectively. Here $P$ is a scalar radial momentum parameter only in the shooting formulas. Take $0<\epsilon<\delta$, $b=\sqrt{1-c^2}$ and

$$
v^2=\frac{1+\epsilon^2(E+1/(Y+\epsilon^2/2)+1/(Y-\epsilon^2/2)-3P^2/4)}
{1+3\epsilon^4 b^2/(4Y^2)},\qquad v>0 .
$$

Start at

$$
u=\epsilon,\quad u'=v(c+ib),\quad y=Y,\quad
p=-P-i\epsilon v b/Y .
$$

These data give exactly the required energy and zero angular momentum. The derivative of $y\times x$ at the starting syzygy in backward physical time is positive. In particular the terminal point is transverse for every allowed $\epsilon$. The limiting collision itself is excluded. Since $0.6<c<0.7$, $1.6<Y<1.61$ and $|P|<0.01$, one has $|v-1|<10\epsilon^2$ and $|b-2h_0/(1+h_0^2)|<2\delta$. Each of the eight real seed components is therefore within $2\cdot 2^{-160}$ of the integer center used in the verifier, including the floor errors. This small box is used only for enclosure. The parameterized family satisfies the constraints exactly.

## 4. What the finite computation proves

The [verifier](verify.py) and its [output](check_output.txt) establish the following uniform statements. Section 6 details the error bounds.

1. The regularized equations are followed up to $s=1/2$. Throughout this part $\Re u',\Im u'>1/2$, $\Re y>1$, $|u|^2<1$ and $|\Im p|<1/4$. Thus $A,D$ cannot vanish. For $s>0$ both components of $u$ are at least $s/2$ and the real component stays positive even at zero. Also $|\Im y|\le3s/8$. With $a=\Re u$ and $d=\Im u$, we have $2ad\ge (s/2)(a+d)\ge (s/2)|u|^2$. Consequently $y\times x>0$ on this open flight and no extra syzygy occurs.
2. The Cartesian leg in backward physical time encloses 480 successive simple syzygies. The pair distances exceed $1/20$ at the working scale. The signs alternate starting with a decreasing crossing. Every sixth crossing has the original orientation after reversing velocities. Reversing the segment now gives exactly 80 iterations of $F$ from the last sampled point to the prescribed terminal point. No relabeling is performed.
3. Row $j$ encloses the radius from above and $I_2$ on both sides at the point with $j$ forward laps remaining. All these rows satisfy $0<Q_2<Q_1$. In particular $R_{80}=0.0086995$, $U_{80}=0.000037807$, $L_1=0.061133438$ and $L_k-U_{k+1}>2\cdot10^{-7}$ for $1\le k<80$. Thus the first 79 returns alone give a gain of at least $0.061095631$. This whole portion lies on the Cartesian leg.

## 5. Arbitrary thresholds, volume and time

At the terminal crossing, restore **forward** momenta. The working-scale section coordinates are

$$
X=(Y+\epsilon^2/2,\epsilon^2,P,-cv/\epsilon-P/2).
$$

Write $J$ for the standard symplectic matrix with top right block identity. From $T_*^{-1}=-JT_*^tJ$, the coefficient of $P_2$ in the fourth component of $T_*^{-1}(X-X_*)$ is $(T_*)_{22}>1.6$ (one-based indices). The remaining terms, including the center, are bounded by 10. Since $cv>0.59$, that component has absolute value above $1/(2\epsilon)$. Hence the scaled terminal action exceeds $1/(9\epsilon^2)$. All starting actions in the table are below $0.1$. Choosing

$$
0<\epsilon<\delta/\sqrt{1+\Delta}
$$

gives the required last-return increase from any row. Starting instead at row $j$ and stopping at row $k<j$ proves the two-argument bound in Section 1.

For the four parameters $(Y,\epsilon,P,c)$ the absolute Jacobian of the terminal section coordinates is $2(v+c\,\partial_c v)>1$ because $v$ is increasing in $c$ here. These coordinates recover the four parameters uniquely, since $Q_2$ fixes positive $\epsilon$ and the last coordinate is strictly decreasing in $c$ at fixed $Y,P,\epsilon$. Each backward section flight preserves four-volume and is injective. Transversality and absence of collisions give open images. At the stated normalization the volume of this family at row 80 thus exceeds

$$
\frac12(2\delta)^3\frac{\delta}{\sqrt{1+\Delta}}
=\frac{4\cdot10^{-200}}{\sqrt{1+\Delta}} .
$$

In particular the positive part of the 80-lap gain has infinite integral on the portion of the $0.00870$ ball where those iterates exist, by integrating the tail lower bound in $\Delta$. This last phenomenon comes from near-binary momenta. The volume bound is deliberately small, with no claim of typical behavior.

## 6. Verification details

### Polynomial arithmetic

The unit is $1/S=2^{-160}$. A polynomial with integer coefficients $a_i$ and nonnegative integer error $e$ encloses the functions within $e/S$ in uniform norm of $\sum_i(a_i/S)t^i$ for $0\le t\le1$. In the rest of this section bounds are written in real units. Coefficient absolute sums bound the supremum. Products use exact integer convolution before rounding, charging all omitted coefficients, one unit for each retained coefficient rounded down, and the product errors

$$
e_a(\|b\|_1+e_b)+\|a\|_1e_b .
$$

Integration over a physical step of length $h$ multiplies the input error by $h$ and charges the dropped last term and rounding. Addition and subtraction combine errors. For inverse square roots, a guessed polynomial $g$ is checked positive along with its argument $q$, with $R\ge\|g^2q-1\|_\infty$ and $R<1/2$. Then $\|q^{-1/2}-g\|_\infty\le2R\|g\|_1$ by the mean value theorem. The recurrence that guesses $g$ need not itself be trusted.

On each of 16 regularized steps of length $1/32$, the degree-31 trial polynomial $p$ has the nominal initial value. Evaluate the integral equation on a uniform tube of radius $e$ around $p$ including the preceding initial error. Strict inclusion in the tube bounds the whole solution by the first-exit argument. At a first boundary hit the integrated equation would put the solution strictly inside. Regularity in the verified tube gives continuation. At $s=1/2$ the program converts back to $A,B,\dot A,\dot B$ by the algebraic formulas of Section 3.

### Cartesian integration and variational defect

Use $X=(A,B)$ locally in this subsection for the four **position** components, $V=\dot X$, and $C=B-A$. The acceleration is

$$
g(X)=(-2f(A)-f(B)+f(C),-f(A)-2f(B)-f(C)).
$$

The degree-52 trial polynomials $(X_0,V_0)$ have integral-equation defect bounded by $r$ on the step. The routine `dynamics` evaluates this defect and encloses $Dg(X_0)$ using $Df(a)=|a|^{-3}I-3|a|^{-5}aa^t$. Its four blocks are $-2D_A-D_C,D_C-D_B,D_C-D_A,-2D_B-D_C$, where $D_a=Df(a)$. The Jacobian enclosure keeps degrees 0 through 22 and charges the tail.

The initial error is represented by $Q\xi$ with $|\xi_i|\le B_i$ and $b=\max_i B_i$. Here $B_i$ denote box widths. Let $(Y,W)$ be matrix polynomials of degree $L=23$ for the linear response with initial matrix $Q$. Their equations are $\dot Y=W,\ \dot W=Dg(X_0)Y$. Use maximum row sum for matrices and maximum component for vectors. The verifier bounds the matrix integral-equation defect by $\ell$. In detail, for each degree $k=0,\ldots,L-1$, the new coefficients are the floor-rounded integrals of the degree-$k$ right sides. The factor $h/(k+1)$ accounts for the physical step length. This costs at most $8L/S$ per row in total. For a Jacobian entry with coefficients $a_i$ and error $e$, multiplying the corresponding row of $Y$ with coefficient row sums $y_m$ costs at most

$$
e\sum_m y_m+\sum_{i=0}^{L-1}|a_i|\sum_{m\ge L-i}y_m
$$

for error and omitted degrees. Sum over entries of a row. For the other equation the omitted term has row sum bounded by the degree-$L$ row sum of $W$. Multiply the maximum by $h$ and add the rounding charge. This is the suffix-sum computation in `tangent`. Let $m_x,m_v$ bound the matrix norms of $Y,W$ by coefficient sums.

### Nonlinear tube

Let $d$ be the verified lower bound for the minimum trial pair distance, multiplied by $0.99$ and rounded down. The program requires $d>1/20$. If the position error has maximum norm at most $U$ with $400U<d$, each pair vector changes in Euclidean norm by at most $2\sqrt2 U$. Distances along the entire connecting segment are then at least $d$.

On this tube take $C_1=15/d^3$ for the Jacobian norm and $H=200/d^4$ for the quadratic remainder coefficient, both rounded up. Indeed $\|Df\|_2\le2/d^3$ gives a maximum row sum below $3/d^3$ for a planar pair. Combining the three contributions costs $2+1+2=5$. Twice differentiating $f$ gives Euclidean bilinear norm at most $(3+3+3+15)/d^4$. Thus the Taylor remainder for one pair with component changes bounded by $U$ is at most $24U^2/d^4$. Combining costs $2+1+4=7$, so 200 suffices.

Subtract the trial solution and $(Y\xi,W\xi)$ from the true solution. With $e_0=r+\ell b$, the two residual suprema $E_x,E_v$ satisfy, up to any first exit,

$$
E_x\le e_0+hE_v,\qquad
E_v\le e_0+h(C_1E_x+HU^2).
$$

As $2h^2 C_1<1$, it suffices to use

$$
e_v=2(e_0+h(C_1e_0+HU^2)),\qquad e_x=e_0+he_v .
$$

The code proposes $U=2(m_x b+4e_0)$ with upward allowances and checks $m_x b+e_x<U$. This rules out a first exit. At all intermediate times the errors around the trial are bounded by $U$ and $m_v b+e_v$. At the end, the new error set lies in $M\xi+\eta$, with $M=(Y(1),W(1))$ stacked and $\|\eta\|_\infty\le\max(e_x,e_v)$.

### Basis change and crossings

Floating point proposes a new basis $Q'$ and the next step size. All tests on both proposals use integers. The verifier checks $\rho=\|Q'^t Q'-I\|_\infty<1/2$ and bounds the components of $Q'^t(M\xi+\eta)$ by a vector $a$ of absolute sums. The coordinates in $Q'$ are therefore bounded by $a_i+\rho\|a\|_\infty/(1-\rho)$ using the inverse Gram matrix expansion. The next step starts with this full box.

On each Cartesian step either the area polynomial enclosure excludes zero throughout or the physical derivative $\dot A\times B+A\times\dot B$ excludes zero and the two endpoint signs decide the count. Every sixth crossing is bracketed by bisection with proved signs. When a sign is undecided the current bracket is retained. Its width must be below $10^{-9}$ in unit step time. Horner evaluation charges one rounding unit per coefficient, and evaluation over a bracket of width $w$ adds $w\sum_i i|a_i|$. At a crossing the physical forward radial momenta are $(\dot B-2\dot A)\cdot e/3$ and $(\dot A-2\dot B)\cdot e/3$ in terms of the backward velocities.

Finally each section coordinate has error below $10^{-8}$ and each computed displacement component has magnitude below 2. Use $-JT^tJ$ on this displacement. The column sums of the rounded $T$ are below 4, so the center, frame, section errors and integer rounding together contribute below $10^{-7}$ in each mode coordinate. The radius upper bound uses the enlarged absolute values. Squaring the lower and upper absolute values in components 2 and 4 and dividing by two gives the action bounds. These are rounded out again for scaling and reporting. Six negative controls test count, radius, ordering, gain, orientation and a singular distance enclosure.
