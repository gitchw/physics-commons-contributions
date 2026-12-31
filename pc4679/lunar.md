# Construction of the transverse family

This is the dynamical input to [the main proof](proof.md). We derive it here to make explicit the mass dependence, the fixed-integral twist condition and the size of the transverse intersection relative to the final perturbation. We do not assume that a secular averaging transformation divided by an outer apsidal frequency is uniformly small at zero inner angular momentum.

## 1. Kepler coordinates through the radial orbit

Put $m=m_1+m_2$, $M=m+m_3$, $\mu=m_1m_2/m$, $\nu=m m_3/M$. Let $x=q_2-q_1$ and $R=q_3-(m_1 q_1+m_2 q_2)/m$ be Jacobi positions, with conjugate momenta $P,P_o$. Substituting into the kinetic energy gives the two reduced masses $\mu,\nu$. With $r=|x|$ and $R_0=|R|$,
$$
H=\frac{|P|^2}{2\mu}-\frac{\mu m}{r}
 +\frac{|P_o|^2}{2\nu}-\frac{\nu M}{R_0}+U,\qquad
U=-m_3\left(\frac{m_1}{|R+(m_2/m)x|}
+\frac{m_2}{|R-(m_1/m)x|}-\frac{m}{R_0}\right).
$$
The inner angular momentum is $h=x\times P$. Describe the outer osculating ellipse by circular action $L=\nu\sqrt{M a_o}$, angular momentum length $G$, mean anomaly $l_o$, and an oriented frame $F_o$ with first axis toward periapsis and last axis along its normal. Its eccentricity is $e_o=\sqrt{1-(G/L)^2}$, kept in a compact subinterval of $(0,1)$. Up to an exact differential its Liouville form is
$$
L\,dl_o+G (F_o^{-1}dF_o)^\vee_3 .
$$
The vee notation takes the axial vector of a skew matrix. The formula follows either from Delaunay coordinates or by substituting the eccentric-anomaly parametrization in $P_o\cdot dR$ (the rotational part pairs angular momentum with infinitesimal rotation).

Set
$$
d=\nu^3 M^2/2,\quad f=1-d/L^2,\quad \kappa=\sqrt{2\mu f}.
$$
We work on $H=-1$ with $L$ large. The Hamiltonian for $dt=r\,ds$ is $\mathcal K=r(H+1)$. Use the KS quotient described in [Zhao, §§3.1–3.2](https://arxiv.org/abs/1308.2484). In quaternion notation $x=\bar z i z$, $P=\bar z i w/(2|z|^2)$, with $\operatorname{Re}(\bar z i w)=0$, modulo common left multiplication by $e^{i\theta}$. Off $z=0$ this is canonical on the quotient. At $z=0,w\ne0$ the constraint is regular and the circle action is free. Here
$$
\mathcal K=|w|^2/(8\mu)+f|z|^2-\mu m+rU,\qquad r=|z|^2 .
$$
In particular $z'=w/(4\mu)$ at collision, and $r$ has a quadratic zero there.

Write the oscillator energy divided by $\kappa/\mu$ as $I$. Use a unit vector $n$ toward inner periapsis, $h\perp n$, $e=\sqrt{1-|h|^2/I^2}$, $a=I/\kappa$, $b_v=(h/I)\times n$, and inner angle $u$ of period $2\pi$. The regularized Kepler formulas are
$$
x=a[(\cos u-e)n+\sin u\,b_v],\quad r=a(1-e\cos u),\quad
P=\kappa\,\frac{-\sin u\,n+\cos u\,b_v}{1-e\cos u}.
$$
We use $I$ in a compact positive interval and $|h|/I$ small. Direct differentiation gives
$$
P\cdot dx= I\,du+h\cdot(n\times dn)+d(Ie\sin u)
             -Ie\sin u\, d\log\kappa .
$$
Thus $l=l_o+Ie\sin u\,\partial_L\log\kappa$ is the canonical outer angle, up to an exact differential in the combined form. The unperturbed Hamiltonian is
$$
K_0(I,L)=(\kappa/\mu)I-\mu m.
$$

These are analytic coordinates also at $h=0,u=0$ on the KS quotient. For an explicit extension start at $u=\pi$, where the formulas are regular, lift locally to KS, and flow by the oscillator at fixed $L$ through angle $u-\pi$. Indeed off collision the displayed parametrization solves $dx/ds=rP/\mu$ at $du/ds=\kappa/\mu$, with the conjugate equation given by differentiation. The oscillator changes sign after a full turn in $u$, a gauge change. This defines an analytic extension agreeing off collision. Nondegeneracy of the symplectic form follows by continuity of the displayed canonical identity, since $h\cdot(n\times dn)=(h\times n)\cdot dn$ is the cotangent form of the sphere. At the collision the direction is recovered by flowing back to apoapsis, so the coordinates do not fold there. Collision is exactly $u=0$, $h=0$.

## 2. Reduction in the outer frame

Use a small positive number $\delta$, write $C=|\mathbf C|=c/\delta$, $L=\ell/\delta$, and keep $c,\ell$ near fixed $0<c_*<\ell_*$. These are scaled parameters, **not** a change of the canonical action $L$. Fix the total vector $C e_3$ and quotient its stabilizer. In a section we have
$$
k=(Ce_3-h)/G,\qquad G=|Ce_3-h|,\qquad F_o=\mathcal R(k),
$$
where $\mathcal R(k)$ is the minimal rotation taking $e_3$ to $k$. This is a section since the residual axial rotation rotates the outer periapsis pulled back by $\mathcal R(k)^{-1}$ in the horizontal plane. It works even for $h=0$. Take sphere coordinates
$$
n=(\sqrt{1-s^2}\cos\phi,\sqrt{1-s^2}\sin\phi,s),
\qquad h\cdot(n\times dn)=p\,ds+b\,d\phi .
$$
In this file $s$ in a coordinate pair denotes latitude coordinate, distinct from regularized time. Then $b=h_3$ and $|h|^2=(1-s^2)p^2+b^2/(1-s^2)$.

With $B=C-G$ and $\chi=\arg(h_1+i h_2)$, the extra rotational form is
$$
G(\mathcal R^{-1}d\mathcal R)^\vee_3
 =(C-b-G)d\chi=(B-b)d\chi
 =-\frac{h_1\,dh_2-h_2\,dh_1}{G+C-b}.
$$
Indeed write the minimal rotation as the tilt conjugated by the azimuth rotation. The final expression is regular, $O(\delta)$, and independent of $I,L,u,l$. Work throughout on a small fixed real neighborhood of $s=p=b=0$, including the entire azimuth circle.

For precision, interpolate the reduced slow form from $\lambda_0=p\,ds+b\,d\phi$ to $\lambda_1=\lambda_0+(B-b)d\chi$. The two-forms $d\lambda_t$ are nondegenerate for small $\delta$. Integrate $\iota_{Y_t}d\lambda_t=-(\lambda_1-\lambda_0)$. The resulting analytic change pulls $d\lambda_1$ to $d\lambda_0$, is $O(\delta)$ from identity, is equivariant for azimuth shifts and fixes $h_1=h_2=0$ pointwise. The momentum for this circle pulls back to $b$ since $\lambda_1(\partial_\phi)=B$ and the additive constant vanishes at $h=0$. Here the azimuth generator rotates $h$ with $n$. Hence in the new canonical pairs $(s,p),(\phi,B)$ the original $C-G$ equals the new momentum $B$ exactly. We reuse $s,p,\phi$ for these canonical coordinates. In particular collision is now exactly
$$
u=p=B=0\quad (u\bmod 2\pi).
\tag{6}
$$
No small denominator from a line of nodes enters this reduction. All changes above are uniform analytic on smaller complex neighborhoods by the explicit formulas and compactness.

## 3. Fast averaging and the short-period torque

For $r/R_0$ small the convergent Legendre expansion of $rU$ starts at degree two in the potential. Its quadrupole and octupole are
$$
-\mu m_3\frac{r^3}{R_0^3} P_2(\widehat x\cdot\widehat R),
\qquad
-\mu m_3\,\frac{m_1-m_2}{m}\frac{r^4}{R_0^4}
                  P_3(\widehat x\cdot\widehat R).
$$
Use their polynomial extensions in $x,r$ through collision. With $a_o=\ell^2/(\delta^2\nu^2 M)$ the orders are $\delta^6,\delta^8$ and the tail is $O(\delta^{10})$. The imaginary neighborhoods for the angles and scaled variables can be fixed independently of $\delta$ since $e_o$ is bounded away from 1 and 0. In particular Kepler's equation is analytic there by its nonzero real derivative.

Average first in $u$, then in $l$. For each fixed integer $N>10$ this gives
$$
K_0+\delta^6\big(Q_\delta+\delta^2 V_0+O(\delta^3)\big)
       +O(\delta^N).
\tag{7}
$$
The parentheses are independent of both fast angles, including their remainder. $Q_\delta$ is the double averaged quadrupole divided by $\delta^6$. $V_0$ is the limit of the similarly averaged octupole divided by $\delta^8$. All finite-order estimates here and below hold analytically on smaller domains, including fixed-order derivatives in scaled variables.

Here are details of the orders and of the **inverse** change needed in testing (6). We give maps from normalized to original variables. For a term $\delta^j P$ with $u$ dependence use the time-one Hamiltonian map of $\delta^j S$ with $(K_0)_I S_u=P-\langle P\rangle_u$. The other fast derivative $(K_0)_L=\delta^3\omega_o$, where $\omega_o$ is analytic and bounded away from zero. The leftover fast term gains three powers and brackets with perturbations gain at least six relative to the generator. Repeat to any fixed order. Next on $u$-independent terms use the generator $\delta^{j-3}S$ with $\omega_o S_l=P-\langle P\rangle_l$. Its bracket with $K_0$ removes precisely the oscillation, and brackets with terms of order six or higher have order at least $j+3$. Both procedures use periodic primitives, bounded on smaller strips. A derivative in $L$ costs no loss since it is $\delta\partial_\ell$. This proves (7) by finite induction using Taylor's formula for each flow. The canonical correction $l-l_o$ does not affect a double average, since it is independent of $l$. Arbitrarily high finite orders can use a common smaller domain by subdividing the strip loss and then choosing $\delta$ sufficiently small depending on $N$.

Let $P_0$ now denote the leading quadrupole divided by $\delta^6$ averaged only in $u$, at $\delta=0$, and $\omega_o^0=\omega_o|_{\delta=0}$. The map back from fast averaging is identity plus $O(\delta^3)$ and has
$$
B_{\rm old}=B-\delta^3 S_\phi+O(\delta^4),\qquad
\omega_o^0 S_l=P_0-\langle P_0\rangle_l .
\tag{8}
$$
Coordinates on the right are those just after fast averaging. This formula concerns the physical collision condition, so the oscillatory term cannot be dropped.

At $s=p=B=0$ the inner ellipse is radial in the horizontal plane. $P_0$ is a nonzero constant times
$$
(a_o/R_0)^3 P_2(\cos(f_o-\phi)),
$$
where $f_o$ is outer true anomaly in the limiting ellipse. The $l$ average is independent of $\phi$. For every $\phi$ one can therefore choose $l$ with $S_{\phi l}\ne0$, and this persists in a neighborhood. This uses only the quadrupole.

## 4. Secular scales and twist

We calculate $Q_\delta$ using the original geometric variables before the slow Darboux change, and pull it back by that change. Put
$$
A_\delta=\frac{\mu m_3 a^3(\nu^2 M)^3}{8\ell^3(c-\delta B)^3}.
$$
Then
$$
Q_\delta=A_\delta\left[-5+\frac{6|h|^2-3(h\cdot k)^2}{I^2}
          +15(1-|h|^2/I^2)(n\cdot k)^2\right].
\tag{9}
$$
Indeed the outer mean of $\widehat R\widehat R^t/R_0^3$ is $(1-kk^t)/[2a_o^3(1-e_o^2)^{3/2}]$, where $1$ in a matrix denotes identity. Use the true anomaly weight $dl_o=(1-e_o^2)^{3/2}(1+e_o\cos f_o)^{-2}df_o$. The inner $u$-mean of $rxx^t$ is $a^3[(1+4e^2)nn^t+b_v b_v^t]/2$. Their contraction gives (9). It is independent of $\phi$ by equivariance. Denote $A_\delta|_{\delta=0}$ by $A$.

At $s=p=0$ the Darboux change fixes the point, $h=B e_3$, and (9) is $A_\delta(-5+3B^2/I^2)$. This is a critical point in $s,p$ for each $B$. In fact at fixed $B$, $|h|^2$ and $h\cdot k$ have zero first variations there (use $G=C-B$), and $n\cdot k=0$. At $\delta=B=0$ the exact expression is
$$
Q_0=A[-5+6p^2/I^2+15s^2-21s^2p^2/I^2+15s^4p^2/I^2].
$$
Consequently the equilibrium is elliptic for all nearby parameters. Let $J$ denote the enclosed area divided by $2\pi$ for its small closed level curves, and $\psi$ the angle starting at a turning point. Write the value as $q_\delta(J,B)$, suppressing $I,\ell,c$. The oscillator frequency is bounded away from zero. In particular
$$
q_0(J,0)=A[-5+2\sqrt{90}\,J/I-21 J^2/(2I^2)+O(J^3)] .
\tag{10}
$$
For the quadratic oscillator the angle average of $s^2p^2$ is $J^2/2$. There are no cubic terms, so removing the zero-mean quartic by a periodic primitive gives the displayed coefficient. The area is analytic in the energy offset at a nondegenerate minimum, as is seen by analytic Morse coordinates and integration of the analytic area density over disks. It has nonzero derivative, so (10) and its parameter derivatives extend to $J=0$.

Use henceforth a small **fixed positive** $J$ in a compact subinterval away from zero. The action-angle maps on this annulus are jointly analytic: flow from a turning point for the fraction $\psi/(2\pi)$ of the period, using $dJ/dq=\text{period}/(2\pi)$. A turning point here has $p=0$ and $\partial_\psi p\ne0$. This follows at $\delta=B=0$ from (9), and the section $p=0$ persists by transversality. The parameter-dependent map is completed canonically by shifting the angles conjugate to $I,L,B$. For example, in an annulus the difference $p\,ds-J\,d\psi$ is exact at fixed parameters since its period vanishes. Subtract the full differential of this periodic primitive. The remaining coefficients of the parameter differentials give the angle corrections by integration by parts in the Liouville form. Normalize the primitive at the chosen section. At $\delta=0$ the oscillator depends evenly on $B$, so the $\phi$ correction vanishes at $B=0$. The action $B$ is unchanged.

Consider $B=\delta y$ for bounded $y$. The evenness just used gives
$$
q_\delta(J,\delta y)=q_\delta(J,0)+\delta^2[a_2(J)y^2+b_1(J)y]+O(\delta^3),
\quad
a_2=\tfrac12 q_{0,BB}(J,0),\quad
b_1=\left.\partial_\delta\partial_B q_\delta(J,0)\right|_{\delta=0}.
$$
At $J=0$ these coefficients are $3A/I^2$ and $-15A/c$ respectively by (9). Keep $J$ small so $a_2>0$, $b_1<0$, and $q_{0,JJ}(J,0)\ne0$. Let $\varphi$ be the corrected azimuth. The average over $\psi$ of the leading octupole in these coordinates is denoted $V(J,\varphi)$, evaluated at $\delta=B=0$. It is analytic on the annulus and tends with angular derivatives as $J\to0$ to
$$
V(0,\varphi)=\frac{m_1-m_2}{m}
 \frac{105\,\mu m_3\,a(0)^4\, e_o(0)}
 {64\,(\delta^2 a_o)^4(1-e_o(0)^2)^{5/2}}\cos\varphi .
\tag{11}
$$
Here $a(0)=I/\sqrt{2\mu}$ and $e_o(0)=\sqrt{1-c^2/\ell^2}$. Indeed at the radial ellipse $x=-a(1-\cos u)n$, the mean of $(1-\cos u)^4$ is $35/8$, and the outer weight for $R_0^{-4}$ gives the mean of $(1+e_o\cos f_o)^2 P_3(\cos(f_o-\varphi))$, equal to $3e_o\cos\varphi/8$. For equal masses the entire octupole vanishes.

It remains to average over $\psi$ **without** dividing by an apsidal frequency. In the secular parentheses of (7), in scaled momentum $y$, the order-zero part for this operation is $q_\delta(J,0)$. The rest starts at order $\delta^2$. At each order $j\ge2$ remove the $\psi$ oscillation by a generator of order $\delta^j$ solving the periodic primitive equation with divisor $\partial_J q_\delta(J,0)$, bounded away from zero. The slow bracket in $\varphi,y$ costs $\delta^{-1}$, so every bracket with the remaining terms gains at least one power relative to the generator. Fast actions are fixed. The transformed $y,\varphi$ differ by $O(\delta)$, $J,\psi$ by $O(\delta^2)$, with the same bounds for derivatives in the scaled chart. This works to any fixed finite order on smaller domains. The resulting integrable part is
$$
K_{\rm int}=K_0+\delta^6 q_\delta(J,0)+\delta^8 W_\delta(J,y,\varphi),
\qquad
W_\delta=a_2 y^2+b_1 y+V(J,\varphi)+O(\delta).
\tag{12}
$$
The discarded remainder can be made $O(\delta^N)$ for arbitrary fixed $N$. All fast angles remain free coordinates on each of these integrable tori.

### A rotating branch crossing $y=0$

Choose the limiting parameters $I_*=\mu m/\sqrt{2/\mu}$, $c_*,\ell_*$ as above, and $J$ sufficiently small. At $\delta=0$ choose $\varphi_*$ with
$$
V(J,\varphi_*)>\max_\varphi V(J,\varphi)-b_1^2/(4a_2).
$$
There is strict room even in the equal-mass case. Put $E_*=V(J,\varphi_*)$. At this energy the lower root
$$
y=\frac{-b_1-\sqrt{b_1^2+4a_2(E_*-V)}}{2a_2}
$$
is a periodic graph through zero at $\varphi_*$. Its derivative of Hamiltonian with respect to $y$ is strictly negative everywhere. The graph persists analytically for nearby energies, parameters and small $\delta$ by the implicit function theorem. Write $w_*$ for its limiting mean momentum. In general use the mean $w=\langle y\rangle_\varphi$ and denote the inverse energy function by $E_\delta(I,\ell,c,J,w)$. Since
$$
w_E=\langle 1/W_y\rangle<0,\qquad
w_{EE}=\langle -W_{yy}/W_y^3\rangle>0 ,
$$
we have $E_{\delta,ww}>0$. Also $\partial_w y=E_{\delta,w}/W_y$ is bounded away from zero, including at the crossing.

The true action is $D=\delta w$. For example use a type-two generating function with slow term
$$
D\varphi+\delta\int_0^\varphi (y(\zeta;w)-w)\,d\zeta
$$
and the identity terms in the other pairs. Its mixed derivative in $\varphi,D$ is $y_w>0$. It defines a canonical chart on the entire rotating annulus. All corrections of other angles are bounded, and one may still use the old $\varphi,\psi$ and the pre-averaging-map fast angles as free torus parameters. The integrable Hamiltonian in actions $A'=(I,L,J,D)$ is
$$
K_*(A';c)=K_0(I,L)+\delta^6 q_\delta(J,0)+\delta^8 E_\delta(I,\ell,c,J,D/\delta).
\tag{13}
$$
Here the same letter $K_*$ denotes the integrable part for the chosen truncation. Evaluating (13) at zero energy uniquely adjusts $I$ near $I_*$ by $O(\delta^2)$ since $(K_*)_I$ stays strictly positive.

### Fixed-integral frequency map

Set $\alpha=((K_*)_L,(K_*)_J,(K_*)_D)/(K_*)_I$ on $K_*=0$ at fixed $c$. We verify invertibility directly. The tangent vectors from varying $L,J,D$ have $I$ components of orders $\delta^3,\delta^6,\delta^7$. The Hessian restricted to these tangent vectors, with rows and columns scaled by $\delta^{-2},\delta^{-3},\delta^{-3}$ respectively, tends to a diagonal matrix with entries
$$
-6d\,I_*\sqrt{2/\mu}/(2\ell^4),\qquad
q_{0,JJ}(J,0),\qquad E_{0,ww}.
$$
Indeed $(K_0)_{IL}=O(\delta^3)$ and the mixed $LJ,LD,JD$ derivatives of (13) are $O(\delta^7),O(\delta^8),O(\delta^7)$. Each diagonal limit is nonzero. The derivative of the ratio map is exactly the unscaled restricted Hessian divided by $(K_*)_I$. This proves the required twist at **fixed** energy and angular momentum, with inverse bounded by a power of $\delta^{-1}$. Equivalently the Hessian bordered by the frequency vector is invertible. No twist in the direction of an overall rotation is needed.

## 5. A transverse contact surviving on a parameter box

First use the integrable tori (13) mapped back by all the normalizing transformations. Keep $c,\ell,J$ as above, let $w$ vary near $w_*$, and impose $K_*=0$. To parametrize each torus use $\varphi$ on the graph of (12), the oscillator angle $\psi$ before the last pure action-angle conversion, and $u,l$ **immediately before mapping back by fast averaging**. The last choice is legitimate because all intervening secular maps fix $I,L$ and merely translate their angles by functions independent of those angles. Denote the slow coordinates in this same preimage of the fast map by $p_f,B_f,\phi_f,s_f$. They do not depend on $u,l$. Then
$$
B_f=\delta y(\varphi;w)+O(\delta^2),\qquad
\partial_\psi B_f=O(\delta^2)
$$
at fixed $\varphi,w$. The estimates follow because the quadrupole oscillator map preserves $B$ and only the subsequent elimination of $\psi$ changes it by $O(\delta^2)$. Also $p_f$ tends to the oscillator momentum of (10), and $\phi_f$ tends to $\varphi$.

Fix $\varphi=\varphi_*$ and choose $l=l_*$ for which $S_{\phi l}\ne0$ at the limiting turning point. This choice can be made uniformly as $J$ is chosen small: at the radial equilibrium take $f_o-\varphi_*=\pi/4$, and use continuity, uniformly in azimuth. Solve the three equations (6) pulled back by the fast map, dividing the last equation by $\delta$, in variables $u,\psi,w$. At the limit the equations are $u=0$, oscillator momentum zero and $y(\varphi_*;w)=0$. Their triangular Jacobian has nonzero diagonal by the turning point condition and $y_w>0$. Thus an exact root exists for small $\delta$.

Now hold **all actions of this torus fixed**. With $\varphi$ fixed, solve just $u_{\rm old}=p_{\rm old}=0$ for $u,\psi$ as $l$ varies. Their $l$ derivatives are $O(\delta^3)$ since the fast map is identity plus $O(\delta^3)$ and the limiting two-by-two Jacobian is invertible. By (8),
$$
\frac{d}{dl}B_{\rm old}
   =-\delta^3 S_{\phi l}+O(\delta^4).
$$
In particular the three angular columns $u,\psi,l$ give full rank at the root, with determinant bounded below in magnitude by a positive constant times $\delta^3$. Notice the factor $\partial_\psi B_f=O(\delta^2)$ above. A change of the turning point cannot cancel the displayed leading torque. The choice of $w$ produced a reference torus. It is not one of the angular columns used to claim transversality.

## 6. Passing to the true Hamiltonian

We detail the size bookkeeping to distinguish a transverse torus of an approximation from a true collision torus.

* All charts have analytic domains of at least power size in $\delta$ and bounded norms up to powers of $\delta^{-1}$. Before the last action conversion they have fixed smaller strips in the scaled variables $I,\ell,J,y$ and the angles near the selected annuli. The action conversion uses $D=\delta w$. The bounded-away-from-zero derivatives used to invert the graphs and select the turning point hold on fixed smaller sets. The scaling, the implicit zero-energy equation, the frequency ratio map and the transverse angular Jacobian therefore cost at most powers. These powers can be chosen independently of the finite averaging order. In the averaging steps the bounds for the leading orders on smaller fixed domains were obtained by primitives and flows tending to identity in scaled coordinates. Constants and the smallness threshold for $\delta$ may depend on the chosen order.
* More explicitly, whenever an inverse derivative bound is $O(\delta^{-a})$ and a second derivative bound is $O(\delta^{-b})$, a ball of radius a small constant times $\delta^{a+b}$ (or smaller to stay inside the chart) makes the Newton map with frozen derivative a contraction. Its image contains a ball of radius comparable to the chosen radius times $\delta^a$. The same argument applies to complex domains and to the transverse root under $C^1$ perturbations by using a smaller ball. Thus a box in $(c,\alpha)$ of side at least a power of $\delta$ has a reference torus at each parameter with robust transverse contact. It suffices to keep the parametrizations $C^1$-close by a sufficiently high fixed power of $\delta$. Here the reference torus can be viewed in the full regularized space, even though it need not lie exactly on the perturbed zero level.
* Translate actions by the integrable reference action $A'(c,\alpha)$, use angles in radians, and write the perturbed Hamiltonian as (13) plus the analytic remainder. The lemma in [kam.md](kam.md) applies by the preceding bounds. Choose the required order first, then sufficiently small $\delta$. It gives a smooth extension of the torus family arbitrarily close in $C^1$ by the required power, with the indicated exponentially small defect. In the extended family the map into the true zero level, including $c$, has full rank because this holds for the reference action-angle map with inverse bounded by a power. Indeed the three independent action derivatives within the level follow from the ratio map and the other four columns are the angles. The angular contact survives by the previous item.
* The regularized zero level is smooth since its derivative in the fast action is bounded away from zero in these coordinates. The collision equations define a codimension-three submanifold there: in the original KS chart one may vary the length of $w$ in the KS momentum at $z=0$ to change energy, independently of the three collision normals. Equivalently in the original coordinates (6), $\mathcal K_I=\kappa/\mu$ at contact since $rU$ vanishes there for every $I$. Rotation reduction is regular because the outer ellipse supplies a frame. The compact parameter and angle neighborhoods keep the outer radius of order $\delta^{-2}$ and inner radius bounded. The other two pair separations are uniformly positive.

This gives exactly the input of §2 of [proof.md](proof.md) for all fixed positive masses. The argument has used no division by the mass difference.
