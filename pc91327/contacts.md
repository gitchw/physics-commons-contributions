# First contacts on the original branch

This proves Theorem 2 of [the main note](proof.md). Use its notation, in particular $B=\rho^2$, $g=\nabla\phi$, $m=\rho/U$, and $s=\sqrt{2/3}$. The levels below concern **relative amplitude** $m$. The clearance estimate in Theorem 1 concerns **absolute amplitude** $\rho$.

## 1. A multiplier and the full Hessian

Suppose $1\ge m\ge t>0$. Put $Z=U/\rho=1/m$. The two amplitude equations give the exact identity

$$
 -\operatorname{div}(B\nabla Z)=BZ\big(|g|^2-2B(Z^2-1)\big).
$$

Test with $h^2/(Z-c)$ for real compact interior $h$, $0<c<1$. From $2v\cdot w-|w|^2\le |v|^2$ we have

$$
 \int B\frac{Z}{Z-c}|g|^2h^2
 \le\int B|\nabla h|^2+2\int B^2\frac{Z(Z^2-1)}{Z-c}h^2.
$$

On $1\le Z\le1/t$ the two coefficients obey $Z/(Z-c)\ge(1-ct)^{-1}$ and $Z(Z^2-1)/(Z-c)\le Z(Z+1)\le t^{-1}(t^{-1}+1)$. Multiply by $1-ct$ and take $c\uparrow1$. This proves

$$
 \int B|g|^2h^2\le
 (1-t)\int B|\nabla h|^2+2(t^{-2}-1)\int B^2h^2. \tag{C1}
$$

This endpoint argument never divides by $Z-1$. On finite sectors the same estimate applies to bounded, locally regular $h$ with weighted gradient in $L^2$ and zero arc trace, by approximation. Cutoffs over widths $\epsilon$ along fixed ray segments cost $O(\epsilon)$ in squared weighted gradient because $B=O(d^2)$ there. Cut off the vertex first at cost $O(\epsilon^{4/3})$ using $B\le C r^{4/3}$. Use ordinary zero-trace approximation at the arc away from its endpoints, or first cut the endpoints off by bounded logarithmic cutoffs of vanishing Dirichlet energy. These arguments apply with compact radial support on $W$ as well.

For a compact interior complex perturbation write $v=u(h+i f)$ with real $h,f$. Integration by parts using (5), or taking the second variation along $u(1+\tau h)e^{i\tau f}$, gives

$$
 Q_u(v)=\int\left[B\big(|\nabla h|^2+|\nabla f|^2+4h g\cdot\nabla f\big)+4B^2h^2\right] .
 \tag{C2}
$$

Consequently

$$
 Q_u(v)\ge\int B|\nabla f+2hg|^2
 +(4t-3)\int B|\nabla h|^2+(12-8/t^2)\int B^2h^2. \tag{C3}
$$

The first coefficient on the right after the square is strictly positive at $s$, and the last is zero there. For fixed finite $R$, (C3) implies a nonnegative form by density. If its bottom eigenvalue were zero, take a kernel vector and approximate it in $H^1_0$ by compact interior tests. On each compact interior set the quotients converge in $H^1$, so $\nabla h=0$ and $\nabla f=-2h g$. Thus $h$ is constant, $f=-2h\phi+\mathrm{const}$. The zero trace on any open interior subarc forces $h=f=0$. This contradicts normalization. Compact resolvent follows from the bounded potential and compact Dirichlet embedding. This proves strict positivity even at $s$.

For $t>s$, (C1)–(C3) give the uniform estimate

$$
 Q_u(v)\ge c_t\int B(|\nabla h|^2+|\nabla f|^2+h^2). \tag{C4}
$$

Indeed the square and (C1) control the phase gradient, and $\int B h^2\le C_t\int(B|\nabla h|^2+B^2h^2)$ by ZC (8) since $tU\le\rho\le U$. For fixed $R$, density extends (C2), (C4) to $H^1_0$. In detail, for an approximating sequence the quotient pairs are Cauchy in the indicated weighted gradient and mass norms, using also the exact mass $\int B(h^2+f^2)=\|v\|_2^2$. Their limits agree with the interior quotients. Inequality (C1) also controls the coupling in this passage.

## 2. Finite contacts

At each fixed $R$ the resting field has $m=1$ and strict Hessian by §1. The implicit function theorem gives an initial admissible segment as in ZC §6. For fixed $R$ the map into continuous quotients is continuous by the regularity and compactness in ZC §5. As long as $m\ge s$, choose $t_0\in(\nu,s)$ and a fixed $L$ with $sU\ge t_0$ for $d\ge L$ by the resting bulk bound. Theorem 1 then gives $a\le C$ independent of large $R$.

Fix $s\le t<1$. If the branch never reaches $t$, it has a finite upper endpoint by this bound. For that fixed radius, compactness as drives tend to the endpoint gives a limit in $H^1$ and in the uniform quotient norm. This uses bounded arc data with all needed derivatives at fixed $R$, odd wall reflection including the arc junctions, and the conformal chart at zero, with conformal invariance of the Dirichlet integral. The limit has $m\ge t$ and strictly positive Hessian by §1. The implicit function theorem at the limit continues the branch. Choose a converging subsequence point in the local graph, then local uniqueness and continuity give agreement on the connected overlap. This is a contradiction. At first contact the same argument gives continuation beyond the contact drive. This proves the upper bound, attainment and strict inequality in (3). We give the uniform lower bound in §6 below.

## 3. A finite-energy remainder at bounded, possibly nonperturbative drive

Hereafter $0\le a\le A<\infty$, $m\ge s$. The bound $A$ is fixed and need not be small. Use a smooth radial cutoff $\xi$ rising from zero to one between $D_0$ and $2D_0$, chosen large depending on $A$. Define on $W$

$$
 G=\frac{\cos(\nu\theta)}{2\nu},\quad
 M_a^2=1-\tfrac12 a^2\xi r^{-2/3},\qquad
 \Phi_a=a\xi F+a^3\xi G .
$$

Use positive square roots. On $W_R$ use $M_{a,R},\Phi_{a,R}$ with the density correction multiplied by a cutoff $\lambda_R$ equal to one through $R-1$ and zero at $R$, and the cubic phase by $\eta_R$ equal to one through $R/2$ and zero at $R$. The respective derivative bounds are $O(1)$ and $O(1/R)$ as in ZC (14). Take $R>4D_0$. Write $(M,\Phi)$ for these finite references. We can arrange $s\le M\le1$ and $\|\nabla\Phi\|_\infty$ as small as needed, uniformly in $a\le A$, by increasing $D_0$.

We claim

$$
 \int_{W_R} U^2\left(|\nabla(m-M)|^2+|m-M|^2+
                  |\nabla(\phi-\Phi)|^2\right)\le C_A. \tag{C5}
$$

We give the extension of the ZC §§3–4 argument since their continuation estimate was for small drive. The first variation at a pair $(m,\phi)$ on tests $(p,\chi)$ is

$$
 \int \left[U^2\{\nabla m\cdot\nabla p +mp|\nabla\phi|^2+
 m^2\nabla\phi\cdot\nabla\chi\}+2U^4(m^2-1)mp\right] .
$$

At the reference its magnitude is bounded by $C_A(\|p\|_M+\|\chi\|_P)$, using the ZC test norms
$\|p\|_M^2=\int (U^2|\nabla p|^2+U^4p^2)$ and $\|\chi\|_P^2=\int U^2|\nabla\chi|^2$. The two estimates follow separately.

* $\|U\nabla M\|_2$ is bounded by the integrable squared tail $O_A(r^{-10/3})$ and the outer strip cost $O_A(R^{-1/3})$ in its square. Outside the fixed transition, $U(2U^2(M^2-1)+|\nabla\Phi|^2)$ is bounded in magnitude by a constant times $(1-U^2)r^{-2/3}+r^{-4/3}+R^{-2/3}{\bf1}_{r>R-1}$ in the far region. Its $L^2$ norm is bounded by exponential wall decay and radial integration. Use ZC (8).
* For the phase use precisely the divergence-free wall corrections $J_1,J_3$ of ZC (13), (16)–(17). Their estimate is $\|(U^2\xi v_j-J_j)/U\|_2\le C_{D_0}$, with $v_1=\nabla F$ and $v_3=\nabla G-\tfrac12 r^{-2/3}\nabla F$. Moving the inner cutoff only changes a fixed annulus, where $J_j$ vanishes to at least first order at the rays and $J_j/U$ is bounded. Equivalently retain the original $J_j$ and change just $\xi v_j$ in the estimate. The far product $M^2\nabla\Phi-a v_1-a^3 v_3$ costs $O_A(r^{-5/3})$ plus $O_A(R^{-1})$ on $r>R/2$. Both have bounded $L^2$ norm. The currents pair to zero with $\nabla\chi$ by tangency and zero arc test trace.

Subtract the reference variation from the zero variation at the solution, testing by $p=m-M$, $\chi=\phi-\Phi$. The radial potential derivative is $6m^2-2\ge2$ throughout the interpolation. With $X=\nabla\Phi$, $Y=\nabla\chi$, the phase difference after removing $U^2$ is exactly
$p^2|X|^2+(3m+M)pX\cdot Y+m(2m-M)|Y|^2$.
Here $m(2m-M)\ge s(2s-1)>0$. Absorb the mixed term by ZC (8) and the small reference gradient. This bounds both test norms and proves (C5). The tests are legitimate by the bounded fixed-domain lifts and chart regularity of §2 of the main note. No smallness of the actual velocity has been used.

## 4. Matching on the infinite sector and exclusion of remote contacts

Call an infinite state at drive $a$ **matched at level $t$** if it solves the same equation on $W$, has zero wall data, the same local chart regularity and continuous nonzero quotient, $t\le m\le1$, a lifted phase odd about the bisector and nonnegative on $0<\theta<b$, and

$$
 \int_W U^2\left(|\nabla(m-M_a)|^2+|m-M_a|^2+
                   |\nabla(\phi-\Phi_a)|^2\right)<\infty . \tag{C6}
$$

Changing the sufficiently large inner cutoff does not change this condition. Distinct drives cannot label the same field. On an interior cone the difference of leading phase gradients has size $|a-a'|r^{-1/3}$ with a remainder $O(r^{-1})$, hence is not square integrable. The gauge on the bisector removes the constant ambiguity.

For $R_j\to\infty$, $a_j\to a$ with $m_j\ge t\ge s$, local elliptic compactness gives a subsequence converging to a matched state. In physical coordinates this is local $C^1$ convergence up to the open walls away from the apex. At the apex it is $C^1$ convergence of quotients in the conformal chart, using $C^{2,\alpha}$ bounds for the reflected fields there. Lifts converge locally by fixing the value zero on the bisector. In particular they retain oddness and the half-sector sign. Pass (C5) to each compact interior region and exhaust. Near the apex on the small branch ZC (20) gives $|j_j|\le C a_j r$ for $j_j=\operatorname{Im}(\bar u_j\nabla u_j)$. At each fixed point take the limit first to obtain $|j|\le C a r$, also when $a=0$.

We need the following stronger statement, including the receding arc:

$$
 \lim_{N\to\infty}\ \sup_{\substack{R>4D_0,\ a\le A,\ m\ge s\\
                          x\in\overline W_R,\ |x|>N}}
 (1-m(x))=0. \tag{C7}
$$

The supremum here concerns the finite states just estimated. Otherwise translate a sequence of offending points to the origin. Up to rotations and a subsequence the local domains tend to the plane, a half-plane with one wall or one arc edge, or a quadrant with perpendicular wall and arc edges. Indeed both rays cannot stay at bounded distance, and the arc curvature tends to zero. If both edges remain, center at the junction and keep the marked points at their limiting bounded offsets. The analogous recentering on a single edge is allowed. Resting profiles converge to $U_*=1$ without a wall or $\tanh y$ at wall distance $y$ by ZC (5)–(6) and elliptic regularity. The reference amplitude tends locally to one, its gradient to zero, and $\nabla\Phi\to0$ locally. Subtract a constant from the lifts, chosen at a nearby arc point if there is an arc, otherwise at a nearby interior point. The lifted trace becomes zero in the limit on any arc edge because $a|\nabla F|=O_A(R^{-1/3})$ there.

Local convergence of the rotated fields and quotients, including at the marked points, follows from the same uniform fixed-size estimates as above. At a junction reflect oddly across the ray first. The reflected circular data are smooth with bounded derivatives, and the normal division uses the nonzero derivative of $\tanh$ at zero. Hence the limiting $m_*$ is still at least $s$, equals one on an arc edge, and is below one at the marked point. By (C5) and exhaustion,

$$
 \int U_*^2\left(|\nabla m_*|^2+(m_*-1)^2+
                |\nabla\phi_*|^2\right)<\infty .
$$

In two dimensions choose radial cutoffs $\eta_n$ equal to one through $n$, zero beyond $n^2$, linear in $\log r$ in between. Then $\int|\nabla\eta_n|^2=O(1/\log n)$. Test the limiting phase equation with $\eta_n^2 T_k(\phi_*)$, where $T_k$ truncates to $[-k,k]$. This vanishes on any arc edge. At a wall use the weighted cutoff argument above. The cutoff error tends to zero by the finite phase energy and bounded truncation. First $n\to\infty$ then $k\to\infty$ gives $\nabla\phi_*=0$. Test the amplitude variation with $\eta_n^2(m_*-1)$. Its cutoff error vanishes in the same manner and both remaining terms are nonnegative, with potential $2U_*^4 m_*(m_*+1)(m_*-1)^2$. Thus $m_*=1$, a contradiction. This proves (C7).

## 5. Uniqueness at a given drive

Here is a two-solution estimate that does not require small drive. Suppose two matched states at the same $a$ have $m_i\ge s$. Use $B_i=\rho_i^2$, $g_i=\nabla\phi_i$ and put
$D=B_1-B_2$, $H=\log(\rho_1/\rho_2)$, $G_d=g_1-g_2$, $S=B_1+B_2$.

Subtract the amplitude equations divided by their respective $\rho_i$ and multiply by $D$. For the gradients the identity is

$$
 \nabla\rho_1\cdot\nabla(D/\rho_1)
 -\nabla\rho_2\cdot\nabla(D/\rho_2)=S|\nabla H|^2 .
$$

The phase equations give $\int 2(B_1 g_1-B_2 g_2)\cdot G_d=0$. Adding yields

$$
 0=\int\left[S|\nabla H|^2+2D^2+S|G_d|^2+
               2D(g_1+g_2)\cdot G_d\right] . \tag{C8}
$$

Here are the integrability details. Condition (C6) gives $U\nabla m_i$, $U(m_1-m_2)$ and $U G_d$ in $L^2$. The reference amplitude has finite gradient energy. Thus $U\nabla H$ and both $U h_i,U\nabla h_i$ for $h_i=D/B_i$ are in $L^2$ by the ratio bounds. Apply (C1) with radial cutoffs to $h_i$ and pass to the limit, obtaining

$$
 \int D^2 |g_i|^2/B_i\le
 (1-s)\int B_i|\nabla h_i|^2+2(s^{-2}-1)\int D^2. \tag{C9}
$$

In particular the difference flux divided by $U$ is in $L^2$, by $2(B_1g_1-B_2g_2)=S G_d+D(g_1+g_2)$. Test this flux first against $\eta_n^2 T_k(\phi_1-\phi_2)$ with the cutoffs of §4. The cutoff term tends to zero for fixed $k$ by the flux bound, then remove the truncation by integrability. For the subtracted amplitude test the only derivative-of-cutoff term is $\int D\nabla H\cdot\nabla(\eta_n^2)$, which tends to zero by Cauchy–Schwarz since $|D|/U$ is bounded. At walls and the vertex the same computation with additional local cutoffs is justified by $|D|\le C U^2$ and the vanishing costs in §1. The combined velocity term $D(g_1+g_2)\cdot G_d$ is integrable by (C9). This proves (C8) without assuming separate finite energies for the two full phases.

Complete the square in $G_d$. The possible loss is at most

$$
 D^2 |g_1+g_2|^2/S\le D^2\sum_i |g_i|^2/B_i .
$$

In the sum of (C9), the potential cost $4(s^{-2}-1)D^2$ is exactly $2D^2$. The gradient cost is strictly smaller than the available gradient term. In fact, with $q=B_1/B_2\in[2/3,3/2]$,

$$
 \sum_i B_i|\nabla h_i|^2
 =4S(q+q^{-1}-1)|\nabla H|^2
 \le \tfrac{14}{3} S|\nabla H|^2,\qquad
 \tfrac{14}{3}(1-s)<1 .
$$

Thus $\nabla H=0$. The constant ratio must be one by $U(m_1-m_2)\in L^2$ and $m_i\ge s$ on an infinite interior cone. Now (C8) forces $G_d=0$ and the bisector normalization fixes the lifts. This proves uniqueness. The identical proof on a finite sector uses zero arc differences in place of the cutoffs at infinity. The ratio constant is then fixed by the arc trace.

## 6. The limit of the first-contact drives

First, if a sequence of first-contact drives at a fixed $t<1$ tended to zero as $R\to\infty$, §4 would give a matched limit at zero drive, with value $m=t$ somewhere by (C7). But $U$ is matched at zero drive and §5 gives uniqueness. This proves the uniform lower bound in (3) independently of the small-drive continuation estimate of ZC.

Define the intrinsic number

$$
 B_*(t)=\sup\{A\ge0:\ \text{for each }a\in[0,A]\text{ there exists a matched state at level }t\}.
$$

For $s\le t<1$ the exact conclusion is

$$
 0<B_*(t+)\le\liminf_{R\to\infty} A_R(t)
 \le\limsup_{R\to\infty} A_R(t)\le B_*(t),\qquad
 B_*(t+)=\lim_{t'\downarrow t,\ t'>t}B_*(t'). \tag{C10}
$$

For the upper bound choose a sequence realizing the limsup. At every fixed drive strictly below it the finite path along that sequence eventually has $m\ge t$. Compactness and (C5) give a matched state. This works separately at each drive, as required by the definition. It also gives positivity of $B_*(t')$ for every $t'<1$ in range by (3).

For the lower bound take first contacts along a sequence realizing the liminf, with limiting drive $\alpha$. Their matched limit has $\min m=t$, attained at a finite point by (C7) and local quotient convergence. If $B_*(t')>\alpha$ for some $t'>t$, at $\alpha$ a matched state exists with $m\ge t'$, contradicting §5. Thus $B_*(t')\le\alpha$ for every $t'>t$, proving the lower bound. For clarity, even $B_*(s)$ is finite. For any matched state choose $t_0\in(\nu,s)$ and a fixed $L$ with $sU\ge t_0$ when $d\ge L$. The argument through (11) of the main note is local up to radius $LT/2$ and works for arbitrary large $T$ with these same constants. In particular on any fixed interior interval of positive angles separated from both the wall and bisector, the disk comparison gives $\phi(r,\theta)\le C r^\nu$ for every large physical $r$, taking $T=32r/L$. On such an interval $I$, (C6) and zero bisector values give

$$
 \int_{r_1}^\infty\int_I |\phi-\Phi_a|^2\,d\theta\,\frac{dr}{r}<\infty .
$$

Indeed integrate the angular derivative from the bisector and use $U$ bounded below between $I$ and the bisector for large $r_1$. Choose $I$ around $b/2$ so $\min_I\cos(\nu\theta)>0$. If $a$ exceeded a fixed constant, $\Phi_a-\phi$ would be bounded below on $I$ by a positive multiple of $r^\nu$ for all sufficiently large $r$, contradicting this integral. Thus even drives admitting an individual matched state at level $s$ are uniformly bounded.

Since $B_*$ is nonincreasing, it has at most countably many discontinuities on $(s,1)$. At every right-continuity point the limit equals $B_*(t)$. Furthermore, for fixed $a<B_*(t+)$ the whole family of finite branch states converges locally to the unique matched state, by (C10), compactness and uniqueness. This preserves the drive label even though the outer arc has disappeared.

The limiting characterization stops at amplitude levels. Nothing here asserts that a loss of stability or a quotient zero occurs at a contact, or that all right jumps are absent.
