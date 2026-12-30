# PC-10305 · Correction to the issue summary and details of the analytic estimates

曹皓玮 | 广州工商学院 | | gitchw | solver

This note corrects the wording of [#14407](https://github.com/OpenRSI-Foundation/physics-commons/issues/14407). Equation numbers refer to [the original proof at 22933ab](https://github.com/gitchw/physics-commons-contributions/blob/22933ab2a1c07a2e2bfa609f2bb39f7ea9d6208f/pc10305/proof.md). Its theorem and equations (1)–(26) are unchanged.

## What is prescribed

Fix an irrational $0<\omega<1/2$ satisfying the dyadic Brjuno condition (1) for the two-impact multiplier $e^{2\pi i\omega}$. The free datum is **one** analytic support germ $p$ at the left end of the length-two double normal. The construction produces the other germ $q$. Both have value one and zero first derivative at their respective origins in normal angle. The letters $a=q''(0)$ and $b=p''(0)$ denote second derivatives of the support functions. The expression “with curvature a” in the issue is incorrect.

Indeed $X=h e+h'J e$ has derivative $(h+h'')J e$. Consequently the two curvature radii are $1+a$ and $1+b$, and the positive geometric curvatures are

$$
 \kappa_R=(1+a)^{-1},\qquad \kappa_L=(1+b)^{-1}.
$$

With $c=\cos(\pi\omega)$, (3) becomes $(1-2\kappa_R)(1-2\kappa_L)=c^2$. In particular the prescribed side must have $1-2\kappa_L\notin[0,c^2]$. Every such positive-curvature analytic germ with the stated normalization is allowed under (1). There is no assertion that the two germs may be specified independently.

The distinction affects the sign. Take $p(t)=1+2t^2/5$ and the angle in §8, where $0<\omega<1/4$. Then $b=4/5$, $(b-1)/(b+1)=-1/9$, and

$$
 a=\frac{1-9c^2}{1+9c^2}<0,\qquad
 \kappa_R=\frac{1+9c^2}{2}>0.
$$

## Precedence and scope

[Yue Ma's #13398](https://github.com/OpenRSI-Foundation/physics-commons/issues/13398), [pinned text, §§2–5](https://github.com/yuema137/physics-commons-tasks/blob/43f1c43e8b2ba23a02202d79c019f273e482a638/results/pc-013023-symmetric-treschev/manuscript.txt), already proposes convergence of both the symmetric germ and the conjugacy for a Diophantine reduced step. Squaring that step and completing the two arcs would suffice for the existential question. We credit the fixed-phase coefficient norm, the endpoint estimate for powers in the average, diagonal preconditioning and the two derivative columns to that work. Our extension constructs a partner for a prescribed possibly asymmetric arc, transports its unknown support in a moving coordinate, and uses the two sectors of the alternating shift with the Brjuno sum for the return angle. The following verifications do not assume the earlier theorem.

## A. Time reversal and the old frame

Put $\alpha=-s-\beta$ and $j=1-i$. For fixed $S_0,S_1$, the residual at the reversed functions is

$$
 E_i(\mathcal I F)(s)=
 S_{i,2}(F_i(\alpha+\beta),F_j(\alpha))
 +S_{j,1}(F_j(\alpha),F_i(\alpha-\beta))
 =E_j(F)(\alpha).
$$

Here $S_{i,l}$ is the partial derivative in slot $l$ of $S_i$. Only exchange of the arguments **within each** action is used. Thus at (7) the derivative with respect to $F$ at fixed physical supports commutes with $\mathcal I$. Differentiating while holding the stored support $Q$ fixed would be a different operation.

To verify (15) directly, use the rows $x=\partial F$, $y=\partial(F^-)$, $l=\partial(F^+)$, with $\partial=(\partial_z,\partial_w)$. The chain rule gives

$$
 \partial E=A y+B x+A^+ l,\qquad
 D_F^+ R=\begin{pmatrix} l\\ x\end{pmatrix}.
$$

Wedging the first equation with $x$ on the right gives
$\det(\partial E,x)=-W+W^+$ because $\det R=1$. Here $\det D_F^+=\det(\partial(F^+),\partial F)$ by the row identity above. At component zero $x(0)=((1-ik)/2,(1+ik)/2)$ and $y(0)$ is the swapped row. This gives $W_*=-ik(1+a)/4\ne0$. The zero-order identity forces the same value at component one. All these quantities use the old supports.

## B. A uniform bound through both endpoints

Use the two norms of §3. At each fixed real phase, removing one factor of $r$ from a series with zero constant preserves its absolute scalar coefficient sum at radius one. This step never divides a bivariate holomorphic series by $\sqrt{zw}$. Put $x=\cos s$, $u=\sin^2s$, $G(t)=t+g(t)$ and $D_s=(M-G(rx))/r$.

Both $D_s$ and its phase derivative vanish at $0,\pi$ by (7) and homogeneous parity. At $\pi$ use $M(r,\pi)=G(-r)$ even when $G$ has even powers. Degree $j\ge2$ of $F_0-F_0^*$ contributes at most $(j+1)j^2$ times its coefficient supremum to the second phase derivative of $M$, by the Fourier bound. The corresponding factor for $G(rx)$ is at most $j^2$. Their sum is at most $(j+1)^4$. The linear terms cancel. Twice integrating coefficientwise from the nearest multiple of $\pi$, whose distance is at most $\pi|\sin s|/2$, gives

$$
 |D_s|_s\le (\pi^2/8)\eta u .
$$

The fixed point map $h\mapsto x+D_s-(g(rh)-g(rx))/r$ has Lipschitz constant at most $\eta$ on the scalar unit ball. For $\eta\le1/4$ and $K\eta\le1/4$ with $K=\pi^2/4$, it maps the closed ball $|h-x|_s\le K\eta u$ to itself. Indeed $|x|\le1-u/2$. At $u=0$ this is a singleton. Uniqueness in formal series identifies $rh$ with $H$, so $H$ is a bivariate series with the required homogeneous frequencies. In particular $|h|_s\le1-u/4$, uniformly in the phase, degree and block. For derivatives of the unknown support the only reciprocal needed here is $1/G'(H)$, bounded by $(1-\eta)^{-1}$ in the first norm.

Here is an explicit column estimate for (13). Write $y=u/4$ and bound $|\cos(\delta Y_0)-1|$ by $C_Y\delta^2$ using (10). For $j=2n\ge2$, telescoping gives $|h^{2n}-x^{2n}|_s\le 2n|h-x|_s(1-y)^{2n-1}$. Before division by $d_{2n}$ the column error in absolute coefficient sum is bounded by the angular mean of

$$
 8K\eta n y(1-y)^{2n-1}+ C_Y\delta^2(1-y)^{2n}
 \le (8K\eta+C_Y\delta^2)(1-y)^n .
$$

Indeed $ny(1-y)^{n-1}\le1$ by the binomial theorem. Taking absolute coefficient sums before integration is justified by the pointwise bound and nonnegative summation. On $[0,\pi/2]$, $\sin s\ge2s/\pi$, so the mean of $(1-y)^n$ is at most $\sqrt{\pi/n}$. Also $d_{2n}\ge1/(2\sqrt n)$ by induction from $d_2=1/2$ and the ratio $(2n+1)/(2n+2)$. Hence the preconditioned column is within $2\sqrt\pi(8K\eta+C_Y\delta^2)$ of the identity column. Degree zero costs at most $C_Y\delta^2$. This argument bounds all finite sections with one choice of parameters. Applying $D^{-1}$ at the end costs $O(\sqrt{N+2})$.

## C. Resonant modes and the projected equation

Write $N=2m$. All equalities in this section involving truncation are coefficientwise. At the corrected *physical* support $\widehat P=P+U\circ G^{-1}$ keep its coefficients fixed when differentiating the action. The corrected mean is $O_{N+2}$. Multiplying its radial derivative by $r$ and using the phase derivative identity in (12) gives separately

$$
 [z f F_z+w f F_w]=O_{N+2},\qquad
 [z f F_z-w f F_w]=0 .
$$

The bracket projects to the common angular mean, including all powers of $zw$. Thus multiplication by $z$ tests frequency $-1$ of the sum of the two components of $f F_z$ through degree $N$. Multiplication by $w$ tests frequency $+1$ of the sum for $f F_w$. The two tests are preserved under multiplication by the common radial unit $1/\bar W$.

For the scalar shift the eigenvalues on mode $\ell$ are $\sigma\lambda^\ell$ in the sectors $\sigma=\pm1$. Only $(\sigma,\ell)=(1,0)$ is invariant, since $\omega$ is irrational. The determinant on the right in (15) vanishes through degree $m-1$. Hence all terms of $W$ below degree $m$ are common radial terms. This proves (16) without division by any small number. In particular a difference-sector angular constant has shift eigenvalue $-1$ and gives no kernel.

For (17) the resonances are different. An entry with multiplier $\lambda^\epsilon$, $\epsilon=\pm1$, has kernel only at $(\sigma,\ell)=(1,\epsilon)$. The two tests above annul this kernel projection on the right side, with $-F_w$ in the first slot and $F_z$ in the second. For the difference sector at $\ell=\epsilon$ the divisor has modulus two. Elsewhere, excluding the kernel, (18) follows by multiplying by $\sigma\lambda^\ell+\lambda^\epsilon$ when $\ell\ne\epsilon$. The maximum index is $N+1$.

For the sign and shift in (19), define $\xi=(-F_w,F_z)^{\mathsf T}$. With the rows from part A,

$$
 (D_F^+ R)\xi=\binom{-\det D_F^+}{0}.
$$

Thus for $(u,t)^{\mathsf T}=D_Fv$ we have $t^+=u$ modulo $O_{N+1}$ and

$$
 A^+u^+ + B u + A t=(\partial E)v-W^+ f/\bar W
                 \pmod{O_{N+1}} .
$$

Substitution gives (19). The two remainders have order at least $m+(m+1)=N+1$. Real projection and reversal averaging preserve this conclusion, since the old linearization and the new forcing are evaluated at the same reversal-invariant $F$ with each respective physical support fixed.

### A bound that counts the derivative costs

The strong norm controls the first norm of each row $x,y,l$ in part A because each degree $j$ costs at most $j(j+1)$ times the coefficient supremum. No estimate of a derivative of the **new** direction increment is needed in (19). The derivative on $E$ drops its order by one, already counted above. In the forcing, $|U'|\le(N+1)|U|$ and the reciprocal of $G'(H)$ is uniformly bounded. This gives $|f|\le C(N+2)^{3/2}$.

For any series $h$, let $L_N(h)$ be the sum of the absolute values of its monomial coefficients through degree $N$. With normalized angular mean,

$$
 L_N(h)\le\sum_{j\le N}(j+1)\langle |h_j(s)|\rangle
 \le (N+1)|h|.
$$

Apply this to the right side of (17) and then (18). It follows that $L_N(v)\le C(N+2)^{5/2}\Omega(N+1)$. The full absolute monomial sum of $\partial F$ is bounded using the same $j(j+1)$ estimate. Thus the same bound holds for $L_N(u)$ after projection and truncation. Evaluation at phase zero is bounded by this sum. Since $Q'/G'$ has bounded scalar absolute norm, (21) gives the same bound for $|V|$. Multiplying by $(N+2)^4$ suffices for both strong norms. In particular $\|u\|+\|V\|\le C(N+2)^{13/2}\Omega(N+1)$, which implies (24).

## D. Why changing the coordinate does not change the target

The old variation $U$ solves the mean equation in the coordinate given by $G$. The new coordinate is $G+\gamma$, where $\gamma=u_0(r,0)=O_{m+1}$. In particular $\widehat P'(G)=(Q'+U')/G'$. Hence

$$
 \widehat P(G+\gamma)
 =Q+U+(Q'/G')\gamma+O_{2m+2}.
$$

The omitted linear term with $U'$ has order at least $(m+1)+(m+1)$, as do the terms with two factors of $\gamma$ or higher. Truncating the increment through $N+1$ and composing with $(G+\gamma)^{-1}$ preserves this order. The positive transport term cancels the negative variation of the inverse coordinate. Omitting it could change the physical support at degree $m+2$, already inside the block.

The replacement of $\widehat P$ by the resulting physical support in (6) costs at most one derivative, leaving order $2m+1$. The change of the Jacobi operator from $P$ to $\widehat P$ costs at most two derivatives on a term of order $m+2$, giving $O_m$ times $O_{m+1}$. The purely nonlinear direction remainder is $O_{2m+2}$. This verifies (23) as a formal identity before shrinking. For the first block $m=1$, $U=0$ by parity and order, but the transport term may already be cubic.

Finally (25) gives $S_{i,\mathrm{rescaled}}(u,v)=t_n^{-2} S_{i,\mathrm{old\ scale}}(t_n u,t_n v)$ for the same updated physical germs. This gives the factor $t_n^{-1}$ on the residual. A direction term of degree $j$ acquires $t_n^{j-1}$ and a stored support term acquires $t_n^{j-2}$. On the two increments both factors are at most $t_n^m$. The old admissible bounds plus the sum of the scaled increments therefore give a closed induction. This does not assume a large intermediate polynomial is small on the old disk.

Using $C_0\ge1$, $0<\eta<1/4$ and $2^n+1\le2^{n+1}$ in (26) yields the simpler estimate

$$
 \sum_{n\ge0} 2^{-n}\log K_n\le 2\log(C_0/\eta)+46\log 2,
 \qquad
 \delta_\infty\ge 2^{-46}\delta_0(\eta/C_0)^2 e^{-\mathcal B}>0.
$$

Indeed $\log K_n\le \log(C_0/\eta)+(11n+12)\log 2$ and both $\sum 2^{-n}$ and $\sum n2^{-n}$ equal two. At this common scale all earlier rescaled increments still satisfy the same summable bounds. The strong norm is a weighted absolute sum of finite-dimensional homogeneous norms, hence complete. Each coefficient stops changing, and finite coefficients of composition, inversion at a tangent-to-identity germ and (6) depend on only finitely many input coefficients. The formal identities thus hold for analytic germs. The support radius in the original variable is at least $\delta_\infty/2$ by the inverse estimate in §7. This is a data-dependent bound. For the physical conjugacy take a sufficiently small disk on which the reflection charts and flights are defined. In real phase coordinates the derivative of the right direction pair has determinant $2k\delta_\infty^2\ne0$, and two shifts give $R^2$. These arguments use no finite-order computations as evidence of convergence.
