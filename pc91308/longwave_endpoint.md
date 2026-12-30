# Uniform exclusion of the long-wave vertical-frequency endpoint

## Theorem

Fix $0<h<1$ in [PC-91308](https://github.com/OpenRSI-Foundation/physics-commons/issues/11989). On the original $2\pi$-periodic torus the velocity is $(\sin y,0,0)$ and the scalar diffusivity is $\eta_{N,h}=N^{-2}(1+h\cos N(x+y))$. Let $\sigma_{N,k}$ be the supremum of zero and the real parts of the induction eigenvalues on mean-zero, solenoidal $H^2$ fields in the vertical mode $e^{ikz}$. Keep the full $y$ circle and all streamwise residues. For $\sigma^0_{N,k}$ impose just the additional $x$ period $2\pi/N$.

Whenever $N_j\to\infty$ and $k_j\in\mathbb Z$ satisfy $q_j=k_j/N_j\to0$,

$$
 \limsup_j \sigma_{N_j,k_j}=\limsup_j \sigma^0_{N_j,k_j}=0.
$$

Equivalently, with the same zero floor,

$$
 \lim_{\delta\downarrow0}\limsup_{N\to\infty}
 \sup_{|k|\le\delta N}\sigma_{N,k}=0
$$

and likewise for $\sigma^0$. Indeed, failure of the uniform statement gives a contradicting sequence by taking $\delta=1/j$ and choosing successively larger $N_j$ with a common positive lower bound. Conversely, every such sequence eventually lies in each fixed window. No rate in $\delta$ is asserted.

## Proof

### Full fields and the horizontal limit

Suppose the unrestricted assertion fails. Pass to eigenvalues $\lambda_j$ with $\gamma_j=\operatorname{Re}\lambda_j\ge c>0$. Translation by $2\pi/N_j$ in $x$ commutes with the operator and the constraints, so choose a residue for which the projected eigenfield is nonzero. The residue itself may be zero. Use $X=N_jx$, $Y=N_jy$ and factor out $e^{i\alpha_j X+ik_jz}$, with $N_j\alpha_j\in\mathbb Z$ and $|\alpha_j|\le1/2$. Write $B_j=(b_j,B_{z,j})$ for the periodic amplitude, $b_j=(B_{x,j},B_{y,j})$. Normalize $\|B_j\|_2=1$ using the average on one $2\pi$ cell in $X$ and Lebesgue measure on the full $2\pi N_j$ circle in $Y$. Put

$$
 D_j=\partial_X+i\alpha_j,\quad
 \nabla_j=(D_j,\partial_Y,iq_j),\quad
 a=1+h\cos(X+Y),\quad V_j=N_j\sin(Y/N_j).
$$

The rescaled curl is $\nabla_j\times$. The factor $N_j^2$ from the two physical curls cancels $N_j^{-2}$ in the diffusivity. Solenoidality gives the stretching term $V_j' B_{y,j}e_x$ and transport $-V_jD_j B_j$. Taking the real inner product with $B_j$, transport vanishes by skew symmetry and integration by parts in the curl term gives

$$
 \gamma_j+\int a|\nabla_j\times B_j|^2
 =\operatorname{Re}\int V_j' B_{y,j}\overline{B_{x,j}}
 \le \tfrac12\|b_j\|_2^2 .
$$

The physical lower bound $\eta_{N_j,h}\ge(1-h)/N_j^2$ gives $a\ge1-h$. In particular

$$
 \|b_j\|_2\ge\sqrt{2c},\qquad
 (1-h)\|\nabla_j\times B_j\|_2^2\le\tfrac12 .
$$

By the Fourier curl-divergence identity and $\nabla_j\cdot B_j=0$, the squared curl norm equals $\|\nabla_j B_j\|_2^2$. Since $|\alpha_j|\le1/2$, this controls the $H^1$ norm of the amplitudes in $X,Y$. Also

$$
 \|D_j B_{x,j}+\partial_Y B_{y,j}\|_2
 =|q_j|\,\|B_{z,j}\|_2\le |q_j|\longrightarrow0 .
 \tag{1}
$$

We use the **upper-bound direction only** of the [fixed note by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/striped-shear-dynamo/blob/55a71d3148b7718109cb0b33ab10b0d62d5a270d/proof.md). Its §2, equation (5), gives the closed horizontal operator on $b_j$. The fields $b_j/\|b_j\|_2$ satisfy §3, equation (8), with zero residual and $c_*=c$. The frequency separation argument there, equations (9)–(11) and the ensuing weighted energy estimate, rules out escape from both zeros of $V_j$ and bounds $\operatorname{Im}\lambda_j$. The first paragraph of §4 then gives a subsequence with $\alpha_j\to\alpha$, $\lambda_j\to\lambda$, and a nonzero limit $b=(b_x,b_y)\in H^1(\mathbb T_{2\pi}\times\mathbb R)$ of the normalized horizontal fields. On each bounded cylinder after centering, convergence is weak in $H^1$ and strong in $L^2$. At the second zero shift $X$ as well to retain $a$. The limit solves (5) of that note in distributions with $q=0$, $V=gY$ and $V'=g$, where $g=1$ or $-1$ as in its (6).

The note's horizontal limiting problem allows general horizontal fields at $q=0$. For this sequence, (1) survives division by $\|b_j\|_2\ge\sqrt{2c}$ and passage to the local limit. Thus, writing $D=\partial_X+i\alpha$,

$$
 D b_x+\partial_Y b_y=0 .
 \tag{2}
$$

### Construction and regularity of the stream function

Seek $b=(\partial_Y\psi,-D\psi)$ with $\psi$ periodic in $X$. For the Fourier coefficient of index $m$ with $m+\alpha\ne0$, put

$$
 \widehat\psi_m=-\frac{\widehat b_{y,m}}{i(m+\alpha)} .
$$

Equation (2) gives $\partial_Y\widehat\psi_m=\widehat b_{x,m}$. For fixed $\alpha$ the nonzero denominators are bounded away from zero. This part of $\psi$ is in $L^2$, and both first derivatives are in $H^1$ by the two stream function identities and $b\in H^1$. Hence it is in $H^2$ and bounded by Sobolev embedding on the cylinder. No uniform bound as $\alpha\to0$ is needed.

Only $\alpha=0$, $m=0$ remains. Then $\partial_Y\widehat b_{y,0}=0$ and $\widehat b_{y,0}\in L^2(\mathbb R)$, so $\widehat b_{y,0}=0$. Take

$$
 \widehat\psi_0(Y)=\int_0^Y\widehat b_{x,0}(t)\,dt,\qquad
 |\widehat\psi_0(Y)|\le |Y|^{1/2}\|\widehat b_{x,0}\|_2 .
$$

This primitive belongs to $H^2_{\mathrm{loc}}$ and need not belong to $L^2(\mathbb R)$. Together the modes give $\psi\in H^2_{\mathrm{loc}}$ with $\sup_X|\psi(X,Y)|\le C(1+|Y|^{1/2})$.

Set $J_\alpha f=(\partial_Y f,-Df)$ and $L_\alpha=-gY D+a(D^2+\partial_Y^2)$. Substituting $b=J_\alpha\psi$ in the second line of (5) of the note gives $J_\alpha(\lambda\psi-L_\alpha\psi)=0$. Indeed $D b_y-\partial_Y b_x=-(D^2+\partial_Y^2)\psi$, and $\partial_Y(-gY D\psi)$ includes the required stretching $g b_y$. The kernel of $J_\alpha$ on periodic distributions is zero for $\alpha\ne0$ and consists of constants for $\alpha=0$. In the latter case, if the residual is $C_0$, subtract $C_0/\lambda$ from $\psi$, which is allowed since $\operatorname{Re}\lambda\ge c$. This preserves $b$ and the growth bound. We have

$$
 \lambda\psi=L_\alpha\psi,\qquad
 L_\alpha=-gY D+a(D^2+\partial_Y^2).
 \tag{3}
$$

Divide by $a\ge1-h$ and express $\Delta\psi$ as a sum of first and zeroth order terms with smooth, locally bounded coefficients. If $\psi\in H^s_{\mathrm{loc}}$ for an integer $s\ge2$, the right side is in $H^{s-1}_{\mathrm{loc}}$, so interior Laplacian regularity gives $H^{s+1}_{\mathrm{loc}}$. Iteration and local Sobolev embedding justify classical differentiation below.

### The ordinary operator on the squared modulus

For $w=|\psi|^2$, the identities

$$
 \partial_X w=2\operatorname{Re}(\overline\psi D\psi),\qquad
 \partial_X^2 w=2\operatorname{Re}(\overline\psi D^2\psi)+2|D\psi|^2
$$

follow by differentiating $|e^{i\alpha X}\psi|^2$. Thus (3) yields the ordinary scalar equation

$$
 L_0 w=2\operatorname{Re}\lambda\, w
       +2a\bigl(|D\psi|^2+|\partial_Y\psi|^2\bigr),
 \qquad L_0=-gY\partial_X+a\Delta_{X,Y}.
 \tag{4}
$$

For $\varepsilon>0$ write $r=\sqrt{1+Y^2}$, $\chi=e^{-\varepsilon r}$ and $F=\chi w$. The function $F$ is periodic in $X$, tends uniformly to zero as $|Y|\to\infty$, and is positive somewhere because $b\ne0$. At its positive maximum, $\nabla F=0$, $\Delta F\le0$ and $w_Y=-(\chi'/\chi)w$. Hence

$$
 0\ge L_0 F
 =\chi L_0 w+a(2\chi' w_Y+\chi''w).
$$

Use (4) and divide by $\chi w>0$ there to obtain

$$
 2\operatorname{Re}\lambda
 \le a\left[2(\chi'/\chi)^2-\chi''/\chi\right]
 =a\left[\varepsilon^2(r')^2+\varepsilon r''\right]
 \le (1+h)(\varepsilon^2+\varepsilon),
$$

since $|r'|\le1$ and $r''=r^{-3}$. Letting $\varepsilon\downarrow0$ contradicts $\operatorname{Re}\lambda\ge c$. This proves the unrestricted assertion and hence also the restricted one by inclusion.

The argument concerns actual complex eigenfields. It uses neither a converse lifting of line modes nor a numerical spectral approximation. It gives no comparison for vertical frequencies bounded away from zero.
