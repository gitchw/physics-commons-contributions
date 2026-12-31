# An adaptive upper bound for PC-91605

## 1. Result and plan

**Theorem.** For all sufficiently large dimensions $d$, there is an adaptive protocol using at most

$$
 O\!\left(\frac{d^3}{(\log d)^4(\log\log d)^{1/4}}\right)
$$

copies in the worst case. Each measurement acts on one fresh copy. Only classical data persist. Uniformly over all states, the sorted output probability vector has total variation error $o(1)$ with probability $1-o(1)$. In particular the answer to [PC-91605](https://openrsi.foundation/openrsi-physics/commons/p/PC-091605/) at error $1/20$ and success $0.99$ is **no**.

The comparison is with [Bakshi, Singh and Tan, Theorem 1.3 and Remark 1.4](https://arxiv.org/pdf/2609.30171). Their algorithm and the joint-measurement lower bounds are not used in the proof.

The object we estimate is the normalized resolvent trace

$$
 F_X(z)=\operatorname{tr}_D (I+zX)^{-1},\qquad
 \operatorname{tr}_D=D^{-1}\operatorname{Tr},\qquad X\succeq0,\quad z\ge0.
$$

Here $X$ is a $D$-dimensional compression of $d\rho$. A noisy estimate $H$ of $X$ serves two purposes. At the last stage it gives an interval of values of $F_X$. At each earlier stage we use $(I+bH)^{-1}$ as a covariance for forming a smaller random compression. This lets us transport the interval **backwards**, adding a positive shift to its argument at every stage. Relative to a single stage the resulting interval is narrow. We prove a quantitative inversion statement for exactly this regime.

It suffices to work with powers of two. For arbitrary dimension pad the input by zeros to the next power of two, pulling every effect back by the inclusion isometry. At the end truncate the sorted nonnegative estimate to the original length and renormalize. Truncation cannot increase the $\ell_1$ error against the padded target and renormalization at most doubles it. The cost changes by a constant factor.

Use natural logarithms except where marked. Put

$$
 \ell=\log d,\qquad m=\lfloor\sqrt{\log\ell}\rfloor,\qquad
 p=2^{-\lceil 6\log_2 m\rceil},\qquad D_j=p^j d,\quad 0\le j\le m,
 \qquad S=\ell^2 m^{3/4},\qquad B=d^3/S^2.
$$

All $D_j$ are even for large $d$. In fact $p^{-m}=\exp(O(m\log m))=\ell^{o(1)}$. We use $m+2$ batches of at most $\lceil 6B\rceil$ copies each. This gives the asserted rate. $L=2\ell^3$ will be the cutoff on the initial residual spectrum.

All failures, including overflow of any copy cap or failed matrix checks, may return the uniform vector. Random variables used for simulation and choices of bases are private classical randomness. We specify the protocol by measurable choices of finite-outcome POVMs using real-valued classical randomness. Section 6 gives a finite grid for the final inverse problem. Choose any fixed measurable rule for eigenbases in tied eigenspaces, for example Gram–Schmidt on projected coordinate vectors.

**Where the gain comes from.** The typical noise size in dimension $D_j$ will be $\eta_j=4SD_j/d$. The protocol trades dimension for precision. In units of $\eta_j z$, each step of the backward calculation adds an approximately constant shift, with a cumulative error tending to zero. Consequently the useful spectral scale falls from order $S$ to order $S/m$. This allows $S$ to exceed $\ell^2$ while retaining enough resolution for sorted error $o(1)$. With $S=\ell^2m^{3/4}$ the $m+2$ batches cost order $d^3/(\ell^4\sqrt m)$ in total.

### Accuracy convention

A polynomially small error in this proof means $O(d^{-c})$ for some **absolute** $c>0$, uniformly in the input and stage. We also write $\epsilon_*$ for such an error, with possibly different signs and values at different occurrences. We spell out the losses in propagating errors. Multiplication by $\ell^{O(1)}$ per stage is harmless even over all $m$ stages since $\ell^{O(m)}=d^{o(1)}$. Errors $o(1/m)$ used to locate the window will be kept separate from the polynomially accurate transform values.

## 2. Single-copy implementation of a noisy matrix

At a given stage a known matrix $V:\mathbb C^D\to\mathbb C^d$ satisfies $\|V\|^2\le2$ (operator norm), and

$$
 X=d V^*\rho V.
$$

In an ordinary stage assume $\operatorname{tr}_D X\le 2$ and $\|X\|\le 2L$. There is a procedure producing a Hermitian $H$ with the following properties, conditional on all preceding choices, except with polynomially small probability.

1. With $\eta=4SD/d$, we have $\|H-X\|\le C_0\eta$ for an absolute constant $C_0$.
2. For the analysis we can couple $H$ to $X+\eta W$ so that
   $$
   \left(\operatorname{tr}_D (H-X-\eta W)^2\right)^{1/2}\le d^{-1/12}.
   $$
   $W$ is GUE with off-diagonal complex variance $1/D$ and real diagonal variance $1/D$. It has the standard law conditional on the past. The algorithm does not need $W$.

There is also a coarse version for $D=d$, $V=I$, without an operator norm promise, giving $\|H-d\rho\|=O(S\sqrt{\ell})=o(L)$ with probability $1-o(1)$.

**Implementation.** Rotate the column coordinates by a fresh Haar unitary, undoing this basis choice on output. Write $x_i=X_{ii}$ in the rotated basis. With high probability all $x_i\le3$ in the ordinary case and all $x_i\le 20\ell$ in the coarse case. Indeed a diagonal entry is distributed as $\sum_i \lambda_i E_i/\sum_i E_i$ for eigenvalues $\lambda_i$ and independent mean-one exponentials. For the ordinary case the estimate follows by exponential tails, since $\sum\lambda_i^2\le 4LD$ and $\max\lambda_i\le 2L$. For the coarse case bound the numerator by $d\max_i E_i$. Take a union bound over columns. Here and below the exponential tail used for weighted sums follows from

$$
 \log \mathbb E e^{t(E_i-1)}=-t-\log(1-t)\le 2t^2\quad(|t|\le 1/2).
$$

For any orthonormal basis $(u_i)$ we can measure effects $Vu_i u_i^* V^*/2$ and the remaining positive effect on one copy. Draw a Poisson number of copies of mean $B$ for the coordinate basis. Multiplying each coordinate count by $2d/B$ gives a diagonal estimate $h_i$ with $\max_i|h_i-x_i|\le d^{-1/3}$ except with negligible probability. This follows from Poisson tails since the means are $Bx_i/(2d)$.

Partition the unordered pairs into $D-1$ perfect matchings (rotate $D-1$ vertices around one fixed vertex). For each matching use two bases of pair superpositions, with vectors $(e_i\pm e_k)/\sqrt2$ and $(e_i\mp \mathrm i e_k)/\sqrt2$ for $i<k$. Use independent Poisson numbers of mean $\lambda=B/D$ per basis. For either component $u=\Re X_{ik}$ or $\Im X_{ik}$ the two counts have means

$$
 \frac{\lambda}{4d}(x_i+x_k\pm 2u).
$$

With uncapped draws, Poisson splitting makes all real counts independent conditional on the basis and input. Indeed the joint probability generating function of category counts from a Poisson number of trials of mean $\lambda$ with category probabilities $\pi_i$ is $\exp(\lambda\sum_i \pi_i(z_i-1))$, which factorizes. The remaining effect can be ignored after counting all trials. In the ordinary case add independent synthetic Poisson counts of mean $\lambda(16-h_i-h_k)/(4d)$ to **each** sign, aborting if any mean is negative. In the coarse case add nothing. Set the estimated component to $d/\lambda$ times the signed difference. Put $h_i$ on the diagonal. The mean of each off-diagonal component is $u$ conditional on the diagonal experiment. In the ordinary case its variance is

$$
 \frac{d}{2\lambda}(16+x_i+x_k-h_i-h_k)
 =\frac{\eta^2}{2D}(1+O(d^{-1/3})).
$$

The total number of real copies requested in a batch has mean at most $3B$ and a Poisson law. Pre-draw the sizes and abort on overflow of $\lceil6B\rceil$. Its probability is exponentially small in $B$. We analyze uncapped draws and add this failure probability, so no independence assertion is made conditional on passing the cap.

**Norm and coupling details.** For clarity, the following estimates give elementary justifications for the two different norms used here. Conditional on good diagonal estimates and basis, each centered off-diagonal real component $Z$ satisfies

$$
 \Pr\{|Z|>t v\}\le 2\exp(-c t^2),\quad 0\le t\le \ell,\qquad
 v^2=(d/\lambda)K,
$$

where $K=1$ in ordinary batches and $K=\ell$ in the coarse batch. This follows by applying the Poisson log moment generating function $\mu(e^u-1-u)$ to both counts, using $d/\lambda=d^{-1+o(1)}$. More explicitly, the two Poisson means sum to at most $20K\lambda/d$. Since $|s|d/(\lambda v)\le1$ for $|s|\le\ell$ for all large $d$, the bound $e^u-1-u\le u^2$ for $|u|\le1$ gives $\log\mathbb E e^{sZ/v}\le20s^2$. Taking $s=\pm t/40$ allows $c=1/1000$.

For analysis only, clip the centered components at $\pm\ell v$ and recenter. The probability of any clip and the effect of recentering on the matrix norm are superpolynomially small by the tail bound and Cauchy–Schwarz. The resulting independent components are subgaussian with scale $Cv$. To see the constants, let $Y$ be the clipped variable and $Y'$ an independent copy. The clipped tail now holds at every $t$. The difference $Y-Y'$ is symmetric with tail at $tv$ bounded by $4e^{-t^2/4000}$. Integration gives $\mathbb E|Y-Y'|^{2k}\le4 k!(4000v^2)^k$ for $k\ge1$. By Jensen's inequality and the exponential series,

$$
 \mathbb E e^{s(Y-\mathbb E Y)}\le\mathbb E e^{s(Y-Y')}
 \le 1+4(e^{4000s^2v^2}-1)\le e^{16000s^2v^2}.
$$

Each fixed unit-vector quadratic form has squared coefficient sum at most $4$ in these independent components. A $1/4$-net of the complex unit sphere of size at most $9^{2D}$ therefore gives a bound $10^4\sqrt D v$ for the centered clipped operator norm with high probability. In fact the two-sided probability for a single quadratic form at $5000\sqrt D v$ is at most $2\exp(-5000^2D/256000)$. The net bound uses the volume packing argument and the fact that a nearest net point changes a quadratic form by at most half the operator norm. The diagonal error is negligible. This proves the asserted norm estimates.

For the second assertion, each augmented count has mean $\mu=d^{1+o(1)}$, bounded above and below by constant multiples of $\lambda/d$ on the good event. Couple it independently to a rounded $N(\mu,\mu)$ variable. To bound the mismatch probability by $O(\ell^3/\sqrt\mu)$, observe that on $|k-\mu|\le\sqrt\mu\,\ell$, Stirling's formula and the Taylor expansion of $\log(1+(k-\mu)/\mu)$ give the point probability

$$
 (2\pi\mu)^{-1/2}e^{-(k-\mu)^2/(2\mu)}
 \left(1+O(\ell^3/\sqrt\mu)\right).
$$

The rounded Gaussian has the same approximation by integrating over a unit cell. Both tails are superpolynomially small. Matching common probability masses gives the coupling. Relative to the **unrounded** normal, the mean squared discrepancy divided by $\mu$ is $d^{-1/2+o(1)}$ or smaller, by bounding the discrepancy on the central mismatch event by $2\sqrt\mu\,\ell+2$ and using the fourth moments on the tails. Combine each pair of normals and adjust its centered standard deviation to $\eta/\sqrt{2D}$ using the variance estimate above. Supply independent Gaussian diagonal entries. The conditional mean square per off-diagonal component is at most $O(\eta^2/D)(d^{-1/2+o(1)}+O(d^{-2/3}))$, with the second term from variance adjustment. Thus the expected normalized squared Hilbert–Schmidt error on good bases and diagonal data is at most

$$
 O(\eta^2)d^{-1/2+o(1)}+O(d^{-2/3}+\eta^2/D)
 = d^{-1/2+o(1)}.
$$

Markov's inequality gives the claimed bound. Unitary invariance of GUE follows from its density proportional to $\exp(-D\operatorname{Tr}W^2/2)$ and allows us to undo the rotation. On bad preliminary data the auxiliary GUE can simply be drawn independently.

In particular we may take $C_0=10^5$, since $\sqrt{D}v=\eta/4$ in ordinary batches. The Gaussian **coupling** and the clipping in the norm proof use unobserved quantities. Neither enters the measurement rule or the returned $H$.

## 3. Two resolvent estimates

Fix a small absolute $h>0$ with $2h\max(C_0,20)<1/4$, for example $h=10^{-7}$ with the above $C_0$, and set

$$
 A(u)=\frac{1+\sqrt{1-4u^2}}2,\qquad a_0=A(h).
$$

All statements below hold with polynomially small failure probability conditional on any fixed admissible input. They hold simultaneously for the indicated real parameters. We include the proofs because the precision and the dependence of the next measurement on the current data matter.

### 3.1. Additive noise

For an ordinary batch and $0\le b\le2h/\eta$, $0\le t\le1$, let

$$
 R=(I+bH+tX)^{-1},\quad M=\operatorname{tr}_D R,\quad
 N=\operatorname{tr}_D XR,\quad a=1-(b\eta)^2 M,\quad z=(b+t)/a.
$$

Then $R$ is positive with norm at most $2$, $a\ge 0.9$, and

$$
 \boxed{\quad aM+(b+t)N=1+\epsilon_*,\qquad
 F_X(z)=aM+\epsilon_*.\quad} \tag{1}
$$

For $t=0$ we also have

$$
 M\le 1/A(b\eta)+\epsilon_*,
 \qquad N\le (\operatorname{tr}_D X)/A(b\eta)+\epsilon_* . \tag{2}
$$

To prove these assertions first use the coupled matrix $X+\eta W$. The event $\|W\|\le 20$ has overwhelming probability by the same net argument with Gaussian tails. In the eigenbasis of $X$ the diagonal entry of the inverse at index $i$ is, by the Schur complement,

$$
 \big[1+(b+t)x_i+b\eta W_{ii}-(b\eta)^2 w_i^* R^{(i)} w_i\big]^{-1}.
$$

Here $x_i$ denotes an eigenvalue, $w_i$ is the off-diagonal column and $R^{(i)}$ is the inverse of the principal submatrix formed by first removing row and column $i$. Conditional on the minor, $w_i$ has independent centered circular complex Gaussian entries of variance $1/D$. For any fixed minor with inverse norm at most $2$, diagonalization and the exponential tail bound in Section 2 show that its quadratic form differs from $D^{-1}\operatorname{Tr}R^{(i)}$ by at most $D^{-1/3}$ except with probability $\exp(-\Omega(D^{1/3}))$. Interlacing changes this normalized trace by at most $2/D$ when passing to the full inverse. Gaussian diagonal entries are also uniformly $O(D^{-1/3})$ with high probability. Thus the diagonal entries equal

$$
 \frac{1}{a+(b+t)x_i}+\epsilon_* .
$$

Averaging with weights $1$ and $x_i$ proves (1) for the coupled matrix. For (2), use the positive semidefinite order bound $R\preceq (I+b\eta W)^{-1}$. The same diagonal argument with $X=0$ gives entries $1/A(b\eta)+\epsilon_*$, since the solution of $a(1-a)=(b\eta)^2+\epsilon_*$ has $a\ge0.9$. This argument applies in the fixed eigenbasis of $X$.

The inverse identity $U^{-1}-T^{-1}=U^{-1}(T-U)T^{-1}$, the norm bounds for both inverses, and normalized Hilbert–Schmidt Cauchy–Schwarz transfer the trace estimates to the actual $H$. The cost in error is at most a polynomial in $\ell$ times $d^{-1/12}$, since $\|X\|\le2L$. For simultaneous validity one can first apply the Gaussian estimates on a mesh of spacing $d^{-3}$ in $b,t$, including the analogous noise-only case. On the norm events all resolvents and traces are Lipschitz with constants $\ell^{O(1)}$, by the same inverse identity. Only the Gaussian concentration bounds require the mesh union bound. The coupling is a single matrix event.

### 3.2. Rectangular compression

Take $b=h/\eta$ and

$$
 Q=a_0(I+bH)^{-1},\quad r=pD,\quad
 X'=G^*Q^{1/2} X Q^{1/2}G,
$$

where $G$ is $D$ by $r$ with independent centered circular complex Gaussian entries of variance $1/D$, drawn after $H$. For $0\le s\le 1$ write $f=F_{X'}(s)$. Then

$$
 \boxed{\quad 1-f=s a_0 f N+\epsilon_*,
 \qquad t=p a_0 s f,\quad
 N=\operatorname{tr}_D X(I+bH+tX)^{-1}.\quad} \tag{3}
$$

Indeed let $U=Q^{1/2}XQ^{1/2}$ and use its eigenbasis with eigenvalues $\lambda_i$. Write $g_i^*$ for rows of the rotated $G$. If $T=(I+sG^*UG)^{-1}$ and $T^{(i)}$ omits the contribution of row $i$, the rank-one inverse formula gives

$$
 g_i^*Tg_i=\frac{v_i}{1+s\lambda_i v_i},\qquad
 v_i=g_i^*T^{(i)}g_i=pf+O(D^{-1/3}).
$$

The quadratic-form estimate follows as above conditional on the other rows, using $\|T^{(i)}\|\le1$ and a change of at most $1/D$ in the trace divided by $D$ on adding a row. In $1-f=(s/r)\sum_i \lambda_i g_i^*Tg_i$, replacing $v_i$ by $pf$ costs at most $O(p^{-1}\|U\|D^{-1/3})$. This yields

$$
 1-f=s f\,\operatorname{tr}_D U(I+ps f U)^{-1}+\epsilon_* .
$$

The identity

$$
 Q^{1/2}(I+ps f U)^{-1}Q^{1/2}=(Q^{-1}+ps f X)^{-1}
$$

holds by multiplication. By cyclicity the trace is $\operatorname{tr}_D X(Q^{-1}+ps f X)^{-1}=a_0 N$. The argument does not assume that $X$ and $H$ commute. The same mesh argument applies, since $\|G\|\le 3$ with overwhelming probability, also a consequence of the concentration estimate just below.

We will use two more consequences of the Gaussian draw. For fixed $0\preceq Q\preceq 2I$,

$$
 \|G^*QG-(\operatorname{tr}_D Q)I_r\|\le C\sqrt p .
 \tag{4}
$$

For a fixed unit vector the centered quadratic form has tails $2\exp(-cD u^2)$ for $0<u<1$, by the exponential estimate in Section 2. Taking $u=C'\sqrt p$ and a $1/4$-net in dimension $r$ proves (4) with failure $\exp(-\Omega(r))$ for a large absolute $C'$. The same proof with $Q=I$ bounds $\|G\|$. Also

$$
 \operatorname{tr}_r X'=\operatorname{tr}_D XQ+\epsilon_* . \tag{5}
$$

For instance, apply the fixed-vector estimate to $U$ after dividing by $\max(1,\|U\|)$ and union bound over the $r$ coordinate vectors at tolerance $D^{-1/3}$. This last, more accurate trace estimate does not use the net.

## 4. Forward measurements

Start with the coarse estimate $H_{\rm c}$ from Section 2. Let $P$ be its projector onto eigenvalues below $\ell^3$. Keep the other eigenvalues of $H_{\rm c}$ as the large part of the answer. Use $V_0=P$ **with its full $d$ columns**, so the residual has padded zeros. Write $X_j=dV_j^*\rho V_j$.

On the coarse success event let $\delta=\|H_{\rm c}-d\rho\|=o(\ell^3)$. Then $X_0$ has norm at most $L$ and normalized trace at most $1$. If $q=\operatorname{rank}(I-P)$ then $q\le d/(\ell^3-\delta)$. Replacing $d\rho$ by

$$
 X_0+(I-P)H_{\rm c}(I-P)
$$

costs at most $3q\delta=o(d)$ in trace norm. Indeed each of the two off-diagonal blocks and the large diagonal block of the difference has rank at most $q$ and norm at most $\delta$. The sorted eigenvalue $\ell_1$ error is at most this trace norm. To see this, decompose a Hermitian perturbation into its positive and negative parts and use eigenvalue monotonicity and the triangle inequality. The displayed replacement has the large estimates together with the spectrum of $X_0$ stripped of $q$ zeros.

For $j=0,\ldots,m$ obtain a fresh ordinary estimate $H_j$ for $V_j$, with $\eta_j=4 S D_j/d$. For $j<m$ form

$$
 b_j=h/\eta_j,\qquad Q_j=a_0(I+b_j H_j)^{-1},\qquad
 V_{j+1}=V_j Q_j^{1/2} G_j,
$$

with fresh Gaussian $G_j$ as in Section 3.2. Stop on a nonpositive inverse argument, $\|Q_j\|>2$, or $\|V_{j+1}\|^2>2$. The algorithm can check these conditions from classical data.

Here are the promised bounds needed for induction. Equations (2), (4) and (5) give

$$
 \operatorname{tr}_{D_j} Q_j\le1+\epsilon_*,
 \qquad \|V_{j+1}\|^2\le \|V_j\|^2(1+C\sqrt p+\epsilon_*),
 \qquad \operatorname{tr}_{D_{j+1}} X_{j+1}
 \le \operatorname{tr}_{D_j} X_j+\epsilon_* .
$$

Since $m\sqrt p\le m^{-2}$, both the squared lift norm and the normalized trace stay at most $1+o(1)$. Every lift has range in $P$, so $\|X_j\|\le\|V_j\|^2\|X_0\|\le2L$. This verifies all ordinary-batch assumptions recursively, conditional on successful past stages. A union bound over $m+2$ batches and the Gaussian compressions gives simultaneous success $1-o(1)$. No unobservable success event is used for choosing a measurement. In particular each $V_j$ is a classical matrix that specifies single-copy effects on the original system. The protocol never requests a copy of a normalized compressed state, and it counts every trial including the remaining effect. Conditional on the past, the next batch uses fresh copies of the same $\rho$. The auxiliary Gaussian $W$ of Section 2 is absent from this procedure, whereas $G_j$ is sampled privately and used in the next choice of effects.

## 5. Backward calculation from the same data

No copies are used in this part. We describe the computation for each $u\in[h,2h]$. The empirical functions below use only $H_m$ and the known scales. Earlier estimates have already influenced $H_m$ via the lifts.

At stage $m$, put $b=u/\eta_m$, $M=\operatorname{tr}_{D_m}(I+bH_m)^{-1}$, and compute

$$
 a=1-u^2 M,\qquad z_m=b/a,\qquad f_m=aM .
$$

By (1), $f_m=F_{X_m}(z_m)+\epsilon_*$. For $j=m-1,\ldots,0$ calculate, using $s=z_{j+1}$, $f=f_{j+1}$,

$$
 \begin{aligned}
 t&=p a_0 s f, & n&=\frac{1-f}{s a_0 f},\\
 g&=1-(b_j+t)n, &
 a&=\frac{1+\sqrt{1-4h^2g}}2,\\
 z_j&=(b_j+t)/a, & f_j&=g .
 \end{aligned} \tag{6}
$$

Abort on invalid operations. To check the recursion first insert the true $F_{X_{j+1}}(s)$ at the **computed** argument $s$. Then (3) identifies $n=N+\epsilon_*$ when $s$ is bounded below by an inverse power of $\ell$ and $f\ge1/2$. Equation (1) gives $g=a_{\rm true} M+\epsilon_*$, so $a_{\rm true}=1-h^2M$ solves $a_{\rm true}(1-a_{\rm true})=h^2g+\epsilon_*$. It is the larger root up to polynomially small error. Using (1) again gives $g=F_{X_j}((b_j+t)/a)+\epsilon_*$. This is why no unknown trace of a mixed product needs to be supplied.

For precise window control define $y_j=\eta_j z_j$ and $c_0=h/a_0$. Uniformly in $u$,

$$
 \begin{aligned}
 y_j&=(m-j)c_0+u/A(u)+o(1),\\
 |f_j-F_{X_j}(z_j)|&\le d^{-1/40}
 \end{aligned} \tag{7}
$$

for all sufficiently large $d$ on the success events. Here are details verifying both estimates together.

* All local errors in (1)–(3) are at most $d^{-1/13}$ for large $d$, by the $d^{-1/12}$ coupling, the $D^{-1/3}$ estimates and polylogarithmic losses. Work provisionally in a band where $y_j$ differs from $(m-j)c_0+u/A(u)$ by at most $h/2$. In this band
  $$
   c/\ell^3\le z_j\le C m/\eta_m=\ell^{-2+o(1)} .
  $$
  Consequently $1-F_{X_j}(z_j)\le 2 z_j$ by the trace bound. At the terminal point the norm estimate first gives $a\ge0.9$, hence $z_m=O(1/\eta_m)$ and $f_m=1+O(1/\eta_m)+\epsilon_*$. The equation $a(1-a)=u^2 f_m$ gives $y_m=u/A(u)+O(1/\eta_m)+\epsilon_*$.
* If the next point is in the band with error $e_{j+1}=|f_{j+1}-F_{X_{j+1}}(s)|\le d^{-1/40}$, both the measured and exact inputs to (6) have $f=1+O(m/\eta_m)+O(d^{-1/40})$. In particular $n=O(1)$ since $|1-f|\le 2s+d^{-1/40}$, while $g=1+O(m/\eta_m)+O(d^{-1/40}\ell^{O(1)})$ and the discriminant stays bounded away from zero. The derivatives with respect to $f$ of (6) are bounded by $\ell^{C}$ for some fixed $C$ by the lower bound on $s$. The same estimate covers division by $s$ in (3). Since $|F'_{X_j}|\le 2$, the preceding exact-input calculation gives
  $$
    e_j\le \ell^C(e_{j+1}+d^{-1/13}).
  $$
  More precisely, using the terminal estimate, any partial induction of length $r\le m$ gives error at most $(2\ell^C)^{r+1}d^{-1/13}<d^{-1/40}$ for large $d$.
* In (6), $a=a_0+O(m/\eta_m)+O(d^{-1/40}\ell^{O(1)})$ and $\eta_{j+1}=p\eta_j$. Thus
  $$
   y_j=(h+a_0 y_{j+1} f_{j+1})/a
      =c_0+y_{j+1}+O(m^2/\eta_m)+O(d^{-1/40}\ell^{O(1)}).
  $$
  The cumulative drift is $o(1)$ since $m^3/\eta_m=\ell^{-2+o(1)}$. These bounds close the band induction, starting at the terminal point. They prove (7).

As $u$ varies continuously, $\eta_0 z_0$ therefore covers the deterministic interval

$$
 [m c_0+5h/4,\ m c_0+7h/4].
$$

Indeed $h/A(h)<5h/4$ and $2h/A(2h)>7h/4$. The normalized center and relative half width of the corresponding $z_0$ interval are

$$
 z_*=\frac{m c_0+3h/2}{4S},\qquad
 w=\frac{h/4}{m c_0+3h/2}.
$$

In particular $R_*=1/z_*\asymp\ell^2/m^{1/4}$ and $w\asymp1/m$. We can evaluate $F_{X_0}$ on $z_*(1+wv)$, $-1\le v\le1$, to error $2d^{-1/40}$. One implementation uses bisection for a preimage, keeping a bracket by sign. No monotonicity is needed. The formulas have Lipschitz constants at most $\ell^{O(m)}$ in $u$ on the band by the inverse identity and the displayed denominators, so a bracket of length $d^{-2}$ suffices.

## 6. Inverting a short window at fixed absolute spectral accuracy

Use

$$
 k=\lfloor\ell/m^{1/16}\rfloor,\qquad n=2k.
$$

Take the $n+1$ nodes $v_i=\cos(\pi(i+1/2)/(n+1))$ for $0\le i\le n$. Choose a list of $d$ numbers in $[0,L]$ of mean at most $1$ whose empirical transform at these nodes agrees with the computed values within $4d^{-1/40}$. This is a finite search on the grid of multiples of $d^{-2}$ using arbitrary classical computation. Take the first feasible list in lexicographic order. Rounding down the true list works on the good event by the derivative bound in the eigenvalue variable. Abort if the search fails.

Let $\mu$ be the empirical law of the true residual eigenvalues and $\nu$ the chosen law. We prove that their Wasserstein distance $W_1$ for cost $|x-x'|$ is $o(1)$. For two equal-size lists this is exactly their mean absolute sorted error, by uncrossing any inverted matching.

### 6.1. From the nodes to trigonometric moments

Map $x$ to $y=x/(R_*+x)$ and let $\Delta$ be the difference of the two pushed-forward laws. The transform difference at $v$ equals

$$
 \int\frac{1-y}{1+w v y}\,d\Delta(y)
 =\sum_{a=0}^{n}(-wv)^a c_a+E(v),\quad
 c_a=\int (1-y)y^a\,d\Delta,\quad
 |E(v)|\le 2 w^{n+1}/(1-w).
$$

A real polynomial of degree at most $n$ bounded by $M$ at the chosen nodes has every monomial coefficient bounded by $C^{n+1}M$. Indeed discrete cosine orthogonality gives Chebyshev coefficients bounded by $2M$ (sum the finite geometric series at the half-grid angles), and the recurrence $T_{i+1}=2vT_i-T_{i-1}$ bounds the sum of absolute coefficients by $3^i$. Thus, with an absolute constant $C$,

$$
 \max_{0\le a\le k}|c_a|\le C^{2k+1}
 \big(w^{-k}d^{-1/40}+w^{k+1}\big).
$$

Since the two masses are equal, telescoping $c_a$ recovers the moments through degree $k$ with at most a factor $k$ in error. Map now to $\theta=2\arctan\sqrt{x/R_*}$, so $\cos\theta=1-2y$, and symmetrize by choosing either sign with equal probability on the circle. The first $k$ Fourier coefficients differ by at most

$$
 \delta_k=k C_1^{k+1}
 \big(w^{-k}d^{-1/40}+w^{k+1}\big).
$$

This uses the same recurrence for $T_i(1-2y)$. For every fixed $C_2$ we have $\ell^{C_2}\delta_k\to0$ because $k\log m=o(\ell)$ while $\log(1/w)\to\infty$ and $k/\log\ell\to\infty$. Using degree $2k$ in the expansion when recovering only $k$ moments is important for the second term.

### 6.2. From the circle to sorted eigenvalues

On the circle convolve each symmetrized law with the probability density proportional to

$$
 \left|\frac{\sin(M u/2)}{\sin(u/2)}\right|^{20},
 \qquad M=\lfloor k/10\rfloor .
$$

It is a nonnegative trigonometric polynomial of degree $10(M-1)\le k$. For a random angle $U$ drawn from it, represented in $[-\pi,\pi]$,

$$
 \mathbb E|U|\le C/k,\qquad
 \mathbb E U^2\le C/k^2,\qquad
 \Pr(|U|>v)\le C(kv)^{-19}.
$$

Indeed the ratio is bounded by $\min(M,\pi/|u|)$ and is at least $c M$ on $|u|\le1/M$, giving a normalizing integral of order $M^{19}$. By the finite Fourier expansion and the unit bound on Fourier coefficients of probability laws, the two smoothed densities differ in total variation by at most $Ck\delta_k$. Sending them through

$$
 J(\theta)=\min\{L,R_*\tan^2(\theta/2)\}
$$

(with the continuous clipped value at the pole) therefore costs at most $CL k\delta_k=o(1)$ in $W_1$ between the two smoothed images.

We bound the smoothing cost for each original law separately. For $x\le L$, $\tan(\theta/2)=\pm\sqrt{x/R_*}$. If $|u|\le v_0=c/\sqrt{1+L/R_*}$ with small absolute $c$, the tangent addition formula has denominator bounded away from zero. It gives

$$
 |J(\theta+u)-x|
 \le C(1+x/R_*)\big(\sqrt{R_* x}\,|u|+R_* u^2\big).
$$

For example, subtract the two tangents to bound their difference by $C(1+x/R_*)|u|$ and bound the sum of their magnitudes by $C(\sqrt{x/R_*}+|u|)$. Clipping can only help. For larger angles use $L$. Using $\mathbb E\sqrt{x}\le1$ and $\mathbb E x^{3/2}\le\sqrt L\,\mathbb E x\le\sqrt L$ for each law, the smoothing cost is at most

$$
 C\left(
 \frac{\sqrt{R_*}+\sqrt{L/R_*}}{k}
 +\frac{R_*+1}{k^2}
 + L (k v_0)^{-19}
 \right)=o(1).
$$

Here $\sqrt{R_*}/k=O(m^{-1/16})$, $\sqrt{L/R_*}/k=\ell^{-1/2+o(1)}$ and $kv_0=\ell^{1/2+o(1)}$. This proves the desired $W_1$ bound by the triangle inequality. The mean bound is what permits the growing cutoff $L$.

### 6.3. Final output

Discard the $q$ smallest entries of the reconstructed residual list. The true residual list has at least $q$ zeros, so this does not increase the total absolute discrepancy on the retained entries. Adjoin the large estimates from Section 4 and sort. Sorting minimizes the matching cost. The total absolute error against the eigenvalues of $d\rho$ is $o(d)$ by Sections 4 and 6. Divide by $d$ and normalize to sum one, using the uniform fallback in case of zero sum. Normalization increases the error by at most the original error. All estimates are uniform, so for sufficiently large $d$ the resulting total variation error is at most $1/20$ with probability at least $0.99$.

**Randomness and budget.** The continuous private randomness is allowed by the measurement model. One can even reduce to finite randomization if desired. For fixed $d$ and copy cap $T$, fixing all private coins gives a finite decision tree with at most $d+1$ outcomes at each node, after padding halted paths by trivial measurements. Round each POVM in the tree to a finite net of valid POVMs so that the sum of operator norm errors is at most $d^{-1}/T$ at each node, and each leaf vector to a finite net of sorted probability vectors of $\ell_1$ mesh $d^{-1}$. Such nets exist by compactness. Coupling outcomes until the first disagreement costs probability at most $d^{-1}$ uniformly over inputs. There are finitely many rounded trees, so their mixing law can also be approximated to total variation $d^{-1}$ by dyadic weights. These changes preserve the two vanishing errors. The continuous formulation above suffices directly.

The worst-case cost is $(m+2)\lceil 6B\rceil=O(d^3/(\ell^4\sqrt m))$. As $m\to\infty$ this is a vanishing fraction of the proposed lower bound. The proof makes no claim of an efficient classical inverse search, a practical crossover dimension, or a matching lower bound. $\square$
