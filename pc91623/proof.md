# Ball mutual information from the vacuum stress subnet in five dimensions

## 1. Result for PC-91623

Use the problem's vacuum representation, spatial complements taken with interiors, and translation Ward normalization. The theories under comparison in the application are unitary local bosonic CFTs in $4+1$ dimensions, with unique vacuum and the stated completeness for *every* smooth region. For clarity, set $J_{ab}(x)=\delta_{ab}-2x_a x_b/|x|^2$. The two normalizations throughout are

$$
\begin{aligned}
\langle T_{ab}(x)T_{cd}(0)\rangle
 &=\frac{C_T}{|x|^{10}}\left(\frac{J_{ac}J_{bd}+J_{ad}J_{bc}}{2}
 -\frac{\delta_{ab}\delta_{cd}}5\right)\quad(x\ne0),\\
\frac12 I(B_{R-\epsilon/2},B_{R+\epsilon/2}^c)
 &=a_3(R/\epsilon)^3+a_1 R/\epsilon+F_0+o(1),\qquad F_0>0.
\end{aligned}
$$

All algebras are von Neumann algebras. A spatial ball denotes its time-zero algebra, equivalently the algebra of its causal diamond in the usual net realization. Write

$$
L=B_a,\quad D_r=B_r,\quad E_r=D_r^c,\quad
C_r=\{a<|\mathbf x|<r\},\quad U_r=L\cup E_r,\qquad r>a>0.
$$

Use Araki mutual information on the join of the two component algebras, relative to the normal product of the vacuum marginals. We use normality at positive separation, as in the split formulation. The comparison itself only needs normal products in one of the two parents to start. For fixed $a$ it suffices to have a normal product at arbitrarily small positive gaps, since restriction gives the larger gaps. No split across a touching boundary is used.

**Theorem 1 (comparison).** Suppose two such theories have unitarily equivalent vacuum subnets on balls, with the modular and local commutant conditions below. Their ball/exterior mutual informations agree at *every* positive gap. In particular their three coefficients $a_3,a_1,F_0$ agree. For subnets identifying the normalized stresses, the ratios agree as well. The local commutant condition follows for a subnet containing the stress tensor under the local Ward hypotheses in Section 4.

**Theorem 2 (stress correlation criterion).** In the local Wightman setting of Sections 4–5, suppose the full ordered vacuum stress distributions of a PC-91623 theory agree with those of a second complete theory in the same setting whose real smeared stresses are essentially self-adjoint on the indicated stress polynomial domains. Then Theorem 1 applies. In particular, if for a positive real $m$ all truncated (connected) Wightman distributions satisfy

$$
W_{n,T}^{\rm conn}=m W_{n,T_s}^{\rm conn}\qquad(n\ge 1),
$$

where $T_s$ is the improved real scalar stress, then $m$ must be an integer and

$$
I_T(L,E_r)=m I_s(L,E_r).
$$

Equivalently the scalar hypothesis at nonzero $C_T$ is equality of the connected stress distributions divided by their respective $C_T$ values, since the two-point function fixes $m=C_T/C_{T,s}$. It concerns the full distributions, including their ordering. Here $I_T$ means the mutual information of the **full theory** with stress $T$. No factorization of that theory, free fields in its observable list, classification of extensions or identification of its gauge group is assumed. Section 6 proves the domain assertion for the free reference. Section 7 proves the integrality assertion, and Section 8 gives the resulting equality in PC-91623 with the scalar benchmark quoted in the problem. There is also a transfer statement for sums of different stress laws.

Theorems 1 and 2 give a partial result. One application is the scalar branch of a higher-spin analysis whenever it gives the full stress distributions as in [11]. We make no inference from bosonic locality alone to that branch or to the existence of a higher-spin current. The two-point function alone does not meet the correlation criterion. No assertion about the existence of distinct complete realizations of a given stress law is needed.

## 2. A lift through a connected shell

Here are the precise hypotheses for the operator-algebra argument. In each parent net $A$ on $H$, let $B(D)\subset A(D)$ be isotonic subalgebras for balls $D$, all leaving a common closed subspace $K\ni\Omega$ reducing. Write $P$ for the orthogonal projection onto $K$, and $B_0(D)=B(D)|_K$. Require

1. $\Omega$ is cyclic and separating for $A(D)$, and $\overline{B(D)\Omega}=K$ for every ball.
2. The modular group of $(A(D),\Omega)$ preserves $B(D)$ globally. For conformally covariant subnets this is the geometric ball flow [3]. This input concerns single balls. The disconnected duality used below is a separate hypothesis of PC-91623.
3. For every ball $D$ the only elements of $A(D)$ commuting with **all** $B(V)$, $V$ any bounded ball, are scalars. We need no irreducibility assumption for $B(D)\subset A(D)$ at one fixed radius.

Identify the two copies of $(K,\Omega,B_0)$ by a single vacuum-preserving unitary intertwining all the ball algebras. The ambient Hilbert spaces can differ. Denote the second parent by $\widetilde A$.

By the modular restriction theorem [4, Thm. 6.6 and its proof], the modular conjugation $J_D$ of $A(D)$ preserves $K$ and restricts to the conjugation of $B_0(D)$. Consequently

$$
N_D=J_D B(D) J_D\subset A(D)',\qquad
N_D|_K=B_0(D)' .
$$

The prime on the right is on $K$. Restriction is a faithful normal isomorphism onto this algebra, since $\Omega$ separates $A(D)'$. Its inverse is normal. Also $N_D\Omega$ is dense in $K$. The same statements hold for the second parent. These properties, or just the indicated mirror algebras with these restriction properties, suffice below.

Define

$$
M_r=A(L)\vee A(E_r)=A(C_r)',\qquad
Q_r=\left(\bigvee_{V\subset C_r} B_0(V)\right)' \quad\text{on } K .
$$

In the join, $V$ runs over balls in the open shell. The equality with the shell commutant uses exactly the problem's completeness for the disconnected region. The map $p_r(X)=P X|_K$ is normal unital completely positive from $M_r$ into $Q_r$, by locality and reduction. In general it need not be multiplicative.

**Lift lemma.** There is a normal unital injective homomorphism $j_r:Q_r\to M_r$ preserving adjoints, whose image reduces $K$ and whose restriction to $K$ is the given operator. The lifts are consistent as $r$ increases.

For $q\in Q_r$ lift it first by the inverse restriction into $N_V$ for a ball $V\subset C_r$. Two such lifts for overlapping balls lie in $A(W)'$ for a ball $W$ in the overlap and have identical action on $\Omega$. Cyclicity for $A(W)$ makes them equal. A chain of overlaps connects any two balls in the shell. Thus this one lift commutes with every $A(V)$ there. Additive generation of $A(C_r)$ and completeness put it in $M_r$. The resulting map is normal and multiplicative by using any fixed $V$ for all $q$. This is where connectedness of the open shell matters. If $s>r$, then $Q_s\subset Q_r$ and the same $V$ works for both. This proves consistency. In particular the proof does not replace $Q_r$ by the join of the two additive subnet algebras.

## 3. Recovery of the product state

Consider the channel in the Heisenberg picture

$$
\Phi_r=\widetilde j_r p_r:M_r\longrightarrow\widetilde M_r .
$$

It preserves vacuum expectations and is compatible for all $r>a$. We prove that pulling back the second parent's product state $\widetilde\psi_r$ gives the first parent's product state $\psi_r$. This is essential because equality of vacuum expectations by itself would give no such comparison of mutual informations.

First observe that $p_r(A(E_r))\subset B_0(D_r)'$. Its lift belongs to $\widetilde N_{D_r}\subset\widetilde A(E_r)$ by ball duality. Indeed that lift commutes with the algebra of every ball in the shell and agrees with the shell lift on the vacuum, so the two coincide. Hence

$$
\tau_r=\widetilde\psi_r\circ\Phi_r,\qquad
\tau_r|_{A(E_r)}=\omega|_{A(E_r)} .
$$

Here $\omega$ denotes the first vacuum. On $N_{D_r}$ the channel is just the isomorphism to $\widetilde N_{D_r}$ via restriction to $K$. For $c\in N_{D_r}$, $\Phi_r(Xc)=\Phi_r(X)\widetilde c$ and likewise on the left, directly by reduction and the lift. The states $\tau_r$ are consistent because the channels and the product states are.

Fix $0\le x\le1$ in $A(L)$. The normal functional $y\mapsto\tau_r(xy)$ on $A(E_r)$ lies between zero and the vacuum functional. There is a positive contraction $h_r\in A(E_r)'=A(D_r)$ with

$$
\langle u\Omega,h_r v\Omega\rangle=\tau_r(xu^*v),\qquad u,v\in A(E_r).
$$

Indeed the right hand side defines a bounded positive form dominated by the Hilbert norm squared on the diagonal. Moving an algebra element between the two slots proves commutation. The vacuum is cyclic for the exterior since it contains a ball. For $s>r$ the displayed forms agree on the dense subspace $A(E_s)\Omega$, so $h_r=h_s=h$.

We show $[h,B(D_r)]=0$. Fix $b\in B(D_r)$ and let $\widetilde b$ denote the corresponding element in the second theory. Choose $c_n,d_n\in N_{D_r}$ with

$$
c_n\Omega\longrightarrow b\Omega,\qquad d_n\Omega\longrightarrow b^*\Omega.
$$

The same vector convergences hold in the second theory. No uniform operator norm approximation is required. In the product GNS representation of $\widetilde\psi_r$ the two components act on separate tensor factors with cyclic vector $\xi=\widetilde\Omega\otimes\widetilde\Omega$. This follows by factoring inner products of simple products, using cyclicity for each component. Write $\pi$ for that representation. The operator $1\otimes\widetilde b$ commutes with $\pi(\widetilde M_r)$ by exterior duality and normality of the product representation. For $Z=\Phi_r(xu^*v)$ we obtain, with inner products linear in the second entry,

$$
\begin{aligned}
\langle u\Omega,h b v\Omega\rangle
 &=\lim_n \tau_r(xu^*v c_n)
 =\langle \xi,\pi(Z)(1\otimes\widetilde b)\xi\rangle,\\
\langle u\Omega,b h v\Omega\rangle
 &=\lim_n \tau_r(x d_n^* u^*v)
 =\langle (1\otimes\widetilde b^*)\xi,\pi(Z)\xi\rangle .
\end{aligned}
$$

In the second line $d_n$ commutes with $x$. Both limits only use convergence on a vacuum vector. The two expressions agree. Since $r$ can be arbitrarily large, $h$ commutes with every bounded-ball subnet algebra, while belonging to a fixed bounded ball algebra. Condition 3 gives $h=\lambda 1$.

To identify $\lambda$, compression of $x\in A(L)$ belongs to $B_0(L)$ by [4, Thm. 6.6], or by commutation with $N_L$ after compression. Its ordinary lift in $\widetilde B(L)$ equals the shell lift by separation in a shell ball's commutant. Thus $\tau_r(x)=\omega(x)$ and $\lambda=\omega(x)$. This proves factorization by linearity and normality. In particular a normal product on the second side also supplies one on the first, so the argument can then be reversed.

Applying data processing for Araki relative entropy [5, Cor. 3.15] to the two pulled-back states now gives

$$
I_A(L,E_r)=S_{M_r}(\omega\Vert\psi_r)
\le S_{\widetilde M_r}(\widetilde\omega\Vert\widetilde\psi_r)=I_{\widetilde A}(L,E_r).
$$

Interchange the parents for equality. The map out of $M_r$ used only locality for the compression, whereas the lift into the other parent used disconnected duality. For a projected theory the lift may land outside the additive join, as in Section 8.

Set $a=R-\epsilon/2$, $r=R+\epsilon/2$. The coefficient equality follows by subtracting the two assumed expansions of $I/2$, taking the cubic, linear and constant coefficients in that order. There is no interchange of a gap limit with an index or a number of species.

## 4. Why the full Ward tensor suffices for the local commutant condition

We spell out regularity assumptions to delimit the field-theoretic version. Use a positive-energy local Wightman realization with the usual invariant field domain, vacuum cyclic for the field polynomials, local smeared fields affiliated with their local algebras, and the unique translation-invariant vacuum. For local polynomials we use closed extensions of the field-domain action, affiliated with the local algebras, whose adjoints extend the formal adjoint on that domain. This ensures commutation on their domains with bounded spacelike operators. For the real stress smears use closed symmetric local realizations extending their action on the field domain. Affiliation with the subnet means that the entries of their graph projections are in the subnet. We use the local translation charge identity on field polynomials. For clarity, let

$$
Q_{s,\mu}=\int d^5x\,s^{-1} f(x^0/s)\chi(\mathbf x/s)T_{0\mu}(x),
$$

where the real smooth cutoffs have compact support, $\int f=1$, $\operatorname{supp} f\subset(-1,1)$ and $\chi=1$ on $|\mathbf x|\le2$. Use the sign convention for which

$$
[Q_{s,\mu},Y]\Omega=[P_\mu,Y]\Omega=P_\mu Y\Omega
$$

for a fixed compactly localized field polynomial $Y$ and sufficiently large $s$. This is the integrated translation Ward identity. For $|x^0|<s$ the part of the spatial integral outside the plateau is spacelike to the fixed localization for large $s$. Conservation makes the spatially integrated commutator time independent on this interval, and the normalized time smear gives the Ward charge. We require this identity on the common domain, without assuming convergence of global charges in operator norm.

Let $h$ be bounded in $A(D)$ and commute with all $B(V)$ containing the local stress smears as affiliated operators. For any one $Q=Q_{s,\mu}$ this gives strong commutation with $h$ and $h^*$, since its support fits in some large diamond. By scaling of the dimension-five stress and the vacuum, $\|Q\Omega\|=s^{-1}\|Q_{1,\mu}\Omega\|$. The argument uses the dilation law for the Wightman two-point distribution and scales the time smear as well.

Choose $Y$ in a fixed open diamond spacelike to $D$. By the Ward identity, symmetry of $Q$, and locality for $Y$,

$$
\begin{aligned}
|\langle h\Omega,P_\mu Y\Omega\rangle|
&=|\langle Qh\Omega,Y\Omega\rangle-\langle Y^* h\Omega,Q\Omega\rangle|\\
&\le \|h\|\,\|Q\Omega\|\big(\|Y\Omega\|+\|Y^*\Omega\|\big)\longrightarrow0 .
\end{aligned}
$$

The local polynomial vectors here are a core for each $P_\mu$. Indeed use a slightly smaller diamond, whose polynomial vectors are dense by Reeh–Schlieder [6]. Smearing a vector along small translations in direction $\mu$ with a smooth compactly supported kernel maps the Hilbert norm continuously to the graph norm, by differentiating the kernel. Approximate an arbitrary domain vector first by such approximate identities, then approximate the input vector by the smaller-diamond vectors. For these inputs the integrals are graph limits of sums of translates in the original diamond. This proves the core assertion. Hence $P_\mu h\Omega=0$ for every $\mu$. Vacuum uniqueness and separation give $h\in\mathbb C1$. In particular condition 3 follows from a Ward tensor acting on **all** fields. A tensor generating translations on only one decoupled factor would not justify this argument.

## 5. From vacuum distributions to the common subnet

Assume the hypotheses of Section 4, geometric ball modular covariance [3], and covariant stress transformations on the local polynomial vectors under the ball-preserving conformal flow. These are explicit hypotheses of the correlation version. In the reference theory assume for every diamond $D$ and every real tensor test function $g$ compactly supported there that $T(g)$ on the vectors of stress polynomials localized in $D$ is essentially self-adjoint in the stress cyclic space. Section 6 checks this last input for an arbitrary finite number of free real scalars. No moment-determinacy hypothesis on the candidate's other fields is required.

Equality of ordered distributions gives an isometry of all stress polynomial vectors by equality of their Gram matrices. Complete this space to $K$, identifying the vacua. Reeh–Schlieder applied to the stress field in its own cyclic space gives density already from each diamond. The restricted symmetric operators on these dense local domains have the same self-adjoint closures on $K$ in the two theories. They are restrictions of the closed symmetric full-space realizations. In fact $K$ reduces each realization $S$. If $S_0$ is the self-adjoint restriction just obtained, then for $\eta\in\operatorname{Dom} S$, testing against $\operatorname{Dom} S_0$ gives $P\eta\in\operatorname{Dom} S_0^*$ and $S_0^*P\eta=PS\eta$. Since $S_0=S_0^*$, the graph splits.

Take $B(D)$ generated by the entries of the graph projections of all these real smears in $D$. On $K$ this is exactly the von Neumann algebra of the spectral measures of the common self-adjoint restrictions. For example the graph of a self-adjoint operator $S_0$ gives $(1+S_0^2)^{-1}$ and $S_0(1+S_0^2)^{-1}$, hence its resolvents. The algebras reduce $K$ and have $\overline{B(D)\Omega}=K$, since successive spectral truncations recover local polynomial vectors (at each step apply the truncated outer operator to the already obtained vector and take its strong vector limit). They are isotonic by the use of the same full-space closed smears.

For precision about modular invariance, the ball flow preserves $K$ by covariance and density of the local polynomial vectors. On $K$ it acts on the closed restrictions by covariance on their local cores. Thus it preserves $B_0(D)$. In $A(D)$ each transformed bounded generator reduces $K$ and agrees there with an element of $B(D)$, hence equals that element by separation of $\Omega$. The inverse flow gives equality. This verifies the modular hypothesis without making a separate essential self-adjointness assumption on the full Hilbert space of the candidate. Section 4 supplies condition 3. Theorem 1 applies.

## 6. Checks for the free reference in four spatial dimensions

### Duality

For a real massless scalar, real one-particle Cauchy data have norms from $\dot H^{1/2}(\mathbb R^4)\oplus\dot H^{-1/2}(\mathbb R^4)$ with the canonical symplectic pairing. This follows by writing the positive-frequency data as $(|p|^{1/2}\widehat q+i|p|^{-1/2}\widehat p_{\rm can})/\sqrt2$ in momentum space. The additive subspace of a spatial open set is the closure of test data there by the Cauchy evolution and partition of unity. Symplectic orthogonality to test data in the open complement is precisely distributional support in the closure of the region for a smooth domain.

For both indicated orders, data supported in the closure can be approximated by tests inside. First multiply by smooth expanding cutoffs equal to one near the origin. These are uniformly bounded multipliers by scaling. For a fixed cutoff at order $1/2$, in weighted Fourier variables the kernel is $\widehat\chi(p-q)|p|^{1/2}|q|^{-1/2}$. The part $|q|\le1$ is Hilbert–Schmidt, and for $|q|>1$ use convolution with $(1+|p-q|)^{1/2}|\widehat\chi(p-q)|$. Duality handles order $-1/2$. Convergence follows by density. Localize compactly supported pieces in a finite smooth partition in boundary graph charts and the interior. Translate each boundary piece slightly in the inward graph direction, then mollify inside the region. Translations and mollification converge in the two Fourier norms. This argument works also for the shell and its disconnected complement. Weyl second quantization takes symplectic complements to commutants [7, Prop. 2.1], proving the needed duality. Finite direct sums of the data give tensor products of the algebras with the same property.

### Stress domains

Here are details to avoid assuming that equality of arbitrary unbounded moments determines spectral projections. Work first in the free Fock representation with one-particle energy $h(p)=|p|$, total energy $H=d\Gamma(h)$ and $G=1+H$. We use a finite number of species. The improved tensor is the normal ordered canonical tensor plus the improvement $\frac{3}{16}(\eta_{\mu\nu}\Box-\partial_\mu\partial_\nu):\!\phi^2\!:$ for each scalar. A real compact smooth spacetime smear $S$ is a sum of a number-preserving $d\Gamma(A)$ and mutually adjoint pair terms. Write $u=|p|$, $v=|q|$. Ignoring fixed constants, the mode expansion with a factor $(2u)^{-1/2}$ per field gives, for every $N$,

$$
|A(p,q)|\le C_N\frac{(1+u+v)^2}{\sqrt{uv}}(1+|p-q|)^{-N},\qquad
|k(p,q)|\le C_N\frac{(1+u+v)^2}{\sqrt{uv}}(1+u+v)^{-N}.
$$

The derivatives contribute at most two powers of momentum. In the pair kernel $k$ rapid decay comes from the **sum** of the positive frequencies. The same bounds hold for the time differentiated test function.

Both $Ah^{-1}$ and $h^{-1/2}Ah^{-1/2}$ extend boundedly. In the region $\min(u,v)\ge1$, $\max(u,v)\le2\min(u,v)$ the kernels are bounded by integrable convolution kernels. In the remainder either both momenta are bounded or $|p-q|$ controls their maximum up to a fixed constant. There the weighted kernels are square integrable, since even the worst individual small-momentum power $u^{-3/2}$ is square integrable against $u^3\,du$. Thus $\|A\xi\|\le c\|h\xi\|$ and $-ch\le A\le ch$ as forms. On each finite particle space the diagonal terms in the squared norm of $\sum_i A_i$ are bounded by $c^2\sum_i h_i^2$ in form sense. For $i\ne j$ the bound is $c^2 h_i h_j$ by sandwiching the tensor product of the two bounded form kernels. Therefore $\|d\Gamma(A)\Psi\|\le c\|H\Psi\|$ uniformly in particle number.

For the annihilation term $K_-=\int\overline{k(p,q)}a_p a_q\,dp\,dq$ with symmetric kernel, Cauchy–Schwarz gives

$$
\|K_-\Psi\|^2\le \|k/\sqrt{uv}\|_2^2
 \int uv\,\|a_p a_q\Psi\|^2\,dp\,dq
\le \|k/\sqrt{uv}\|_2^2\|H\Psi\|^2.
$$

For $K_+=K_-^*$, the canonical commutator adds $2\|k\|_2^2\|\Psi\|^2+4\langle\Psi,d\Gamma(kk^*)\Psi\rangle$ to this squared annihilation norm when computing the creation norm (with the integral kernel viewed as a matrix). The last one-body form is bounded by $c h$ because $h^{-1/2}k$ is Hilbert–Schmidt. All weighted pair integrals converge by the displayed bound. These estimates hold first for finite particle smooth wave functions supported away from zero and then on $\operatorname{Dom} H$ by graph continuity.

We have $\|S\Psi\|\le c\|G\Psi\|$. Also the commutator form of $G$ and $S$ is bounded on the diagonal by $c\langle\Psi,G\Psi\rangle$. Indeed it is a smear with time differentiated test function up to a phase. For its pair terms set $b_p=\int\overline{k(p,q)}a_q\,dq$. Then

$$
|\langle\Psi,K_-\Psi\rangle|
\le \left(\int u\|a_p\Psi\|^2 dp\right)^{1/2}
     \left(\int u^{-1}\|b_p^*\Psi\|^2 dp\right)^{1/2},
$$

where, writing $\langle H\rangle_\Psi=\langle\Psi,H\Psi\rangle$, the second integral is bounded by
$\|k/\sqrt{uv}\|_2^2\langle H\rangle_\Psi+\|k/\sqrt u\|_2^2\|\Psi\|^2$
by the canonical commutator. This gives the stated form bound.

### Closing the operators

For completeness, the two bounds imply essential self-adjointness on any core for $G$ on which $S$ acts as above. The symmetric extension to $\operatorname{Dom}G$ lies in the closure from that core. If $S^*\eta=\pm i\eta$ in the adjoint of this restriction, put $w=(1+tG)^{-1}\eta$ for $t>0$. Test against $w$. The imaginary part of $\langle w,Sw\rangle$ vanishes, so

$$
|\langle\eta,w\rangle|=t\,|\operatorname{Im}\langle Gw,Sw\rangle|
\le c t\langle w,Gw\rangle\longrightarrow0 .
$$

The last limit follows by bounded convergence for $t\lambda/(1+t\lambda)^2$. Since $w\to\eta$, both deficiency spaces vanish.

The free local smears are affiliated with the local algebra. One way to see this directly is to test the weak commutator of $S$ with each complementary Weyl unitary on the finite particle core above. Weyl displacement shifts the free field by the classical commutator solution, zero together with its derivatives on the test support by spacelike separation. The normal ordered quadratic polynomial hence has zero weak commutator there. The displacement identity holds in these matrix elements by expanding the two field modes against finite particle vectors, or by differentiating Weyl matrix elements twice and subtracting the vacuum contraction. The differentiated shift is smooth for complementary smooth compact data. By the core property the weak relation implies $W\operatorname{Dom}\overline S\subset\operatorname{Dom}\overline S$ and $\overline S W=W\overline S$ there, and likewise for $W^*$. The duality just proved gives affiliation.

Finally $K$, the closed span of all stress polynomial vectors, reduces the translations. These vectors lie in every power domain of $H$ by smooth translation of the test functions in the Wightman distributions. On these vectors the smeared quadratic acts by the stated mode formula. For example one can start with the vacuum and apply the finite particle formulas successively, using the same time-derivative bounds for all iterated commutators with $H$ to preserve smooth energy vectors. For each diamond its local stress polynomial vectors are a core for $G|_K$ by the smaller-diamond time smearing argument of Section 4 on $K$. The energy and commutator bounds restrict to this core, and the deficiency argument applies in $K$. This proves the required essential self-adjointness there, even though $K$ need not contain a single one-particle scalar state.

## 7. A finite-order obstruction to fractional scalar multiplicity

The integer in Theorem 2 need not be assumed. This step adapts the bilocal determinant and positivity argument of [10, 11]. We give the reduction from **stress distributions** in five dimensions, including an order count. No higher-spin charge or bilocal field in the candidate is assumed.

**Lemma.** Let $\alpha>0$. If the connected scalar proportionality in Theorem 2 holds with coefficient $\alpha$ through order $8k$, then

$$
\prod_{j=0}^{l-1}(\alpha-j)\ge0\qquad(1\le l\le k).
$$

In particular either $\alpha$ is an integer or $\alpha\ge k-1$. If proportionality holds at all orders then $\alpha$ is a positive integer, since otherwise $l=\lfloor\alpha\rfloor+2$ gives a negative norm. The finite-order assertion alone gives no equality of entropies.

**Reduction to Wick squares.** At any fixed order under consideration the prescribed ordinary distributions are polynomials in $\alpha$ by the ordered moment–cumulant formula. At every positive integer $m$ these polynomials give the stress distributions of $m$ free scalars, with no assumptions on the existence of a theory at other parameters. We will test positivity only for the specified candidate. Polynomial identities and limits of bounded degree can be verified at positive integers, by interpolation.

In the scalar calculation let $W(z)$ be the one-field Wightman two-point function, equal at spacelike separation to $c(\mathbf z^2-(z^0)^2)^{-3/2}$ with $c>0$. Put $\xi=3/16$. The spatial off-diagonal stress per species is

$$
T_{12}=(1-2\xi):\partial_1\phi\,\partial_2\phi:
       -2\xi: \phi\,\partial_1\partial_2\phi: .
$$

Use the centered product of two such **total** stresses at $x+\delta z$ and $x$, subtracting its vacuum expectation times the identity. Average with a real nonnegative smooth compact test $\rho(z)$ supported in a small spacelike neighborhood of the unit vector in direction 3, with integral one. Multiply by $\delta^7/d$, where

$$
d=4\xi^2\int \rho(z)\,\partial_1^2\partial_2^2 W(z)\,d^5z>0 .
$$

Indeed the derivative at that unit vector is $15c$. At each positive integer $m$ these smeared blocks converge in ordered vacuum moments to $Q(x)=\sum_{i=1}^m: \phi_i(x)^2:$. The centering removes the double contraction. Only contracting the two twice differentiated fields produces the homogeneity $-7$. This leaves the two undifferentiated fields, with exactly the coefficient displayed. Other single contractions involve at most three derivatives, and the fully normal ordered term has no internal singular coefficient.

Here convergence includes products with adjoints, with smooth compact joint tests on the block centers. To check it, Wick expand each block internally first. In a vacuum contraction of the remaining normal products, each line goes from an earlier block to a later one in the written order and carries positive energy. If $e_i$ is outgoing minus incoming energy at block $i$, the sum of energies crossing each cut after block $j$ is $\sum_{i\le j}e_i$. Hence every line energy is bounded by $\sum_i |e_i|$. Fourier transformation of the center test gives rapid decrease in the list of net momenta, dominating every fixed polynomial from derivatives and the polynomial volume growth of the massless measures $d^4p/(2|p|)$. These measures are locally integrable at zero. The $\delta z$ shifts give phases of modulus one and the scaled internal coefficients are bounded on the chosen support. Dominated convergence gives the stated limit. Adjoint blocks reverse the internal order at spacelike separation, leaving the same leading term. For fixed $\delta>0$ the change of variables to the two actual stress arguments gives ordinary smooth test functions. Thus joint-test positivity follows by test-function approximation by finite sums of tensor products.

**Obtaining bilocals.** For $2l$ labels choose real smooth tests $f_i$ in small neighborhoods of distinct times at the same spatial point, so different supports are pairwise strictly timelike separated. Their one-particle creation wave functions can be taken linearly independent. Translate one bump in time, nonzero on an open patch of the future mass shell in Fourier space. A linear relation would make a finite sum of distinct exponentials vanish on an interval of energies.

On each cross patch $W(x-y)-W(y-x)$ is smooth and nonzero. The positive-frequency boundary value $c(\mathbf z^2-(z^0-i0)^2)^{-3/2}$ is purely imaginary there. Wick expansion therefore gives

$$
[Q(x),Q(y)]=4\big(W(x-y)-W(y-x)\big)
\sum_{a=1}^m: \phi_a(x)\phi_a(y): .
$$

Here the commutator is taken in the free comparison calculation only. The potential identity term vanishes because the squares of the two boundary values agree. Dividing the joint test $f_i(x)f_j(y)$ by the smooth coefficient expresses each distinct-label bilocal $V_{ij}=\sum_a: \phi_a(f_i)\phi_a(f_j):$ in moments using two square blocks, hence four stresses.

**Positivity test.** Form the determinant of the $l$ by $l$ matrix $V_{i,l+j}$, with each determinant monomial **fully Wick ordered across all its legs**. This is a polynomial of degree at most $l$ in distinct-label bilocals with coefficients polynomial in $m$. To implement full ordering, start with the product of the bilocals in row order and subtract every nonempty pattern of cross contractions by Wick's rule, recursively using fully ordered products on the remaining legs. In the graph with one vertex per original bilocal, every vertex has degree at most two. A closed cycle sums to a factor $m$, and each open path, including an isolated vertex, leaves a bilocal with two distinct unused labels. All edge coefficients are ordinary one-field contractions in the chosen order. This recursion therefore uses only the available bilocals, scalar coefficients and the identity. In the candidate test use the same polynomial with $m$ replaced by $\alpha$.

All scalar contractions are the same for each species, so this is a universal test prescription. For integer $m$ the resulting vacuum vector is the determinant with the fields replaced by commuting creation operators. It vanishes for $m<l$ by the rank bound and is nonzero for $m=l$, since the two square matrices of creation variables then have nonzero determinants by the linear independence above. Its squared norm is polynomial of degree at most $l$ in $m$. Cross contractions between the two fully ordered sides give disjoint species cycles containing at least one bilocal from each side, hence at most $l$ cycles. The polynomial also vanishes at zero. It is therefore a strictly positive constant times $m(m-1)\cdots(m-l+1)$.

The approximating squared norm uses at most $8l$ stresses. Its coefficients, including the centering subtractions, have polynomial dependence of bounded degree on the multiplicity. Interpolation of the limits at positive integers gives the same falling-factorial formula at $\alpha$. Each approximating squared norm is nonnegative by Wightman positivity in the candidate. This proves the lemma.

## 8. Consequences for the proposed bound

The stress of a decoupled product is the sum with coefficient one on each factor, by the translation Ward identity. Truncated ordered distributions add because mixed connected functions vanish. Conversely, equality of all truncated distributions implies equality of the ordinary distributions by the moment–cumulant relations with the original order retained inside each block. Thus a sum of stress laws gives the comparison with the product whenever the product reference satisfies Section 5. The product of finitely many complete theories is complete by the tensor-product commutant formula and additive generation. Mutual information of the product adds by tensor additivity of relative entropy (equivalently, the relative modular operators tensor and their logarithms add).

For finite products of PC theories to which the criterion applies, it follows that

$$
C_T=\sum_i C_{T,i},\qquad F_0=\sum_i F_{0,i},\qquad
\frac{C_T}{F_0}=\sum_i\frac{F_{0,i}}{\sum_j F_{0,j}}\frac{C_{T,i}}{F_{0,i}} .
$$

The extra step beyond product additivity is the implication from a property of the **stress distributions alone** in the stated setting to equality of full mutual information, even for a candidate with unspecified other operator content. A violation with such a law would require a violating summand.

For the pure scalar law Section 6 supplies the reference-domain input. The free vacuum is the usual positive-energy Fock vacuum. The free conformal transformation law and translation generator follow from the massless scalar of dimension $3/2$ with the improvement above. In particular the spatial integral of the improvement in the translation charge is a spatial divergence. The same conformal covariance can be seen from the free two-point function proportional to $|x|^{-3}$ and Wick contraction. Using the **scalar calibration supplied in the problem and [2]**, the resulting values are

$$
C_T=m\frac{45}{256\pi^4},\qquad
F_0=\frac{m}{256}\left(\log4+\frac{2\zeta(3)}{\pi^2}-\frac{15\zeta(5)}{\pi^4}\right),
\qquad
\frac{C_T}{F_0}=\frac{45}{\pi^4\log4+2\pi^2\zeta(3)-15\zeta(5)} .
$$

The sign is the positive constant in $I/2$ in five spacetime dimensions. The absolute identification of the reference scalar MI constant with the quoted sphere value is an input from the problem and its source. Independently of that calibration the comparison proves exact equality to $m$ times the reference MI at every gap. In particular if only the candidate expansion is assumed, the free MI inherits the expansion by division by $m$.

### Why a finite projection can evade the argument only outside its hypotheses

For example, take the global sign fixed point of the scalar on its invariant vacuum space. In two separated balls choose nonzero bounded odd operators $X,Y$ (odd parts of Weyl unitaries suffice). Their product is globally even and commutes with the invariant complement algebra. It is absent from the additive invariant join. Indeed the split tensor product for the separated balls admits the sign action on the first factor only, which fixes the additive invariant join and negates $XY\ne0$. The test can be made in the parent before restricting to invariant vectors. Restriction of the globally even two-ball algebra is faithful, since the vacuum separates the parent two-ball algebra by a third disjoint ball. Thus the projected net fails exactly the disconnected condition of the question. In this example a split realization can equivalently be obtained from a faithful normal product on the separated pair by its product GNS representation. This illustration uses the split property. The comparison proof makes no assumption about a finite group or an expansion in charged intertwiners.

## 9. Scope and sources

[8, eqs. (3.15)–(3.17)] already relates the full mutual information of a field algebra to relative entropy on a dual invariant algebra for a symmetry fixed point. [9] studies classification of subsystems under superselection hypotheses. The comparison above works directly between two complete realizations via shell lifts and compatible exterior marginals. Neither a fixed-point description nor triviality of all abstract superselection representations is used as an input. The theorem does not show that the parents are isomorphic. It excludes a change of the ball constant within the indicated common stress data. It leaves the sharp inequality for general interacting stress data open. PC-91614 asks a different, three-dimensional finite-shape question.

1. [Physics Commons PC-91623](https://openrsi.foundation/openrsi-physics/commons/p/PC-091623/) and [proposal #15882](https://github.com/OpenRSI-Foundation/physics-commons/issues/15882).
2. P. Bueno et al., [Entanglement entropy and conformal bounds for d = 5 CFTs](https://arxiv.org/html/2604.01436v1), sections 2, 3.3.2 and B.1, [journal record](https://link.springer.com/article/10.1007/JHEP08%282026%29133).
3. R. Brunetti, D. Guido and R. Longo, [Modular Structure and Duality in Conformal Quantum Field Theory](https://arxiv.org/pdf/funct-an/9302008), Theorem 2.3(ii).
4. F. Hiai, [Concise lectures on selected topics of von Neumann algebras](https://arxiv.org/pdf/2004.02383), Theorem 6.6 and proof.
5. A. Jenčová, [Rényi relative entropies and noncommutative Lp-spaces](https://arxiv.org/pdf/1609.08462), Corollary 3.15.
6. E. Witten, [Notes on Some Entanglement Properties of Quantum Field Theory](https://arxiv.org/pdf/1803.04993), section 2.
7. F. Figliolini and D. Guido, [Inclusions of second quantization algebras](https://arxiv.org/pdf/math/9911186), Proposition 2.1.
8. H. Casini, M. Huerta, J. M. Magán and D. Pontello, [Entanglement entropy and superselection sectors I. Global symmetries](https://arxiv.org/pdf/1905.10487), section 3.
9. S. Carpi and R. Conti, [Classification of Subsystems for Local Nets with Trivial Superselection Structure](https://arxiv.org/pdf/math/0002204).
10. B. Bakalov, N. Nikolov, K.-H. Rehren and I. Todorov, [Unitary Positive-Energy Representations of Scalar Bilocal Quantum Fields](https://arxiv.org/pdf/math-ph/0604069), determinant relations.
11. V. Alba and K. Diab, [Constraining conformal field theories with a higher spin symmetry in d > 3 dimensions](https://arxiv.org/pdf/1510.02535), section 5, especially the norm argument following (5.11).
