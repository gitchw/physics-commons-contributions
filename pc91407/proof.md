# A sharp quadratic growth constant for planar Stokes-wave perturbations

## 1. Result and scope

Consider [Physics Commons PC-91407](https://openrsi.foundation/openrsi-physics/commons/p/PC-091407/) with unit undisturbed depth and gravity, no surface tension, and the primary irrotational branch. Take the first harmonic to be $a\cos(\kappa x)$ after a translation, with $a>0$. Write $s_\kappa(a)$ for the supremum of the real parts of the temporal eigenvalues of the planar Bloch problems, over $0<|\xi|\le\kappa/2$. A mode always has a nonzero periodic profile.

**Theorem.** For every fixed $\kappa>0$,

$$
\lim_{a\downarrow0}\frac{s_\kappa(a)}{\kappa^2 a^2}
=M(\kappa),\qquad
M(h)=\max\{|B(h)|,W(h)\}.
\tag{1}
$$

The two signed coefficients $B=-\sqrt h\,\beta$ and $W=\sqrt h\,e_{\rm WB}/2$ are given in (8) and (4). Here $h$ denotes the nondimensional depth after rescaling the wavenumber to one. The limit is unchanged if the co-periodic fiber is included. The function $M$ has a unique global minimizer $h_0$. In exact decimal bounds,

$$
1.43080616746633<h_0<1.43080616746634,
\qquad
0.04849597716042<C_*:=M(h_0)<0.04849597716045.
\tag{2}
$$

Consequently one may take $c_\kappa=0.04849\,\kappa^2$ in the question. More generally **every** positive $C<C_*$ works in $c_\kappa=C\kappa^2$ and **no** $C>C_*$ works for all $\kappa$. The leading asymptotic alone leaves equality undecided. The small-amplitude cutoff may depend on $\kappa$ and $C$. This is an infimum of pointwise limits. The result gives neither an amplitude cutoff uniform over all wavelengths nor an exchange of the infimum and the limit. If the amplitude variable is instead the modulus of the complex coefficient of the positive frequency, replace $a$ by twice that modulus throughout.

Sections 2–5 prove the lower bound and determine the minimum of the two-mechanism envelope. Section 6 proves the matching upper bound, including perturbations whose frequencies diverge as the amplitude tends to zero. That section is only needed for sharpness. The scalar certificate uses exact integer arithmetic and rational bounds. The spectral arguments use cited theorems and ordinary analysis.

### Relation to prior work

* [Deconinck and Oliveras, 2011, Fig. 11 and p. 161](https://depts.washington.edu/bdecon/papers/pdfs/gravity_wave_instability.pdf) observed a change of dominance near 1.4306 at amplitude 0.01 in period $2\pi$. See also [Creedon, Deconinck and Trichtchenko, p. 2](https://arxiv.org/abs/2107.11489v1) for the comparison and their perturbative work on the isolas. We distinguish their numerical comparison from a certified minimum of a small-amplitude limit.
* [Hur and Yang, Corollary 5.4 and §6](https://arxiv.org/abs/2010.10766v4) studied both mechanisms and the exceptional depth. [Rodrigues, Sun and Yang (RSY), §§1.4–1.5](https://arxiv.org/abs/2612.24996v1) discuss the remaining maximal-growth question. We use the high-frequency estimates of RSY, Theorem 1.4, in §6.
* Our spectral inputs for small amplitudes are [Berti, Maspero and Ventura (BMV)](https://arxiv.org/abs/2204.00809v2) and [Berti, Corsi, Maspero and Ventura (BCMV)](https://arxiv.org/abs/2405.05854v3). The two local coefficients and their local growth interpretations are theirs. We give a direct elimination for the second-order coefficient to track both signs and normalization. Its expression before simplification also appears as (S1) in [Anonymous, v0.1.0-candidate](https://zenodo.org/records/25593144).
* The latter unrefereed manuscript states negativity of $\beta$ through $9/5$, uniqueness of its positive zero and the Whitham–Benjamin signs. [Yang's archived draft](https://zenodo.org/records/25716913) and [revised companion material](https://zenodo.org/records/25718250) report nonvanishing through $3/2$. Taken with BCMV Theorem 1.2 and BMV Theorem 1.1, these results already imply the pointwise existence asked for. We claim no priority for qualitative coverage. We do not rely on their computer-assisted inequalities, rerun their software, or identify their indices by an unproved numerical match.
* The additional claims here are the explicit bound in physical units, the exact leading **supremum over all fibers and bands**, and its sharp normalized lower constant with a unique minimizing wavenumber. The proof uses a rational reduction on the resonance, a shallow-water polynomial bound and a uniform estimate between fixed collisions and the far tail. It requires no classification of all zeros of either index.

## 2. Units, operator and the long-wave pair

Set $X=\kappa x$, $Z=\kappa z$, $\tau=\sqrt\kappa\,t$, scale the elevation by $\kappa$ and the potential by $\kappa^{3/2}$. These scalings preserve the gravity-one surface equations and the impermeable flat bed. The period becomes $2\pi$ and the rest depth is $h=\kappa$. For normalized exponent $\mu$ and eigenvalue $\Lambda$,

$$
\xi=\kappa\mu\pmod\kappa,\qquad \lambda=\sqrt\kappa\,\Lambda .
$$

An integer change in $\mu$ is absorbed into the periodic profile. In particular, on writing $k=\xi+j\kappa$ the flat dispersion in physical variables is $(\lambda-i\sqrt{\tanh\kappa/\kappa}\,k)^2=-k\tanh k$.

Use the Bernoulli-zero branch at depth $H$ of BCMV Theorem 2.3. Write $\epsilon$ for its parameter and $c_\epsilon$ for its speed. The leading elevation is $\epsilon\cos X$, and the order-two correction has no first harmonic. Thus $\kappa a=\epsilon+O(\epsilon^3)$, a locally invertible analytic parametrization. One can take $H=h$ for the rest-depth convention. For a branch with the spatial mean of the elevation constrained to zero, write $\bar\eta(H,\epsilon)$ for the mean in the cited convention. Solve $H+\bar\eta(H,\epsilon)=h$ and translate the vertical origin by $\bar\eta$. This fixes the mean, shifts the Bernoulli constant and preserves the linearization because a constant vertical shift only changes the additive gravity constant when the bed moves with the shift. BCMV Theorem 2.3 and BMV (2.7) give $H=h+O(\epsilon^2)$ analytically by the implicit function theorem. The same reasoning applies to fixed conformal depth using BMV (2.14)–(2.15). We allow these $H$ throughout. A constant horizontal current can be removed by a Galilean translation of both flow and frame.

By BMV (2.10)–(2.18) and BCMV (2.10)–(2.12), the good unknown and a periodic change of coordinates give the following matrix on Fourier coefficients after dividing the generator by $i$ and conjugating by $\operatorname{diag}(1,i)$ (inverse on the left). Put $D_\mu=-i\partial_X+\mu$ and $c=\sqrt{\tanh H}$. The spectral variable is $z=-i\Lambda$ and

$$
A=\begin{pmatrix}
D_\mu\circ(c+p_\epsilon)&D_\mu\tanh((H+f_\epsilon)D_\mu)\\
1+a_\epsilon&(c+p_\epsilon)D_\mu
\end{pmatrix}.
\tag{3}
$$

Here $a_\epsilon$ denotes an operator coefficient. These transformations are invertible and preserve the Bloch multiplier since the coordinate map commutes with translation through a period. The new matrix is real **in Fourier coordinates** by evenness and reality of the coefficients. The eigenvalue problem can be taken on $H^1(\mathbb T)^2$ into $L^2(\mathbb T)^2$. Indeed the second row first recovers one derivative of component two from two $L^2$ components, and the first row then recovers one derivative of component one, since $c+p_\epsilon$ stays positive. Iteration gives smoothness, also for the maximal-domain eigenvectors used by RSY. In particular the transformations recover modes of the elevation and surface potential.

At $\epsilon=0$ let $\Omega(k)=\sqrt{k\tanh(Hk)}$. The flat frequencies in (3) are $ck\pm\Omega(k)$ with $k=j+\mu$. Hold $H$ at its actual value when forming this flat operator $A_0$. The perturbation $V=A-A_0$ has norm $O(\epsilon)$ from $H^1$ to $L^2$, locally uniformly in $H$ and in a bounded interval of $\mu$. By BCMV Lemma 2.5 and Remark 2.6, its Taylor coefficient of order $n$ in $\epsilon$ at fixed $H$ changes Fourier index by at most $n$. The depth correction $f_\epsilon=O(\epsilon^2)$ acts diagonally in Fourier index. These expansions and fixed-order remainder estimates are locally uniform by analyticity.

For the long-wave pair set $t=\tanh h$, $v=1-t^2$ and define

$$
g=\frac{9t-10/t+9/t^3}{8},\quad n=1+\frac v2+\frac{3v^2h}{4t},
\quad d=h-\frac{(t+hv)^2}{4t},\qquad
W(h)=\frac12\sqrt{\frac ht}\left(g-\frac nd\right).
\tag{4}
$$

This is $\sqrt h\,e_{\rm WB}(h)/2$ from BMV (1.1)–(1.2), with $d>0$ by their Lemma 5.7. BMV Theorem 2.5 gives the whole zero cluster. Two eigenvalues are purely imaginary in temporal coordinates. For the other pair, (1.6) and (2.41) imply that instability requires $|\mu|=O(\epsilon)$, since $e_{22}(h)>0$ and the discriminant has a negative quadratic term in $\mu$. For $\mu=m\epsilon$ with bounded $m\ge0$, the nonnegative real growth divided by $\epsilon^2$ is

$$
\frac{m}{8}\sqrt{e_{22}(h)}
  \sqrt{[8e_{\rm WB}(h)-e_{22}(h)m^2]_+}+o(1)
$$

uniformly, by continuity of the positive-part square root. The opposite sign of $\mu$ follows by conjugation of physical modes. At $\mu=0$ all four eigenvalues are zero. The maximum limit is $[e_{\rm WB}(h)]_+/2$, attained to leading order for $m=2\sqrt{e_{\rm WB}/e_{22}}>0$ when $e_{\rm WB}>0$. At a zero of $e_{\rm WB}$ this calculation gives $o(\epsilon^2)$ growth in this cluster, consistent with the higher-order instability in [BMV's critical-depth analysis](https://arxiv.org/abs/2306.13513v1). We will use the other mechanism there.

## 3. The second-order collision

For $H=h$ temporarily, let $f$ denote the unique positive root

$$
G(h,f)=\Omega(f)+\Omega(f+2)-2c=0.
\tag{5}
$$

Here $f$ is a frequency, distinct from the conformal depth correction $f_\epsilon$. Strict increase of $\Omega$ on the positive axis and strict decrease of $\Omega(k)/k$ give $G(h,0)<0<G(h,1)$. Thus $0<f<1$ and $G_f>0$. The collision at $z_* = cf+\Omega(f)$ occurs at $\mu=f$ with indices 0 and 2. BCMV Lemmas 2.7 and 2.9 and Remark 2.8 classify the multiple eigenvalues. Apart from the zero cluster they are isolated double crossings of the two signs with positive base frequency, gap $p\ge2$, and their reflections. This can also be seen using strict concavity of $\Omega$ on the positive axis. Differences over a gap $p\ge1$ have magnitude at most $\Omega(p)\le pc$, with equality only at an endpoint for $p=1$. For a sum over two frequencies straddling zero the maximum is $2\Omega(p/2)$, below $pc$ for $p>2$, with equality at the midpoint for $p=2$. For $p=1$ the minimum of that sum is $c$, at the endpoints. All equality cases here give zero frequency. For two positive arguments the sum increases strictly and yields one crossing per $p\ge2$. The lower base frequency, and thus the crossing frequency, increase strictly with $p$ because $\Omega(k+1)-\Omega(k)<c$ for $k>0$.

### Local elimination

Choose a neighborhood of a nonzero double crossing. For $k=j+\mu$ and sign $\alpha=\pm1$ the flat right vector and dual row in its Fourier block are

$$
u_{j,\alpha}=(\alpha\Omega(k),1)^T,\qquad
l_{j,\alpha}=(\alpha/\Omega(k),1)/2 .
$$

Use the two crossing columns $U$ and rows $L$ at the actual $H,\mu$, with Fourier inclusions understood. Write $Q=1-UL$ and $R(z)=(z-A_0)^{-1}Q$, the inverse on the complementary modes extended by zero on the two selected modes. It is bounded $L^2\to H^1$ in the neighborhood. Indeed the large Fourier blocks of the inverse are $O(1/|j|)$ by direct inversion and finitely many remaining complementary eigenvalues are separated. Even if a complementary block is a Jordan block at zero its resolvent is regular here.

Solving the complementary equation by a Neumann series gives the exact two-dimensional equation $z b=E(z)b$,

$$
E(z)=L A_0 U+L V\,(1-R(z)V)^{-1}U .
\tag{6}
$$

It is real for real $z$, analytic locally and its diagonal correction has $z$ derivative $O(\epsilon^2)$. Each $R$ preserves Fourier index. Hence off-diagonal entries are $O(\epsilon^p)$, since traversing gap $p$ costs at least $p$ powers by (3). For a nonreal root, both components of $b$ are nonzero, since
$|\operatorname{Im}(z-E_{ii}(z))|\ge(1-O(\epsilon^2))|\operatorname{Im}z|$
by comparison with $E_{ii}(\operatorname{Re}z)$. Multiplying the two row bounds yields

$$
(1-O(\epsilon^2))|\operatorname{Im}z|\le\sqrt{|E_{12}(z)E_{21}(z)|}.
\tag{7}
$$

### Computing the coupling

In the following coefficient formulas take $H=h,\mu=f,z=z_*$ at amplitude zero. Write $\Omega_j=\Omega(f+j)$, $t_j=(f+j)/\Omega_j$. The top cosine coefficients of $p_\epsilon,a_\epsilon$ at orders 1 and 2 from BMV Lemma 2.2 are

$$
p_1=-2/c,\quad a_1=-(c^2+c^{-2}),\qquad
p_2=-(3+c^4)/(2c^7),\quad a_2=(9c^8-14c^4-3)/(4c^8).
$$

From (3), the order-$n$ matrix element between two such frequencies with $|i-j|=n>0$ is

$$
l_{i,\alpha} V_n u_{j,\delta}
=\frac{\delta\Omega_j}{4}\,[a_n+p_n(\alpha t_i+\delta t_j)] .
$$

Indeed the unprojected block has first row $((f+i)p_n,0)/2$ and second row $(a_n,(f+j)p_n)/2$. For $p=2$ the only indirect path at degree two goes through index 1. Adding both signs there to the direct term gives

$$
\begin{aligned}
J={}&\frac{a_2-p_2(t_2-t_0)}4\\
&+\frac{\Omega_1}{16}\sum_{\sigma=\pm1}
\frac{\sigma\,[a_1-p_1(\sigma t_1-t_0)]\,[a_1-p_1(\sigma t_1+t_2)]}
     {c-\sigma\Omega_1-\Omega_0},\\
\beta={}&\sqrt{\Omega_0\Omega_2}\,J,\qquad B(h)=-\sqrt h\,\beta .
\end{aligned}
\tag{8}
$$

In fact the intermediate sign is $-\sigma$ and its resolvent denominator is $-(c-\sigma\Omega_1-\Omega_0)$. With the lower Fourier index listed first, $E_{21}/\epsilon^2\to\Omega_0 J$ and $E_{12}/\epsilon^2\to-\Omega_2 J$ as the parameters tend to the crossing. Their product has **negative** leading coefficient when $J\ne0$. This reproduces BCMV (5.11)–(5.12) at $p=2$ and the formula (S1) cited in §1.

For the upper estimate at this crossing, (7) now gives $|\operatorname{Im}z|/\epsilon^2\le|\beta|+o(1)$ along any sequence approaching it, even when $\beta=0$. For the lower estimate when $\beta\ne0$, solve the two real equations $z_c=E_{11}(z_c)=E_{22}(z_c)$ for $z_c,\mu_c$ at small $\epsilon$. The implicit function theorem applies because the difference of the flat slopes is $\Omega'(f)+\Omega'(f+2)>0$. This uses the real diagonal entries only. At that same $\mu_c$, put $z=z_c+\epsilon^2 w$ in the full determinant. Dividing by $\epsilon^4$ gives $w^2+\beta^2+o(1)$ locally uniformly in complex $w$, by the diagonal derivative estimate and (8). The two simple roots persist by Rouché's theorem. The negative imaginary root gives $\operatorname{Re}\Lambda=(|\beta|+o(1))\epsilon^2$. Since $\mu_c\to f\in(0,1)$, reduction modulo one leaves a nonzero exponent for every sufficiently small amplitude.

This proves the lower half of (1) wherever $M>0$. Indeed the conversion factor from growth in units of $\epsilon^2$ to growth in units of $\kappa^2a^2$ tends to $\sqrt\kappa$. The arguments for the two pairs allow $H=h+O(\epsilon^2)$ by the analytic dependence in §2.

## 4. Eliminating the resonance denominators

Work at $H=h$ and put

$$
x=\Omega_0/c,\quad b=2-x=\Omega_2/c,\quad r=f/x,\quad z_0=\tanh^2h,
\quad m=1+xr,\quad u=(2+xr)/b .
$$

Here $0<x<1$, $0<r<1$ by (5) and $\tanh(hf)>f\tanh h$. Also $\tanh(hf)=\tanh(h)x/r$. Substituting this into $\tanh(hf+2h)$ and using the expression for $\Omega_2$ yields

$$
z_0=\frac NK,\qquad N=x(1+r)^2,\quad K=(1-x)(2r+x(3-x)).
\tag{9}
$$

For example before dividing, the identity is $(f+x)^2=z_0(1-x)(2f+x^2(3-x))$. Adding just $h$ gives, with $q=r(x^2-2x+2)+x$,

$$
y=\Omega_1^2/c^2=m\,\frac{x+r}{r+z_0 x}=\frac{mK}{q},\qquad
(1-x)^2-y=-\frac{2N(1-x)}q .
$$

These are identities at the positive root of (5). We never infer resonance from a squared equation. Use $ct_0=r$, $ct_2=u$, $ct_1=m/\sqrt y$. Summing the two terms of (8) over their common denominator gives, for $A=-1-z_0-2r$, $D=-1-z_0+2u$,

$$
16z_0^2 J=9z_0^2-14z_0-3+2(3+z_0)(u-r)
 +2z_0\frac{yAD+4m^2+2(1-x)m(A+D)}{(1-x)^2-y}.
\tag{10}
$$

Multiplying the right side by $b(1-x)K^2$ after (9) gives $x(r+1)P(x,r)$. It follows that

$$
B(h)=\frac{-\sqrt h\,c\,P(x,r)}
 {16\sqrt{x(2-x)}(1+r)^3(1-x)} .
\tag{11}
$$

The rows of the following array are the coefficients of $r^j$ in $P$, starting at $j=0$, with columns in ascending powers of $x$.

$$
\begin{pmatrix}
0&0&0&-12&44&-52&22&-3\\
0&-168&752&-1288&1088&-484&104&-8\\
-120&588&-1100&1132&-812&418&-128&16\\
48&-160&272&-292&160&-32&0&0\\
0&8&-18&9&0&0&0&0
\end{pmatrix}
$$

The function **algebra** in [verify.py](verify.py) checks the polynomial identity with $KA$ and $KbD$ substituted for the two numerators, as well as the two identities for $y$. All cleared differences have degrees at most 10 in $x$ and 6 in $r$ by inspection. Evaluation on a $13\times9$ integer grid proves the identities by successive univariate interpolation. The grid checks polynomials, without division at singular parameter values.

## 5. Certifying the unique minimum

### Shallow endpoint

If $0<h\le7/8$, then $7/10<\tanh(7/8)<71/100$, and

$$
z_0-x(2-x)=\frac{x(r-1+3x-x^2)^2}{K}\ge0,\qquad
r^2=\frac{f\tanh h}{\tanh(hf)}\ge\frac{\tanh h}{h}.
$$

The first bound and $x<1$ give $x<3/10$. The second and monotonicity of $\tanh h/h$ give $r>4/5$. In this rectangle $P<-8$. To verify this last assertion, expand $P(3s/10,4/5+w/5)=\sum a_{ij}s^i w^j$. The tensor Bernstein coefficients of degrees $(7,4)$ are

$$
b_{kl}=\sum_{i\le k,\,j\le l}a_{ij}
 \frac{\binom{k}{i}\binom{l}{j}}{\binom7i\binom4j}.
$$

Their maximum is $-17427729/2000000$, by **shallow**. The Bernstein basis is nonnegative and sums to one on the unit square, proving the assertion. Since $\sqrt h\,c\ge\sqrt{z_0}/r$, (9) and (11) imply

$$
B(h)\ge\frac{-P(x,r)}{16r(1+r)^2(1-x)\sqrt{(2-x)K}}>\frac1{16}.
$$

Here $(2-x)K\le(2-x)(1-x)(2+x(3-x))=4-x^2(3-x)^2\le4$. This avoids any numerical root enclosure at vanishing depth. As a normalization check, $r\to1$, $x\sim h^2/2$ by (9), and (11) tends to $9/16$, consistent with BCMV Theorem 6.1.

### Deep finite depths

For $h\ge2$, $t>24/25$, $v<2/25$ and $hv<4/25$ because $(hv)'=v(1-2ht)<0$. In (4), $g\ge1$ since $g(1)=1$ as a function of $t$ and $9+10/t^2-27/t^4<0$ for $0<t\le1$. Also $n<1.06$ and $d>1.64$. Hence $W(h)>1/5$. This argument concerns finite $h$. As $h\to\infty$, $e_{\rm WB}\to1$ and $\beta\to0$ by (8) and BCMV (2.27) with $f\to1/4$. It does not use the order of splitting for the infinite-depth problem.

### Compact ranges

The remaining certified facts are

$$
B'(h)<-1/100\quad(7/8\le h\le29/20),
\qquad W'(h)>1/10\quad(7/5\le h\le2).
\tag{12}
$$

Let $a_0,b_0$ be the two bounds for $h_0$ in (2). At $a_0$, $B>W$, and at $b_0$, $B<W$. Both coefficients at both endpoints are strictly between the two displayed bounds for $C_*$. These facts and (12) imply a unique crossing $h_0$ in $[7/5,29/20]$ with the claimed value. To its left down to $7/8$, $M\ge B>B(h_0)$. To its right up to $2$, $M\ge W>W(h_0)$. The endpoint estimates cover the rest. This proves the unique global minimum without needing to rule out any other crossings outside the overlap.

Here are details for replaying the interval proof of (12) and the endpoint tests.

1. Use [verify.py](verify.py) with standard Python. All interval endpoints are integer multiples of $10^{-32}$. Multiplication rounds the minimum down and maximum up. Division multiplies by a rounded reciprocal of an interval with strictly positive lower endpoint. Square roots use integer square root with one unit added above. For $0\le u\le8$ evaluate $\exp(u/8)$ through term 32, with a nonnegative tail bounded above by twice term 33. Four squarings and $1-2/(\exp(2u)+1)$ enclose $\tanh u$.
2. Use 32 equal closed cells on the first interval of (12) and 4 on the second. At each cell $I$ requiring (5), Newton steps at a center $h_c$ merely suggest endpoints $f_-,f_+$. The signs are proved separately at each fixed endpoint $k$ by enclosing
   $G(h_c,k)+(I-h_c)G_h(I,k)$.
   The strict signs and $G_f>0$ enclose $f$ over the **whole** cell. The same tests apply to singleton depth inputs.
3. Use $\Omega_h=k^2(1-\tanh^2(hk))/(2\Omega)$ and $\Omega_k=(\tanh(hk)+hk(1-\tanh^2(hk)))/(2\Omega)$ for $k>0$. With $f'=-G_h/G_f$, differentiate $x=\Omega(f)/c$, $r=f/x$ by the chain rule. For (11), **bubble** evaluates $P$ and its derivatives by Horner's rule after exact translation about $(2/5,4/5)$. The logarithmic derivative of the positive multiplier of $-P$ is
   $1/(2h)+c'/c-3r'/(1+r)+x'/(1-x)-(1-x)x'/(x(2-x))$.
   **sideband** differentiates (4) directly with $t'=v$. **cross** compares the two values on the stated rational endpoints. No floating-point step is used in these tests.
4. As a transcription check, **direct_check** also evaluates the two unsummed couplings from the unprojected Fourier blocks in §3 and the original BMV expression at $7/8,a_0,b_0,29/20$. At each depth the two couplings have opposite signs and the differences from the simplified growth formulas enclose zero with width below $10^{-18}$. These spot checks supplement the identities. The seven negative controls include a changed polynomial coefficient, wrong resonance bracket and an erroneous factor of two.

At this point positivity and the stated explicit $c_\kappa$ follow from §§2–3 independently of the upper bound.

## 6. Uniform control of the other bands

We prove that (1) holds with the supremum over **all** planar Bloch eigenvalues. The order estimate for each fixed gap alone would leave open a sequence of gaps tending to infinity as $\epsilon\downarrow0$. Throughout this section $h>0$ is fixed, $H=h+O(\epsilon^2)$, and constants may depend on a small compact neighborhood of $h$. Use $z=-i\Lambda$ as in (3) and $Y=1+|\operatorname{Re}z|=1+|\operatorname{Im}\Lambda|$.

### Far tail

We use just the spectral localization and width assertions of RSY Theorem 1.4. For clarity, we spell out a consequence in the present units. At all sufficiently large $Y$,

$$
|\operatorname{Re}\Lambda|\le C_L Y^{-L}
\quad\text{for every fixed positive integer } L
\tag{13}
$$

uniformly for small $\epsilon$ and all fibers.

Indeed, the conformal strip in (3) has depth $d_c=H+f_\epsilon=h+O(\epsilon^2)$. In normalized physical coordinates of §2 rescale lengths by $1/d_c$, place the bed at $-1$, and use time $c_\epsilon\tau/d_c$ and potential divided by $d_c c_\epsilon$. This gives the speed-one normalization in RSY (1.8), with wavenumber $d_c$ and gravity parameter $d_c/c_\epsilon^2$. The spectral parameter in RSY is $d_c\Lambda/c_\epsilon$. Both the scaling and its inverse stay bounded. This is the small branch of RSY Theorem 1.1 by local uniqueness. In particular, the first harmonic after this scaling is $(\epsilon+O(\epsilon^3))/d_c$ and the derivative in the local RSY parameter is $\sinh(d_c)$ at zero, bounded away from zero. One can take a fixed parameter rectangle as in RSY Proposition 1.2(ii) and Appendix A, pp. 60–61, which uses local bifurcation with wavenumber as parameter. See also their comparison on p. 56. The good unknown and regularity observation after (3) identify the corresponding eigenmodes. The Bloch spectrum is the union used on RSY p. 10.

By RSY Theorem 1.4, outside the high-frequency disks the high spectrum is imaginary, and within disk $\ell$ its real width on either side is at most $\sqrt{I_\ell}/2$ with $I_\ell=O_N(\ell^{-N})$ for every $N$, uniformly on the rectangle. For a nonimaginary point in that disk $Y\le C\ell^2$ by the center estimate there (also RSY pp. 52 and 55, Lemma 7.8). Reflection covers negative frequencies. Taking $N=4L$ proves (13), including disks with zero index. No generic nonvanishing of the indices is needed. With $L=48$, (13) gives $O(\epsilon^3)$ for $Y\ge\epsilon^{-1/16}$.

### Frequencies between a fixed large cutoff and the tail

For $Y_0\le Y\le\epsilon^{-1/16}$ use a Schur complement with estimates uniform in $Y$. We give details to retain control despite the non-orthogonal flat eigenvectors.

Choose a fixed $\delta>0$ smaller than one eighth the minimum of $c$ in the chosen neighborhood. At $y=\operatorname{Re}z$ select all flat frequencies in $[y-\delta,y+\delta]$. For sufficiently large $Y_0$ there are at most two, at most one per sign. Indeed the selected $k=j+\mu$ have the sign of $y$ and satisfy $|k|\asymp Y$ since $\Omega(k)=O(\sqrt{|k|})$ at infinity. The two dispersion derivatives there are $c+O(Y^{-1/2})$. If both signs are selected, their indices differ by at least four after increasing $Y_0$, since the sum of the two $\Omega$ values tends to infinity and must differ from $c$ times the absolute index gap by at most $2\delta$.

Use the selected eigenvectors as in (6), rescaling each to unit Euclidean norm and inversely scaling its dual. Thus

$$
\|U\|_{\mathbb C^j\to H^1}\le C Y,\qquad
\|L\|_{L^2\to\mathbb C^j}\le C Y,\qquad j\in\{1,2\}.
$$

Here $j$ denotes the number selected. The latter loose bound follows from (3) and the displayed flat rows, whose norm after rescaling is $O(\sqrt Y)$. Keeping the selection fixed, for every complex $w$ with $|\operatorname{Re}w-y|\le\delta/2$ we have

$$
\|R(w)\|_{L^2\to H^1}\le C Y^2 .
\tag{14}
$$

To see this, at large $|k|\le C_0Y$ the two individual flat projections have norm $O(1+\sqrt{|k|})$ and each retained inverse denominator is bounded by $2/\delta$. The $H^1$ weight costs $O(Y)$. For bounded $k$ near a possible Jordan block use the full inverse, uniformly bounded there for large $|y|$. Finally for $|k|>C_0Y$ with $C_0$ large, both denominators are bounded below by a constant times $|k|$ and direct inversion gives $O(1/|k|)$ in Euclidean norm. Explicitly the numerator matrix has diagonal entries $w-ck$, upper right $\Omega(k)^2$ and lower left 1, and the denominator is $(w-ck)^2-\Omega(k)^2$. Here $|w-ck|\gtrsim|k|$ even for unbounded imaginary part. This proves (14) without summing Fourier norms over the blocks.

In the case of an empty selection (14) holds for the full inverse, and $\|RV\|_{H^1\to H^1}\le C\epsilon Y^2=o(1)$ excludes an eigenvalue. Otherwise (6) holds throughout the strip, and the correction to the flat diagonal has matrix norm $O(\epsilon Y^2)$ there. Cauchy's estimate on disks of radius $\delta/4$ centered on the vertical line through $y$ gives the same bound on its $w$ derivative. As in (7), comparing with the real matrix at $y$ excludes nonreal roots for one selected mode and gives (7) with factor $1-O(\epsilon Y^2)$ for two.

For two modes the off-diagonal correction is in fact at most $C\epsilon^4Y^8$. For a direct estimate, expand (6) in products with one, two and three copies of $V$. All products of total amplitude degree at most three vanish off the diagonal by the gap and the index property following (3). For $j=1,2,3$ copies the remaining terms are $O(\epsilon^4Y^{2j})$ from (14), the two outer norms and the uniform Taylor remainders. The tail with at least four copies is bounded by a constant times $(\epsilon Y^2)^4$ by the convergent geometric series. Thus (7) gives

$$
|\operatorname{Re}\Lambda|=|\operatorname{Im}z|
 \le C\epsilon^4Y^8\le C\epsilon^{7/2}.
$$

This argument makes no comparison of a growing gap's individual radius of analyticity with the amplitude.

### Bounded frequencies and conclusion

When $Y\le Y_0$, eigenvalues also have bounded $|\operatorname{Im}z|$ for small $\epsilon$. Otherwise the flat inverse is uniformly bounded from $L^2$ to $H^1$ by the same direct inversion on large blocks and the large imaginary part on bounded blocks, contradicting the perturbation estimate. Along any sequence $\epsilon\downarrow0$ in this region take a subsequence with $\mu$ and $z$ convergent, using a compact Floquet cell. The limit lies on the flat spectrum by the identical inverse argument off that spectrum. A simple flat eigenvalue stays real in $z$ by (6) with a single column and the real symmetry. The zero cluster is handled by §2. For every other multiple eigenvalue §3 gives $O(\epsilon^p)$ for $p\ge3$ and the required upper coefficient for $p=2$, including its possible vanishing. Reflections and integer shifts do not affect the growth bound.

Every sequence therefore satisfies the asserted upper bound on the limsup, by the bounded, intermediate and far estimates. This applies also to sequences approaching the spectral supremum within $o(\epsilon^2)$. The lower bound from §§2–5 uses only nonzero fibers, proving (1). At $h_0$ the upper bound excludes every proposed $C>C_*$. For $C<C_*$ the strict margin in (1) gives an actual nonzero mode above the requested threshold at every sufficiently small amplitude, as claimed.

The conclusion concerns linear planar spectral growth. It does not assert nonlinear departure on a prescribed time scale, a classification for finite amplitudes, or a lower bound at a fixed amplitude-independent Floquet exponent.
