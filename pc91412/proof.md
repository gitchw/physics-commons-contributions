# A nine-interface construction for Physics Commons PC-91412

## 1. Result and setting

Take unit springs, device masses in $\{1,2\}$ and two semi-infinite leads of mass 16. The displacement satisfies

$$
 u_{j+1}+u_{j-1}=(2-m_j\omega^2)u_j,\qquad 0<\omega<1/2.
$$

Use an incident wave of unit amplitude from the left and no incoming wave on the right. With $\theta_{16}=2\arcsin(2\omega)$ the outgoing right wave is $t e^{ij\theta_{16}}$. For the first $n$ masses let $G_n=\int_0^{1/2}|t|^2\,d\omega$ and let $J_n$ count adjacent unequal pairs inside those $n$ sites. All logs are natural.

**Theorem.** There is a computable infinite word of device masses for which, using the two specified leads at every truncation,

$$
 \sup_{n\ge1} nG_n<\infty,\qquad
 J_n=\frac{9}{\log\lambda}\log n+O(1),
 \qquad \lambda=\frac{1069773}{1000000}.
$$

In particular, the infimum $A_*$ in [PC-91412](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91412), which permits separate designs at each length, satisfies

$$
 A_*\le\frac9{\log\lambda}<133.43915.
$$

The [proposal by X. Zhang and Z. Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/14022) gives $1/(2\log\cosh\chi_0)\le A_*\le1/(-\log Q_0)$, where $\chi_0=(\log 2)/4$ and $Q_0$ is the single-interface mean below. Their upper coefficient exceeds $133.622758841$. We improve the upper side only. Their acoustic lower estimate $G_n\gtrsim 1/n$ is consistent with every prefix here.

We use the bond coordinates and inverse-norm method from their [fixed analysis, Sections 1, 2, 5 and 6](https://github.com/DelicateNorman/phonon-interface-budget/blob/279b8f7605186eaf46255ef9653492ad08f20e07/proof.md). We adapt the spacer and block averaging, finite Fourier approximation, exceptional-set estimate and greedy extension in [H. Sun, PC-91286, Theorem 1](https://github.com/DavetheSlayer/physics-commons-solutions/blob/95cd30537fcc3f5d8a60fce741f1039704c13da8/pc-91286/proof.md) ([issue 12344](https://github.com/OpenRSI-Foundation/physics-commons/issues/12344)). That model has one common propagation phase. Here the phases differ. We impose two separate additive identities among lengths, one per material. They retain a negative Fourier contribution for all contrasts in this band. A weighted integral controls the resonance error for integer lengths.

## 2. Physical transfer and a bounded integrand

Write $v_j=((u_j+u_{j-1})/2,(u_j-u_{j-1})/\omega)^t$. Substitution gives $v_{j+1}=M_{m_j}v_j$, with

$$
 M_m=\begin{pmatrix}
 1-m\omega^2/2&\omega(1-m\omega^2/4)\\
 -m\omega&1-m\omega^2/2
 \end{pmatrix},\qquad
 Z_m=\sqrt{m/(1-m\omega^2/4)},\qquad
 C_m=\operatorname{diag}(\sqrt{Z_m},1/\sqrt{Z_m}).
$$

Then $C_m M_m C_m^{-1}=R_{\theta_m}$, where $R_\phi$ rotates clockwise through $\phi$ and $\theta_m=2\arcsin(\sqrt m\,\omega/2)$. At a change from $a$ to $b$ insert $C_b C_a^{-1}=D_\eta=\operatorname{diag}(e^\eta,e^{-\eta})$, with $\eta=\frac12\log(Z_b/Z_a)$. The internal changes alternate between $\eta=\chi$ and $\eta=-\chi$, where

$$
 \chi=\frac14\log\frac{2(1-\omega^2/4)}{1-\omega^2/2},
 \qquad r=\tanh\chi,\qquad
 r_0=3-2\sqrt2\le r<0.19 .
$$

Indeed the displayed ratio increases from $2$ to $15/7$.

All these matrices have determinant one. Let $B_n=C_{16} M_{m_n}\cdots M_{m_1} C_{16}^{-1}$. The lead channels in scaled coordinates are proportional to $(1,\pm i)^t$ with equal normalization, since $2\tan(\theta_{16}/2)=\omega Z_{16}$. In the orthonormal channel basis, reality and determinant one give entries $\alpha,\beta$ in the first row and $\bar\beta,\bar\alpha$ in the second, with $|\alpha|^2-|\beta|^2=1$. Solving for zero right incidence gives $|t|^2=1/|\alpha|^2$ and reflected power $|\beta|^2/|\alpha|^2$. In particular

$$
  |t|^2=\frac4{2+\|B_n\|_F^2}\le\frac4{\|B_n\|},
$$

where the unsubscripted norm is the Euclidean operator norm and is at least one. For convenience put

$$
 P_n=C_{m_{n+1}} M_{m_n}\cdots M_{m_1} C_{m_1}^{-1},
 \qquad P_0=I.
$$

This convention includes the coordinate change into the next layer if the prefix ends at a boundary. It adds no physical site or counted interface. The actual right lead is always mass 16. Both internal scalings and inverses are bounded on the closed band. The two lead factors together cost at most $C(1-4\omega^2)^{-1/2}$ in comparing $\|P_n\|$ to $\|B_n\|$. Thus

$$
 G_n\le C F(P_n),\qquad
 F(P)=\int_0^{1/2}\frac{1}{\|P(\omega)\|}\,d\mu(\omega),\qquad
 d\mu=\frac{d\omega}{\sqrt{1-4\omega^2}}. \tag{1}
$$

The integrand relative to $\mu$ is at most one, even if a previously chosen prefix has a large norm. This bound will be used on the exceptional frequencies.

## 3. The layer correlations

One block consists of nine consecutive constant layers of alternating masses, each followed by a change. The next block starts in the new material. Either first mass works. In order the lengths are

$$
 \boxed{(s,\ x+y,\ d+e,\ z+t,\ f,\ x+z,\ d,\ y+t,\ e)} . \tag{2}
$$

Here $t$ in a length tuple denotes an integer parameter. All eight parameters $s,x,y,z,t,d,e,f$ independently range from $L$ to $2L-1$. The choice will be deterministic. With the first layer numbered 0, the four layers $1,3,5,7$ share one mass and their first two lengths sum to the sum of the last two. The other mass has length $d+e$ at layer 2 and lengths $d,e$ at 6 and 8. Layer 4 separates two groups and layer 0 is an independent spacer. Every parameter occurs in just one material.

At fixed $\omega$, temporarily give each of the eight parameters an independent angle, uniform modulo $\pi$. Form each layer angle by the additions in (2). Let $H$ be the ordered product applying a layer rotation then its outgoing change, nine times. For any real unit vector $v$ we will prove

$$
 \mathbb E_{\rm angles}\,\|Hv\|^{-1}\le \gamma,\qquad
 \gamma=0.9347775. \tag{3}
$$

The spacer removes dependence on $v$ from this mean. Section 6 transfers (3) to actual integer choices and the full continuous band.

## 4. Exact reduction of the angular mean

Represent direction $(\cos u,\sin u)$ modulo sign by $w=e^{2iu}$. On functions of direction the action of one change, weighted by the inverse stretch, is

$$
 (U_r h)(w)=\frac{\sqrt{1-r^2}}{|1+rw|}
 h\left(\frac{w+r}{1+rw}\right).
$$

This follows by expressing the stretched vector as the complex number $\cosh\chi\,e^{iu}+\sinh\chi\,e^{-iu}$. Negative changes use $-r$. Since the angular derivative of the new direction is the inverse squared stretch (determinant one), $U_r$ is unitary for normalized uniform measure and $U_r^{-1}=U_{-r}$. Composition of these weighted substitutions multiplies the inverse stretches, so the first physical operation acts on the left of the function product. A rotation through $\phi$ acts on $w^j$ by $e^{-2ij\phi}$.

Let $M_{ij}(r)$ denote the coefficient of $w^i$ in $U_r(w^j)$, distinct from the physical step $M_m$. All coefficients are real by conjugation symmetry. Reflection of indices, translation $w\mapsto-w$ and the inverse formula give

$$
 M_{-i,-j}=M_{ij},\qquad
 M_{ij}(-r)=(-1)^{i-j}M_{ij}(r)=M_{ji}(r).
$$

Use $a_j=|M_{j0}|=|M_{0j}|$ for $j\ge0$, $Q=a_0=M_{00}$ and $m=M_{11}$. Define $c_j=\binom{2j}{j}4^{-j}$. Expanding the two binomial factors of the weight gives

$$
 a_j=\sqrt{1-r^2}\,r^j\sum_{k\ge0} c_k c_{k+j} r^{2k}
 \le c_j r^j,\qquad M_{j0}=(-1)^j a_j. \tag{4}
$$

The inequality uses $c_{k+j}\le c_j$ and $\sum c_k r^{2k}=(1-r^2)^{-1/2}$. In particular $Q(r_0)=Q_0$ from the proposal. For $m$, take the constant term after removing $w$ from

$$
 U_r(w)=\sqrt{1-r^2}\, w(1+r/w)^{1/2}(1+rw)^{-3/2}.
$$

The terms at $r^{2k}$ inside the square-root prefactor for $k\ge1$ are negative, of magnitude $|\binom{1/2}{k}|(2k+1)c_k$. They start at $3/4$ and decrease since the successive ratio is $(k-1/2)(k+3/2)/(k+1)^2$. Consequently

$$
 a_1\ge \sqrt{1-r^2}\,r(1/2+3r^2/16),\qquad
 m\ge\sqrt{1-r^2}\left(1-\frac{3r^2}{4(1-r^2)}\right)>0. \tag{5}
$$

Start the product with a uniform direction and end with the constant function 1. Equivalently, the spacer has already averaged the initial direction. Label the modes during the eight remaining rotations $k_1,\ldots,k_8$. Averaging $f$ sets $k_4=0$. The four angles for $x,y,z,t$ set $k_1+k_5=k_1+k_7=k_3+k_5=k_3+k_7=0$. Those for $d,e$ set $k_2+k_6=k_2+k_8=0$. Including the outer constant modes, the entire path is

$$
 (k_0,\ldots,k_9)=(0,p,q,p,0,-p,-q,-p,-q,0),\qquad p,q\in\mathbb Z . \tag{6}
$$

The summand is $\prod_{j=1}^9 M_{k_{j-1},k_j}((-1)^{j-1}r)$ for a positive first change. Starting with a negative change has no effect because the index differences telescope. To justify this calculation, insert orthogonal projections onto modes $|k|\le N$ between consecutive changes. They commute with rotations. The finite products converge strongly by unitarity and strong convergence of the projections, with each scalar matrix element bounded by one. Dominated convergence gives the averaged limit. The surviving sum is absolutely convergent by (4) and the bound below.

Each term has magnitude

$$
 a_{|p|}^3 a_{|q|}\, |M_{pq}|^5 . \tag{7}
$$

The origin gives $Q^9$. The two terms $p=q=\pm1$ each give **$-a_1^4m^5$**. Indeed for a positive change $M_{0,\pm1}=a_1$ and $M_{\pm1,0}=-a_1$. With all changes positive the four endpoint factors have positive product. Alternation inserts $(-1)^{k_1+\cdots+k_8}=(-1)^q$ by the parity identity above. This is the improvement over independent angular sampling.

## 5. Bounding all other modes

Use a contrast interval $l\le r\le u$ and constants $a\le a_1$, $b=u/2$, $c=3u^2/8$, $0<M\le m$, $\delta\ge\sqrt{1-M^2}$ and $Q\le Q_{\max}$. From (4), $a_j\le b u^{j-1}$ for $j\ge1$ and $a_j\le c u^{j-2}$ for $j\ge2$. The total absolute contribution outside the three specified terms is at most

$$
 E=\frac{2b^8}{1-u^8}+\frac{2b^6}{1-u^6}
   +\frac{2c^4}{1-u^3}+2(b^4+bc^3)\delta^5 . \tag{8}
$$

To see this, split (7) into four parts.

* For $q=0$ and $p\ne0$, the magnitude is $Q a_{|p|}^8$. For $p=0$ and $q\ne0$, it is $Q^3 a_{|q|}^6$. These yield the first two terms.
* If both absolute indices are at least two, fix $p$ and sum over $q$. The row has squared norm one and $\sum_q|M_{pq}|^5\le1$. Bound $a_{|q|}$ by $c$ and sum $a_{|p|}^3$ geometrically. This gives the third term.
* When $|p|=1$ and $q\notin\{0,p\}$, the row outside its diagonal has squared norm $1-m^2$. The sum of fifth powers there is at most $(1-m^2)^{5/2}$ by comparison of sequence norms. These terms cost at most $2b^4\delta^5$.
* For $|q|=1$, $|p|\ge2$, use the same estimate in the two columns, giving $2bc^3\delta^5$.

Thus the mean is bounded above by $Q_{\max}^9-2a^4M^5+E$. All entries in the following table are exact terminating decimals, with the last column rounded up.

| $l$ | $u$ | $a$ | $M$ | $\delta$ | $Q_{\max}$ | mean upper bound |
|---:|---:|---:|---:|---:|---:|---:|
| 0.17157287525 | 0.172 | 0.08544 | 0.96255 | 0.272 | 0.992544179 | 0.934777342365 |
| 0.172 | 0.19 | 0.085 | 0.954 | 0.3 | 0.99252 | 0.934578900509 |

For $a$ use $\sqrt{1-u^2}\,l(1/2+3l^2/16)$ in (5), and for $M$ evaluate the lower bound at $u$. For $Q$ put $X=r^2$. Since $c_j\le1/2$ for $j\ge1$, differentiating (4) gives

$$
 \frac{dQ}{dX}\le -\frac12+\frac{1}{4(1-X)^{3/2}}<0
 \qquad(0\le X\le 0.19^2).
$$

At $X=l^2$, bound $\sum_{j\ge0}c_j^2 X^j$ by the terms with $j<20$ plus $X^{20}/(1-X)$. Squaring the positive bounds removes all radicals. The [exact arithmetic check](verify.py) implements these inequalities and (8). Both rows prove (3).

## 6. Integer lengths and the band edge

Fix $\rho=0.9347776$, so $\gamma<\rho$ and $\lambda\rho<1$. For fixed $L$ average the eight integers of (2) uniformly over $\{L,\ldots,2L-1\}$, independently. We show that, outside a set $S_L$ with $\mu(S_L)\le C/L$, every real unit $v$ satisfies

$$
 \mathbb E_{\rm integers}\|H(\omega)v\|^{-1}\le\rho. \tag{9}
$$

The function of the eight angles, contrast and direction in (3) is continuous on a compact product, for both starting masses. A change of one angle by $\pi$ multiplies a layer transfer by a sign at each occurrence and preserves the norm. A finite trigonometric polynomial in the angles therefore approximates the function uniformly to error less than $(\rho-\gamma)/3$, with continuous parameter-dependent coefficients. For example, apply the product of the one-variable Fejér kernels. Uniform continuity and concentration of their mass at zero give uniform convergence, and convolution preserves the constant coefficient, equal to the angular mean. Write $K\ge1$ for an upper bound on all absolute Fourier indices, using characters $e^{2ik\phi}$. Let $B$ bound the sum of absolute nonconstant coefficients uniformly.

For a nonzero multi-index choose one nonzero coordinate $k$. Its variable appears in a single material $h\in\{1,2\}$. Substituting the actual angle (that integer times $\theta_h$), the average of its character is bounded by

$$
 \left|\frac1L\sum_{j=L}^{2L-1} e^{2ikj\theta_h}\right|
 \le\min\left(1,\frac1{L|\sin(k\theta_h)|}\right)
$$

with the bound one at resonance. All other coordinate averages have magnitude at most one. Choose fixed $D>0$ so $B/D<(\rho-\gamma)/3$ and set

$$
 S_L=\bigcup_{h=1,2}\bigcup_{k=1}^K
 \{\omega\in(0,1/2):|\sin(k\theta_h(\omega))|\le D/L\}.
$$

This proves (9) off $S_L$. There is no assumption of uniform phases at rational angles.

For each fixed $h,k$ these sines have finitely many zeros on the closed band, all simple since $\theta'_h>0$. The endpoint $1/2$ cannot be a zero. There $2\cos\theta_h$ equals $7/4$ or $3/2$. If $\theta_h$ were a rational multiple of $\pi$, this number would be an algebraic integer, as a root of unity plus its inverse. A rational algebraic integer is an integer. Thus for large $L$ the union lies in finitely many intervals of length $O(1/L)$ away from the upper endpoint. The lower endpoint causes no weight singularity. This proves $\mu(S_L)=O(1/L)$ by (1), extending to small $L$ by finiteness of $\mu$. The constants may be large but do not depend on the prefix or $L$.

## 7. A deterministic word for every truncation

For any previous internal transfer $P$, fix a frequency and take a real unit vector attaining $\|P\|$. Feeding its normalized image to (9) yields

$$
 \mathbb E_{\rm integers}\frac1{\|HP\|}
 \le \frac{\rho}{\|P\|}\qquad(\omega\notin S_L).
$$

The choice of test vector bounds a matrix norm only. The physical incident wave stays fixed. On $S_L$ the reciprocal is at most one by determinant one. Integrating the finite mean gives

$$
 \mathbb E_{\rm integers} F(HP)\le \rho F(P)+C/L. \tag{10}
$$

Start at mass 1. At step $j=1,2,\ldots$ take $L_j=\lceil\lambda^j\rceil$. For every parameter tuple in (2) at that scale compute a rational estimate of $F(HP)$ within $1/(2L_j)$ by the procedure below. Choose the least estimate, breaking ties lexicographically in $(s,x,y,z,t,d,e,f)$, and continue alternating materials. The true value is at most the mean in (10) plus $1/L_j$. This selection is made once per block for the entire band.

Let $N_j$ be the number of sites after $j$ blocks, $N_0=0$. With $F_j=F(P_{N_j})$ we have $F_j\le \rho F_{j-1}+C'/L_j$. Multiplying by $\lambda^j$ gives a bounded sequence $\lambda^j F_j$ by the geometric series with ratio $\lambda\rho<1$ and $F_0=\pi/4$. Each block has length between $14L_j$ and $28L_j$ by (2). Hence $N_j$ is comparable to $\lambda^j$ for $j\ge1$.

For $N_j\le n<N_{j+1}$ the partial next block contains at most nine changes and rotations of norm one. The norm of its inverse is at most $\exp(9\chi(1/2))$. Therefore $F(P_n)\le \exp(9\chi(1/2))F_j$. By (1) this gives $G_n=O(1/n)$ including truncations within layers. The interface count is $9j+O(1)$, since a completed block's last change is counted only when a site from the next block is present. Also $\log n=j\log\lambda+O(1)$ for $n\ge1$. This proves the theorem, with an ordinary limit for the ratio.

### Effective integration rule

The selection rule can be implemented with rational interval arithmetic. Set $\omega=u/(1+u^2)$ for $0\le u\le1$, so $d\mu=du/(1+u^2)$. Use the physical product in Section 2 with the known next mass. If $S=\|P\|_F^2$, determinant one gives

$$
 \|P\|^{-1}=\sqrt{\frac{2}{S+\sqrt{(S-2)(S+2)}}}.
$$

Bisect $[0,1]$ uniformly to depth $h=1,2,\ldots$. Evaluate $1/((1+u^2)\|P\|)$ on each cell by natural interval operations with exact rational endpoints. For the internal endpoint scalings one can take $C_m=\operatorname{diag}(c,1/c)$ with $c=(m/(1-m\omega^2/4))^{1/4}\ge1$, using two square roots. Clip $c$ below by 1 and $S$ below by 2 before subsequent operations. Enclose square roots of nonnegative rational endpoints by rounding outward to multiples of $2^{-h}$ using integer square roots. Multiply the sum of cell enclosures by $2^{-h}$. At the first depth giving width at most $1/L_j$, return its midpoint.

All exact denominators are uniformly positive on $[0,1]$. In particular the range of $u/(1+u^2)$ is first intersected with $[0,1/2]$. With this intersection and the indicated clips, divisions remain defined even on coarse cells. For each fixed finite product the cell widths of the output intervals tend uniformly to zero by continuity of the elementary operations on the relevant compact ranges, including the square root at zero. The rule terminates. It is an existence construction with finite steps for each prefix. No efficiency or practical crossover length is claimed.

### Arithmetic of the coefficients

For $0<z<1$, the first 18 terms of $\sum_{k\ge1}(1-z)^k/k$ bound $-\log z$ from below and the remaining error is at most $(1-z)^{19}/(19z)$. Applying this to $z=1/\lambda$ yields $133.43914<9/\log\lambda<133.43915$. The same check with $z=1-r_0^2$ and $z=Q_0$, using (4), reproduces the two comparison intervals in the proposal. These comparisons do not narrow the uncertainty in the optimal lower bound.
