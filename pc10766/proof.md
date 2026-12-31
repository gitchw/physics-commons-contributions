# Two-sided accumulation on a polynomial-size solid torus at parabolic infinity

## 1. Statement and conventions

Use positive masses with $m_0\ne m_1$, and fix the negative energy. Reflect the plane for negative total angular momentum. Use Newtonian similarity to make the limiting inner Delaunay action $L_0=1$ in the coordinates of [GMPS](https://arxiv.org/pdf/2207.14351v1), §3. Indeed the dilation of lengths by $s$, momenta by $s^{-1/2}$ and times by $s^{3/2}$ multiplies both angular momenta and Kepler actions by $\sqrt s$. Here $s$ depends only on the energy and masses. Write $\Theta>0$ for the resulting total angular momentum and $T=\Theta-1$.

Use the prograde Poincaré coordinate $z=\eta$ of GMPS (15), with $\xi=\bar z$. At infinity, $|z|^2=1-\Gamma$ where $\Gamma$ is the inner angular momentum, and $\lambda$ is mean longitude relative to the outer direction. The parabolic states in this chart have $x=y=0$, $L=1$, $|z|<1$, and $\lambda\in\mathbb T=\mathbb R/(2\pi\mathbb Z)$. Write $P_z$ for their periodic orbit as $\lambda$ varies. This follows from GMPS §§3, 5 and [GP](https://arxiv.org/pdf/2512.02133v2), (5.9)–(5.10) and Remark 11. We stay in this chart. Including the opposite orientation or regularized rectilinear states in the target only enlarges the remaining problem.

Let $a_T$ be the elliptic fixed point of the first scattering branch in GMPS (47). Define $A$ and $B$ by the leading terms $a_T=T^{-2}(A+o(1))$ and $z_{\rm bad}=T^{-2}(B+o(1))$ in GMPS (47) and §4.3 before (42). In their normalization, with $N_2,N_3$ from (35),

$$
 A=\frac{5N_3}{8\sqrt 2 N_2},\qquad
 B=\frac{N_3}{24\sqrt 2 N_2},\qquad D=|A-B|>0 .
$$

The scale in the result is measured in these coordinates. The argument uses the separation of the two centers, with no numerical lower bound on the masses.

**Theorem.** For every fixed $0<\kappa<1$ and all sufficiently large $T$ there is one complete collision-free physical orbit, based at finite separation, whose two limit sets in the reduced McGehee space satisfy

$$
 \alpha\cap\omega\ \supset\ \bigcup_{|z-a_T|\le \kappa D T^{-2}} P_z . \tag{1}
$$

The center disk has area $\pi\kappa^2 D^2 T^{-4}$. The orbit can also be required to return to a fixed compact region of finite configurations at arbitrarily late and arbitrarily early times. In fact both limit sets can contain the primary homoclinic trajectories of **both** branches over this same closed disk of incoming labels. The threshold and the orbit may depend on $\kappa$.

GP's geometric Theorem D already gives two-sided accumulation on an open subset. Its proof uses a KAM annulus at an exponentially small radius in the chart about the scattering fixed point (proof of Theorem 5.6, Step 2, then §6). Here (1) gives a **filled disk at algebraic radius**, including the fixed point and all intermediate radii. This comparison concerns what the constructions guarantee. We make no upper-bound claim about the closure of any GP orbit. The disk in (1) still shrinks with $T$. Neither the full scattering domain (44) nor the entire parabolic manifold is asserted to be covered.

## 2. A relative estimate on a disk of radius comparable to the separation

Denote the two center maps by $F,G$. Fix constants

$$
 \kappa<k_1<k_2<k_3<k_4<1.
$$

All the following estimates can be taken on slightly larger disks than needed, with scaled radii strictly less than $D$. The closed disk $|z-a_T|\le k_4 DT^{-2}$ lies strictly in GMPS (44) for large $T$. Choose the fixed domain constant there sufficiently small compared with $(1-k_4)D$, allowing also for the norm of the pair $(z,\bar z)$. Its outer radius is of order $\Theta^{-3/2}$, while the excluded ball is centered at $z_{\rm bad}$. Neither map is assumed available through this hole.

We use GMPS Theorem 4.5 for symplecticity, fixed points, smooth estimates and channels, and the phase-dependent estimates in its proof. These are inputs from the cited arXiv version, in particular (155) for one phase derivative after solving the two center equations. Here are details of the latter use, since subtracting the separate algebraic remainders in (45) would give no useful control.

Put $u=T^2 z$. Factor the positive exponential at $z=0$ out of the first harmonic in GMPS Proposition 4.2 and denote it by $E_T$ (the exponential with cubed argument $T^3$ in that formula). Thus $\log E_T=-c T^3$ with $c>0$. Only the common scale matters. In the above disk the coefficient of $e^{i\sigma}$ satisfies

$$
 \mathcal L^{[1]}=C E_T T^{-1/2}(B-u+o(1)),\qquad C=3\widetilde\nu N_2\sqrt\pi/4>0, \tag{2}
$$

with the little-oh also in first real derivatives in $u$. Indeed the two terms in the bracket in that proposition have ratio of constant to unsigned linear coefficient $B$ after scaling, and replacing $T$ by $T+|z|^2$ in the exponent changes the exponent by $O(T^{-2})$ in scaled $C^1$. The bracket remainder $R_1$ is $O(T^{-1})$ for bounded $u$. Even just the mixed derivative bound with $i=j=1$ there suffices. On the real slice $\Delta_z R_1=4\partial_\eta\partial_\xi R_1=O(T^{5/2})$, hence $\Delta_u R_1=O(T^{-3/2})$. The interior gradient estimate on a fixed larger $u$-disk gives $\nabla_u R_1=O(T^{-1})$. For this estimate subtract the logarithmic potential of the Laplacian cut off on the larger disk. Its value and gradient are bounded by a constant times the supremum of the Laplacian by local integrability of $\log|u|$ and $|u|^{-1}$. Apply the harmonic interior estimate to the difference.

The opposite coefficient is the conjugate. The higher harmonics and their first center derivatives are negligible here by the bound on $\partial_\sigma\mathcal L^{\ge}$ and its derivatives in Proposition 4.2, using zero phase average. Put $v=(B-u)/|B-u|$. At a channel the first equation of (153) sets the phase component to zero. Its error in (39) divided by $E_T T^{-1/2}$ is $O(T^{-2}\log^2 T)$. Since $|B-u|$ is bounded away from zero, this gives

$$
 \operatorname{Im}(v e^{i\sigma})=o(1),\qquad \sigma=\gamma-\omega u^* ,
$$

where $u^*$ is the fixed section parameter of GMPS, unrelated to our scaled center $u$. Consequently $e^{-i\sigma}$ is within $o(1)$ of $v$ or $-v$. It is essential to retain the phase of the complex coefficient away from the real axis. We do not use a uniform approximation of the phases by $0,\pi$ on the disk or the derivative assertion (157).

For clarity the two branches have opposite choices. We will distinguish them at the fixed center by (48) below. On the connected disk the choices then persist by continuity and uniform separation.

In (154) the center increment is, up to the convention for its sign, $i\partial_\xi\mathcal L$ plus an error whose **phase variation** is $O(T^{1/2}E_T)$ by (155) with zero center derivatives and one phase derivative. A fixed logarithmic loss here would also suffice. The phase-independent part cancels exactly. In differentiating (2) at fixed phase, $\partial_\xi$ kills the leading linear term in the positive harmonic and differentiates its conjugate in the negative harmonic. Thus, for opposite choices,

$$
 G(z)-F(z)=d\,\bigg(\epsilon i\frac{B-u}{|B-u|}+o(1)\bigg),
 \qquad d=2C T^{3/2}E_T,\qquad \epsilon\in\{-1,1\}. \tag{3}
$$

The sign depends only on labeling and convention. For the same choice the difference would be $o(d)$. To rule this out without any phase labeling convention, let $b_T$ be the other fixed point. By (48), $|b_T-a_T|\asymp T^{9/2} E_T$. By (45) and its first derivative estimate, $D(G-\mathrm{id})$ throughout the segment is $T^{-3}$ times a fixed invertible infinitesimal rotation plus $o(T^{-3})$. Integration gives $|G(a_T)-F(a_T)|\asymp d$. This proves the opposite-choice assertion and (3). We use no high derivatives of a chosen critical phase.

The derivative estimates of Theorem 4.5 give bounded third derivatives for both maps. Interior centered differences with step $d^{1/3}$ now give

$$
 \|D(G-F)\|=O(d^{2/3}). \tag{4}
$$

Indeed the difference quotient costs $O(d/d^{1/3})$ and the two-sided Taylor error costs $O(d^{2/3})$. The margin between the disks is much larger than that step. This interpolation will only be needed on an exponentially small annulus.

## 3. The first map and a recurrent region

We give details of the uniform normal form used at both scales. Set $h=T^{-3}$. In symplectic coordinates $w$ centered at $a_T$, with derivative $\mathrm{Id}+o(1)$ throughout the working disk, the first map has the form

$$
 F(w)=e^{i\Omega(r)}w+R(w),\quad r=|w|,\quad
 \Omega(r)=\beta+t r^2+t_2 r^4+t_3 r^6 ,
 \tag{5}
$$

where $|\beta|\asymp h$, $|t|\asymp h$, $t_j=O(h)$ and $D^j R=O(h r^{8-j})$ for $0\le j\le 5$. We reuse map names under coordinate changes.

Here is a derivation to specify uniformity in this finite normal form. By GMPS (45)–(47) with the derivative bounds of Theorem 4.5, the derivative at the fixed point equals identity plus $h$ times a nonzero infinitesimal rotation plus $o(h)$. The quadratic coefficients are $o(h)$ and the cubic homogeneous term is $ih(c_3+o(1))|w|^2w$ up to $o(h)$ in the other coefficients, with real $c_3\ne0$ by the $2A_2$ term of (45). Derivatives through any fixed positive order of $F-\mathrm{id}$ are $O(h)$. These statements also follow at jet level from Proposition 4.6. For the linear normalization take the real logarithm of the derivative divided by $h$. It is traceless and its Hamiltonian quadratic form tends to a nonzero scalar form. A determinant-one linear change tending to identity therefore conjugates the derivative to rotation by $\beta$.

At each degree $m=2,\ldots,7$, factor off the already normalized rotation with radial angle. The first remaining homogeneous vector of degree $m$ is divergence free by area preservation, hence is generated by a homogeneous Hamiltonian of degree $m+1$. Remove its nonradial monomials by a time-one Hamiltonian change. The homological operator on a monomial $w^j\bar w^k$ has divisor $e^{i(j-k)\beta}-1$, of magnitude at least a fixed multiple of $h$ for $0<|j-k|\le8$. Radial terms generate the successive radial angles. The generating coefficients are bounded because before each step the transformed map still differs from identity by $O(h)$ in every needed fixed differentiability norm, by conjugation with uniformly smooth polynomial flows on a neighborhood of the shrinking disk. At degree two the generator is $o(1)$, so the leading cubic twist is unchanged. Taylor's theorem gives the stated remainder bounds. This argument requires no infinite normal form and no arithmetic assumption on $\beta$.

**Recurrence for replacing inverse letters.** Use (5) on the annulus with radii $k_2 DT^{-2}$ to $k_3 DT^{-2}$ in $w$. With $s=DT^{-2}$ and $I=r^2/s^2$, its angular increment is

$$
 \beta+t s^2 I + O_{C^5}(h s^4),
$$

and its action increment is $O_{C^5}(h s^7)$. These bounds follow by scaled differentiation on a fixed annulus away from zero. The map is exact there since it preserves area on a disk containing the center and fixes the center. In particular the integral of $I\,d\theta$ around a loop is preserved by Stokes' theorem.

Use the Moser small twist theorem as stated in [Lectures on Bouncing Balls, Proposition 3.2, p. 24](https://math.umd.edu/~dolgop/BBNotes.pdf). Reverse the angle if needed. The twist parameter is $\varepsilon=|t|s^2\asymp T^{-7}$, the fixed twist function is $I$, and both errors are $O_{C^5}(\varepsilon^{1+1/2})$. The constant rotation is arbitrary. If a map of the whole cylinder is desired, use a slightly larger scaled annulus. After removing the integrable rotation and twist, the exact map close to identity has a periodic generating correction in old angle and new action. Indeed for old coordinates $(\theta,I)$ and new $(\theta',I')$, $(I-I')d\theta+(\theta'-\theta)dI'$ is exact by exactness and the small angular lift. Multiply its primitive by a cutoff equal to one on the annulus and extend by zero. The mixed derivative is small, so the generating equations still define a diffeomorphism. Restore the integrable part. The invariant essential curve supplied on the original annulus therefore bounds a disk invariant under $F$ containing the $k_2s$ disk. All relevant maps are embeddings on these disks by $C^1$ closeness to identity and a margin to the boundary.

In this finite-area disk an inverse $F^{-1}$ can be simulated for **open-to-open connections**. If $F^{-1}U$ meets $V$ in a nonempty open set, some $y$ there returns to this set under $F^n$, $n\ge2$, by area recurrence. Indeed, otherwise the even forward iterates of this open intersection would be pairwise disjoint sets of the same positive area. Then $Fy\in U$ and $F^{n-1}(Fy)\in V$. In a finite word the sets $U,V$ can be the open output of the prefix and open input to the suffix, restricted to the invariant disk. Replace one inverse at a time. No inverse of $G$ will need this argument.

## 4. Open-to-open connections in a central box

First work with the additional letter $F^{-1}$ and hence with $H=G\circ F^{-1}$. Back in (3), the coordinate change has derivative $\mathrm{Id}+o(1)$, and $F^{-1}$ moves points by $O(hs)$ in our disks. Consequently for $|w|\le k_1s$ and on a margin,

$$
 H(w)=w+d(V(w/s)+o(1)),\qquad
 V(X)=\epsilon i\,\frac{B-A-DX}{|B-A-DX|},\qquad
 \|D(H-\mathrm{id})\|=O(d^{2/3}). \tag{6}
$$

The derivative estimate uses (4) and the uniformly bounded second derivatives of the changes. In particular $V$ is a continuous unit field on $|X|<1$.

Put $r_*=\sqrt d$, $\sigma_t=\operatorname{sign}t$, and use the variables

$$
 x=\arg w-\theta_*,\qquad y=\sigma_t(r-r_*)/d.
$$

Choose $\theta_*$ so $\sigma_t\operatorname{Re}(e^{-i(\theta_*+x)}V(0))=\sin x$. For bounded $y$, (6) gives in $C^1$

$$
 H:(x,y)\longmapsto (x,y+\sin x)+o(1). \tag{7}
$$

Indeed the angular displacement is $O(d/r_*)$, the scaled radial Taylor error is $O(d/r_*)$, and differentiating the vector displacement with respect to $x$ costs at most $O(r_*d^{2/3}/d)=O(d^{1/6})$ in scaled radial units. The $y$ derivative has the smaller factor $d$ in place of $r_*$. These estimates also control the derivatives of the polar Taylor errors.

Write $l=\sigma_t d\Omega'(r_*)\asymp h d^{3/2}>0$. For every prescribed angular shift $b$ choose an integer $n=1/l+O(h^{-1})$ with $n\Omega(r_*)=b+O(h)$ modulo $2\pi$. Starting at $\lfloor1/l\rfloor$, increments of size $|\Omega(r_*)|\asymp h$ cover a whole turn within that range. In the scaled variables one step of $F$ is

$$
 (x,y)\mapsto(x+\Omega(r_*)+ly,y)+o_{C^1}(l)
$$

uniformly on fixed bounded $y$ intervals. The nonlinear angular error is $O(hd^2)$ and the scaled remainder from (5) is $O(h r_*^8/d)$ in $C^1$. Summing for $O(1/l)$ steps keeps the radial change $o(1)$, and the product of derivative norms is bounded by $(1+O(l))^{O(1/l)}$. Telescoping against the constant affine derivative gives the same $o(1)$ error in $C^1$ for the iterate. Thus the words $F^n H$ approximate, uniformly for the required shifts,

$$
 M_b(x,y)=(x+y+\sin x+b,\ y+\sin x). \tag{8}
$$

We spell out why finite angular resolution suffices even for arbitrarily small open sets. Let $e=(1,0)^\top$ and

$$
 M=\begin{pmatrix}2&1\\1&1\end{pmatrix}.
$$

Two successive maps (8) with shifts $b,c$ have linear approximation $M^2 X+Me\,b+e\,c$ near zero. The translation matrix $[Me,e]$ has determinant $-1$. Change to orthonormal eigenvectors of $M$ and divide both coordinates by a fixed small number $\rho>0$. For any fixed finite set of translations $v$, solve $Me\,b+e\,c=\rho P v$, where $P$ has these eigenvectors as columns, expanding one first. In the new coordinates the two-word compositions approximate

$$
 X\longmapsto L X+v,\qquad
 L=\operatorname{diag}(\Lambda,\Lambda^{-1}),\qquad
 \Lambda=(7+3\sqrt5)/2 .
$$

On any fixed box the $C^1$ error can be made arbitrarily small by first choosing $\rho$ small and then $T$ large. This follows from Taylor expansion of $\sin$ and (8). The inverse maps approximate their affine inverses on any fixed smaller box by choosing the original box large enough to contain all required affine preimages with margin. For instance this follows by solving the perturbed affine equation by contraction after applying $L^{-1}$. Only finitely many shifts are used.

Here are explicit margins for the crossing argument. Take a finite $1/100$ net in the max norm of $[-10,10]^2$ for $v$ and include also the translations $-Lv$ for those same net points. The forward family and its inverse family then approximate translations of $L$ and of $L^{-1}$ respectively with the same net. Require map and derivative errors below $1/100$ on $[-2,2]^2$ in max norm and induced norm.

Start with any small horizontal segment in an open subset of $(-1/4,1/4)^2$. Maintain a graph of slope at most $1/4$ over a symmetric interval about its marked point in the first coordinate. Choose a translation sending this point within $1/50$ of the origin. This is possible initially and at every subsequent step since $6<\Lambda<7$. The derivative bounds expand each horizontal half-width by at least $6-1/100>5$ and keep the slope below $1/4$, since $(1/24+1/100)/5<1/4$. Trim symmetrically to the smaller of the two new half-widths and $5/4$. The trimmed graph stays in $[-2,2]^2$. In finite time it crosses $[-1,1]^2$ from left to right with $|X_2|<1/2$. Starting from an open target in the same small square and applying the inverse family gives a vertical crossing by the identical estimates with coordinates interchanged. The two graphs intersect by continuity. Reading the inverse part forward proves an open-to-open connection in the small square, denoted by $Q$ in the original $w$ coordinates. All words used for this conclusion involve only $F,G,F^{-1}$.

## 5. Reaching the box from the entire disk

For $0\le j\le \lceil 2\pi/|\beta|\rceil+1$ consider $K_j=F^j H F^{-j}$. In the $k_1s$ disk with a small fixed relative margin, $F^{\pm j}$ differ from rotations by $\pm j\beta$ by $o(s)$ in value and $o(1)$ in derivative. Indeed (5) gives a one-step difference $O(hs^3)$ and derivative difference $O(hs^2)$, and we take only $O(1/h)$ steps. Intermediate points stay inside the $k_2s$ disk. Integrating the derivative on the short displaced segment in (6) gives

$$
 K_j(w)=w+d\left(e^{ij\beta}V(e^{-ij\beta}w/s)+o(1)\right). \tag{9}
$$

For $K_j^{-1}$ the same expansion holds with a minus sign. Inversion here is a geometric way of constructing the terminal part of a word backwards.

For fixed $X=w/s$ the circle map $\alpha\mapsto e^{i\alpha}V(e^{-i\alpha}X)$ has degree one by contracting $X$ to zero inside the disk. Indeed, before normalization and the constant quarter-turn the field traces the circle $(B-A)e^{i\alpha}-DX$, enclosing zero. It is onto after normalization. On our closed subdisk these maps are uniformly equicontinuous. Sampling a turn with step $|\beta|$ thus gives a unit displacement direction to within $o(1)$ of **any** desired direction, uniformly in position, for either family. This is where the distance to the first-harmonic zero enters.

From any starting point of radius below $k_1s$ steer to $|r-r_*|\le d$ with either family. While the discrepancy exceeds $d$, choose a radial step toward $r_*$ (any outward step at zero). The new discrepancy is at most the previous one minus at least $d/2$ for large $T$, uniformly, by comparison with an exactly radial step of length $d$. The procedure terminates after finitely many steps, with no need to sum errors along a prescribed exponentially long word. At discrepancy at most $d$, choose the radial component $(r_*-r)/d$ of a unit direction. Since $d/r_*\to0$, one further step leaves discrepancy $o(d)$. Now $O(1/h)$ ordinary rotations by $F$ or $F^{-1}$ put the angle within $o(1)$ of $\theta_*$ while changing the radius by $O(r_*^8)=o(d)$ by (5). This lands in $Q$ for large $T$.

For a nonempty open source and target in the $k_1s$ disk, steer the source forward to $Q$ and the target backward to $Q$. Continuity gives open pieces there. Connect the pieces by §4 and reverse the terminal construction. In this forward reading the inverse kicks have become forward kicks. Replace all remaining negative letters $F^{-1}$ by §3. All these replacements occur within the invariant disk. The other letters remain on open sets in the common channel domain. We have proved

> For any two nonempty open subsets of the $k_1s$ disk in $w$, a finite **positive** word in the two actual scattering branches connects them, with every intermediate label in the common domain.

This also holds for the original $z$ disk of any fixed relative radius strictly between $\kappa$ and $k_1$, for large $T$, since the coordinate derivative tends uniformly to identity. Fix such an open disk $U$. At both ends we may reserve smaller open neighborhoods inside $U$. The intermediate points need not stay in $U$.

## 6. From center connections to a physical orbit

We give the lifting argument because a sequence in the scattering correspondence alone would not prove (1). We use the local parabolic passage of GMPS Theorems 5.2 and 5.4 with smoothness order $N>10$, and the transverse global maps of §6.1, (59)–(63). These are used on compact subsets of the channels, prior to any choice of an isolating block. The local theorems apply to (54) in the original smooth center chart as well. A further change of center variables alone preserves its form. Fix the local sections sufficiently close to infinity for a compact disk inside (44) containing the constructions with margin. For fixed $T$ the boundaries of the invariant disk and the intermediate labels above lie in such a compact set.

Use incoming section $p=a$ with coordinates $(q,t,z)$ and outgoing section $q=a$ with coordinates $(p,t,z)$, where $a>0$ is small, $t$ is the periodic time $\lambda$, and $z$ denotes the straightened center, equal to the original label at infinity. Local stable and unstable sheets are respectively $q=0$ on entry and $p=0$ on exit. A channel segment travels from the outgoing section to the incoming section at finite separation. Its past and future wave labels are the two values of $z$ on these sheets. The primary segments are collision-free by the hierarchical construction of GMPS §§3–4, 7, 9 (the inner elements stay near circular and the outer distance is large, of order $\Theta^2$ or greater). All uses of continuity below concern compact finite pieces of regular trajectories. The local passages with $p,q>0$ are also regular.

Call a finite segment **transverse** here if its finite section map $J$ takes $(0,t_-,z_-)$ to $(0,t_+,z_+)$ and

$$
 \partial_{t_-}(\pi_q J)(0,t_-,z_-)\ne0. \tag{10}
$$

Time coordinates are taken in local lifts. The primary segments satisfy (10) by GMPS (60)–(62). The implicit function theorem gives a local family parametrized by $z_-$. We need that $z_+$ also parametrizes this family, including after concatenations.

### Both label projections are open

Here are details using the Hamiltonian structure. On the fixed energy the symplectic form restricted to either local sheet induces the constant center area form on its quotient by the asymptotic phase and the flow. More explicitly, on the three-dimensional sheet in a transverse section it equals the pullback of $i\,dz\wedge d\bar z$ up to the common coordinate convention. We justify this at the parabolic end.

First take a section of fixed $\lambda$ and the stable sheet. Its coordinates are $(p,z)$ at $q=0$. By (52), Theorem 5.2 and (55), on this sheet $x,y$ have constant linear terms in $p$, with $x$ comparable to $p$, and center derivatives $O(p^2)$. The original center equals $z+O(p)$ smoothly. The two-form on the section in the original variables is the sum of the center form and a constant times $x^{-3}dx\wedge dy$. Thus on the sheet its center-center part tends to the center form, and its mixed radial-center coefficients are $O(p^{-1})$. In periodic time the equation is

$$
 \dot p=-p^4+O(p^5),\qquad \dot z=0 .
$$

After $n$ turns write the radial coordinate as $p_n$. Then $\partial_{p_0}p_n=O_{p_0}(p_n^4)$, since the derivative of the radial field minus four times the field divided by $p$ is $O(p^4)$, integrable along the tail. Also $\partial_z p_n=O_{p_0}(p_n^2)$ by variation of constants: the forcing is $O(p^5)$, the transition factor is bounded by a constant times $(p_n/p)^4$, and $\int^{t_n}p\,dt=O_{p_0}(p_n^{-2})$. Pulling the section form back by these turns and passing to the limit proves the assertion. On the unstable sheet apply the same calculation to $q$ in reversed time. Passing to the sections $p=a$ and $q=a$ preserves the restricted forms and the labels, since Hamiltonian flight maps on a fixed energy preserve section forms even for variable flight times (the flow vector is in the kernel of the restricted form).

Restricting this identity to any family from (10) shows that $z_-\mapsto z_+$ preserves a nondegenerate area form, hence is a local diffeomorphism. This gives open labels at both ends without any uniform derivative bound on a long composed scattering word.

### Joining two segments

Suppose transverse segments $J_1,J_2$ have matching final and initial labels $z_1$. Keep the initial label of $J_1$ fixed and vary its initial phase. By (10) the resulting incoming curve at its end is parametrized by small $q\ge0$ and has bounded $C^1$ norm for this fixed segment. For $q>0$ follow the local passage to the outgoing section. By GMPS Theorem 5.4 (1)–(2) its outgoing $p$ tends to zero, its center tends to $z_1$, and its lifted outgoing phase winds to $+\infty$ with nonvanishing derivative of unbounded magnitude. Moreover the derivatives of $p,z$ **with respect to that lifted phase** tend to zero by the derivative bounds there. In particular $|dt_{\rm out}/dq|$ is bounded below by a positive constant times $q^{-3/5+Ca}$ with $Ca<3/5$, whereas $|dz_{\rm out}/dq|$ is bounded. Consequently over any fixed small interval about the starting phase of $J_2$, shifted by sufficiently many turns, the exiting curves converge in $C^1$ to $(0,t,z_1)$. Applying $J_2$ and (10) gives a simple zero of its terminal $q$ on each such curve. Simplicity in the original phase follows by the chain rule. The combined segment is transverse, its two finite pieces approach the prescribed pieces, and its terminal label tends to that of $J_2$.

Every fixed finite chain with matching labels can thus be approximated by a single transverse segment. For example attach the next segment from its nearby family at the actual terminal label. For a finite list this works to any prescribed tolerances by continuity of the primary maps, or by shrinking the permitted neighborhoods backwards through the list. Each inserted passage can be required to last arbitrarily long. Near its start the trajectory follows the stable tail of the preceding segment on any fixed finite interval as the joining parameter tends to zero. Near its end it follows the unstable tail of the next segment backwards in the same sense. Both statements follow by ordinary continuous dependence at the two limiting section points. These observations allow approximation on any preassigned compact time window, including a window on either tail. The section time changes to physical time are regular on finite pieces. Near infinity $d\lambda/dt_{\rm phys}$ stays bounded above and away from zero by GMPS §5.1, so entire tails have infinite physical duration in the appropriate direction.

### A nested construction at finite separation

Start with a primary segment with both labels in $U$, for example at $a_T$ on the first channel. Use a small transverse section at a finite point on it as time zero. At each stage keep a transverse segment through this section with both labels in $U$, continued in both directions by its asymptotic tails.

For a requested future visit, take a sufficiently small family about the current segment to preserve any previous finite-time requirements and the time-zero neighborhood. Its terminal labels contain an open set in $U$. By §5 choose a positive word from this set into an open disk of labels in $U$ close to the requested label. Choose the matching family member and append the corresponding primary segments by the joining argument, retaining both endpoints in $U$. Its new stable tail comes as close as desired to the requested state at arbitrarily large times. Indeed the tail approaches its labeled periodic orbit, the phase makes full turns, and the label disk can be arbitrarily small. For a requested past visit use a word **from** a disk near the requested label **to** the open set of initial labels, and prepend the chain. The joining argument is applied in chronological order in both cases. The joined trajectory passes close to the old time-zero point and intersects the same section by transversality to the flow. Its unstable tail supplies the past visit. If desired include a first-branch step in each extension, by routing through a small neighborhood of its fixed point inside $U$ using §5 on each side. Its finite section crossing lies in a fixed compact neighborhood. By taking the joining delays adjacent to the old segment sufficiently long these extra crossings occur beyond any prescribed time bounds.

Choose a countable dense list of states of (1), repeated in both time directions with every tail dense. At stage $n$ enforce one visit on each side to within $1/n$ of the indicated state, at physical times above $n$ and below $-n$ respectively, together with the finite returns. Choose strict tolerances. After each stage take a closed ball of positive radius in the time-zero section centered at the new point, inside the preceding ball's interior, of diameter at most $2^{-n}$. Make it small enough that every point of the ball is regular on the entire finite interval covering all recorded times and $[-n,n]$, and still satisfies the strict visit and return requirements at the recorded times. This is possible by continuous dependence away from collisions. At the next stage use the interior of that ball. Compactness of the first closed ball gives a single limiting initial point. The finite intervals guarantee collision freedom and existence for all physical times. The visit conditions and a diagonal subsequence for each target give (1) in the compactified phase space. Reflection and similarity undo the initial normalization.

**Extra finite-separation targets.** In the optional routing step above, use also any requested primary branch over a label of (1). Its outgoing-to-incoming center map moves this label by $O(hs)$ by (5)–(6), so both endpoints are inside $U$ with margin. The source of this step can be chosen in a small disk whose image is in any prescribed open neighborhood of its terminal label. To route from the old segment, first connect to that disk and include this step, leaving the terminal label in $U$. For routing into the old segment, first connect from the open image of the disk to the old initial-label family, using the inverse on that image just to choose the initial label of the step. The joining argument preserves the desired finite section visits with strict tolerances. Interleave a dense list of such section targets on both sides in the nested construction. Taking fixed finite time shifts of their limit points gives all points on the corresponding primary trajectories, by continuity of the regular flow.

The same argument identifies a remaining sufficient condition for the whole problem within a regular chart. One would need open-to-open channel connections from the central disk to arbitrarily small neighborhoods in a dense family of target labels and back, with regular transverse segments and the same local passage control. In the construction one could then insert a trip out and back, using a long joining passage at the target. The present estimates stop short of even the excluded first-harmonic region. They provide no such global family.
