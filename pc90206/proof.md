# A $T^{5/4}(\log T)^{3/4}$ information cone for the static square-lattice Bose–Hubbard model

**Physics Commons PC-90206 · Partial result**

## 1. Statement and comparison

On the square torus $(\mathbb Z/L\mathbb Z)^2$, $L\ge4$, use graph distance and put

$$
 V(n)=n(n-1)/2,\quad n_x=b_x^\dagger b_x,\quad
 h_{xy}=-(b_x^\dagger b_y+b_y^\dagger b_x),\qquad
 H=\sum_x V(n_x)+\sum_{\langle x,y\rangle}h_{xy}.
$$

Each undirected nearest-neighbor edge occurs once. Write $\tau_t^G(A)=e^{itG}Ae^{-itG}$. Assume that the density operator $\rho$ commutes with total number and $\sup_x\operatorname{Tr}(\rho e^{c n_x})\le M$ for fixed $c>0,M>1$. The self-adjoint contractions $A_X,B_Y$ have disjoint supports of diameter at most $\ell$ and commute with number on their respective supports.

**Theorem.** For each $p>0$ there is a constant $C_p$ depending only on $c,M,\ell,p$ such that for $T\ge2$,

$$
 d(X,Y)\ge C_p T^{5/4}(\log T)^{3/4}
 \quad\Longrightarrow\quad
 \sup_{0\le t\le T}
 \left|\operatorname{Tr}\rho[\tau_t^H(A_X),B_Y]\right|\le T^{-p}.
 \tag{1}
$$

The constants are independent of volume and number sectors. There is no occupation cutoff in (1). The **linear** scale in [1] remains undecided.

Zhang and Cui [2] report $T^{5/3}\log T$ for these quantifiers. We use their weighted local Hamiltonian and power comparison (§2), their partition of a low-energy input before truncation and leakage control by a weighted number (§3), and their arrangement of the two Duhamel integrals (§4), following Elgart and Lemm [3]. The public review of [2] leaves the main bound unconfirmed. We prove all estimates needed here.

Three changes give (1).

1. Couple the field and density commutators in the spirit of Wang and Hazzard [4]. Use a ladder whose **squared** coefficients turn down linearly above $Q$. The rate on regular layers is $O(\sqrt Q)$. Remove a whole exterior at each exceptional layer. The resulting unit-time estimate reaches distance $v$ with input squared occupation of order $v^5/\log v$.
2. Estimate connected iterated commutators of the weighted Hamiltonian. The offset for order $m$ is $O(m^4+\sum w_x)$ even for weights covering many sites. This permits exponential accuracy with $m=v$ at the intermediate scales.
3. Build estimates in norm on low-energy inputs by selecting separated good shells. Each group of $n$ time slices can spend $n$ times the preceding energy budget up to a constant. A change of weight across an extended observable controls the order of multiplication that would otherwise require an extra state estimate. Two groups of $v$ slices and a final group of order $T/v^3$ yield a budget of order $T v^4/\log v$. This pays the initial tail cost $T^2(\log T)^2$ at $v\asymp T^{1/4}(\log T)^{3/4}$.

The power count can also be read off from the following table. Fixed constants are suppressed. The third group uses $n_3\asymp T/v^3$. Each row describes a local commutator, before testing the physical state.

| Group | Duration | Radius | Allowed sum of squared occupations |
| --- | --- | --- | --- |
| Base | $1$ | $v$ | $v^5/\log v$ |
| First | $v$ | $v^2$ | $v^6/\log v$ |
| Second | $v^2$ | $v^3$ | $v^7/\log v$ |
| Third | $T/v$ | $T$ | $T v^4/\log v$ |

For context on static information propagation, driven protocols and energy or particle transport see [5–7]. No dynamical estimate from those papers is assumed.

**Conventions.** Work first on finite sums of number sectors. Number-preserving expressions act there as matrices. We use an explicit finite tensor product when working with individual lowering operators. Every graph restriction retains the potentials at its sites. Hoppings may be deleted arbitrarily. Potentials on unused exterior sites commute with observables evolved inside. All distances refer to the original torus even after deletions. The shell of integer radius $j\ge1$ about a site has at most $4j$ sites by shortest coordinate representatives. Bounds about an edge follow by adding two site bounds. $C$ denotes uniform constants that may increase. All logarithms are natural.

## 2. Local energy at large moment orders

Let $G$ be the Hamiltonian on a subset $\Omega$ with any hopping deletions. Let $0<w_x\le1$ with $|\log w_x-\log w_y|\le 1/s$ on adjacent sites, $s\ge1$. For integer $m\ge1$ put

$$
 D_w=a\Big(m^4+\sum_{x\in\Omega} w_x\Big)+\sum_{x\in\Omega} w_x V(n_x),
 \quad
 K_w=\sum_{xy\in G}\tfrac12(w_x+w_y)h_{xy},\quad E_w=D_w+K_w .
$$

The sum in $K_w$ is over the retained edges and $a$ is a large absolute constant.

**Lemma 1.** For $|t|\le s$,

$$
 \|D_w^m e^{-itG}\xi\|\le C^m\|D_w^m\xi\|.
 \tag{2}
$$

Thus one can concatenate a fixed number of such intervals with different edge sets. The diagonal operator is independent of those sets. The offset of order $m^2$ at each site used in [2] would be too costly in the third group of time slices.

**Proof.** Suppress $w$. In occupation configuration $\nu$ one has $\sum_x w_x(1+\nu_x^2)\le C D(\nu)$ and $D(\nu)\ge a m^4$. A hop changes $D$ by at most $C\sqrt{D(\nu)}$ by the first differences of $V$. This holds from either end. Along at most $m+2$ hops even the ratios of $D$ raised to powers through $m+1$ are bounded by an absolute constant. The log change per hop is at most $C/(\sqrt a\,m^2)$. The absolute column sum of $K$ is bounded by

$$
 C\sum_x w_x(1+\nu_x)
 \le C\Big(\sum_x w_x\Big)^{1/2} D(\nu)^{1/2}
 \le C D(\nu)/\sqrt a .
$$

Use the amplitude $\sqrt{(\nu_x+1)\nu_y}$, comparability of adjacent weights and degree at most four. Symmetry gives the same row estimate. Hence $D^j K D^{-j-1}$ has maximum absolute row and column sums at most $C/\sqrt a$ for $0\le j\le m$. Take $a$ large so that its norm is at most $1/2$. The product of $I+D^j K D^{-j-1}$ in increasing order $0\le j<l$ equals $E^l D^{-l}$. Thus

$$
 \|E^lD^{-l}\|,\ \|D^lE^{-l}\|\le 2^l,\qquad 0\le l\le m .
 \tag{3}
$$

We avoid paying this exponential comparison at every differentiation. Put $F=[G,E]$ and $F_k=\operatorname{ad}_E^k(F)$ with $\operatorname{ad}_P(B)=[P,B]$. For $0\le k<m$ we claim

$$
 \|F_k D^{-k-1}\|
 \le \frac{C(k+2)^2}{s}
 \left(\frac{C(k+2)^2}{\sqrt a\,m^2}\right)^k .
 \tag{4}
$$

Constants used to choose $a$ are uniform for sufficiently large $a$. Decompose $G$ into individual potential and hopping terms $G_i$ with site or averaged edge weights $w_i$. Then $F$ is the sum of $(w_j-w_i)[G_i,G_j]$ over overlapping pairs $i<j$. At a shared site $z$ the difference is bounded by $C w_z/s$. Each pair has a bounded number of transitions per column. The amplitudes before weighting are bounded by $C(1+\sum_{x\in U}\nu_x)^2$ on the union $U$ of its supports. For a potential and a hop use the potential difference across the hop. For two hops use the product of amplitudes including the first unit shift.

Start with one pair and expand the $k$ outer brackets in order. Keep a bracket with the **whole diagonal** as one choice. Otherwise choose a hopping intersecting the current support, a side and an orientation. At each stage there are at most $C(k+2)$ choices because the support starts with at most three sites and acquires at most one site per hopping. Disjoint brackets vanish before the two sides are separated. A diagonal bracket does not enlarge support. It multiplies each entry of the inner expression by the difference of $D$ at its indices.

For an input column $\nu$, every intermediate configuration lies within $k+2$ hops of $\nu$. Follow the right multiplications, the initial pair and the left multiplications in action order. Each extra weighted hop costs at most $C\sqrt{D(\nu)}$. Each diagonal difference costs at most $C(k+2)\sqrt{D(\nu)}$ by telescoping over the enclosed hops. The initial pair may act on a shifted configuration, but its column bound including weight is at most

$$
 \frac{C(k+2)^2}{s}\sum_{x\in U}w_x(1+\nu_x^2).
$$

Indeed, each occupation shifts by at most $k+2$ and weights on $U$ are comparable. This bound is independent of the outer choices. Each site occurs in boundedly many initial pairs. Summing over the choices and pairs gives an absolute column sum for $F_k$ at most

$$
 \frac{C(k+2)^2}{s} D(\nu)
 \left[C(k+2)^2\sqrt{D(\nu)}\right]^k .
$$

Absolute entries are symmetric since $F_k^*=\pm F_k$. For right division by $D^{k+1}$ use the power ratio estimate also in the rows. The Schur test and $D\ge a m^4$ give (4).

Commuting each left factor through gives the exact identity

$$
 E^j F E^{-j-1}=\sum_{k=0}^j \binom{j}{k} F_k E^{-k-1}.
$$

Here $F_k E^{-k-1}=(F_kD^{-k-1})(D^{k+1}E^{-k-1})$, so only the order $k+1$ comparison enters that term. By (3)–(4) the $k=0$ term costs $C/s$. For $1\le k\le j<m$ the norm of a summand is at most

$$
 \frac{C(k+2)^2}{s}\left(\frac{C k}{\sqrt a\,m}\right)^k ,
$$

using $\binom{j}{k}\le (em/k)^k$. Enlarge $a$ so the sum is bounded by $C/s$. Since $[G,E^m]E^{-m}=\sum_{j=0}^{m-1} E^j F E^{-j-1}$, summing in $j$ gives $\|[G,E^m] E^{-m}\|\le Cm/s$. In the derivative of $E^m e^{-itG}\xi$ the homogeneous term generated by $G$ is norm preserving. Integration costs at most $e^{Cm|t|/s}$ and (3) at the two ends proves (2). The proof works with an auxiliary Hilbert space, in particular for left action on Hilbert–Schmidt operators. $\square$

## 3. The estimate at time one

For an edge $e$ write $r(x)=d(x,e)$ for distance to its nearer endpoint, $U_R=\{r\le R\}$ and $\Theta_R=U_{R+1}$. Let $G$ have arbitrary retained edges **inside** $U_R$ and let $f$ cross out of $U_R$. We may put all potentials on $\Theta_R$. The support of the resulting commutator is contained in $\Theta_R$. Define

$$
 W_R=\sum_{x\in\Theta_R} n_x^2,\qquad
 J_{e,f}^G(t)=[h_f,\tau_t^G(h_e)].
$$

The test $h_e$ need not occur in $G$. With $N$ the number on $\Theta_R$, on each sector $\|J_{e,f}^G(t)\|\le C(1+N)^2$ since each edge has norm at most $C(1+N)$ by row and column sums. An absent crossing requires no estimate.

**Lemma 2.** For large integers $v$ there are absolute $\varepsilon,\gamma_0>0$ such that, with $R_0=v$, $t_0=1$ and $E_0=\varepsilon v^5/\log v$,

$$
 \left\|J_{e,f}^G(t)\mathbf{1}_{\{W_{R_0}\le E_0\}}\right\|
 \le e^{-\gamma_0 v},\qquad |t|\le t_0 .
 \tag{5}
$$

**Proof.** Set $R=v$, $\Theta=\Theta_R$. For this proof we may restrict to $N\le P=v^{10}$ since $N^2\le|\Theta|W_R$. For the operator norm argument use the tensor product with local levels $0,\ldots,P$. All number-preserving products coincide with their original counterparts on the specified sectors when the ladders are compressed at $P$. In particular all fields and densities have polynomial norms on the tensor product.

### 3.1. Marking and the comparison of dynamics

Take $Q=\lfloor\delta v^2\rfloor$ with a small fixed $\delta>0$. Define

$$
 L_x=\sum_{z\in\Theta}e^{-d(x,z)}n_z,\qquad
 S=\{k\mid \max_{r(x)=k} L_x>\eta Q\}.
$$

Empty layers are unmarked. Split the input projection of (5) according to the exact set $S$. The squared $\ell^2$ operator norm of the weight matrix is bounded by a constant by its row and column sums. Hence $\sum_x L_x^2\le C W_R$ pointwise, and

$$
 |S|\le C E_0/(\eta Q)^2.
 \tag{6}
$$

Here $\eta>0$ will be fixed independently of $v$. Use $a_x=b_x$ on marked layers, with the tensor cap understood. Elsewhere use

$$
 a_x|j\rangle=\sqrt{g(j)}\,|j-1\rangle,\qquad
 g(j)=\min\{j,(2Q-j)_+\}\quad (j\ge0)
$$

with zero action at $j=0$. Replace the fields only in the generator's hoppings, giving a Hamiltonian $G_S$. Keep the full $n_x$, potential, and both raw test hoppings. The modified entries have no larger absolute values. The difference on an edge vanishes on inputs with every unmarked endpoint strictly below $Q$.

For a unit input $\psi$ of the pattern and any unmarked $x$, the weighted norm $\|e^{\alpha(u)L_x}\psi(u)\|$ is nonincreasing along either evolution in either direction, with $u$ measuring elapsed absolute time and $\alpha(u)=e^{-C_0u}$. Indeed the Hermitian part of the conjugated skew generator has off-diagonal entries bounded by

$$
 |\sinh(\alpha(w_z-w_y))|\sqrt{(\nu_z+1)\nu_y},
 \qquad w_z=e^{-d(x,z)}
$$

for a hop $y\to z$. Since $\nu_y\ge1$ for such a hop and weights are comparable, this is bounded by $C\alpha(w_z\nu_z+w_y\nu_y)$. The absolute row sums are at most $C\alpha L_x(\nu)$. The corresponding quadratic form bound follows from $2|uv|\le |u|^2+|v|^2$ and is canceled by $\alpha' L_x$ for large $C_0$. The potential gives no Hermitian part. Each insertion of a raw test edge costs at most $C(1+P)$ in this norm by row and column sums, since one hop changes $L_x$ by at most one.

Thus after total absolute duration at most two and at most two insertions the norm on $n_x\ge Q$ is at most $C(1+P)^2\exp(\eta Q-e^{-2C_0}Q)$. Choose $\eta=e^{-2C_0}/2$. Replace the propagators one at a time in both products of the commutator by Duhamel's formula. To the right of a difference edge use this bound at its unmarked endpoints. To the left use ordinary norms. There are $O(v^2)$ edges. We obtain

$$
 \|(J_{e,f}^{G}(t)-J_{e,f}^{G_S}(t))\psi\|
 \le C v^C e^{-\eta Q}.
 \tag{7}
$$

### 3.2. Field and density inequalities on regular layers

In the capped tensor product let $G^{(b)}$ retain just the edges of $G_S$ inside $U_b$, $0\le b\le R$. Write $A=h_e$. For $0\le k\le b$ let

$$
 M_{k,b}=\max_{r(x)=k,\ Z=a_x,a_x^\dagger,n_x}
 \ \sup_{|t|\le1} e^{-\lambda |t|}
 \|[Z,\tau_t^{G^{(b)}}(A)]\|.
$$

Use zero for empty layers or missing indices. All these quantities are at most $C v^C$. Call $k\ge1$ regular if none of $k-1,k,k+1$ is marked. The equations on a site of a regular layer, with time evolution understood on the right and the sum over retained neighbors, are

$$
 \dot a_x=-i n_x a_x+i d_x\sum_{y\sim x} a_y,\qquad
 \dot n_x=i\sum_{y\sim x}(a_x^\dagger a_y-a_y^\dagger a_x),\qquad
 d_x=[a_x,a_x^\dagger]=g(n_x+1)-g(n_x).
 \tag{8}
$$

Indeed $[V(n_x),a_x]=-n_x a_x$ on every level, including the top where $g(P+1)=0$. We have $\|a_x\|,\|a_y\|\le\sqrt Q$ and $\|d_x\|\le1$. For any $B$,

$$
 \|[d_x,B]\|\le 2\pi\|[n_x,B]\|.
$$

Average $B$ under conjugation by $e^{i\theta n_x}$ over $[0,2\pi]$. The average commutes with $d_x$ by integer spectrum and differs from $B$ by at most $\pi\|[n_x,B]\|$ by integration. The same inequality holds for the evolved pair $d_x(t),n_x(t)$.

By unitary invariance we may instead estimate $[Z(t),A]$ with time reversed. Commute (8) with $A$. In the field equation the term $-i n_x(t)[a_x(t),A]$ acts by norm-preserving left evolution, since $n_x(t)$ is self-adjoint. The remaining potential term costs at most $\sqrt Q\|[n_x(t),A]\|$. The commutators of the hopping part cost at most the sum over neighbors of $\|[a_y(t),A]\|+2\pi\sqrt Q\|[n_x(t),A]\|$. In the density equation expand each product by Leibniz, leaving one field of norm at most $\sqrt Q$. Adjoint fields have the same commutator norm since $A=A^*$. Initial commutators vanish for $k\ge1$. Integrating in either direction and using $\int_0^t e^{-\lambda(t-u)}du\le1/\lambda$ for $t\ge0$ gives

$$
 M_{k,b}\le\tfrac12\max(M_{k-1,b},M_{k,b},M_{k+1,b})
 \quad\text{on regular layers},\qquad \lambda=C_1\sqrt Q
 \tag{9}
$$

with absolute $C_1$ sufficiently large. There is no term involving a site outside $U_b$.

### 3.3. Deleting an exterior and summing the patterns

For any $1\le k\le b$, delete all hopping terms except those internal to $U_{k-1}$. The resulting evolution of $A$ commutes with every test on layer $k$. Subtract it by Duhamel. Only edges crossing $U_{k-1}$ contribute a commutator with that smaller evolution. On each edge the outside field commutes through and the inside field is measured by $M_{k-1,k-1}$. Bounding the outside field, the test and the number of edges by polynomials, and using $e^{-\lambda |t|}e^{\lambda |u|}\le1$ along the integration interval, gives

$$
 M_{k,b}\le C v^C M_{k-1,k-1}.
 \tag{10}
$$

More explicitly, for any test $P_0$ supported in $\{r\ge k\}$ the subtraction bounds the commutator by

$$
 2\|P_0\|\sum_{xy}\int_0^{|t|}
 \left\|[ -(a_x^\dagger a_y+a_y^\dagger a_x),
 \tau_{\pm u}^{G^{(k-1)}}(A)]\right\|\,du ,
$$

where $r(x)=k-1,\ r(y)=k$ on the crossing edges of $G^{(b)}$. This integrand is at most $2\|a_y\|e^{\lambda u} M_{k-1,k-1}$. The same deletion at $k=R$ with the raw $h_f$ as test bounds $\sup_{|t|\le1}e^{-\lambda|t|}\|J_{e,f}^{G_S}(t)\|$ by $C v^C M_{R-1,R-1}$.

Start at the top layer $b=R-1$. If $l+1,\ldots,b$ form the regular run above the next exceptional layer $l$ (or $l=0$), (9) gives $M_{b,b}\le 2^{-(b-l)} M_{l,b}$. In fact from a positive value one can follow neighbors at least twice as large until leaving the run. One cannot turn back or exit above $b$. If $l>0$ apply (10) there and restart at $b'=l-1$. This also covers a run of length zero. Thus each exceptional layer costs only once. At most $3|S|$ layers in $1,\ldots,R-1$ are exceptional. We conclude

$$
 \sup_{|t|\le1}\|J_{e,f}^{G_S}(t)\|
 \le e^{C_1\sqrt Q}(C v^C)^{1+3|S|}
 2^{-(v-1-3|S|)}.
 \tag{11}
$$

Choose $\delta$ so $C_1\sqrt\delta<(\log 2)/4$. With $\delta,\eta$ fixed, (6) gives $|S|\le C'\varepsilon v/\log v$. There are at most $\sum_{j\le C'\varepsilon v/\log v}(v+2)^j$ patterns. Take $\varepsilon$ sufficiently small. Even after summing over patterns the right sides of (7) and (11) decay exponentially in $v$. The original operator restricted to the low input is the sum of its restrictions to these projections. The norm sum therefore works for coherent inputs too, proving (5). $\square$

## 4. Localization identity

We state the identity of [2, §4] in a form that allows unequal spatial increments. Let $K$ be the current generator, $O_0$ the target, and $S_0$ its support. Take increasing regions $S_i$, $i=1,\ldots,n$, and $K_i$ obtained from $K$ by deleting hoppings across $S_i$. Put $O_i=\tau_\Delta^{K_i}(O_{i-1})$, $\Delta=t/n$, so $O_i$ is supported on $S_i$. Then

$$
 \tau_t^K(O_0)-O_n
 =\sum_{i=1}^n\tau_{t-i\Delta}^K
  (\tau_\Delta^K-\tau_\Delta^{K_i})(O_{i-1}).
 \tag{12}
$$

Write $O=O_{i-1}$, $G=K_i$ and let $e'$ be a deleted crossing edge. Its contribution to the inner difference is

$$
 i\int_0^\Delta \tau_{\Delta-s}^K\tau_s^G
 [\tau_{-s}^G(h_{e'}),O]\,ds .
$$

Suppose the radius-$R$ neighborhood of $e'$ is disjoint from $S_{i-1}$. Let $G'$ retain only the edges of $G$ internal to that neighborhood. Subtract $\tau_{-s}^{G'}(h_{e'})$ inside the bracket, since it commutes with $O$. The subtracted difference is

$$
 \tau_{-s}^G(h_{e'})-\tau_{-s}^{G'}(h_{e'})
 =-i\sum_{f'}\int_0^s \tau_{-(s-u)}^G
 J_{e',f'}^{G'}(-u)\,du ,
$$

where $f'$ ranges over edges of $G$ crossing that neighborhood. Both formulas follow by differentiating the interpolation between two evolutions. Exterior terms commute with the smaller observable. Including the outside evolution, the resulting integrand in (12) is

$$
 \tau_w^K\tau_u^G [J,\tau_{s-u}^G(O)],\qquad
 w=t-i\Delta+\Delta-s,\quad J=J_{e',f'}^{G'}(-u).
 \tag{13}
$$

The factors $i$ and $-i$ cancel. All integrals are oriented, so negative $t$ is allowed. We have $|w|\le |t|$ and $|u|,|s|,|s-u|\le|\Delta|$.

## 5. Iterating the estimate on low-energy inputs

Fix $v$ as in Lemma 2. Set $n_1=n_2=v$ and let $1\le n_3\le v$ be any integer. For $j=1,2,3$ define

$$
 R_j=12n_jR_{j-1},\qquad t_j=n_jt_{j-1},\qquad
 E_j=\delta_j n_j E_{j-1}.
 \tag{14}
$$

We will choose absolute constants $0<\delta_j\le1$. The $E_j$ here are scalar thresholds for squared occupation.

**Lemma 3.** With these choices there are $\gamma_j>0$ independent of $v,n_3$ such that for all large $v$, all tests and generators as in §3 at radius $R_j$,

$$
 \sup_{|t|\le t_j}
 \left\|J_{e,f}^G(t)\mathbf{1}_{\{W_{R_j}\le E_j\}}\right\|
 \le e^{-\gamma_j v}.
 \tag{15}
$$

**Proof.** At step $j$ assume the preceding estimate, starting with (5). Write $n=n_j$, $R=R_{j-1}=12^{j-1}v^j$, $E=E_{j-1}$, $h=t_{j-1}=v^{j-1}$. Thus $nh\le R$ and $h\le R/v$. Work on $\Omega=\Theta_{R_j}$ with center edge $e$. Call the generator on this set $K$. It has no edges outside $U_{R_j}$. All products needed for the estimate preserve $N=N_\Omega$. Since $|\Omega|\le C v^8$, $E_j\le C v^8$ and $N^2\le|\Omega| W_{R_j}$ on configurations, the low input lies in $N\le v^{10}$ for large $v$. Every edge, test commutator and evolved target has polynomial norm there. The sector bound is used only in this induction, where the entire domain has polynomial size.

### 5.1. A choice of cuts for each input pattern

Use $2n$ candidate radii $b_k=4kR$, $1\le k\le 2n$, and diagonal quantities

$$
 Z_k=\sum_{x\in\Omega} \exp(-|r(x)-b_k|/R)\, n_x^2 .
$$

By spacing, $\sum_k Z_k\le C W_{R_j}$ with an absolute constant (sum the two geometric tails). Mark $k$ if $Z_k>\beta E$, for a small constant $\beta>0$ to be fixed. Split the low input by the exact pattern of marked indices. The number marked is at most $C\delta_j n/\beta$. We will make this at most $\theta n$ for small $\theta<1/2$.

Choose the first $n$ unmarked radii in increasing order and take $S_i$ to be the corresponding balls about $e$. For a unit vector $\psi$ in the pattern, apply (12) with $O_0=h_e$ and $S_0=e$. The last support has radius at most $8nR<R_j$, so $O_n$ commutes with $h_f$. The two inputs needed for the error in the outer commutator are

$$
 \xi=\psi\quad\text{or}\quad \xi=h_f\psi .
$$

For the former we may also multiply on the left by $h_f$ at a polynomial cost. Each crossing $e'$ at $b_k$ has an endpoint $y$ with $r(y)=b_k$. The endpoint $y$ is at distance at least $4R$ from $S_{i-1}$, as is the other endpoint. Apply (13) with radius $R$. The full radius-$(R+1)$ neighborhood of $e'$ lies in $\Omega$, and its points are within $R+2$ of $y$. Thus the preceding lemma applies to $J$ for $|u|\le h$.

### 5.2. The two orders of the inner commutator

For clarity define the two vectors

$$
 \Psi=e^{-iuG}e^{-iwK}\xi,\qquad
 \Phi=\tau_{s-u}^G(O)\Psi=e^{i(s-u)G} O e^{-isG} e^{-iwK}\xi.
 \tag{16}
$$

The norm of (13) applied to $\xi$ is at most $\|J\Phi\|+\|O\|\|J\Psi\|$ on these sectors. We must bound **both** vectors near $e'$, even though $O$ may be spatially extensive. Put $m=v$ in Lemma 1, and define

$$
 w_x^{(1)}=e^{-d(x,y)/R},\qquad
 w_x^{(2)}=\exp\big(- (d(x,y)-2R)_+/(R/v)\big).
$$

Denote the corresponding diagonals by $D_1,D_2$. Both weight sums are at most $C R^2$, $w^{(2)}\le e^2 w^{(1)}$, and $D_2\le e^2 D_1$. Moreover

$$
 v^4+R^2=o(E).
 \tag{17}
$$

Indeed $E$ is a fixed positive multiple of $v^{j+4}/\log v$ and $R^2=12^{2j-2}v^{2j}$ for $1\le j\le3$. Constants at this step depend only on previously fixed choices. Because $|r(x)-b_k|\le d(x,y)$, the first weighted sum of squared occupations is bounded by $Z_k\le\beta E$ on the pattern. On the support of $h_f\psi$ the sum is at most $2\beta E+4$ since each hop changes two occupations by one. Thus for large $v$ at fixed $\beta$,

$$
 \|D_1^v\xi\|\le C v^C(C\beta E)^v .
$$

By (2) the same form of bound holds for $\Psi$ and $\chi=e^{-isG}e^{-iwK}\xi$, since both intervals have lengths at most $R$. Changing the retained edges uses the same $D_1$.

On the support of $O$ the second weight is at most $e^{-2v}$. Write $D_2=D_{\rm out}+D_{\rm in}$ with only the weighted potentials on $S_{i-1}$ in $D_{\rm in}$, leaving the whole offset in $D_{\rm out}$. On $N\le v^{10}$, $0\le D_{\rm in}\le e^{-2v}v^{20}\le1$ for large $v$. Since $O$ preserves number and commutes with $D_{\rm out}$,

$$
 \|D_2^v O\chi\|
 \le \|(D_{\rm out}+1)^v O\chi\|
 \le \|O\|\,\|(D_{\rm out}+1)^v\chi\|
 \le \|O\|\,(2e^2)^v\|D_1^v\chi\|.
 \tag{18}
$$

The first inequality uses commuting diagonal matrices on the **output**. Propagate the remaining interval of length at most $h\le R/v$ by (2) using $D_2$. Thus for $B=\Psi,\Phi$ we have $\|D_2^v B\|\le C v^C(C\beta E)^v$. The constants multiplying $\beta$ are independent of $\beta,\theta,\delta_j$ once (17) makes the offsets negligible.

Let $W'$ be squared occupation summed on the radius-$(R+1)$ neighborhood of $e'$. There $w^{(2)}=1$, so $W'\le C D_2$ by $n^2\le C(1+V(n))$. Consequently

$$
 \|\mathbf{1}_{\{W'>E\}} B\|\le C v^C(C\beta)^v .
 \tag{19}
$$

On the complementary input use (5) or (15) at the preceding scale, tensored with the identity outside the neighborhood. On (19) use only the polynomial norm of $J$. This treats the projections on the input side with no commutation assumption on $W'$ and $J$.

### 5.3. Recombination

There are at most $v$ slices, at most $C v^8$ edges for each of the two sums, and each integration area is at most $h^2$. All remaining factors are polynomial. Hence the error norm for one pattern is bounded by

$$
 C v^C\big(e^{-\gamma_{j-1}v}+(C\beta)^v\big).
$$

Choose $\beta$ small so the second base is at most $e^{-\gamma_{j-1}}$. The number of patterns with at most $\theta n$ marks is at most

$$
 \sum_{k\le\theta n}\binom{2n}{k}
 \le \theta^{-\theta n}(1+\theta)^{2n}
 \le \exp\big(n\theta(2+\log(1/\theta))\big).
$$

The first bound follows by weighting each summand with $\theta^k$. Choose $\theta$ so the last exponent is at most $\gamma_{j-1}v/4$, using $n\le v$, then choose $\delta_j$ small enough for the mark bound. Summing norms on these input projections proves (15), for instance with $\gamma_j=\gamma_{j-1}/2$ at large $v$. This completes the three steps. $\square$

## 6. The physical state and full-time propagation

### 6.1. The only state assumption is at time zero

Restrict $\rho$ first to a finite sum of total-number sectors without renormalizing. Use Hilbert–Schmidt vectors $\xi=\sqrt\rho$ and $\xi=B_Y\sqrt\rho$, of norms at most one. In the diagonal distribution of either vector, the $4m$-norm of each $n_x$ is at most $C_{c,M,\ell}m$. For $\sqrt\rho$ use the exponential moment and $(4m)!/c^{4m}$. For the second vector use commutation and contraction outside $Y$. Inside use $n_x^{4m}\le N_Y^{4m}$, commute $N_Y$ through $B_Y$, and use Minkowski for the original joint distribution to bound $\|N_Y\|_{4m}\le C |Y|m$. The support size is bounded in terms of $\ell$. The argument permits subprobability measures.

Take $m=\lceil\log T\rceil$, $\omega_x=e^{-d(x,z)/T}$ for an arbitrary site $z$, so $\sum\omega_x\le CT^2$. Minkowski applied to $D_\omega$ gives

$$
 \|D_\omega^m\xi\|_2\le (C(m^4+m^2T^2))^m\le (C m^2 T^2)^m .
$$

For $\Psi=e^{-iuG}e^{-iwH}\xi$, $|u|,|w|\le T$, $G$ obtained by any fixed deletions from $H$, apply (2) twice on the full torus. In any subset of the radius-$T$ ball at $z$ the sum $W$ of squared occupations satisfies $W\le C D_\omega$. Thus

$$
 \|W^m\Psi\|_2\le (C m^2 T^2)^m .
$$

For any fixed $b>0$ and sufficiently large $T$, taking $D_b$ large gives

$$
 \|(1+W)\mathbf{1}_{\{W>D_b T^2(\log T)^2\}}\Psi\|_2\le T^{-b}.
 \tag{20}
$$

Indeed for a threshold $q\ge1$ the left side is at most $2q^{1-m}\|W^m\Psi\|_2$. This derivation requires neither stationarity nor independence nor any prior tail estimate along the evolution.

### 6.2. The last group and the physical slices

Take $b=p+30$. For a large fixed $D$ set

$$
 v=\left\lceil D T^{1/4}(\log T)^{3/4}\right\rceil,\qquad
 n_3=\left\lfloor T/(24R_2)\right\rfloor,\qquad R_2=144v^3 .
$$

For large $T$, $T/(24R_2)\to\infty$ and $T/v^4\to0$, so $1\le n_3\le v$. We have $R_3\le T/2$ and $R_3+2\le T$. Moreover $t_3=n_3v^2$ and

$$
 E_3=\varepsilon\delta_1\delta_2\delta_3\, n_3 v^7/\log v
 \ge c_* T v^4/\log v
 \ge c_* D^4 T^2(\log T)^2 ,
 \tag{21}
$$

where $c_*>0$ is absolute, using $n_3\ge T/(48R_2)$ and $v\le T$ eventually. Choose $D$ so $c_*D^4\ge D_b$.

For $0<t\le T$ apply (12) to $K=H$, $O_0=A_X$, with $n=\lceil t/t_3\rceil$ and $S_i$ the radius-$i(R_3+2)$ neighborhood of $X$. Then $n\le C v$ by the lower bound on $n_3$. Each crossing edge has distance at least $R_3+2$ from the previous support. In (13) use $R=R_3$. The target edge's radius-$(R_3+1)$ neighborhood $\Theta$ fits in a radius-$T$ ball about either endpoint. For $W=\sum_{x\in\Theta}n_x^2$ and $J$ of (13), (15), (20) and (21) imply

$$
 \|J\Psi\|_2\le e^{-\gamma_3 v}+ C T^{2-b}.
 \tag{22}
$$

On the high-$W$ input use the sector norm $C(1+N_\Theta)^2$ and $(1+N_\Theta)^2\le C T^2(1+W)$ by Cauchy–Schwarz. Explicitly, decompose the high input in local number sectors and sum the squared norm bounds. The high projection commutes with $N_\Theta$. It need not commute with $J$.

Evaluate (13) between the two Hilbert–Schmidt vectors in either order. Moving the outer evolutions to the vectors gives precisely the $\Psi$ of §6.1 on each side. Since $J^*=-J$, use (22) on the left vector for the first product of the inner bracket and on the right for the second. The other operator has norm at most one. This step never estimates a moment after applying $O$ to the physical state.

The final approximant commutes with $B_Y$ if $d(X,Y)>n(R_3+2)$, guaranteed by the hypothesis of (1) for sufficiently large $C_p$ since $n(R_3+2)\le C v T$. The two orders of the desired commutator are exactly the two matrix elements just considered, by cyclicity of the trace. For a coarse count use $C T$ slices, $C_\ell T^4$ edges in the first sum from balls of radius at most $C_\ell T^2$, $C T^2$ edges in the second, and integration area at most $T^2$. Thus the total error is at most

$$
 C_\ell T^9(e^{-\gamma_3 v}+ C T^{2-b})\le T^{-p}
$$

for large $T$. At zero time disjoint supports suffice. On a bounded interval $2\le T\le T_0$ use the estimate at a sufficiently large fixed $T_0$ and increase the distance constant to cover that threshold throughout.

Finally each full finite-volume dynamics is the direct sum of its finite number-sector dynamics. The restricted density operators converge in trace norm. The tested commutator is bounded by two in norm, so (1) passes to the full Fock space. This proves the theorem. $\square$

For example, put $x=d(X,Y)/[(2+t)^{5/4}(\log(2+t))^{3/4}]$. For $x\ge1$ use $T=(2+t)x^{1/2}$. Since $x^{5/8}(1+\log x)^{3/4}=o(x)$, the distance condition holds for all sufficiently large $x$ uniformly in $t$. One may use the profile $2$ below this threshold and $x^{-p/2}$ above it. Its denominator is superlinear. The proof gives no lower bound on signaling.

## Sources and attribution

1. Physics Commons [PC-90206](https://openrsi.foundation/openrsi-physics/commons/p/PC-090206/), [proposal #2178](https://github.com/OpenRSI-Foundation/physics-commons/issues/2178). Model, initial tail and quantifiers.
2. Xinglang Zhang and Zhiqing Cui, [PCR-2617](https://openrsi.foundation/openrsi-physics/commons/r/PCR-2617/), [issue #2617](https://github.com/OpenRSI-Foundation/physics-commons/issues/2617), [fixed full text](https://github.com/DelicateNorman/pc-90206/blob/4558fd97387f4876ed0fd504ab67589562ad5859/submission/proof.md), §§2–4. Their weighted energy, pattern and leakage arguments and localization are adapted here as detailed in §1. Their text is licensed CC BY 4.0.
3. Alexander Elgart and Marius Lemm, [Lieb-Robinson bounds for Bose-Hubbard Hamiltonians via path expansions](https://arxiv.org/pdf/2611.02263), §4, especially (4.10)–(4.11). Localization background.
4. Zhiyuan Wang and Kaden R. A. Hazzard, [Tightening the Lieb-Robinson Bound in Locally-Interacting Systems](https://arxiv.org/pdf/1908.03997), abstract and the coupled-equation method, especially the rotor calculation (87)–(89). Square-root rates in truncated systems are prior motivation. Equations (8)–(11) above handle the particular modified ladders and exceptional layers used here.
5. Tomotaka Kuwahara and Marius Lemm, [Symmetry-Enhanced Lieb–Robinson Bounds for a Class of Bose–Hubbard Type Hamiltonians](https://link.springer.com/article/10.1007/s00023-026-01733-9), Question 1 and Theorem 1.1. Their enhanced bound uses symmetry and strong repulsion.
6. Tomotaka Kuwahara, Tan Van Vu and Keiji Saito, [Effective light cone and digital quantum simulation of interacting bosons](https://arxiv.org/pdf/2206.14736), information propagation and the controlled acceleration protocol.
7. Tomotaka Kuwahara, Marius Lemm and Carla Rubiliani, [A ballistic upper bound on the accumulation of bosonic on-site energies](https://arxiv.org/pdf/2511.07558), Theorem 2.1. Background on energy accumulation.
