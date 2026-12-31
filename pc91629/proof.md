# Quantitative roundness of the dilute planar frog front

## 1. Result and order of limits

Set $L=\log(1/r)$, $W=\log L$, $N=L/r$ and $s=\sqrt N$. All logarithms are natural. Work at sufficiently small $r$. Define

$$
a=\sqrt\pi,\qquad \theta=2a,\qquad d=\frac{\pi^2\theta}{4}.
$$

**Theorem.** In the model of [PC-91629](https://openrsi.foundation/openrsi-physics/commons/p/PC-091629/), uniformly over Euclidean unit vectors $u$,

$$
\frac{s}{\mu_r(u)}=a-\frac{d}{W^2}
   +O\left(\frac{\log W}{W^3}\right).
\tag{1}
$$

In particular,

$$
\sup_{|u|=1}\left|\frac{\mu_r(u)}{\mu_r(e_1)}-1\right|
   =O\left(\frac{\log W}{W^3}\right).
\tag{2}
$$

Here $|\,\cdot\,|$ denotes Euclidean length. The relative speed loss $d/a=\pi^2/2$ multiplying $W^{-2}$ is common to every direction. Equation (2) follows by taking the ratio of the axial and directional speeds in (1).

We use the fixed-density shape theorem in [Fukushima and Kubota, (1.3)–(1.5)](https://arxiv.org/pdf/2602.07763). In units of $s$ lattice spacings and $N$ rounds the deterministic velocity set is

$$
\mathcal V=s\{x\in\mathbb R^2\mid \mu_r(x)\le 1\}.
$$

It is compact and convex. More precisely, for any fixed $\varepsilon>0$ small enough, almost surely at all sufficiently large scaled times $t$ corresponding to integer rounds, the visited sites in scaled coordinates include the scaled lattice points in $(1-\varepsilon)t\mathcal V$ and lie in $(1+\varepsilon)t\mathcal V$. We bound its support $\sup_{x\in\mathcal V}e\cdot x$ in every unit direction $e$ from above and below. By separation, uniform support bounds between two positive constants put $\mathcal V$ between the corresponding concentric disks. This bounds the radial speeds too. All infinite propagation arguments below take place at **fixed** $r$. The estimates used to choose that $r$ are uniform in the direction.

**Relation to earlier claims.** The [DataCite abstract of Zixuan He](https://api.datacite.org/dois/10.5281/zenodo.25258580) already claims roundness and the leading speed $a$. It describes counting first discoveries and repeating finite experiments with a branching Brownian approximation in fresh boxes. These broad ideas therefore precede this work. The [version record](https://zenodo.org/api/records/25258581) is deleted and the manuscript could not be checked. We make no claim to the first proof. The argument below derives (1) independently of that claim. The advance over the public abstract is the explicit second term and the smaller uniform remainder, obtained by controlling strip confinement, disjoint witnesses and depletion quantitatively. A related correction occurs in [Bérard and Gouéré, Theorem 1](https://arxiv.org/pdf/0811.2782) for branching with selection. Frogs have no deterministic population cap. We prove the two bounds directly using the spatial supply of sleepers.

### Why the second term appears

A unit of scaled area contains about $L$ sleepers. Under an exponential tilt close to $\theta$, an excursion of height $H$ costs about $\exp(-\theta H)$. For the upper bound we can afford to sum over all possible local starting frogs if $\theta H$ is just above $W$. For the lower bound a population of order $\exp(\theta H)$, up to polynomial factors in $W$, can use almost fresh sites if $\theta H$ is just below $W$. Inside the strip the exponential growth per scaled time at speed $v$ is controlled by

$$
\pi-v^2-\frac{\pi^2}{4H^2}.
$$

Balancing the two terms at $H=W/\theta$ gives $d$. Sections 2–3 quantify this comparison. Section 4 bounds arbitrarily long fast paths and Section 5 constructs sustained propagation.

## 2. Discrete walks and two segment laws

Start with the origin occupied and active and independent Bernoulli($r$) occupancy elsewhere, one sleeper per occupied site. Each label is its frog's original site. Each label has its own independent simple nearest-neighbor walk, read from age zero upon activation. All active frogs step at each integer round. A sleeper hit in that round takes its first step in the **next** round.

For the upper bound, an admissible path starts at an occupied label and follows its walk from age zero. After a positive number of steps it may switch to a different occupied label at the current site, then follow that walk from age zero, and so on. All labels used are distinct. A switch is permitted only on the **departing walk's first visit** to the site of the new label. There is no test of whether some other walk already visited that site, and no obligation to switch. The terminal point needs no occupancy. Thus adding occupied sites preserves every admissible path. Tracing first activations backwards gives such a path to every actual visit. The $m$-round bounds below also handle a suffix starting at a prescribed age of its first walk, testing first visits only within the suffix.

For the lower bound one can ignore frogs, delay their starts or pause them between steps. In any such schedule, each certified visit has occurred in the original process by the scheduled time. Induct on the steps of the schedule. A label reached by a certified visit has been activated by then, and when the schedule has used its $i$th step, the original process has already used at least $i$ of its steps. Earlier activation does not change the sequence. This comparison is for sites visited **by** a time. It need not hold for the simultaneous positions of the frogs.

Fix a unit projection direction $e$ and its perpendicular $f$. Positions and times below are scaled unless explicitly given as lattice sites or rounds. Put

$$
m=\lfloor N W^{-40}\rfloor,\qquad h=m/N,\qquad
B=\lceil W^{10}m/L\rceil.
$$

A segment lasts exactly $m$ rounds. Thus $h\sim W^{-40}$. All floor errors will be absorbed into bounds valid for sufficiently large $W$.

### 2.1 Range estimates

For a simple walk $S$ let $R_n$ count distinct sites through round $n$, including the start, and let $G_n=\sum_{i=0}^n P(S_i=0)$. The two coordinates $S^{(1)}+S^{(2)}$ and $S^{(1)}-S^{(2)}$ are independent simple sign walks. Hence the return probabilities vanish at odd times and at $2j$ equal $\binom{2j}{j}^2/16^j$. Stirling's formula gives $G_n=\pi^{-1}\log n+O(1)$ for $n\ge2$ and the same binomial representation gives $\sup_z P(S_j=z)\le C/(1+j)$.

Writing $p_i$ for the probability that time $i$ discovers a new site, decomposition at each site's first hit gives $n+1=\sum_{i=0}^n p_iG_{n-i}$. With $b=\lfloor m/L\rfloor$,

$$
\frac{m+1}{G_m}\le E R_m\le\frac{m+b+1}{G_b},\qquad
E R_m^2\le 2(E R_m)^2.
$$

For the last inequality, after a discovery at $i$, a discovery at $j\ge i$ must be new even within the suffix starting at $i$, with conditional probability at most $p_{j-i}$. Since $\log m=L+O(W)$ and $\log b=L+O(W)$,

$$
r E(R_m-1)=\pi h+O(h W/L),\qquad r^2 E R_m^2=O(h^2).
\tag{3}
$$

For any fixed set $A$ of $b_0$ lattice sites with $1\le b_0\le m$, uniformly in the starting point,

$$
E|\{S_0,\ldots,S_m\}\cap A|
 \le \frac{C b_0}{L}\big(1+\log(m/b_0)\big).
\tag{4}
$$

Each distinct site first hit by $m$ contributes in expectation at least $G_m$ visits through $2m$, by the strong Markov property. Sum $\min(1,Cb_0/(j+1))$ to bound these visits from above.

### 2.2 Mean measures

Let $P_m$ denote the law of $S_m/s$. Define two finite measures on displacements.

* $K_+$ counts paths of duration $m$ from a single available frog. Include its own endpoint. Also allow a switch after $i$ steps, $1\le i\le m$, at any discovery other than its starting site. Weight the switch by $r$, then repeat with an independent walk for the remaining rounds. Each choice is counted, including a switch at the final round with zero time left. Only the current piece of walk is used to test a discovery.
* $K_-$ is the expected offspring measure of a branching walk. One child is the parent at its endpoint. On the first $B$ discoveries other than the start, or all of them if fewer, use fresh independent Bernoulli($r$) trials. At the first success add just one child at that discovery site, waiting there until the segment ends. All particles use independent experiments in the next generation.

The upper measure dominates first moments of actual distinct-label paths, including intermediate restrictions at segment boundaries. To see this, sum over chains of switch times and distinct sites. Each new label contributes $r$ and independent increments. With a switch exactly on a boundary, count it on the segment just ended. If a walk continues, its suffix has independent increments. Relax distinctness **after** this factorization, still assigning a fresh walk and weight to every new label, and test discovery only since the last switch or segment boundary. This gives iterates of $K_+$. The same argument works starting at a fixed age of a specified occupied frog with no further use of that label after switching. For this suffix bound one may condition on the prescribed frog's own prefix and on its occupancy. After translating by its current position, the bound is uniform in that prefix. Other labels are still independent. We will only sum such unconditional or fixed-prefix estimates over a deterministic list of possible starting labels and ages.

For either sign let $M_\pm(z)=\int e^{z\cdot x}K_\pm(dx)$. Uniformly for bounded vectors $z$,

$$
\log M_\pm(z)=h\left(\pi+\frac{|z|^2}{4}+O(W^{-10})\right).
\tag{5}
$$

Here and below constants in $O(\cdot)$ can depend on a fixed bound for $|z|$. We give details, including the tail bounds needed later. Write $U=\max_{i\le m}|S_i|/s$. The exponential maximal inequality for the two sign walks gives $P(U>b)\le C\exp(-c b^2/h)$, by optimizing the exponential parameter using $\cosh t\le e^{t^2/2}$. In particular $E\exp(C_0 U/\sqrt h)$ is bounded for each fixed $C_0$.

By (3) and Cauchy–Schwarz, $r E[R_m\exp(C_0 U/\sqrt h)]\le C h$. For paths with $k$ switches, bounding each piece by a full segment gives a bound $C(Ch)^k$ for their total mass weighted by the exponential of $C_0/\sqrt h$ times the sum of piece maxima. Indeed each nonfinal piece has at most $R_m$ choices, and the last piece has no switch. This also bounds the expected sum of exponential maxima over all possible **partial** paths within one segment, counting each switch history once and taking a supremum over its final walk duration. In particular the no-switch part is $P_m$ and

$$
\int \exp(C_0 |x|/\sqrt h)\,(K_\pm-P_m)(dx)\le C h.
\tag{6}
$$

For $K_+$ the one-switch mass is exactly $r E(R_m-1)$, and two or more switches contribute $O(h^2)$. For $K_-$ the loss relative to $r E(R_m-1)$ is at most $r E R_m^2/B+r^2 E R_m^2=O(hW^{-10}+h^2)$. Tilting the extra mass by bounded $z$ changes it by $O(h^{3/2})$ by (6). Finally the no-switch transform is $[(\cosh(z_1/s)+\cosh(z_2/s))/2]^m$. Its logarithm is $h|z|^2/4+O(h/N)$. This proves (5).

## 3. Tilt and strip estimates

Take $v=a+O(W^{-2})$, $q=2v$, and a moving longitudinal coordinate $X=e\cdot x-vt$ (an additive origin is arbitrary). Let $Y=f\cdot x$. For either kernel, normalize $e^{q e\cdot x}K_\pm(dx)/M_\pm(qe)$ to a probability law, and take independent increments of this law, subtracting $vh$ in the longitudinal coordinate. Write $\widehat P$ for this centered-frame walk. For $n$ segments, $t=nh$, the mean path measure in moving coordinates is

$$
 e^{\gamma t-q(X_n-X_0)}\,d\widehat P,\qquad
 \gamma=h^{-1}\log M_\pm(qe)-qv=\pi-v^2+O(W^{-10}).
\tag{7}
$$

This follows by multiplying the one-step measures. In particular it holds for restrictions on all segment endpoints.

### 3.1 A comparison on polynomial time intervals

The walk under $\widehat P$ up to time $3W^4$ can be coupled to a planar Brownian motion of covariance $tI/2$ starting at the same point, with probability of error at most $\exp(-W^3)$. On success, the positions at every mesh point differ by less than $1/10$, and the Brownian oscillation within any mesh interval is less than $1/10$.

Here is a direct verification, to fix both the precision and lattice convention.

1. By (6) the tilted law before subtracting $vh$ is a mixture of the tilted $P_m$ and an extra part of probability $O(h)$. Generate independent primary increments even when replaced. In at most $4W^4/h$ steps, more than $W^5$ replacements have probability at most $(C/W)^{\lfloor W^5\rfloor}$ by the binomial bound. By the maximal inequality and (6), the probability that any primary or used replacement exceeds $W^{-10}$ in norm is at most $C(W^4/h)\exp(-cW^{10})$. On the complementary events the accumulated change is at most $2W^{-5}$.
2. For $z=qe$, the tilted sign sums $S^{(1)}_m\pm S^{(2)}_m$ have independent signs in each coordinate with tilts $\alpha_\pm=(z_1\pm z_2)/(2s)$. Each sum can be coupled to a normal of mean $m\alpha_\pm$ and variance $m$, rounded to the nearest integer of parity $m$, with mismatch probability $O(m^{-1/4})$. Indeed, on $|k|\le m^{1/2+1/16}$ of that parity, Stirling's formula gives the untilted probability
   $2(2\pi m)^{-1/2}\exp(-k^2/(2m))(1+O(m^{-3/4}))$
   by bounding $k^4/m^3+k^2/m^2+1/m$. Multiply by $\exp(\alpha_\pm k-m\log\cosh\alpha_\pm)$, using $m\alpha_\pm^4=O(1/m)$. The corresponding normal mass on $[k-1,k+1]$ agrees to relative error $O(m^{-1/4})$ by the density ratio there. The omitted tails are $O(\exp(-c m^{1/8}))$ by exponential bounds, since $m|\alpha_\pm|=O(\sqrt m)$. This proves the coupling by matching common masses.
3. Inverting the sign coordinates and dividing by $s$ gives, before rounding, covariance $hI/2$ and mean $hz/2=vhe$. Subtracting the drift gives Brownian increments. The total rounding error is $O(W^4/(hs))$ and the total mismatch probability is $O(W^4 m^{-1/4}/h)$. Both are smaller than $\exp(-2W^3)$ for large $W$. Fill in the Brownian path between mesh points with its conditional law. The reflection bound and a union bound give oscillation failure probability $O((W^4/h)\exp(-c/h))$. The bounds sum to less than $\exp(-W^3)$.

The comparison is only for the tilted **mean measure**. No independent Brownian approximation of all actual frogs is assumed.

### 3.2 Consequences

For a Brownian coordinate of variance $t/2$ killed upon leaving $(0,b)$, the density is

$$
\frac{2}{b}\sum_{k\ge1}\sin(k\pi x/b)\sin(k\pi y/b)
            \exp(-k^2\pi^2 t/(4b^2)).
\tag{8}
$$

Indeed the sine basis diagonalizes the zero-boundary heat equation with generator $\frac14\partial_x^2$, giving (8) first on smooth compactly supported test functions and then by approximation. Its integral is bounded above by $C\exp(-\pi^2 t/(4b^2))$, by summing absolute values for $t\ge b^2$ and using probability at most one otherwise. As $t/b^2\to\infty$ the first term dominates uniformly in the interior by $|\sin(kz)|\le k\sin z$ for $0<z<\pi$.

For any longitudinal interval of length $b\asymp W$, the probability under $\widehat P$ of staying inside at all mesh points up to $t\le 3W^4$ is bounded by

$$
 C\exp\left(-\frac{\pi^2 t}{4(b+2)^2}\right).
\tag{9}
$$

Enlarge the interval by one at either end and use the coupling. The failure probability is absorbed even at the largest time.

For the lower bound take $T=h\lfloor W^3/h\rfloor$, $D=\sqrt T$ and $H\asymp W$. Use the rectangle $(0,H)\times(-10D,10D)$, starting in

$$
 I\times[-D,D],\qquad I=[H-3,H-2].
$$

For either sign, the probability of remaining in the rectangle at mesh points and ending in $I\times(\pm 3D+[-D,D])$ is at least

$$
 c H^{-3}\exp\left(-\frac{\pi^2 T}{4(H-1)^2}\right).
\tag{10}
$$

Use the Brownian interval $(1/2,H-1/2)$ with final longitudinal coordinate in the middle half of $I$. Each first sine factor in (8) is at least $c/H$. In the transverse coordinate use $(-9D,9D)$ and the middle half of the target. After scaling by $D$, this probability is uniformly positive. For example the free density at time one on the target is at least $\pi^{-1/2}e^{-4.5^2}$, and the two reflected densities for boundary hits are each at most $\pi^{-1/2}e^{-13.5^2}$. Independence and the coupling prove (10).

We will use widths and velocities of the form

$$
 H=\frac{W+b\log W}{\theta},\qquad
 v=a-\frac d{W^2}+c_0 d\,\frac{\log W}{W^3}.
$$

For any fixed $b,c_0$ and bounded $\ell$, (7) gives

$$
 \gamma-\frac{\pi^2}{4(H+\ell)^2}
 =(2b-c_0)\theta d\,\frac{\log W}{W^3}+O(W^{-3}).
\tag{11}
$$

Here $\theta d=\pi^3$. In particular a fixed change of strip width has lower order than the logarithmic margin.

## 4. Upper speed bound

In this section take $b=1000$, $c_0=2001$ in (11), $T=h\lfloor W^4/h\rfloor$, and $F=H+10$. Work first in the unconditioned product of site variables, empty with probability $1-r$ and otherwise marked by the site's walk. Conditioning the origin to be occupied costs at most $1/r$ in probability bounds.

### 4.1 Local fast excursions

A cell is a translate of $[0,1)^2$ by an integer vector in scaled coordinates. It contains at most $C N$ sites and hence at most $C L$ occupied sites in expectation. We use the following two bounds.

**Locality.** For paths from any occupied label in one cell, the probability of reaching displacement at least $R$ in norm at any time up to $t$ is at most

$$
 C L(1+t/h)\exp(C(t+1)-c R).
\tag{12}
$$

Use the four signed coordinate projections with tilt one, (5) at each completed segment and the exponential maximum bound in Section 2.2 on one last partial segment. Sum over the possible numbers of completed segments and starting labels. This applies to distinct-label paths with first-visit switches, without testing occupancy at their endpoints.

**Excursion.** The probability that one such path has centered displacement $e\cdot(x_t-x_0)-vt\ge H+1$ at some time $t\le 2T+1$ is at most $W^{-800}$ for all sufficiently large $W$.

To prove this, (12) lets us restrict the whole path to distance $C_1 T$ from the starting cell, with exceptional probability at most $\exp(-T)$, by fixing $C_1$ large. There are $O(NT^2)$ possible frog labels there. For each occupied label, look at age intervals of $m$ rounds beginning at multiples of $m$ up to scaled age $2T+1$. Except with probability at most $C L T^2(1+T/h)\exp(-c/h)$, the oscillation of the centered projection on every such interval is less than one. This follows from the walk maximal bound, including the deterministic drift $vh$.

For a path as in the assertion take a minimum of its centered projection up to the indicated endpoint, over integer rounds. Use the outgoing walk at this minimum, and go back to the start of its current age interval. This is still on that walk since its activation. Relative to this mesh start the centered suffix stays above or at $-1$ and reaches at least $H$. Up to the first crossing of $H$, its complete mesh intervals have endpoints in $[-1,H]$, with the crossing itself allowed at the end of the last partial interval. We have reduced a minimum at an arbitrary round to a union over only $O(1+T/h)$ deterministic ages per label.

For a **fixed** occupied label and fixed mesh age, ignore the past and count all such suffixes, forbidding reuse of its label. For $k$ full segments before the crossing segment, (7), (9) and the partial-segment bound show that the probability is at most

$$
 C e^{-qH}\exp\left[\left(\gamma-\frac{\pi^2}{4(H+3)^2}\right)kh\right]
 \le C e^{-qH}.
$$

Indeed for centered height $x$ after $k$ segments the last crossing costs at most $C e^{-q(H-x)}$ by the exponential maximum bound, canceling the tilt factor $e^{-qx}$. The exponent is negative by (11). This argument sums over deterministic starting labels and ages, without asserting independence at a selected minimum. The resulting bound apart from the two exceptions is

$$
 C L T^2(1+T/h)^2 e^{-qH}
 \le C W^{96-1000}\exp(o(1)),
\tag{13}
$$

because $qH=W+1000\log W+o(1)$. This proves the excursion estimate.

### 4.2 Product bound for pieces with disjoint labels

An event in finitely many marked sites is increasing here if adding occupied sites with arbitrary marks preserves it. A witness is a subset of occupied sites whose marks alone suffice. For two such events $A,B$, write $A\circ B$ for existence of disjoint witnesses. For $r\le 1/2$,

$$
 P(A\circ B)\le P(A)P(B).
\tag{14}
$$

For completeness, induct on the number of sites, the case of zero sites being immediate. Use subscript $0$ for the last site empty and $z$ for a fixed mark there. The empty section is $A_0\circ B_0$. The marked section lies in the union of $A_z\circ B_0$ and $A_0\circ B_z$, whose intersection contains $A_0\circ B_0$. Thus, with $a_i=P(A_i)$, $b_i=P(B_i)$ and averaging over a mark, induction bounds the probability by

$$
 (1-2r)a_0b_0+r E_z(a_z b_0+a_0 b_z).
$$

The difference from the desired product is the nonnegative quantity $r^2(E_z a_z-a_0)(E_z b_z-b_0)$, with the product larger. Iteration proves the bound for multiple disjoint witnesses, since a union of witnesses certifies the preceding disjoint occurrence. The events below with bounded times involve finitely many sites by the step bound. Marks may be truncated at the same time horizon.

### 4.3 Cutting a path at switches

Within a piece measure time and displacement from its own start. Call a switch a cut if its time is at least $T$ **or** its centered displacement is at least $F$. Starting from an actual ancestry, end the piece at the first such switch, then reset. In the last piece there may be no cut.

For cells with index difference $z\in\mathbb Z^2$ and time bin $[j,j+1)$, $j\ge0$ an integer, let $P_{zj}$ be the supremum over starting cells of the following probability. There exists a path from some occupied label in the cell to the indicated terminal cell in this bin, with distinct labels, first-visit switches, and every internal switch having time less than $T$ and centered displacement less than $F$. Its endpoint satisfies the cut criterion, but **we require no terminal mark**. Let $Q_{zj}$ use the same conditions without the endpoint criterion. These witness events use just the walks followed in the piece. In particular a frog taken over at a cut belongs to the next witness only. Any actual path has a decomposition into disjoint witnesses of these types. The cells are kept in fixed lattice axes and the projected displacement differs from $e\cdot z$ by at most $\sqrt2$.

Put $y=e\cdot z-vj$, $\lambda=1/W$ and $v'=v+1000\log W/W^3$. We claim

$$
 \sum_{z,j} e^{\lambda(e\cdot z-v' j)}P_{zj}=o(1),
 \qquad
 \sum_{z,j} e^{\lambda(e\cdot z-v' j)}Q_{zj}<\infty .
\tag{15}
$$

Here the second assertion is for each sufficiently small fixed $r$. We verify all tails since a piece can end with a very long single walk.

* For $|z|>R_0(T+j)$ with $R_0$ large, (12) with $t=j+1$ gives a summable bound after weighting, tending to zero in total. In fact the prefactor $L(1+(j+1)/h)$ and the time exponent are absorbed by half the spatial exponent. For nearer cells we may also discard paths leaving the ball of radius $R_0(T+j)$ about their starting point. Enlarging $R_0$ if needed, the exceptional probability from (12) times the weight is at most $\exp(-c' (T+j))$ since $\lambda\to0$. There are $O((T+j)^2)$ near cells per bin.
* In the ball, the final uninterrupted walk starts before $T$ at centered displacement below $F$, including the case of the initial walk. Its age at the endpoint is at least $(j-T)_+$ in scaled units, and its own centered gain is at least $y-F-4$. For a single walk $\exp(e\cdot S_i/s-(v-1)i/N)$ is a nonnegative supermartingale for large $W$, by the one-step transform and $v-1>1/4+o(1)$. The maximal inequality and a union bound over occupied labels in this ball therefore give the bound
  $C L(T+j)^2\exp(F+4-y-(j-T)_+)$.
  This uses the walk from its birth, with no sum over birth times. For $j>2T$ and $y\ge-j/4$, the weighted bound decays exponentially in $j$ since $j-T\ge j/2$ and $W+F=o(T)$. For $j>2T$ and $y<-j/4$ use probability one and weight at most $\exp(-j/(4W))$. Both tails sum to $o(1)$. For $j\le 2T$ and $y>10W$, the same single-walk bound after weighting gives total $o(1)$ since $F<W$ eventually.
* It remains to consider $j\le2T$, near cells and $y\le10W$. There are $O(W^{12})$ terms of weight at most $e^{10}$. For $P_{zj}$, if the endpoint has centered gain at least $F$, apply (13) with its exceptions. Otherwise $j\ge T-1$, so the weight is at most $\exp(10-1000(T-1)\log W/W^4)$. Both contributions vanish. For $Q_{zj}$ this region is finite.

This proves (15). In particular counting unrestricted early pieces repeatedly would be invalid. The endpoint criterion is what makes the first sum small.

For any visit to $x$ at time $t$ in scaled units, the successive cell differences $z_i$ telescope to the final cell index, since the initial index is zero. This index differs from $x$ by at most $\sqrt2$ in norm, and $\sum_i j_i\le t$. In particular,

$$
 \sum_i (e\cdot z_i-v'j_i)\ge e\cdot x-v't-\sqrt2.
$$

For a fixed list of cell and bin increments, (14) bounds the probability of the required disjoint witnesses by the product of their respective bounds. Summing with (15) over any number of complete pieces and one final piece shows that the probability of **any** visit with $e\cdot x-v't\ge b_*$ is at most

$$
 \frac{e^{-\lambda(b_*-\sqrt2)}}{r}
 \frac{\sum_{z,j}e^{\lambda(e\cdot z-v'j)}Q_{zj}}
 {1-\sum_{z,j}e^{\lambda(e\cdot z-v'j)}P_{zj}}.
$$

A piece of zero final duration may be included. Taking $b_*\to\infty$ at fixed density gives almost surely a finite upper bound on centered progress. The inner inclusion of the fixed-density shape theorem now implies $\sup_{x\in\mathcal V} e\cdot x\le v'$.

## 5. Lower speed bound

Now take $b=-10000$, $c_0=-20001$ in (11), $T=h\lfloor W^3/h\rfloor$, $D=\sqrt T$, and use the rectangle and the intervals of (10). Let $n=T/h$. Thus $n\le 2W^{43}$. All tests inside the rectangle are at segment boundaries. The internal walk of a segment can leave and return.

### 5.1 An ideal experiment

Run independent $K_-$ branching experiments as defined in Section 2.2, killing children outside the moving rectangle. For one starting particle at longitudinal coordinate $x$, (7), (9) and (11) give, uniformly over $0\le k\le n$,

$$
 E_x\sum_{\text{alive at }k} e^{q(X_k-H)}
       \le C W^{40} e^{q(x-H)}.
\tag{16}
$$

Indeed $2b-c_0=1$ and the maximal exponential factor over this time interval is at most $\exp((\pi^3+o(1))\log W)$, with $\pi^3<40$. The bound holds for every transverse start in the rectangle. With a start in $I\times[-D,D]$, the expected count $Z$ in **either specified** target from (10) at generation $n$ satisfies

$$
 E Z\ge W^{20},\qquad E Z^2\le W^{170}.
\tag{17}
$$

For the mean use (7) and (10). The endpoint tilt factor is bounded below by a positive constant and the mean is at least $W^{\pi^3-3+o(1)}$ by (11). For the second moment, the expected target count from a particle at any generation is at most $C W^{40} e^{q(x-H)}$ by (16), since in the target $X\ge H-3$. For ordered distinct target pairs split at their last common parent. Given its children, the two subtrees are independent. There are at most two children. Bound one child's expected count by $C W^{40}$ and the other by $C W^{40}$ times its weight. Summing over the children of all parents of that generation and applying (16) gives at most $C W^{120}$ per generation. Adding identical pairs and summing over the $n$ possible split generations gives (17), since $120+43<170$.

Start with $K=\lceil W^{300}\rceil$ particles anywhere in the starting region, with independent future increments. Chebyshev's inequality and (17) show that with probability $1-o(1)$ each target gets at least $2K$ particles. The expected total population summed over all generations is at most

$$
 C K(n+1) W^{40} e^{qH}
 \le C L W^{300+43+40-10000}.
\tag{18}
$$

This uses $qH=W-10000\log W+o(1)$ and each live particle has weight at least $e^{-qH}$. Therefore a limit of $J=\lfloor L/W^{3000}\rfloor$ processed particles per experiment is exceeded with probability $o(1)$.

### 5.2 Reusing the actual field

The following implementation preserves the original independent occupation field. It will be used repeatedly. A seed is a distinct labelled frog with a path prefix already certified by the delayed schedule, and no steps of its remaining path revealed. Positions of different seeds may coincide. Every site whose occupancy was inspected is marked as used, even if found empty or if its frog was discarded. Previously uninspected sites still have independent Bernoulli($r$) variables. The word “used” refers only to this exploration. A walk may have crossed an uninspected site, and the original process may even have activated a frog there. The exploration observes neither that activation nor its consequences. The delayed comparison in Section 2 applies to the full field after these partial revelations.

Process one parent at a time in generation order. Stop the experiment with failure before processing more than $J$ parents. Draw the parent's next $m$ steps from its unused sequence. If its maximum displacement from the start of this segment exceeds one, discard both potential children and inspect no sites. Otherwise take the list of at most $B$ distinct candidate sites of Section 2.2. At uninspected sites use their actual occupation variables and mark them used. At previously used sites give the **ideal** process independent auxiliary Bernoulli($r$) variables. The first success produces an actual new child only if it was at an uninspected site. If it was an auxiliary success, lose that child without seeking a replacement. The continuing parent is kept subject to the rectangle test. One can inspect the full list even after a success.

For the coupling, use independent auxiliary variables for all descendants of lost children and for the remaining ideal forest if the cap stops the actual test. For a segment with excessive displacement, also generate the ideal birth trials from independent auxiliary variables. At every real parent the conditional ideal trial has the required independent law, because all sites in its list are distinct and the path is drawn before inspecting that list. New labels come only from previously uninspected sites. Their walk sequences are fresh, as are the remaining increments of a continuing parent. The part of the ideal forest not used for real trials reveals no further field variables. This constructs exactly the independent ideal forest in Section 5.1, even conditional on incoming seed positions and the exploration history.

Suppose that before any parent is processed, the number of previously inspected sites in its possible query region is at most

$$
 m W^{-2980}.
\tag{19}
$$

We verify this deterministic budget in Section 5.3. Conditional on the history before drawing the segment, (4) bounds the probability of an auxiliary success on the list by

$$
 C r\, m W^{-2980}(1+\log W)/L\le C h W^{-2970}.
\tag{20}
$$

Indeed one can count all old sites hit and use the union bound with success probability $r$. The function $b_0(1+\log(m/b_0))$ increases up to $m$. No assumption about the spatial distribution of the inspected sites is used.

Write $w(x)=e^{q(x-H)}$. When the displacement maximum is at most one, a lost child has weight at most $C w(x)$ for a parent at $x$. When it exceeds one the expected sum of lost weights is at most $C w(x)\exp(-c/h)$ by the same maximal bound as in Section 2.2, including the exponential weight of the displacement. Thus the expected weight of children first lost here, conditional on the pre-segment history, is at most $C h W^{-2970} w(x)$. By (16), expected descendants in a specified final target per such child are at most $C W^{40}$ times its weight. Summing over the processed subset of the ideal forest using (16) once more, the expected number of target particles lost through these deletions before any cap stop is bounded by

$$
 C K n h W^{80-2970}=o(1).
\tag{21}
$$

This counts descendants of first losses, with their independent completions, and excludes losses due solely to stopping at the cap. The latter event has probability $o(1)$ by (18). Consequently, **uniformly in the incoming history** subject to (19), the real test supplies $K$ fresh seeds in each target with probability $1-o(1)$.

### 5.3 An unbounded sequence of tests

Index tests by $(i,j)$ with $i\ge0$, $|j|\le i$ and $i+j$ even. In coordinates $(e\cdot x,f\cdot x)$ the moving rectangle of test $(i,j)$ at local time $t$ is

$$
 (v(iT+t),v(iT+t)+H)
 \ \times\ (3jD-10D,3jD+10D),\qquad 0\le t\le T .
$$

Translate the whole system longitudinally by $-(H-5/2)$ so that the initial seed rectangle is centered at the origin. The two target regions are exactly the starting regions of $(i+1,j\pm1)$. Explore reachable tests by increasing $i$, once each, choosing the first supplied group when there is a choice. Only one group per successor is reserved, and the two target regions are disjoint. Unneeded particles are set aside permanently. This prevents any walk suffix from being explored twice. Reaching the same site with several different labels creates no additional sleeper.

For initialization, in the original law condition on the initial frog walking $K$ steps along the positive first lattice axis and all $K$ successive sites being occupied. This has strictly positive probability at fixed density. The sites lie inside the starting region for large $W$ since $K/s\to0$. Hold these frogs until round $K$ and start the tests then, leaving the original frog aside. This exposes at most $K+1$ initial sites.

All inspections in a test are within distance one of the union of its rectangles, including failed tests. Only a bounded number of such enlarged regions intersect any one of them. Longitudinally $H+2=o(T)$ and $v$ stays bounded away from zero, and transversely the centers are $3D$ apart with half-width $10D+1$. Hence the previous inspections relevant at any step number at most

$$
 K+1+C J B \le m W^{-2980}
$$

for large $W$, since $B\le 2W^{10}m/L$. This includes earlier parents of the current test. The calculation proves (19) for an arbitrarily long exploration. It is important that the cap is on actual inspections and that long segment excursions do not query the field.

### 5.4 Survival and the shape theorem

For fixed sufficiently small $r$, each reached test has conditional probability at least $p$ of supplying both successors, where $p$ can be taken arbitrarily close to one as $r$ decreases. This dominates independent oriented site percolation from one seed. Explicitly, if the conditional probability is $p_i$, retain a successful test with independent additional probability $p/p_i$. The retained indicators have conditional probability $p$ given all earlier tests. Assign independent Bernoulli($p$) indicators to unreached sites. Exploring only retained successes gives the independent comparison.

Here is an elementary survival argument. In coordinates $((i+j)/2,(i-j)/2)$ the arrows point east and north. If the origin is open but its reachable open cluster is finite, take the union of unit squares centered on that cluster. Orient their boundaries counterclockwise, canceling shared edges. There is a boundary circuit enclosing the origin, since the total winding number about the origin is one. Indeed the remaining directed edges have balanced degrees and can be split into simple circuits. The cluster square is on the left of each directed edge. For a circuit of length $\ell$, half its edges have outward (right) neighbor east or north, by balance of the two pairs of opposite directions. Those neighbors must be closed, and at least $\ell/4$ are distinct. There are at most $(2\ell+3)^2 4^\ell$ candidate circuits enclosing the origin, counting starting vertices and step choices. Thus the probability of extinction is at most

$$
 1-p+\sum_{\ell\ge4}(2\ell+3)^2 4^\ell(1-p)^{\ell/4},
$$

which is less than one for $p$ close enough to one.

With positive probability, therefore, for arbitrarily large $i$ a certified visit with projected position $viT+O(H)$ occurs by scaled time $K/N+iT$. All these times come from integer rounds, and the delayed schedule certifies visits in the original system by those times. The outer inclusion of the fixed-density shape theorem forces $\sup_{x\in\mathcal V}e\cdot x\ge v$, since the support is deterministic. This reasoning uses positive probability only at each fixed density. It requires no uniform lower bound for the initialization probability.

## 6. Conclusion

Sections 4 and 5 give, in every unit direction, support between

$$
 a-\frac d{W^2}-20001d\,\frac{\log W}{W^3}
 \quad\text{and}\quad
 a-\frac d{W^2}+(2001d+1000)\frac{\log W}{W^3}
$$

for sufficiently large $W$. All estimates were uniform, and each inequality concerns a deterministic set, so no uncountable intersection of random events is needed. The disk inclusions in Section 1 prove (1) and (2). The logarithmic remainder is an upper bound on possible anisotropy. This argument does not identify its optimal order or a nonzero directional term.
