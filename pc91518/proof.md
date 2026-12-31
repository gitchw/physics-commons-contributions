# Three-qubit exchange with a squared logarithmic lower bound and an upper bound of order δ⁻⁴ log(1/δ)

## Result and scope

Write $m(\delta)$ for the minimum in [PC-91518](https://openrsi.foundation/openrsi-physics/commons/p/PC-091518/).

**Theorem.** There are absolute $c,C>0$ such that for all sufficiently small $\delta>0$,

$$
 c\ln^2(1/\delta)\ \le\ m(\delta)\ \le\
 C\delta^{-4}\ln(1/\delta).
$$

The lower bound allows arbitrary pure generators of fixed finite local dimensions, which may grow as $\delta$ decreases. The upper bound uses one list of three-qubit pure states, including states with a product factor. For each pure three-qubit target the intermediate counts are nonnegative integers of order at most $n$. Both maps are deterministic LOCC with vanishing trace distance on the entire required output. The second map uses the ideal intermediate product with exactly the counts of the first. No entanglement is supplied separately. We take $n\to\infty$ at fixed target and loss. The exact growth order remains open.

[Qian, PCR-15562][Q] established finiteness and the bounds $c\ln(1/\delta)$ and $C\delta^{-12}\ln(1/\delta)$. We use the same formation obstruction and some of the same protocols. Part I replaces single-interval interpolation with a scaling limit and a Fourier dimension estimate. Part II replaces nearest-state exchange by splitting pairs across grid points and reduces the cost at a weak cut in the sparse regime. [Li's proposal][P] specifies the loss for the question of [Douglas and Mghirbi, §12][DM].

## I. A lower bound from many scales

### 1. What the two conversions imply

Fix a common list at loss $\delta$ and suppose it works for every target. Use the phase-record states of [Gu, Wang and Qiu][G],

$$
 \chi_p=\sqrt{1-p}\,\Phi^+_{AB}|0\rangle_C+
 \sqrt p\,\Phi^-_{AB}|1\rangle_C,\qquad
 \Phi^\pm=(|00\rangle\pm |11\rangle)/\sqrt2,\quad 0<p<1/2.
$$

For **any finite** choice of $N$ distinct parameters $p_j$, take a common subsequence so all counts divided by $b_n=\lfloor(1-\delta)n\rfloor$ converge. Form the real $m\times N$ matrix $R$ of these limiting columns. For each real vector $\alpha$ in its kernel,

$$
 \left|\sum_j\alpha_j w_{p_j}(s)\right|
 \le \frac{3\delta}{1-\delta}\|\alpha\|_1,\qquad 0\le s\le1. \tag{1}
$$

Here $w_p(s)=h_2(p)+b_p(s)$ is the profile in [G, (S323)–(S326)], with binary entropy $h_2$ in bits and intercept $b_p$ from (S165). We recall why this applies to the **whole** kernel. The first conversion bounds the cut entropy spent per recovered copy by the input cut entropy divided by $1-\delta$. Indeed, refine LOCC to a pure-state ensemble on the output systems by measuring local garbage. Average pure cut entropy cannot increase. Mean squared overlap with the ideal pure output tends to one, hence the mean pure trace distance tends to zero. Entropy continuity on each reduced system gives $o(n)$ mean entropy error since the log dimensions are $O(n)$ for this fixed list. Equivalently one can use entanglement of formation. This proves the comparison even with mixed channel outputs.

As in [P] and [Q, §5], the reverse map is one-way formation from a product of pure generators. The hypotheses of [G] allow separable channels (hence LOCC), limiting nonnegative rates and joint error with liminf below one. Here the error vanishes. The convergence following [G, (S307)] explicitly includes diverging subsequences. Alternatively, make the selected $b_n$ strictly increasing by further thinning. Fill missing output lengths $l$ with counts rounded from $l$ times the limiting rates and any constant product-output channel. This keeps the limiting rates and the required liminf, so Theorem S1 applies directly. Each total cut waste $L_j$ of (S323) is between zero and $3\delta/(1-\delta)$.

For clarity, (S324) compares the intercept for a generator column with that for its target in the presence of any fixed spectator rates, with error between zero and the column's waste, scaled by its multiplicity. For $R\alpha^+=R\alpha^-$ apply this comparison one column at a time to each representation of the common supply. Heterogeneous additivity for the witnesses (S170) gives two sums of profiles, each below the same supply intercept by at most $\sum_j\alpha_j^\pm L_j$. Subtraction gives (1). This is precisely the argument of (S325)–(S326), which only needs the displayed dependence, regardless of $N$. It makes no additivity assumption on arbitrary generators. For complex $\alpha$ a factor two on the right suffices by taking real and imaginary parts.

An independent way to see the direction of these comparisons is to apply [G, (S310)–(S312)] to both legs. With $r_j$ column $j$ padded by zeros, $e_j$ the corresponding target coordinate in the combined species space and $B_s$ the full intercept (S311), one gets

$$
 B_s(x+\lambda e_j)\le B_s(x+\lambda r_j)
 \le B_s(x+\lambda e_j/(1-\delta))\qquad(\lambda\ge0).
$$

Here $x$ is any nonnegative spectator vector. Append spectators unchanged, scale by joint homogeneity and use $n/b_n\to1/(1-\delta)$ on the first leg. For each nonnegative $v$ substitute column by column and apply (S312), (S170) to the pure witness products. Thus $B_s(Rv)$ lies between $\sum v_j w_{p_j}(s)$ and that sum divided by $1-\delta$. Comparing the two signs of the dependence again gives (1), even with constant one since $0\le w_p(s)\le w_p(1)=1$ by the intercept infimum over nonnegative budgets. The spectators here test a monotonicity inequality. They are never supplied to an exchange protocol.

### 2. A uniform profile limit

Put $\xi=1-2p$, $u>2$, $s=1-2/u$, $\nu=u/(u-1)$ and $X=u(1-\xi)=2up$. As in [Q, §5] consider

$$
 D_u(\xi)=\frac{u\ln 2}{2}\big(1-w_p(s)\big).
$$

We use natural logs in Part I. Since $w_p(1)=1$, (1) implies for $\delta<1/2$

$$
 \left|\sum_j\alpha_jD_u(1-2p_j)\right|
 \le C_0 u\delta\|\alpha\|_1 \quad (R\alpha=0). \tag{2}
$$

By [G, (S146), (S165)] this $D_u$ is the maximum over $0<z<1$ of

$$
 u\ln(1+z)-(u-1)\ln(1+z^\nu)-X\operatorname{artanh} z .
$$

Indeed the derivative has the sign of $(\xi-z)-(1-\xi z)z^{\nu-1}$. Its unique change from positive to negative occurs at the root in (S146), giving exactly (S165) after the entropy offset in $w_p$.

Define

$$
 \phi(X)=\sup_{0<z<1}\left\{H\left(\frac z{1+z}\right)-X\operatorname{artanh}z\right\},\qquad
 H(q)=-q\ln q-(1-q)\ln(1-q).
$$

Then, uniformly in the entire parameter range,

$$
 |D_u(\xi)-\phi(X)|\le C_1/u,\qquad
 \tfrac15 e^{-2X}\le\phi(X)\le e^{-X}\quad(X>0). \tag{3}
$$

For the approximation put $f(a)=\ln(1+z^a)$. On $a\ge1$, $0\le f''(a)\le z(\ln z)^2\le4/e^2$. Taylor expansion at one gives $u f(1)-(u-1) f(\nu)=f(1)-f'(1)+O(1/u)$, with $f(1)-f'(1)=H(z/(1+z))$. Take suprema. In the upper estimate use $\operatorname{artanh}z\ge q=z/(1+z)$ and maximize $H(q)-Xq$ to obtain $\ln(1+e^{-X})$. For the lower estimate take $z=e^{-2X}/4$. Then $H(q)=\ln(1+z)+q\ln(1/z)\ge(4z/5)(1+2X)$ and $\operatorname{artanh}z\le16z/15$. This proves (3). In particular this limit also handles $\xi$ approaching one, outside the fixed interval in [Q].

### 3. A frequency interval with enough weight

Let $g(v)=e^v\phi(e^v)$, so $0\le g(v)\le e^v e^{-e^v}$. Use the Fourier convention $\widehat g(t)=\int g(v)e^{-itv}\,dv$. The Mellin integral

$$
 M(s)=\int_0^\infty X^{s-1}\phi(X)\,dX,\qquad \Re s>0
$$

is holomorphic by (3), and $M(1+it)=\widehat g(-t)$. We prove that some absolute $A$ works for all $T\ge 2$ on a subset $E\subset I=[T/4,T/2]$ of measure at least $|I|/2$,

$$
 |\widehat g(t)|\ge e^{-AT}\quad(t\in E). \tag{4}
$$

This allows zeros elsewhere. On the right half of the unit disk consider

$$
 F(z)=T^{-Tz}M(1+Tz).
$$

It is holomorphic on a neighborhood of the closed half-disk. If $a=T\Re z\in[0,T]$, then

$$
 |F(z)|\le\int_0^\infty (X/T)^a e^{-X}\,dX\le 2 e^{C_2 T}.
$$

In fact the maximum of $(X/T)^a e^{-X/2}$ is $(2a/(eT))^a\le1$ for $a>0$, also bounded by one at $a=0$. Thus one may take $C_2=0$. At $z=1/2$ integrate over $[T,T+1]$ in the lower bound of (3) to get $F(1/2)\ge e^{-2(T+1)}/5\ge e^{-C_3T}$ with $C_3=4$. Take $C_4=1$ so $|F|\le e^{C_4T}$. The boundary average of $C_4T-\ln|F|$ with respect to harmonic measure from $1/2$ is at most $(C_4+C_3)T$ by the sub-mean inequality for $\ln|F|$. One can first truncate $\ln|F|$ from below by a large negative constant and then take the monotone limit.

Here is the measure comparison explicitly. The map $z\mapsto 1/z-z$ takes the half-disk conformally onto the right half-plane, sending $1/2$ to $3/2$. The two possible inverse roots have product $-1$, and exactly one has modulus below one and positive real part for each point in that half-plane. The boundary density there is $(3/2)/[\pi((3/2)^2+y^2)]$ at $iy$, by the disk mean-value formula after a Möbius map. On $z=i\tau$ for $1/4\le\tau\le1/2$, $y=-(1/\tau+\tau)$ and $dy/d\tau=\tau^{-2}-1$. Thus the pulled-back density is at least $1/16$. The integral of $C_4T-\ln|F(i\tau)|$ against $d\tau$ on this segment is at most $80T$. Since $|F(i\tau)|=|M(1+iT\tau)|$, at least half the segment has $\ln|M|\ge-AT$ with $A=640$ by the average bound. Reality of $g$ proves (4).

### 4. Counting usable directions

Choose $K>2A+2$ after $A$, and let

$$
 T=\frac{\ln(1/\delta)}{8(K+1)},\quad h=\frac{8\pi}{T},\quad
 N=\lfloor T/h\rfloor,\quad x_j=KT+jh,\quad 2p_j=e^{-x_j}\quad (0\le j<N).
$$

For sufficiently small loss these are admissible distinct witnesses with $KT\le x_j<(K+1)T$. Write $\alpha_j=e^{-x_j}\beta_j$. Impose $R\alpha=0$, which has complex codimension at most $m$ in the $\beta$ variables. For $f_\beta(y)=\sum_j\beta_j g(y-x_j)$, (2)–(3) with $u=e^y$ give on $J=[KT/2,2(K+1)T]$

$$
 |f_\beta(y)|=\left|e^y\sum_j\alpha_j\phi(2e^yp_j)\right|
 \le C_5(1+\delta e^{2y})e^{-KT}\|\beta\|_1
 \le 2C_5e^{-KT}\|\beta\|_1 .
$$

To the left of $J$, each translate is bounded by $e^{y-KT}$. To the right, $y-x_j\ge(K+1)T$ and (3) gives integrated tail at most $\exp(-e^{(K+1)T})$ per translate by substituting $X=e^{y-x_j}$. Consequently

$$
 \sup_t|\widehat f_\beta(t)|\le \|f_\beta\|_1
 \le C_K(1+T)e^{-KT/2}\sqrt N\|\beta\|_2 . \tag{5}
$$

Put $P_\beta(t)=\sum_j\beta_j e^{-itx_j}$. Over $I$ the exponentials are orthonormal for normalized Lebesgue measure since $h|I|=2\pi$. The form $|I|^{-1}\int_E |P_\beta|^2$ therefore has eigenvalues in $[0,1]$ and trace $N|E|/|I|\ge N/2$. At least $N/3$ eigenvalues are at least $1/4$. If $m<N/3$, their span meets the scaled kernel in a unit vector. For this vector $\widehat f_\beta=\widehat g P_\beta$ has supremum at least $e^{-AT}/2$ by (4). This contradicts (5) for $K>2A+2$ and large $T$. Hence $m\ge N/3=\Omega(\ln^2(1/\delta))$.

## II. A smaller common list

### 5. Resources, rates and coordinates

In Part II logs and entropies are in bits. Write $h_2$ for binary entropy. Order the parties by $S_A\ge S_B\ge S_C$, and include all label permutations in the list. We use the following conventions throughout.

- A Bell pair on a link has the other laboratory in a fixed pure state. Every quantum transfer below means teleportation paid for with Bell pairs. A known i.i.d. system of entropy $S$ can be sent at any fixed rate above $S$, preserving a purification, by encoding the typical eigenstrings and allowing a failure space of vanishing weight. The typical projector acts as the identity on a subspace of probability tending to one, so the joint trace error tends to zero. The same argument works in any specified basis using the entropy of its diagonal.
- All costs are achievable with arbitrarily small positive rate slack. All yields allow arbitrarily small downward slack. Set lengths and supplies in advance, return fixed outputs of the right size on any detected shortage, and discard all local work registers. At fixed target and loss we use finitely many stages. Each can be analyzed on its ideal input, with errors added by trace-distance contraction. In particular, an ideal failure probability tending to zero suffices. No success conditioning is part of either channel.

Use [Q, §1] for the easy cases. If $S_A=0$, the empty product suffices. If $S_C=0<S_A$, ordinary pure bipartite concentration and dilution work with a Bell rate strictly between $(1-\delta)S_A$ and $S_A$. Concentration follows by measuring Schmidt types and converting the typical uniform ranks to fixed smaller ranks, with vanishing failure probability. Dilution follows from compressed teleportation. If $0<S_C\le\delta S_A/4$, merge $B$ into $A$ with reference $C$. The cost $S(AB)-S(A)=S_C-S_A$ is strictly negative, so [state merging, Theorem 2][M] yields $S_A-S_C$ pairs on $AB$ and a purification of $C$ at $A$ using LOCC alone. Concentrate the latter to $S_C$ pairs on $AC$. Both yields strictly exceed the respective costs $(1-\delta)S_B,(1-\delta)S_C$ of preparing $b_n$ copies at $A$ and sending the remote systems. Choose intermediate Bell rates strictly between and round down.

In the remaining case

$$
 S_C>\delta S_A/4>0. \tag{6}
$$

As in [Q], reserve $\lfloor\delta n/4\rfloor$ input copies. On disjoint halves distill Bell pairs on $AB$ and $AC$ with the other laboratory assisting. This is the tripartite pure i.i.d. setting of [Smolin, Verstraete and Winter, Theorem 1][S], with smaller endpoint entropy $S_i$ for $Ai$, $i=B,C$. Thus $\lfloor\delta n S_i/12\rfloor$ pairs per link are available with vanishing joint error. We budget **separately** on each link. Keep $\lfloor\delta n S_i/30\rfloor$ explicitly in the intermediate product for the reverse protocol. Costs strictly below $\delta S_i/40$ per original copy in each direction fit, including slack and rounding for large $n$, since $1/30+1/40<1/12$ and $1/40<1/30$.

Use [Q, §2] to choose local zeros maximizing product overlap, with positive vacuum coefficient. Varying one factor kills the single excitations. Solving for three local phases makes the three weight-two amplitudes nonnegative, with arbitrary phase equations for zeros. Write

$$
 U(x)=\sqrt{1-P}\,|000\rangle+x_1|110\rangle+x_2|101\rangle
       +x_3|011\rangle+(x_4+i x_5)|111\rangle,\quad
 P=|x|^2,\quad t=P-x_1^2.
$$

Here $x\in\mathbb R^5$ and $P\le7/8$ by the largest coefficient in a product basis. In particular $t$ is the probability of a one at $C$. Put $L(v)=\log(2/v)$. We need

$$
 S_B\asymp S_A\asymp P L(P),\qquad S_C\asymp tL(t). \tag{7}
$$

Indeed the joint probability of the three dominant local eigenvectors is at least one minus the sum of the smaller eigenvalues, so their sum is at least $P$ by maximality of the vacuum. Thus $S_A\ge h_2(P/3)$ and $S_B\ge S_A/2$ by subadditivity. Local one probabilities are at most $P$, giving the upper estimate by dephasing (use the trivial one-bit bound when $P\ge1/2$). For $C$ the two conditional vectors on $AB$ have squared norms $1-t,t$. The second has no vacuum component. Their Gram determinant is at least $(1-P)t\ge t/8$, so the smaller eigenvalue is at least $t/8$ and at most $t$. This proves (7).

With $D=\log(2/\delta)$ and $w=t/P$, (6)–(7) imply

$$
 w\big(1+\log(1/w)/L(P)\big)\ge c_6\delta,\qquad
 w\ge c_7\delta/D,\qquad L(t)-L(P)=O(D). \tag{8}
$$

For the second assertion use $L(P)\ge1$ and $w(1+\log(1/w))=O(\sqrt w)$ first to get $\log(1/w)=O(D)$, then substitute back. In particular $w\gtrsim\delta$ when $L(P)\ge D$ or when $L(t)$ exceeds a sufficiently large constant times $D$. Constants in comparisons are absolute.

### 6. Splitting a midpoint at quadratic cost up to a logarithm

Work on $|x|^2\le15/16$ where the first two derivatives of $U$ are bounded. For $x,x\pm d$ in this ball, $a=|d|$ sufficiently small, we can exchange

$$
 U(x)\otimes U(x)
 \quad\longleftrightarrow\quad
 U(x+d)\otimes U(x-d) \tag{9}
$$

on many i.i.d. pairs at cost $O(a^2\log(2/a))$ per pair on each link in **either** direction. Take cost zero at $a=0$.

Here are two primitives from the small-rotation method of [Q, §4], based on [Cirac et al.][CDKL]. We spell them out in fixed dimension. A coherent control $\sqrt{1-z}|000\rangle+e^{i\theta}\sqrt z|111\rangle$ and a controlled global unitary on the data of one pair can be implemented at rate $O(h_2(z)+z)$ for $0<z\le1/2$. Prepare the controls at $A$ and distribute the remote shares by compression. Each remote party swaps its two data qubits into a blank message on the active branch only. The marginal message has entropy at most $h_2(z)+2z$ by the entropy bound for a mixture. Send it to $A$, apply the unitary on the active branch and send back at the same bound, then undo the swaps. A retained control distinguishes the branches throughout, so this does not require measuring the branch.

To rotate one known pure state to another at ray angle $\beta$, align phases and take $H_0$ equal to Pauli $Y$ in the real rotation basis of their plane and identity outside. A control with amplitudes $\cos b,-i\sin b$ applying $H_0$ followed by local $X$ measurements implements $\exp(\pm i b H_0)$ with equiprobable signs, by parity. Start at $b=\beta$ and double after each wrong sign until the next correction is at least $1/2$, then use full teleportation to the hub and back for that correction. The final fraction is $O(\beta)$. The sum of the earlier rates is bounded by

$$
 C\sum_{j\ge0,\,2^j\beta<1/2}2^{-j}(2^j\beta)^2\log(2/(2^j\beta))
 =O(\beta)
$$

by summing backwards from the last angle. No operation is needed at coincidence. Each stage on ideal surviving copies has the same input, with independent sign outcomes. The population concentrates about its fixed fraction, so a small count slack and a fallback channel justify these rates with joint error tending to zero.

Now let $V=U(x+d)\otimes U(x-d)$ and let $W$ swap the two **whole** copies, a product of local swaps. Decompose

$$
 V=\sqrt{1-q}\,S+\sqrt q\,A_-,\qquad
 q=\|(I-W)V/2\|^2,
$$

where the unit vectors are the normalized projections in the even and odd sectors, omitting the odd term if zero. Taylor expansion gives $q=O(a^2)$ and $\|S-U(x)^{\otimes 2}\|=O(a^2)$, since the linear term $U'(x)d\otimes U(x)-U(x)\otimes U'(x)d$ is odd. Thus the rotation to or from $S$ costs $O(a^2)$.

If $q=0$, then $V=S$ and the next two operations can be skipped.

**From $S$ to $V$.** Use the first primitive with $z=q$, zero phase and any unitary carrying $S$ to $A_-$. After measuring the three controls in the $X$ basis the sign on the odd component is known. Correct a minus sign by $W$. This costs $O(h_2(q)+q)$.

**From $V$ to $S$.** On $l$ pairs the joint swap sectors have the distribution of independent Bernoulli bits of parameter $q$. Obtain linear checks of this string over the binary field. For each check use one GHZ made from one pair on each hub link. Control the selected local swaps at each party, measure the controls in the $X$ basis and retain the parity. The data Kraus operator for a detailed outcome is proportional to $I\pm\prod_{i\in J}W_i$ for the selected set $J$, so this measures just the check. Measuring individual local swaps instead would reveal excess information.

For any $\epsilon>0$ take a typical set of probability tending to one, with size at most $2^{l(h_2(q)+\epsilon)}$ and weight at most $l(q+\epsilon)$. With $\lceil l(h_2(q)+2\epsilon)\rceil$ independent uniform binary checks, the chance for a given typical string to collide with another typical string is at most $2^{-l\epsilon}$ by a union bound. Fix checks with vanishing average decoding error. To justify the quantum use, before the checks project conceptually onto the span of typical sector strings unique among typical strings for their syndrome. The normalized projection differs in trace distance by $o(1)$. On that input the checks isolate a single string, hence a product of pure even and odd factors. Replace the odd pairs by fresh $S$ prepared at $A$ and teleported at two ebits per link per replacement. Use a fixed fallback if decoding fails or a count is exceeded. Contractivity removes the conceptual projection. Taking arbitrarily small rate slack gives $O(h_2(q)+q)$, proving (9).

### 7. From exact midpoints to a finite grid

In a coordinate cell of side $a$ contained in the above ball, exchange copies of any interior point for a product of vertex states of the same total count, with cost $O(a^2\log(2/a))$ per input on each link in each direction. Faces work as well. Here and below, a vertex means the state $U$ evaluated there.

For one coordinate in an interval, choose the nearer endpoint and reflect it in the current value to obtain a second point still in the interval. Split pairs by (9) with those children. At least half the population now has that coordinate on the grid. Continue on the unresolved half for $r$ levels with $2^{-r}\le a^2$. Move any residual population to the nearest endpoint by outright replacement, costing at most one ebit per remote party per state in either direction. The sum of populations at splitting levels is at most twice the initial population. Repeat for each of five coordinates, keeping previously settled coordinates unchanged. Reverse the entire schedule in reverse order using the same pair counts. All auxiliary interior states occur inside the protocols only.

For example, take the initial population to be the largest multiple of $2^{5r}$ at most $(1-\delta/2)n$. Then no splitting needs fractional copies. This population fits after the reserve and exceeds $b_n$ for large $n$. Reverse the entire population and discard excess output. For each fixed point and loss the depth is finite, and every nonempty group of positive fraction grows without bound. Thus the pair cost applies with any desired total slack. This construction specifies the intermediate integers before any measurements.

### 8. Counting cells by the weak coordinate

Fix a sufficiently large absolute $K_0$ as specified in §9. First cover

$$
 L(P)\le K_0 D/\delta .
$$

By (8) there are $O(D/\delta)$ bands $s/2<t\le s$, $s=2^{-j}$, $j\ge0$. Write $J=L(s)=1+j$. Use an axis-parallel lattice of step

$$
 a=\gamma\sqrt{\frac{\delta s J}{J+D}}
$$

with a sufficiently small fixed $\gamma>0$, and list all vertices of cells meeting the required set in that band. The cells fit inside $|x|^2\le15/16$ for small loss by the fixed margin from $7/8$. Vertices need only be valid pure states. By §7, $\log(2/a)=O(J+D+\log(1/\gamma))$ gives cost at most a constant times $\gamma^2(1+\log(1/\gamma))\delta s J$ per copy. Since $S_C\asymp sJ$, choose $\gamma$ small enough for both link budgets in §5, with strict slack.

Four coordinates lie in $[-\sqrt s,\sqrt s]$. The remaining coordinate satisfies $|x_1|\le\sqrt P\le C\sqrt{sD/\delta}$ by (8). For $J$ above a sufficiently large constant times $D$ this improves to $C\sqrt{s/\delta}$. Thus in such a band the number of vertices is at most

$$
 O\left((1+\sqrt{s}/a)^4(1+\sqrt{s/\delta}/a)\right)=O(\delta^{-3}).
$$

In each of the other $O(D)$ bands the first four factors together cost $O((D/\delta)^2)$ and the last costs $O(D/\delta)$. The total is

$$
 O(\delta^{-4}D+\delta^{-3}D^4)=O(\delta^{-4}D).
$$

There is no dependence of the grid on $n$. The Bell factors for the reverse map are counted in addition to the scheduled vertex copies.

### 9. Very small nonvacuum probability

Suppose $L(P)>K_0 D/\delta$, so $w\gtrsim\delta$ by (8). We adapt [Q, §3]. The change that matters is to **omit the AB-only flag at C**, using a separate cost estimate for the two destinations. This allows a shorter range of bands in §8.

Let $B_0$ be a power of two with $r=B_0P\in(\delta^3/2,\delta^3]$ and $\ell=\log B_0$. Such a power exists in this regime and is fixed before $n$ grows. An event is a nonvacuum letter of $U(x)$, with unconditional probabilities $P_j$ for the four patterns $110,101,011,111$. On a block of $B_0$ letters the global flag distinguishes vacuum, one event of each type, and a bad block with at least two events.

**Extraction.** Each laboratory measures its count of ones capped at two. These three counts determine the flag because every two event supports intersect. In the single-event case the position is in uniform superposition on the occupied parties, giving $\ell$ Bell pairs for an edge or $\ell$ GHZ states for the triple, by binary indexing. The single-event probabilities are

$$
 q_j=B_0 P_j(1-P)^{B_0-1}.
$$

Use full blocks from the unreserved input. For each positive type take $\lfloor(1-\delta/2)n q_j\ell/B_0\rfloor$ factors as main counts. The available extraction rate, chosen rate and mean reverse requirement per original input are respectively $1-\delta/4$, $1-\delta/2$ and $1-\delta$ times $q_j\ell/B_0$, up to rounding. The strict gaps cover fluctuations as well as rounding to $\lceil b_n/B_0\rceil$ ideal blocks in the inverse construction. Zero types require no factors. A shortage is negligible by concentration. Add the explicit Bell reserves of §5, combining counts if the same type is used twice.

**Coherent preparation.** We detail the cost of making many independent blocks. Let $Z$ be the number of events in a block and $b=\Pr(Z\ge2)$. Then $b\le r^2/2$ and $\mathbb E[Z\,1_{Z\ge2}]\le r^2$ by the second factorial moment.

1. At $A$ prepare the coherent global flag with amplitudes the branch norms, including the single-event phases. The normalized bad state carries its own phases. Send $B$ a coherent copy of the flag. Send $C$ the label that identifies the three single types involving $C$ and the bad type, with one common blank for vacuum and the single $AB$ type. The probability of a nonblank label at $C$ is at most $rw+b$. At $B$ the nonvacuum probability is at most $r$. These are copies of orthogonal labels made by reversible local gates. Compress and teleport them.
2. Use the flags in local controlled permutations, inserting the shared position registers for single types. In particular the data at $C$ remain in the vacuum for both cases merged into its blank label. The position bits are mapped locally into strings with a single one at the specified position, an isometry that can reset the source register. Each participant can compute all the positions of its own type in the sequence of blocks. Supply slightly above typical counts from the main factors. For the bad slots prepare independent normalized bad states at $A$, send their remote systems by compression and use the same insertion procedure. Omit this step for a zero bad probability.
3. More explicitly, for $l$ blocks use upper counts rounded up from the means plus $l^{2/3}$ for positive probabilities, discarding any fixed excess beyond them before starting. The joint window of deviations at most $l^{2/3}$ has probability tending to one. On that window there are only $O(l^{2/3})$ unused registers per type. Pack them with blank padding into fixed buffers and teleport the remote buffers to $A$. Using its coherent flag string, $A$ unprepares all unused pure states, including those originally shared only by the outer parties. Reset local counters by reversing their computation. Buffer costs are $o(l)$ since $B_0$ is fixed. The window may be tested by a single typical-versus-failure projection at the hub with negligible disturbance.
4. Return the two remote flag registers by compression and undo their copies at $A$. To erase the global flag, coherently compute the three capped counts from the prepared data, send the remote counts to $A$, erase the flag by the function of the counts, return the counts and undo the local computations. On ideal data the probability of a nonzero count is at most $r$ at $B$ and $B_0t=rw$ at $C$. The data are never measured in this preparation. All compression estimates may use the unrestricted ideal state before the negligible typical truncation.

The label and count costs per block are $O(rD)$ at $B$ and $O(rwD)$ at $C$, including returns. Indeed a finite-alphabet control nonblank with probability at most $v$ costs $O(v\log(2/v))$ for small $v$, $b=O(r^2)=O(rw)$, and $\log(2/(rw))=O(D)$. For the bad state the weighted entropy at either remote party is $O(r^2\log(2B_0))$. Dephase in the local string basis and bound its entropy by that of the global classical string conditioned on $Z\ge2$. Encoding $Z$ costs at most $\log(B_0+1)$ and for $Z=k$ there are at most $(4B_0)^k$ strings. Multiply by $b$ and use the factorial moment estimates.

Thus per original copy the reverse costs, up to arbitrarily small slack, are bounded respectively by

$$
 C_8 P[D+r L(P)],\qquad C_8 P[wD+r L(P)] .
$$

Divide by $S_B$ and $S_C$ using (7). Both ratios are bounded by $C_9[D/L(P)+r/w]$, at most $C_9\delta/K_0+O(\delta^2)$. Choose $K_0$ sufficiently large and then $\delta$ sufficiently small to fit §5. Discard the extra letters from the last prepared block. This case uses only the three Bell links and GHZ, independently of $B_0$.

### 10. Closing the construction

Take the union of the grids, the three Bell types and GHZ, including party permutations. The union has the size claimed in §8 up to an absolute factor. The chosen case and all counts may depend on the target. At fixed target and loss, rounding to integer counts and complete blocks changes the specified rates by $o(1)$. Discard any inputs outside the allocated populations. For the finitely many small lengths before a construction fits, one can use zero counts and fixed local fallback outputs. Every use of a shared control or teleportation is paid from the input reserve or from the explicitly included reverse Bell pairs. Only listed factors occur in the ideal intermediate state, and both full-output errors tend to zero. Larger losses follow by discarding recovered copies, consistent with the finiteness theorem of [Q].

## References

- [P] Xiaotian Li, [proposal #15276][P], including the conversion-to-waste argument.
- [Q] Qingyun Qian, [PCR-15562](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15562/), [issue #15562](https://github.com/OpenRSI-Foundation/physics-commons/issues/15562), [full proof at 48e75df1][Q]. We use §§1–4 for parts of the construction and §5 as the starting point of the converse.
- [DM] S. Douglas and N. Mghirbi, [Pure three-qubit entanglement already needs infinitely many currencies][DM], §12. Background only.
- [G] J. Gu, C. Wang and X. Qiu, [No Finite Reversible Entanglement-Generating Set for Three-Qubit Pure States][G], supplementary Theorem S1 and equations (S146), (S165), (S170), (S305)–(S312), (S323)–(S327).
- [S] J. A. Smolin, F. Verstraete and A. Winter, [Entanglement of assistance and multipartite state distillation][S], Theorem 1.
- [M] M. Horodecki, J. Oppenheim and A. Winter, [Quantum state merging and negative information][M], Eq. (3), Theorem 2 and §IV near (35). The v1 text at Theorem 2 reverses the entropy difference in Eq. (3). We use the operational cost verified in §IV, initial minus final Bell entanglement, $S(\text{sender,receiver})-S(\text{receiver})$, as in the negative-cost protocol.
- [CDKL] J. I. Cirac, W. Dür, B. Kraus and M. Lewenstein, [Entangling operations and their implementation using a small amount of entanglement][CDKL], especially the correction probabilities near (12). The controlled tripartite version used here is from [Q].

[P]: https://github.com/OpenRSI-Foundation/physics-commons/issues/15276
[Q]: https://github.com/QingyunQian/OpenProblemHunter/blob/48e75df17c2499f63a829d6d89e3be473412a735/problems/quantum-information/PC-091518-finite-approximate-entanglement-currencies/submission/solution.md
[DM]: https://arxiv.org/html/2612.23769
[G]: https://arxiv.org/html/2612.22293
[S]: https://arxiv.org/pdf/quant-ph/0505038
[M]: https://arxiv.org/pdf/quant-ph/0512247
[CDKL]: https://arxiv.org/pdf/quant-ph/0007057
