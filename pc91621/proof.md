# Binary steering for every finite-dimensional nonclassical pair

## 1. Statement and witness

**Theorem 1.** Let $A,B$ be finite-dimensional real Archimedean order-unit spaces. If neither ordered dual is a lattice, there are a normalized positive bilinear form on $A\times B$ and two binary measurements of total $1_B$ whose conditional states in $A^*$ admit no common positive refinement. The order of the pair is arbitrary.

The proof turns the no-steering assumption into a constraint on two decompositions of a state of $B$. If one decomposition is distinguished by an extreme ray effect with a unique maximizing state, the other test must be deterministic on that state. Applying this constraint at a center of the measured state space and then in a quotient forces a simplex.

Section 6 gives sufficient conditions in infinite dimensions. The unrestricted infinite-dimensional assertion remains open here.

Write $1$ for the relevant order unit. A positive bilinear form $T$ means $T(a,b)\ge 0$ for $a,b\ge 0$. We use the full cone of these forms, with no further tensor constraint. A nonzero such form has $T(1,1)>0$ by the order-unit bounds, so we can divide by this number. Common refinability is invariant under this scaling.

Choose four positive elements of $A$ and two effects of $B$ with

$$
a_0+a_1=a_2+a_3=P,\qquad 0\le e,f\le 1.
$$

Consider the tensor

$$
W=a_1\otimes 1+(a_2-a_1)\otimes e+(a_3-a_1)\otimes f. \tag{1}
$$

For deterministic values $(e,f)=(1,1),(1,0),(0,1),(0,0)$ its four coefficients on $A$ are $a_0,a_2,a_3,a_1$, respectively. Thus if $T(\cdot,e),T(\cdot,1-e)$ and $T(\cdot,f),T(\cdot,1-f)$ have a common refinement $h_{ij}$, indexed by the two bits, then

$$
T(W)=h_{11}(a_0)+h_{10}(a_2)+h_{01}(a_3)+h_{00}(a_1)\ge 0.
$$

Suppose throughout the finite-dimensional proof that steering from $B$ to $A$ is impossible. It follows that every (1) belongs to the cone

$$
\mathcal S=\left\{\sum_j u_j\otimes v_j : u_j\in A_+,\ v_j\in B_+\right\}.
$$

Indeed, this cone is closed. Choose strictly positive functionals on the two proper cones. The convex hull of products of the two resulting compact bases is compact and sits at height one for the product functional. Its cone is $\mathcal S$, whose dual consists of exactly the allowed positive forms. Separation proves the assertion.

The freedom in $P$ concerns only the coefficients testing a proposed refinement on $A$. The two measurements on $B$ already include all runs. If instead they had a common total $b\le q1$, scaling by $1/q$ would leave the common **third** effect $1-b/q$. Scaling $T$ cannot remove it. No step below discards an outcome.

## 2. Two properties of a kite in a cone

In a finite-dimensional proper cone $C$ use the following data, with indices $0,1,2,3$ in that order.

$$
a_i\in C\setminus\{0\},\qquad a_0+a_1=a_2+a_3=P,\qquad
x_i\in C^*,\qquad x_0+x_1=x_2+x_3=H.
$$

Here $C^*$ denotes the positive dual cone. Require $H$ strictly positive, $x_i(a_i)=0$ and at most one $x_i(u)=0$ for any $0\ne u\in C$. We call these **kite data** and write

$$
D=x_2(a_1)-x_0(a_3).
$$

**Lemma 2.** If $C$ is nonsimplicial, the following assertions hold.

1. There are kite data in which the zero face of $x_0$ is precisely the ray of $a_0$.
2. Suppose $D=0$ for every choice of kite data in $C$. Then there is a sequence of kite data with linear functionals $g$ and numbers $\epsilon\to0$ such that, suppressing the sequence index,

$$
g(a_1)=g(a_3)=0,\quad g(a_0)=g(a_2)=1,\quad
g\ge 0\ \text{on each zero face of the }x_i,\quad
g\ge -\epsilon H\ \text{on }C,\quad H(P)=1. \tag{2}
$$

The first assertion comes from the finite kite argument of Aubrun, Lami, Palazuelos and Plávala (ALPP). The second needs a choice of two different bases in its projection step.

**Geometric input.** On a compact base of dimension $N$ take the least face dimension $d_0$ for which a chord from an extreme point to a point in such a face meets the interior. By [ALPP, Proposition 13 and the discussion preceding it](https://arxiv.org/pdf/1911.09663), $d_0\le N-2$ and we can take an exposed singleton $v$ and an exposed face $F$ of dimension $d_0$. Use as base functional the sum of two nonnegative exposing functionals vanishing respectively on the ray through $v$ and on the cone over $F$. Their zero sets are disjoint on the base. On this new base $K$ denote the corresponding point and face again by $v,F$. The first exposing functional restricts to a coordinate $X$ in $[0,1]$ with $X=0$ precisely at $v$ and $X=1$ precisely on $F$. Changing base preserves faces and interior incidence along rays.

As in ALPP Claim 19, for $V=\operatorname{aff}(\{v\}\cup F)$,

$$
K\cap V=\operatorname{conv}(\{v\}\cup F).
$$

Indeed the relative boundary of the right side lies on the boundary of $K$. The lateral segments run from $v$ to proper subfaces of $F$ and cannot meet the interior by minimality of $d_0$. Since $V$ meets the interior, a proper enlargement of this pyramid in the section would put a relative boundary point of the pyramid in the relative interior of the section. This proves the equality, also when $F$ is a point.

Use an affine projection $\pi$ with zero fiber $V$ onto the quotient by its direction space. The body $\pi(K)$ has positive dimension and contains zero in its interior. Base coordinates and the vector-valued projection extend linearly to the span of the cone. In particular $\pi$ vanishes wherever $X$ equals $0$ or $1$ on $K$.

**Tilted projection.** For integer $n>1$ put

$$
L=1-X+nX,\qquad U=1-X+X/n,\qquad Q_L=\{\pi(z)/L(z):z\in K\},\quad Q_U=\{\pi(z)/U(z):z\in K\}.
$$

These are compact convex bodies containing zero in their interiors. They are projections of bases for strictly positive functionals. Let $k$ be the least positive number with $-Q_L\subseteq kQ_U$. Then

$$
k\longrightarrow 0,\qquad n^2 k\longrightarrow\infty. \tag{3}
$$

In fact $Q_L$ shrinks uniformly to zero by compactness and the vanishing of $\pi$ at $X=0$ (split at $X=\eta>0$), while $Q_U$ contains $\pi(K)$ by convexity. Likewise $Q_U/n$ shrinks to zero using $X=1$, while $nQ_L$ contains $\pi(K)$. Apply the inclusion to $-nQ_L\subseteq n^2k(Q_U/n)$.

At contact take a common supporting functional $h$ with

$$
\max_{Q_U}h=1,\qquad \min_{Q_L} h=-k.
$$

For every minimizing point $z$ of $h$ on $Q_L$, the inclusion gives $-z/k\in Q_U$ with $h(-z/k)=1$. Pass to the base $K'$ for $H=kL+U$. On this base use coordinates

$$
R=(kn+1/n)X,\qquad Y=kL+h\circ\pi
$$

with linear extensions understood. Both range in $[0,1]$. In terms of the original base, $Y=(kL+h\circ\pi)/(kL+U)$ after normalization. On the new section $\pi=0$ we have

$$
Y=c+(d-c)R,\qquad c=\frac{k}{k+1},\quad d=\frac{kn}{kn+1/n}.
$$

In particular $0<c<d<1$ and $(c,d)\to(0,1)$. The section remains the pyramid with vertex $v'$ at $R=0$ and base $F'$ at $R=1$.

Choose $w$ minimizing $R$ on the whole face $Y=0$ and put $m=R(w)$. It projects after $L$-normalization to a minimizer on $Q_L$. The supporting relation gives $w'$ on $Y=1$ with $\pi(w')$ a strictly negative multiple of $\pi(w)$. Neither face meets $R=0,1$. Thus for some $s,t\in(0,1)$ and $u\in F'$,

$$
(1-t)w+tw'=(1-s)v'+su,\qquad t=(1-s)c+sd.
$$

Take

$$
(a_0,a_1,a_2,a_3)=(su,(1-s)v',tw',(1-t)w),\qquad
(x_0,x_1,x_2,x_3)=(1-R,R,1-Y,Y)
$$

on $K'$, extending coordinates linearly. These are kite data, since $Y=c,d$ on $R=0,1$. Swapping $0,1$ in both lists gives the first assertion.

**Error bound.** Under the hypothesis in part 2, $x_2(a_1)=x_0(a_3)$ gives $(1-s)(1-c)=(1-t)(1-m)$. Substituting $t=(1-s)c+sd$ gives

$$
(1-t)m=s(1-d). \tag{4}
$$

On $K'$ put $g_0=R-m+(m/c)Y$. This is zero at $v',w$, nonnegative on $Y=0$ by the choice of $w$, positive on $Y=1$ and constant positive on $F'$. It is at least $-m$ everywhere. Divide by $g_0(a_0)=s(1+m(d-c)/c)$ to get $g$. The relation between the $a_i$ gives $g(a_2)=1$. By (4) the required error is

$$
\epsilon=\frac{m}{g_0(a_0)}
=\frac{c(1-d)}{(1-s)c(1-c)+s d(1-d)}
\le\max\left\{\frac{1-d}{1-c},\frac{c}{d}\right\}\longrightarrow 0.
$$

This proves (2).

## 3. Two crossing decompositions

Suppose positive functionals $y_i$ on $B$ and effects $e,f$ satisfy

$$
y_0+y_1=y_2+y_3=\tau,\qquad y_0(1)>0,\qquad
y_0(1-e)=y_1(e)=y_2(1-f)=y_3(f)=0. \tag{5}
$$

We first show under the no-steering assumption that

$$
y_2(e)=y_0(f).
$$

Take any kite data in $A_+$. Following the crossed tensor in [ALPP, supplemental equations (S4)–(S7)](https://ar5iv.labs.arxiv.org/html/2109.04446), set

$$
T=x_0\otimes y_2-x_2\otimes y_2+x_2\otimes y_0+x_1\otimes y_1.
$$

This form is positive. For $u,v\ge 0$ write $X_i=x_i(u)$ and $Y_i=y_i(v)$. Then

$$
T(u,v)=X_0Y_0+X_1Y_1-(X_2-X_0)(Y_2-Y_0)\ge 0,
$$

since the two differences belong to $[-X_0,X_1]$ and $[-Y_0,Y_1]$. Expansion of (1) using (5) gives

$$
T(W)=D(y_2(e)-y_0(f)). \tag{6}
$$

Interchanging the two ordered pairs on $A$ in both lists $a_i,x_i$ changes the sign in (6). Both evaluations must be nonnegative by the assumption, so the original one is zero.

Take a product decomposition $W=\sum_j u_j\otimes v_j$ in $\mathcal S$ and omit zero factors. Each term has $T(u_j,v_j)=0$. For $\tau(v_j)>0$ the two normalized coordinates

$$
\left(\frac{y_0(v_j)}{\tau(v_j)},\frac{y_2(v_j)}{\tau(v_j)}\right)
$$

must be a corner of the unit square. Indeed $T(u_j,v_j)/\tau(v_j)$ is affine in these coordinates with values $X_0,X_2,X_3,X_1$ at $11,10,01,00$. At most one value is zero. Therefore the indicated $x_i$ vanishes on $u_j$ at the corresponding corner.

For clarity, the scalar expansion in (6) uses the convention that $x_i$ kills $a_i$. For the first measurement the two rows after applying $T$ are

$$
y_2(e)x_0+y_3(e)x_2,\qquad y_2(1-e)x_3+y_3(1-e)x_1.
$$

For the second, the first column is $y_0(f)x_0+y_1(f)x_3$. For example, keeping $y_0(f)$ fixed, the coefficient of $y_2(e)$ in (1) paired with $T$ is $(x_0-x_2)(a_2-a_1)=D$. If the cross probabilities agree, the four row terms above already give a refinement in the indicated order and each is killed by its assigned coefficient. These identities also verify (6) algebraically.

To see reciprocity even when all these scalars vanish, apply Lemma 2(1) to the **dual cone** $A_+^*$, interchanging the roles of the two lists. We then have $x_i\in A_+^*$ and $a_i\in A_+$ with the same sum and zero relations, the zero face of $a_0$ precisely the ray through $x_0$, and $x_0(a_2),x_0(a_3)>0$. The calculation through (6), including positivity and the sign change, only used the sums and paired zeros. Thus $T(W)=0$ for these data too. In a common refinement of the displayed rows and columns, each term of the nonnegative sum in Section 1 vanishes. In particular $h_{11}=\lambda x_0$. Evaluating the first row on $a_2$ gives $\lambda=y_2(e)$, since $h_{10}(a_2)=x_2(a_2)=0$. Evaluating the first column on $a_3$ gives $\lambda=y_0(f)$. This proves reciprocity.

We will also use a limiting version. Allow sequences with the sum identity exact, $y_2$ bounded, $y_0(f)=0$, and all four errors on the right of (5) tending to zero. Then

$$
y_2(e)\longrightarrow 0. \tag{7}
$$

Indeed the displayed rows and first column are correct up to errors tending to zero in norm, by the fixed finite formula for $T$. The second column may be obtained by subtraction. Hence (6) holds up to $o(1)$ with fixed kite data, even if the total mass diverges. The sign change gives $T(W)\to0$ for the exposed-ray data. Each of the four nonnegative evaluations of the refinement tends to zero. The first column is bounded, so $h_{11}$ is bounded as well. Along any convergent subsequence of $h_{11}$ and $y_2(e)$, the limit of $h_{11}$ lies on the ray of $x_0$. Evaluating the first column on $a_3$ gives zero in the limit, forcing that multiple to vanish. Evaluating the first row on $a_2$ then gives (7). We did not take a limit of the entire table.

## 4. Extreme effects with a unique maximizer

**Lemma 3.** Still assuming no steering, let (5) hold. Suppose $e$ spans an extreme ray of $B_+$ and has a unique maximizing state $p=y_0/y_0(1)$. Then $f(p)$ is zero or one.

**Proof.** Assume $0<f(p)<1$. By reciprocity both $y_2(e)$ and $y_3(e)$ are strictly positive.

First we force the hypothesis of Lemma 2(2). Take one ordinary kite in $A_+$ and a product decomposition as in Section 3. There is a factor $b=v_j$ with $y_0(b)>0$. Indeed the contraction of $W$ against $y_0$ is $y_0(f)a_0+y_0(1-f)a_2\ne0$. The corner rule gives $y_1(b)=0$, and either $y_2(b)=0$ or $y_3(b)=0$. Consequently

$$
y_2(b)-p(b)y_2(e)\ne 0,
$$

since $y_2(b)$ is either zero or $y_0(b)$ and $y_2(e)=y_0(1) f(p)$.

For $t>0$ replace $e$ in (1) by $e_t=(e+tb)/\max_{S(B)}(e+tb)$, keeping $T$ fixed. Here $S(B)$ is the normalized state space, and elements of $B$ act on it by evaluation. By compactness and uniqueness the maximizers tend to $p$, and the denominator is $1+tp(b)+o(t)$ by bounding the difference quotient between $p(b)$ and the values of $b$ at the maximizers. Thus the derivative at zero is $b'=b-p(b)e$, which vanishes on $y_0,y_1$. For **any** kite in $A_+$ we have $T(W(e,f))=0$. The right derivative of $T(W(e_t,f))$ is $D y_2(b')$ by linearity, since (6) holds algebraically whenever $y_0(e)=y_0(1)$ and $y_1(e)=0$ with $f$ as in (5). Equivalently, $T(\cdot,b')=y_2(b')(x_0-x_2)$ and $(x_0-x_2)(a_2-a_1)=D$. Interchanging the two pairs changes the derivative's sign. Both functions are nonnegative for $t>0$. Hence $D=0$ for every kite.

Now use (2). For each member of the sequence, contract the separable decomposition of (1) with $g$ on $A$. This gives $e=\sum_j g(u_j)v_j$. For $\tau(v_j)>0$ the coefficient is nonnegative by the corner rule. For $\tau(v_j)=0$ the rule gives no information. Move all negative contributions to the left, obtaining

$$
e+z_n=b_{2,n}+b_{3,n},\qquad
b_{i,n}\ge 0,\quad y_i(b_{i,n})=0\quad(i=2,3).
$$

This grouping is possible because each remaining factor is killed by $y_2$ or $y_3$, including the null terms. Importantly,

$$
0\le z_n\le\epsilon_n\sum_j H(u_j)v_j
=\epsilon_n(H\otimes{\rm id})(W)\le\epsilon_n 1.
$$

For the last inequality evaluate at an arbitrary state of $B$. The four values of the affine expression at the square's corners are $H(a_i)\in[0,1]$. Hence $z_n\to0$ in order-unit norm. Pass to a subsequence of the bounded positive terms in finite-dimensional $B$. In the limit $e=b_2+b_3$ and $y_i(b_i)=0$. Extremality makes each $b_i$ proportional to $e$, impossible since both $y_i(e)>0$. This proves the lemma without any faithfulness assumption on $\tau$.

## 5. Finding the crossing on the measured side

We finish the finite-dimensional proof. Let $K=S(B)$ and view $B$ as all affine functions on $K$, with pointwise order. For $\mathcal E=\{e\ge0:\max_K e=1\}$ choose a maximizer $\tau_*$ of

$$
\lambda=\max_{\rho\in K}\min_{e\in\mathcal E} e(\rho).
$$

The set $\mathcal E$ is compact. Interior states give a strictly positive minimum, and boundary states give zero by support, so $\lambda>0$ and $\tau_*$ is interior. In particular $\tau_*\ge\lambda p$ for every state $p$. Call a member of $\mathcal E$ taking value $\lambda$ at $\tau_*$ a contact. A nonconstant normalized effect takes value less than one at an interior state, so $\lambda<1$.

**Each contact has a unique maximizing state under no steering.** Suppose instead that a contact $e$ has distinct maximizers $p,q$. Put

$$
\rho=\lambda(p+q)/2,\qquad \sigma=\tau_*-\rho,\qquad \eta=\lambda(p-q)/2.
$$

Then $\rho,\sigma\ge\pm\eta$, $\rho(1-e)=\sigma(e)=0$ and $\eta(e)=\eta(1)=0$. Choose an effect $f$ with $\eta(f)>0$, and set $t=4\eta(f)$, which is at most one since $\rho,\sigma$ each dominate $\pm\eta$ on $f,1-f$.

Here is the fixed-unit argument, adapted from [Umekawa, Ono and Wen (UOW), Lemmas 4.6 and 5.10](https://arxiv.org/pdf/2612.45218). Take $v\in A_+^*$ and $-v\le u\le v$. For every $a+b=v$ in the positive dual cone form the maps

$$
B\longrightarrow A^*,\qquad
z\longmapsto \rho(z)a+\sigma(z)b\ \pm\eta(z)u
$$

and the other two maps interchanging $\rho,\sigma$. These are positive because the first two terms dominate $|\eta(z)|v$ for $z\ge0$. Take refinements for $e,f$, swap the rows for the interchanged maps and the columns for the minus maps, and add the four tables. Dividing by two gives a refinement of $(a,b)$ and $((v+tu)/2,(v-tu)/2)$, since $\rho(1)+\sigma(1)=1$.

For $\ell\in A$ put $F(v)=\max_{-v\le w\le v}w(\ell)$. The two column differences between rows bound $(a-b)(\ell)$ above by $(F(v+tu)+F(v-tu))/2$. Maximizing over $a,b$ gives $F(v)$ on the left. This contradicts UOW Lemma 4.6(ii), which supplies $\ell,v,u$ with a strictly positive midpoint deficit for every $0<t\le1$ when $A$ is nonclassical. No variable total on $B$ was used.

**A simplex of contact states.** A finite convex combination of contacts equals the constant $\lambda$. Indeed zero lies in the convex hull of their linear parts on the translation space of $K$. Otherwise a direction strictly increases every contact, uniformly by compactness. Nearby effects still increase, and the remaining compact set has a strict gap at $\tau_*$. A small step from the interior point would increase the minimum. Finite convex combination now follows in finite dimensions, and evaluation at $\tau_*$ identifies the constant.

Each contact is a positive combination of normalized extreme rays, by decomposing on a compact base of $B_+$. If the coefficients sum to $a$, evaluation at a maximizing state gives $a\ge1$ while evaluation at $\tau_*$ gives $\lambda\ge a\lambda$. Hence all rays used are contacts. We obtain

$$
1=\sum_j c_j e_j,\qquad c_j>0
$$

with extreme contact rays normalized to maximum one. For any two such effects use (5) with $\tau=\tau_*$, $y_0=\lambda p_i$, $y_2=\lambda p_j$ for their unique maximizers $p_i,p_j$, and the residuals for $y_1,y_3$. Lemma 3 says that $e_j(p_i)$ is either zero or one. The latter occurs precisely for identical maximizing states.

Group terms with the same maximizing state, naming the distinct states $p_1,\ldots,p_k$ and the grouped sums $E_1,\ldots,E_k$. Then

$$
E_i(p_j)=\delta_{ij},\qquad \sum_i E_i=1.
$$

Thus the $p_i$ are affinely independent and $K$ meets their affine span exactly in their simplex. Evaluation at each $p_i$ gives coefficient sum one in each group. Consequently $k\lambda=1$.

**Projecting away the contact simplex.** Let $J$ be the span of the $p_i$ in $B^*$ and $\pi:B^*\to B^*/J$ the quotient map. If $J=B^*$ we already have a simplex. Otherwise $Q=\pi(K)$ is full dimensional in the nonzero quotient and contains zero.

If zero is interior to $Q$, take a chord through zero with endpoints on parallel opposite support planes. For instance, use the contact of the largest $-rQ\subseteq Q$ as in the projection argument above. Lift the endpoints to $u,v\in K$. The supporting functional, normalized to range from zero to one on $Q$ and pulled back to $K$, gives an effect $f$ with $f(u)=1,f(v)=0$ and $0<f(p_i)<1$ for every $i$. For some $0<\alpha<1$ we have

$$
\alpha u+(1-\alpha)v=\sum_i t_i p_i,\qquad t_i\ge0,\quad\sum_i t_i=1.
$$

Pick any $i$ with $t_i>0$ and one extreme contact $e$ from group $i$. Use the common sum above with $y_0=t_i p_i$, $y_2=\alpha u$ and the residuals. This contradicts Lemma 3, including when some other $t_j$ vanish.

If zero is on the **boundary** of $Q$, let $C$ be the closure of the cone over $Q$ and $z=\pi(\tau_*)$. This $z$ is interior to $Q$ because $\tau_*$ is interior to $K$ and subtracting a multiple of $p_1$ puts any representative of a quotient vector in the affine hull of $K$. Among linear forms $l\ge0$ on $Q$ with $\max_Q l=1$, choose one minimizing $l(z)=\gamma$. This set is nonempty by support at zero, and compact by full dimension of $Q$. Thus $\gamma>0$. Choose $x\in K$ with $l(\pi x)=1$. Then

$$
z-\gamma\pi x\in C.
$$

Indeed each nonzero functional in the dual cone can be normalized in the same way, and its value at $z$ is at least $\gamma$ while its value at $\pi x$ is at most one. Use closed-cone separation.

Put $f=l\circ\pi$ on the states. All $f(p_i)=0$. Choose $i$ and a contact $e$ from its group with $e(x)>0$, possible by the positive representation of $1$. Choose $\xi_n\in B_+^*$ with $\pi\xi_n\to z-\gamma\pi x$. Lifting the vanishing quotient error by any fixed linear section gives $r_n\to0$ and real coefficients $a_{j,n}$ such that

$$
\gamma x+\xi_n=\tau_*+r_n+\sum_j a_{j,n}p_j.
$$

Write $a_{j,n}=a^+_{j,n}-a^-_{j,n}$ with nonnegative parts. Choose positive $\delta_n\to0$ with $r_n+\delta_n\tau_*\ge0$ using interiority. For large $n$ use the two decompositions

$$
\begin{aligned}
y_2&=\gamma x,& y_3&=\xi_n+\sum_j a^-_{j,n}p_j,\\
y_0&=((1-\delta_n)\lambda+a^+_{i,n})p_i,&
y_1&=(1-\delta_n)(\tau_*-\lambda p_i)
       +(r_n+\delta_n\tau_*)+\sum_{j\ne i}a^+_{j,n}p_j.
\end{aligned}
$$

They are positive with equal sums. We have $y_0(f)=0$, $y_0(1-e)=0$, $y_1(e)\to0$, $y_2(1-f)=0$ and $y_3(f)\to0$ by the projected limit. But $y_2(e)=\gamma e(x)>0$ contradicts (7). This case was needed because a simplex of contact states need not a priori meet the interior.

The only remaining possibility is that $K$ is a simplex. This contradicts nonclassicality and proves Theorem 1.

## 6. Infinite dimensions

All spaces below are real Archimedean order-unit spaces. We retain nonclassicality on both sides. The unrestricted infinite-dimensional question is **not settled** by Theorem 1. Here are three extensions.

### 6.1. Arbitrary receiver and a measured cone with dense unit orbit

Suppose the orbit of $1_B$ under linear order automorphisms of $B$ is norm dense in the interior of $B_+$. This includes homogeneous cones. Then steering as in the question exists, with a state of rank at most three.

We specify the input from [UOW, Section 5](https://arxiv.org/pdf/2612.45218). Their proof rules out condition $(*)$ on p. 23 for nonclassical pairs. After introducing that condition, the proof from Section 5.4 through the contradiction on p. 50 assumes only absence of generalized steering in **both** directions for all positive forms of rank at most three. Thus some such form has a nonrefinable pair of binary splittings of a positive total, in at least one direction. We use that part of the proof. The entanglement statement by itself would be insufficient.

Here is the conversion to a fixed direction and fixed unit. For any pair of splittings $b_0+b_1=b_2+b_3=b$ and $a_0+a_1=a_2+a_3=P$ write

$$
W(a,b)=a_1\otimes b+(a_2-a_1)\otimes b_0+(a_3-a_1)\otimes b_2 .
$$

This tensor is symmetric under swapping the two lists and flipping the tensor factors. Indeed it expands to $a_1\otimes b_1+a_2\otimes b_0+(a_3-a_1)\otimes b_2$, with $a_3-a_1=a_0-a_2$. For a fixed form $T$, nonrefinability is equivalent to strict negativity on such a tensor for some test list on the receiving side. For completeness, the cone of refinable quadruples is weak-star closed. A converging net of marginals has eventually bounded total mass at the unit, hence its four positive refining entries are eventually norm bounded. A subnet converges weak-star by Banach–Alaoglu. Separating a point outside the cone thus gives row and column coefficients in the predual, with every pairwise sum positive by testing a single occupied cell. Those four sums in order $11,00,10,01$ are the $a_i$ above. Conversely negativity rules out refinement by the calculation in Section 1.

Consequently we may take $B$ as the side carrying the split total $b$, whichever direction supplied the negative pairing. Add a small multiple of $1_B$ to $b$, distributing it equally between the two parts of each split. Negativity persists. For this interior total $b'$ take an automorphic image $v=S1_B$ close enough to $b'$ that adding $(v-b')/2$ to each of the four parts preserves positivity and strict negativity. Pull all four parts back by $S^{-1}$ and replace $T(a,z)$ by $T(a,Sz)$. Now both totals are exactly $1_B$. The value of the witness is unchanged in the pullback, rank does not increase, and normalizing the nonzero form preserves the sign.

### 6.2. Arbitrary receiver and an infinite-dimensional centrally symmetric measured state space

Suppose $S(B)=o+D$ with $D=-D$ and infinite-dimensional affine hull. The conclusion again holds with rank at most three.

Use the real disk system $B_0=\mathbb R\oplus\mathbb R^2$ with cone $t\ge |u|_2$ and unit $(1,0)$. Its normalized state space is the disk. The map $(t,u)\mapsto\left(\begin{smallmatrix}t+u_1&u_2\\u_2&t-u_1\end{smallmatrix}\right)$ identifies the cone with real positive semidefinite matrices, so congruences send the unit to every interior point. Section 6.1 supplies a form and a strictly negative witness for $A,B_0$.

Give the span of $D$ the norm with ball $D$. This is the restriction of the dual norm. Indeed $D$ is closed, symmetric and convex. For $b\in B$ the centered observable $b-o(b)1$ has norm $\sup_{z\in D}|z(b)|$, by the state description of the order-unit norm. Separation from the weak-star compact $D$ by such centered observables proves the ball assertion. By [Dvoretzky's theorem, as stated by Figiel, p. 297](https://www.numdam.org/article/CM_1976__33_3_297_0.pdf), for any $\epsilon>0$ there is a linear $J:\mathbb R^2\to\operatorname{span}D$ with

$$
|u|_2/(1+\epsilon)\le \|Ju\|\le |u|_2.
$$

The map on states $(t,u)\mapsto to+Ju$ is positive and mass preserving. Its transpose restricted to $B$ is a unital positive map $R:B\to B_0$ with $R(b)=(o(b),J^*b)$, identifying Euclidean coordinates with their duals. Every signed observable $(s,u)$ of the disk, $|s|+|u|_2\le1$, can be approximated in the image under $R$ of the signed unit interval of $B$, with error tending to zero as $\epsilon\to0$. Indeed prescribe $Jv\mapsto u\cdot v/(1+\epsilon)$ on the plane, of norm at most $|u|_2$. The restrictions of $b\in B$ of norm at most $|u|_2$ are dense in that dual ball by finite-dimensional separation and the definition of dual norm. Center such a $b$ by subtracting $o(b)1$ (this cannot increase the norm by symmetry), then add $s1$. The same $J$ works for both observables.

Use the two signed observables $2e-1,2f-1$ of the disk witness and convert their approximants back to effects. Composing its form with $R$ on the measured side gives strict negativity for sufficiently good approximations by continuity in the disk coordinates. The form remains normalized.

### 6.3. Transfer from finite cones

The finite result also applies if both of the following conditions hold.

- $A_+^*$ contains a finite-dimensional nonsimplicial face (a face of the cone), or a positive copy of a nonsimplicial finite-dimensional proper cone admitting a positive linear left inverse on $A^*$.
- There is a finite-dimensional linear subspace $E\subset B^*$ with a generating nonsimplicial cone $E\cap B_+^*$ whose base norm from the mass $z\mapsto z(1)$ equals the ambient dual norm on $E$.

In the first condition use the indicated finite cone as the receiving state cone, choosing any strictly positive mass. In the second use $E$ as the measured state space with its given mass, so its effect space is $E^*$. The restrictions of $[-1,1]_B$ are dense in the signed interval of $E^*$ by separation, since their support function on $E$ is exactly the stipulated base norm. Apply Theorem 1, approximate the two effects by restrictions, and keep a strict separating inequality in the finite model. Compose with restriction on the measured side and embed the output states on the receiving side. A refinement in $A^*$ would lie in the face because its entries sum to an element of that face, or would pull back under the positive left inverse. Either contradicts the finite obstruction. Normalize the resulting form.

These hypotheses do not follow here from the failure of the lattice property. In particular, restricting a general measured cone to a finite list of states does not automatically give the required norm equality. The finite proof uses an exposed ray construction, closed finite product cones and an interior maximizing state. We do not assume these features in general infinite dimension.
