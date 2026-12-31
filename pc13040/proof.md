# A return-matrix bound for gaps in minimizing twist orbits

This is a partial result for [Physics Commons PC-13040](https://openrsi.foundation/openrsi-physics/commons/p/PC-013040/). The extra hypothesis concerns the variation of one entry of the return derivative around the minimizing orbit. It does not assume that an invariant set is a curve, that it has a tangent, or that the rotation is Diophantine.

## 1. Statement

Use the cylinder coordinates $(x,r)$, with $x$ of period one, and a fixed lift $F$ of a real-analytic exact area-preserving positive twist diffeomorphism. We use the global twist convention, so that at fixed $x$ the new angle increases diffeomorphically from $-\infty$ to $+\infty$ as $r$ increases. This includes the standard map. Equivalently for the proof, use a diagonally periodic generating function $S(x,X)$ on the plane with $S_{12}<0$ and

$$
F(x,-S_1(x,X))=(X,S_2(x,X)).
$$

Indeed exactness gives the primitive of $r'\,dX-r\,dx$ in the coordinates $(x,X)$, and $-S_{12}=1/\partial_r X$. Only $C^4$ regularity of $S$ on bounded displacement strips is used.

Fix a compact interval of rotation numbers. For any reduced $p/q$ in that interval, $q\ge3$, choose any orbit minimizing the periodic action with $x_{i+q}=x_i+p$. Write $z_i=(x_i,r_i)$ and define

$$
M_i=DF^q(z_i),\qquad B_i=(M_i)_{12},\qquad
R=(2-\operatorname{tr} M_i)/4,\qquad
\lambda=q^{-1}\operatorname{arcosh}(1+2|R|).
$$

The trace is independent of $i$. We will see that $B_i>0$ and $R\le0$. Put

$$
K=\frac{\max_{0\le i<q} B_i}{\min_{0\le i<q} B_i},
\qquad \epsilon=q^{-1}+\lambda .
$$

Let $G$ be the largest circular spacing between consecutive projected orbit points in **angular order**, including the wrap-around spacing.

**Theorem.** A constant $C$ depending only on the map, lift and rotation interval gives

$$
\boxed{\displaystyle G\le \epsilon\,\exp(C K^{3/2}).} \tag{1}
$$

Consequently, for any irrational $\omega$ and its continued-fraction convergents $p_j/q_j$, suppose the selected minimizing orbits satisfy the problem's condition $\limsup_j |R_j|^{1/q_j}\le1$. An essential invariant curve of rotation number $\omega$ exists if, along some subsequence,

$$
K_j=o\!\left((\log(1/\epsilon_j))^{2/3}\right). \tag{2}
$$

If $K_j$ is bounded along a subsequence, the curve can be taken $C^1$ with dynamics $C^1$ conjugate to the rotation. Conversely, **without** assuming (2), the absence of such an essential curve of any regularity under the residue condition forces

$$
\liminf_{j\to\infty}\frac{K_j}{(\log(1/\epsilon_j))^{2/3}}>0. \tag{3}
$$

The residue condition is equivalent to $\lambda_j\to0$ since $4|R|=e^{q\lambda}+e^{-q\lambda}-2$. In particular (3) applies to sequences containing parabolic minimizers. For bounded residues the scale in (2) and (3) is $(\log q_j)^{2/3}$. We do not deduce (2) from the trace. We make no assertion that the exponent is optimal.

The proof first extracts a positive solution of the linearized angle equation on an interval controlled by the return data. Minimality bounds the third variation there. This yields a lower bound on the sizes of subsequent gaps, and summing the resulting spacings proves (1).

## 2. Ordered points and the Jacobi equation

All constants denoted by $C,c$ below are uniform as in the theorem and can change between occurrences. For completeness, order follows directly from periodic minimization. The coordinatewise minimum and maximum of two minimizers of the same type are admissible. Their total action cannot increase, by integration of $S_{12}<0$ over each rectangle, with strict improvement for a strict crossing on an edge. Thus both are minimizers. Ordered stationary configurations that agree at a site agree at both neighbors by strict monotonicity in those neighbors of

$$
S_2(x_{i-1},x_i)+S_1(x_i,x_{i+1})=0. \tag{4}
$$

Propagation, also applied to the minimum and either original orbit, excludes a crossing through equality. Apply this to all time and integer translates of $x$. The sign of $x_{i+k}+m-x_i$ is the sign of $kp+mq$, by averaging over a period. In particular the $q$ phases are distinct and

$$
|x_{i+k}-x_i-kp/q|\le1. \tag{5}
$$

Choose integers $k,m$ with $kp+mq=1$. The translate $x'_i=x_{i+k}+m$ is the next point to the right, since these translates are ordered by the integer $kp+mq$. Thus $d_i=x'_i-x_i>0$ lists the angular spacings once in a period and $\sum_{i=0}^{q-1}d_i=1$.

By (5) the displacements are bounded. All derivatives needed on the strip enlarged by two are bounded by periodicity, and $-S_{12}$ there is bounded below by a positive constant. Write

$$
b_i=-S_{12}(x_i,x_{i+1}),\quad
a_i=S_{22}(x_{i-1},x_i)+S_{11}(x_i,x_{i+1}),
\quad (Hu)_i=a_i u_i-b_{i-1}u_{i-1}-b_i u_{i+1}.
$$

The equation $Hu=0$ describes the angle components of tangent vectors, with radial component $-S_{11}(x_i,x_{i+1})u_i+b_i u_{i+1}$. Every positive solution has successive ratios in $[c,C]$, by the equation at $i$ and $i+1$. Subtraction in (4) gives the same conclusion for $d$, using the averaged coefficients along the segment between configurations. The argument also works for any positive difference of two ordered translates. Since $r_i=-S_1(x_i,x_{i+1})$, this gives a uniform Lipschitz bound in the angle for the orbit as a graph on its projected points.

## 3. What the full return matrices control

The cyclic Hessian is positive semidefinite. Its restriction to the $q-1$ interior sites between $i$ and $i+q$ is positive definite. In fact taking absolute values cannot increase the form. A nonzero null vector of the restriction would yield a nonnegative null vector of the cyclic matrix with a zero at $i$, impossible by propagation. The restricted matrix has nonnegative inverse, since for nonnegative forcing taking absolute values cannot increase the strictly convex quadratic functional with that linear forcing subtracted.

The solution with $u_i=0$ and $u_{i+1}=1/b_i$ has $u_{i+q}=B_i>0$. This follows by the tridiagonal determinant recurrence, which gives this value as the determinant of the interior restriction divided by $\prod_{l=i}^{i+q-1} b_l$. To check the trace sign, set both endpoint angles of a tangent variation equal to 1 and solve the interior equation. If $M_i$ has first row $(A_i,B_i)$, the initial radial variation is $(1-A_i)/B_i$. The final minus initial radial variation is $(\operatorname{tr} M_i-2)/B_i$ by determinant one. This is the cyclic quadratic form on the variation, since only the two boundary terms survive. Hence the trace is at least two.

Take eigenvectors with first component 1 for eigenvalues $e^{\pm q\lambda}$ at phase zero. Propagation gives positive solutions $u^\pm$ with $u^\pm_{i+q}=e^{\pm q\lambda}u^\pm_i$. Positivity follows from the positive endpoints, the nonnegative interior inverse, and propagation at zeros. When $\lambda=0$ take both solutions equal. Put $w_i=(u_i^+u_i^-)^{1/2}$.

For $\lambda>0$, the difference of the two radial slopes at phase $i$ is $2\sinh(q\lambda)/B_i$. Consequently the positive constant Wronskian is

$$
W=b_i(u_i^- u_{i+1}^+-u_i^+u_{i+1}^-)
  =w_i^2\,\frac{2\sinh(q\lambda)}{B_i}.
$$

With $t_i=\log(u_{i+1}^+/u_i^+)-\log(w_{i+1}/w_i)$, we have

$$
2\sinh t_i=\frac{W}{b_i w_i w_{i+1}},\qquad
\sum_{i=0}^{q-1}t_i=q\lambda .
$$

Thus $\max w/\min w=\sqrt K$ and $0<t_i\le C K\lambda$. Indeed the ratio of the largest to smallest right-hand side is at most $CK$, and $\operatorname{arsinh}$ is increasing and concave on the positive axis. When $\lambda=0$, reduction of order gives

$$
B_i=w_i^2\sum_{l=i}^{i+q-1}(b_l w_l w_{l+1})^{-1}.
$$

To see this, divide the solution starting at $(0,1)$ in angle and radius by $w$. Its successive differences are $w_i/(b_l w_l w_{l+1})$ by the Wronskian. The sum is independent of $i$. Hence the same range formula holds with $t_i=0$.

It follows that on **any** interval of length at most $1/(K\epsilon)$ we can normalize $u=u^+$ by a constant so that

$$
D^{-1}\le u_i\le 1,\qquad D=C_0\sqrt K,\qquad C_0\ge1. \tag{6}
$$

Indeed the factor relative to $w$ varies by at most $\exp(CK\lambda/(K\epsilon))$. The next two sections only use (6) on specified finite intervals.

## 4. A comparison estimate from the third variation

Here $I=[a,b]$ is an integer interval of length $L=b-a\ge1$, with $3L<q$. Suppose $u$ is a positive Jacobi solution with $u\le1$ throughout $I^*=[a-L,b+L]$. Put

$$
y_i=d_i/u_i,\qquad c_i=b_i u_i u_{i+1},\qquad
P(s,t)=\sum_{i=s}^{t-1}c_i^{-1},\qquad P=P(a,b).
$$

Write $\nabla v_i=v_{i+1}-v_i$ and $E_I(v)^2=\sum_{i=a}^{b-1}c_i(\nabla v_i)^2$. In particular $P\ge cL$. Let $h$ be affine in the coordinate $P(a,i)$ with the same endpoint values as $y$, and $M=\max_I y$.

**Comparison lemma.** There are constants $\eta>0$ and $C_1$ independent of the lower bound on $u$ such that

$$
MP\le\eta\quad\Longrightarrow\quad
\max_I|y-h|\le C_1 M^2 P. \tag{7}
$$

*Proof.* For a variation $v$ on $I^*$ vanishing at its endpoints, use $uv$ as an angle variation, extended by zero and then periodically. The support fits inside one period. The action Hessian on this variation is $E_{I^*}(v)^2$ by expansion and $Hu=0$. Denote the third derivative of the action evaluated on $uv_1,uv_2,uv_3$ by $T(v_1,v_2,v_3)$.

For $\|v\|_\infty\le1$ and $0<s\le1$, compare the action at both signs of $suv$ with its minimum. Taylor expansion with fourth-order remainder gives

$$
|T(v,v,v)|\le 3 E_{I^*}(v)^2/s + C Ls.
$$

Since $E_{I^*}(v)\le C\sqrt L$, choose $s=\min(1,E_{I^*}(v)/\sqrt L)$, taking a limit at zero. Hence the right side is bounded by $C\sqrt L E_{I^*}(v)$ for this choice. By scaling, the diagonal bound for arbitrary $v$ acquires a factor $\|v\|_\infty^2$. Polarizing on $v/\|v\|_\infty$ and $z/\|z\|_\infty$, using the identity $Q(v+z)-Q(v-z)-2Q(z)=6T(v,v,z)$ for $Q(v)=T(v,v,v)$, yields

$$
|T(v,v,z)|\le C\sqrt L\left(
\|v\|_\infty^2 E_{I^*}(z)
+\|v\|_\infty\|z\|_\infty E_{I^*}(v)\right). \tag{8}
$$

Zero arguments give zero directly.

Extend $y$ to $v$ on $I^*$ by linear ramps from its endpoint values to zero on the added intervals. Then $\|v\|_\infty=M$ and $E_{I^*}(v)\le E_I(y)+CM/\sqrt L$. For a test $z$ zero at the endpoints of $I$ and outside $I$, we have $\|z\|_\infty\le\sqrt P E_I(z)$ by Cauchy–Schwarz. Subtract the stationarity equations for $x+d$ and $x$, tested against $uz$. Taylor expansion of the first variation gives

$$
\left|\sum_{i=a}^{b-1}c_i\nabla y_i\nabla z_i
       +\tfrac12 T(v,v,z)\right|
\le C L M^3\|z\|_\infty . \tag{9}
$$

Indeed the only edges touching the nonzero test lie in $I$, where $uv=d$. The mixed Hessian term has the displayed form by the same expansion using $Hu=0$. On each edge the remainder uses three factors of $d$ and one of $uz$, with bounded fourth derivatives along the segment connecting the two configurations.

Now take $z=y-h$ on $I$. The weighted gradient of $h$ has constant flux $c_i\nabla h_i$, so the first term on the left in (9) equals $E_I(z)^2$. Also $E_I(h)\le M/\sqrt P$. Substitution of (8) and division by $E_I(z)$ when nonzero give

$$
E_I(z)\le C\left(\sqrt P M^2+P M E_I(z)+P^{3/2} M^3\right).
$$

Here $L\le CP$ and $E_I(y)\le E_I(z)+M/\sqrt P$. Absorb the middle term for small $MP$ and use $\|z\|_\infty\le\sqrt P E_I(z)$ to obtain (7). This proves the lemma.

## 5. Summing the spacings

Reindex so $d_0=G$. Choose a fixed sufficiently large $A$, and let

$$
N=\left\lfloor\frac{1}{A D^2 K\epsilon}\right\rfloor .
$$

Normalize $u$ by (6) on the integer sites in $[-1/(3K\epsilon),1/(3K\epsilon)]$. We show for $1\le n\le N$ that

$$
d_n\ge \frac{c}{D}\min\{G,(D^2 n)^{-1}\}. \tag{10}
$$

On the normalized interval we have $c\le c_i^{-1}\le C D^2$ whenever both sites are present. Set $s=\alpha\min\{G,(D^2 n)^{-1}\}$ with $\alpha$ a small positive constant. Since $y_0\ge G$, if $y_n<s/4$ we can choose the last $a<n$ in $[0,n)$ with $y_a\ge s$. Starting after $n$, stop at the first $b$ with either $y_b\ge s$ or $P(n,b)\ge P(a,n)$.

This construction fits the stated interval. In fact the second stopping condition alone would be attained in at most $C D^2 n$ further steps by the bounds on the edge reciprocals. Equivalently, choose a fixed $C_2$ larger than their upper constant divided by their lower constant, plus three. Then $b\le C_2 D^2n$, and $A>12 C_2$ ensures that both ramps of length $b-a$ fit and $3(b-a)<q$. The possible last edge overshoot gives $P(a,b)\le C D^2 n$.

All interior values of $y$ lie below $s$. By the uniform successive ratio bounds for $d$ and $u$ in Section 2, both endpoint values are at most $Cs$. Thus $MP\le C\alpha$. At $n$ the affine comparison function is at least $s/2$, since either both endpoint values are at least $s$ or $P(n,b)\ge P(a,n)$. By (7), the error is at most $C\alpha s$, less than $s/4$ for fixed small enough $\alpha$. This contradicts $y_n<s/4$ and proves (10).

As $N<q$ and the spacings sum to one, (10) gives

$$
1\ge \frac{c}{D^3}\sum_{n=1}^N\min\{D^2G,1/n\}
\ge \frac{c'}{D^3}\log(1+NG).
$$

For the last step use $\min\{D^2G,1/n\}\ge G/(1+nG)$, $G\le1$, and integral comparison. If $1/(AD^2K\epsilon)\ge2$, then $G\le 2AD^2K\epsilon\exp(CD^3)$. Otherwise $G\le1<2AD^2K\epsilon$. In both cases $D=C_0\sqrt K$ and $K\ge1$ give (1).

## 6. Passage to an irrational curve

If $G_j\to0$ along a subsequence, interpolate the radial coordinates linearly in angular order. These periodic functions are uniformly bounded and uniformly Lipschitz by Section 2. A uniformly convergent subsequence gives a Lipschitz graph. The finite orbit sets converge to the whole graph in Hausdorff distance since the meshes vanish. Invariance follows by continuity of the map and its inverse on compact sets. The induced angular homeomorphism has degree one. For every point on the graph and every fixed integer $k$, approximation by orbit points in (5) gives displacement within one of $k\omega$. Thus the rotation number for the specified lift is $\omega$.

Under the residue condition, (2) makes the right side of (1) tend to zero on the chosen subsequence. If there is no essential invariant curve, the compactness argument instead gives $\liminf G_j>0$. Taking logarithms in (1) now gives (3).

## 7. Rigidity for bounded ratios

Assume $K_j$ stays bounded on the subsequence producing the graph. For each point on it, take periodic points converging to it, and normalize the positive Jacobi solutions to be 1 at these points. By (6) they stay between fixed positive constants on time intervals tending to the whole integer line. A diagonal limit gives a positive solution $u$ on the limiting orbit, with the same bounds independent of the point.

A nonnegative two-sided Jacobi solution with initial value 1 must equal $u$. Indeed the differences of its quotient by $u$ are a constant times $1/(b_i u_i u_{i+1})$, whose sums diverge in both time directions. A nonzero constant would force a negative value on one side.

Take any converging pair of distinct points on the graph tending to the same point. Their radial secant slopes are bounded. Along a subsequence on which the slope converges, the iterated angular differences divided by the initial angular difference converge at each fixed time to the horizontal components of the iterated tangent vector with that slope and initial horizontal component 1. They are nonnegative by order, including for negative times. Uniqueness identifies the limit with $u$. By the twist, the value $u_1$ determines the slope uniquely. Thus all such secants have the same limit at each point, giving a $C^1$ graph (continuity of the derivative follows by approximating derivatives by secants).

For the induced angular diffeomorphism $g$, we have $(g^n)'(x)=u_n$ for all integers $n$ when $u_0=1$. The uniform positive lower bound excludes wandering intervals by length. The dynamics is minimal: a proper compact minimal subset would have a complementary interval with disjoint iterates, since a periodic interval would give periodic endpoints.

For clarity, the bounded derivative products give a continuous density directly. In the skew product $(x,t)\mapsto(gx,t+\log g'(x))$ a two-sided orbit has compact closure. Take a compact minimal subset of that closure. It projects onto the whole circle and has a single point in each fiber, since otherwise it would intersect a nonzero vertical translate of itself, forcing equality by minimality and contradicting compactness. It is therefore the graph of a continuous function $v$ with $v(gx)-v(x)=\log g'(x)$. Integrating the positive density proportional to $e^{-v}$ with total mass one gives a $C^1$ coordinate in which $g$ has derivative one, hence is the required rotation.

This completes the partial result. The remaining case includes strongly varying $B_i$ even when the residues are zero. No smooth wandering-interval construction is used as an analytic example.
