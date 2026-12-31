# A local analytic KAM estimate with nearby frequencies

This supplies the convergence and extension details used in [lunar.md](lunar.md). It is a finite Fourier cutoff version of the usual Kolmogorov iteration. We include the argument to specify the uniformity needed between the invariant tori. Angles have period $2\pi$.

## Lemma

Let $0<\delta\ll1$. Suppose an analytic Hamiltonian with four actions $a$ and four angles has the form
$$
K=K_*(a;c)+P(a,\theta;c)
$$
near a real box of reference tori parametrized by $p=(c,\alpha)$, $\alpha\in\mathbb R^3$. The scalar $c$ is external. Write $v=(1,\alpha)$, and suppose
$$
K_*(a_*(p);c)=0,\quad K_{*,a}(a_*(p);c)=\lambda_*(p)v,\quad
\lambda_*>0 .
$$
Assume the bordered Hessian with border $v$ is nonsingular there. The side lengths of the box, complex widths in parameters, translated actions $r=a-a_*(p)$ and angles, and $\lambda_*$ are bounded below by powers of $\delta$. Analytic norms of the reference functions, parameters and the inverse bordered matrix are bounded above by powers of $\delta^{-1}$, on smaller domains if needed. The reference chart on the zero level including $c$ is an immersion with inverse on its image bounded in derivative by a power. These assumptions refer to fixed power exponents, allowing fixed multiplicative constants.

For any prescribed fixed power of $C^1$ accuracy it suffices to have $\|P\|\le\delta^{N}$ with $N$ sufficiently large in terms of those exponents and that accuracy, and then $\delta$ sufficiently small. There is a compact set $E$ of positive four-dimensional measure inside the box and a smooth family $F(p,\theta)$ in the **true** level $K=0$, with smooth positive $\lambda(p)$, close to the reference parametrizations and speeds to the prescribed accuracy. For $p\in E$ it solves
$$
X_K(F)=D_\theta F\,\lambda v .
$$
The defect on $\operatorname{dist}(p,E)\le r_0$ is at most
$$
C_\delta\exp(-c_\delta r_0^{-\xi}),\qquad
\xi=\frac{\log(3/2)}{12\log 2}>\frac1{24},
\tag{14}
$$
for small $r_0$ and positive constants depending on the fixed system. Here the vector field acts at fixed $c$. The family gives coordinates locally by the rank assumption. Consequently (14) also holds, with changed constants, for the errors in the pulled-back vector field.

## 1. Parameter tubes

Choose a smaller closed box and require
$$
|k\cdot v|\ge\gamma |k|_1^{-5}\quad
(0\ne k\in\mathbb Z^4)
$$
with $\gamma$ a sufficiently small fixed power of $\delta$ (that is, choose the exponent sufficiently large). This leaves a compact positive measure set $E$. Indeed for a nonzero tail of $k$ the thickness in at least one coordinate is at most $2\gamma |k|_1^{-5}$, a summable bound, and a zero tail poses no restriction. The excluded volume is smaller than half the box volume by the power assumptions.

Let $L_n=L_0 4^n$ be integer cutoffs, and $h_n=h_0 2^{-12n}$ with $h_0$ at most $\gamma/(4 L_0^6)$ and at most half the original parameter width and the real margin to the boundary. Take $h_0$ comparable to the minimum of these bounds. In the complex $h_n$ tube about $E$,
$$
|k\cdot v|\ge (\gamma/2)|k|_1^{-5}\qquad (0<|k|_1\le L_n).
$$
The chosen tube also works for parameters with complex $c$. After an initial shrinking, the reference inverse bounds hold by continuity and Cauchy estimates on at least power-sized widths. For phase domains use action balls and angle strips decreasing to half their initial widths, with losses at step $n$ at least $\sigma 2^{-n}$ in each variable, divided into a fixed number of equal sublosses. Here $\sigma$ is bounded below by a power of $\delta$. Reduce widths to at most one.

## 2. One step

After translating by $a_*$ write the current Hamiltonian in the form
$$
H_n=A(\theta)+(\lambda_n v+B(\theta))\cdot r+
          \tfrac12 r^t Q(\theta)r+O(|r|^3)
$$
with $\|A\|+\|B\|\le e_n$. Initially $\lambda_0=\lambda_*$, and Cauchy bounds provide the small initial error. Brackets $\langle\ \rangle$ denote means. Assume $\lambda_n$ and the matrix
$$
\begin{pmatrix}\langle Q\rangle&-v\\
                  \lambda_n v^t&0\end{pmatrix}
$$
retain the reference inverse bounds up to a factor of two. Their persistence is checked below. Let $\Pi$ truncate Fourier series to $|k|_1\le L_n$. Use a canonical change from new to old coordinates given implicitly by
$$
r=r'+d+S_\theta+(D U)^t r',\qquad
\theta'=\theta+U(\theta).
$$
It comes from the generating function $\theta\cdot(r'+d)+S+U\cdot r'$. A constant translation $d$ is allowed on the action cylinder. Choose zero-mean $S,U$ by
$$
\begin{aligned}
\lambda_n v\cdot\partial_\theta S&=-\Pi A+\langle A\rangle,\\
\lambda_n v\cdot d&=-\langle A\rangle,\\
\langle Q\rangle d-v\Delta\lambda&=-\langle B+Q S_\theta\rangle,\\
\lambda_n (D U)v&=-\Pi [B+Q(d+S_\theta)]+v\Delta\lambda .
\end{aligned}
$$
These are solved in the displayed order with the middle two equations simultaneous. Put $\lambda_{n+1}=\lambda_n+\Delta\lambda$. The Fourier inverses are analytic in the parameter tube of step $n$. Substitution at $r'=0$ cancels the truncated constant term to first order. The linear coefficient is, to first order,
$$
\lambda_n v+B+Q(d+S_\theta)+\lambda_n (D U)v,
$$
so its truncated error relative to $\lambda_{n+1}v$ cancels too. These identities use the old angle before substituting the inverse angular map. Composing a small residual with that inverse does not restore its canceled part.

For details of the estimates, on a strip reduced by $t$ a Fourier inverse on zero-mean truncated functions has norm at most
$$
\frac{2}{|\lambda_n|\gamma}\sum_{k\ne0}|k|_1^5 e^{-t|k|_1}
   \le C|\lambda_n|^{-1}\gamma^{-1} t^{-9}.
$$
A derivative costs $O(t^{-1})$ and a Fourier tail costs $O(t^{-4}e^{-t L_n/2})$. Thus there are constants $C,b$ such that with $M_n=C\delta^{-b}2^{bn}$ the following bounds hold after the allocated width losses:
$$
\begin{aligned}
\|\Phi_n-\mathrm{id}\|_{C^2(\text{phase})}
       +|\Delta\lambda|&\le M_n e_n,\\
\|H_{n+1}-H_n\|_{C^2(\text{phase})}&\le M_n e_n,\\
\|A_{\rm new}\|+\|B_{\rm new}\|&\le
M_n(e_n^2+e_n e^{-b_0 \sigma 2^{-n}L_n}) ,
\end{aligned}
\tag{15}
$$
where $\Phi_n$ is the new-to-old map, $H_{n+1}=H_n\circ\Phi_n$, and $b_0>0$ is absolute for the fixed subdivision. In these inequalities one increases $b$ to absorb any fixed finite products of the preceding bounds. More explicitly, $S$ and its derivatives are bounded by the first Fourier estimate and Cauchy. The middle linear solve multiplies by one inverse matrix, and $U$ uses one further Fourier estimate. When $U$ is smaller than a subloss and $\|DU\|<1/2$, angular inversion by contraction and differentiation has the same kind of bounds. Taylor remainders in the constant and linear coefficients contain either two shifts $d+S_\theta$, a product of a shift with $B$, or $DU$ times $B$ or a shift. Their coefficients are bounded by the Hamiltonian norm and Cauchy through third order. The rest is the two Fourier tails above. This gives (15) using only fixed powers of the inverse widths and reference bounds. The Hamiltonian norms are bounded on nested domains by the original norm because the changes map each smaller domain into its predecessor.

## 3. Convergence and extension

Take $e_n=\delta^{B_0(3/2)^n}$ with $B_0$ a sufficiently large constant. Increase $N$ to give the initial bound. Choose $L_0$ the ceiling of a sufficiently large constant times $\sigma^{-1}B_0\log(1/\delta)$. Then the exponential in (15) is at most $e_n$. The inequality $2M_n e_n^2\le e_{n+1}$ holds for all $n$ by increasing $B_0$ and decreasing $\delta$. The sum of the first two bounds in (15) is smaller than the inverse-matrix stability threshold and the required strip margins. Indeed each of these thresholds costs only fixed powers of $\delta$ and, for the strip losses, $2^{-n}$. This proves the induction, including the inverse bounds, by the Neumann series criterion. The exponent controlling $h_0^{-1}$ is fixed independently of $B_0$ since its extra dependence on $B_0$ is only a constant and a logarithm of $1/\delta$.

Let $F_n$ be the translated composition of the first $n$ maps evaluated at $r=0$. The products of their derivative bounds are controlled by $\prod_j(1+M_j e_j)$ on the nested domains. On a common smaller angle strip and the parameter tube at step $n$, $F_{n+1}-F_n$ and $\lambda_{n+1}-\lambda_n$ are therefore bounded by $C M_n e_n$. On that tube $K(F_n)=O(e_n)$ and
$$
X_K(F_n)-D_\theta F_n\,\lambda_n v=O_\delta(e_n)
$$
on real angles, by symplectic covariance, the two jets and Cauchy in the remaining strip. All changes here are canonical for each fixed external parameter, including the initial action translation.

Extend each difference to real parameters by multiplying by a smooth cutoff supported at distance less than $h_n/2$ from $E$ and equal to one up to $h_n/4$. Such cutoffs follow by convolving an intermediate tube indicator with a smooth bump at scale $h_n/16$. Their derivatives of order $j$ cost $O_j(h_n^{-j})$. Add these differences to $F_0,\lambda_0$. Cauchy in parameters gives convergence in every $C^j$ since $e_n$ decays faster than every geometric sequence. In $C^1$ the sum of corrections can be made smaller than any prescribed fixed power by the choice of $B_0$. At distance at most $h_n/4$ the resulting maps agree with $F_n,\lambda_n$ up to the tail $O_\delta(e_n^{1/2})$ including first derivatives. In particular the energy and vector field defects have this bound there. For $h_{n+1}/4<r_0\le h_n/4$ it implies (14), since $(3/2)^n$ is comparable, for fixed $\delta$, to $r_0^{-\xi}$.

Finally project the extended map to $K=0$ by changing the first action. The derivative in that action stays bounded away from zero for fixed $\delta$ on the real patch by the reference bound and smallness. The implicit equation changes the map by $O_\delta(e_n^{1/2})$ on the same tubes, also in the angular derivatives by the energy estimate with derivatives (or Cauchy on a smaller angle strip). The global $C^1$ change is as small as required since the initial reference energy error and the extended corrections are small in $C^1$. This projection preserves (14) after changing constants, is the identity on $E$, and keeps the family locally invertible. The lemma follows.
