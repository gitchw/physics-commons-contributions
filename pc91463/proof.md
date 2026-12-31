# Strict convexity and sharp bounds for the peak position of the split-circle film

## 1. Statement and reduction

Use the geometry, unit tension and zero pressure difference in [Physics Commons PC-91463, proposal #14279](https://github.com/OpenRSI-Foundation/physics-commons/issues/14279). On the unit disk let $u_H$ be the bounded minimal graph with values $H\operatorname{sign} y$ on the open semicircles. The half-height is $H$. Put

$$
F(H)=\int_{-1}^1\frac{(u_H)_y(x,0)}{\sqrt{1+|\nabla u_H(x,0)|^2}}\,dx,
\qquad D=2-F,\qquad L=\frac{F'}{D}.
$$

**Peak position theorem (computer-assisted).** Let $H_s$ be the unique maximizing half-height for the retained deficit fraction $R_s(H)=D(H+s)/D(H)$, where $s>0$ is the increment in half-height. The curve $s\mapsto H_s$ is real analytic and satisfies
$
 H_s''>0,\qquad -1/2<H_s'<0,\qquad
 \max(h_\infty,h_*-s/2)<H_s<h_* .
$
Its range is precisely $(h_\infty,h_*)$. Here $h_*$ minimizes $L$ and $h_\infty$ is the finite solution of $L(H)=\pi$, with $.02505<h_\infty<.02520$. Both limits of the derivative are sharp. Section 6 gives the approach to each endpoint, including the positive quadratic term for small steps and the leading exponential correction for large steps. The prime on $H_s$ means differentiation with respect to $s$.

**Underlying single-peak result (reproved here).** The force is real analytic on $H>0$. The function $L$ decreases strictly to one minimum and increases strictly thereafter. The minimum occurs at a half-height $0.27<h_*<0.28$ with
$3/16<\exp(-2\pi H/F(H))<13/64$.
For every $s>0$, $R_s(H)=D(H+s)/D(H)$ has exactly the strict increase and strict decrease asked for in PC-91463.

For the single-peak implication, proceed as follows. Write $h_*$ for the minimum point. We will also prove $L(0+)=+\infty$. The logarithmic derivative of the ratio is $L(H)-L(H+s)$. It is positive if $H+s\le h_*$ and negative if $H\ge h_*$. On $\max(0,h_*-s)<H<h_*$ it strictly decreases, with opposite signs at the two ends (using a limit when needed). Its unique zero is the required $H_s$. In particular $H_s<h_*<0.28$ for every $s>0$. The lower bound $0.27$ refers to $h_*$ alone.

The starting point is [Xinglang Zhang and Zhiqing Cui, *Force saturation in a stretched soap film*](https://github.com/DelicateNorman/split-circle-film/blob/97bdae05e9227d4c3df16a3caca5068554296b7a/proof.md), hereafter ZC. ZC §§1–6 prove endpoint results for fixed steps, including decrease for $H\ge7,\ s\ge1/2$ and $H\ge5,\ s\ge1$. ZC §6 gives the sufficient condition on $L$ used above. ZC §7 proposes a harmonic iteration as a diagnostic. We use its normalized equation, prove sufficiency by constructing the graph, and validate the change of sign on the entire range of aspect ratios. We do not infer derivatives by differentiating the remainders of the ZC asymptotic formulas.

### Scope relative to public solutions

- [Denis Titov, #15511](https://github.com/OpenRSI-Foundation/physics-commons/issues/15511) and the [revised proof](https://github.com/DTitovAI/physics-commons-research/blob/76e761a0dda752997ad3314babd0bb2d1cc6c830/pc-91463/proof.md) give analyticity, differentiated endpoint estimates, a common compact window and the converse criterion. We do not claim those results or a new short-height expansion of the force.
- The [public review by u9lyfish](https://github.com/OpenRSI-Foundation/physics-commons/issues/15511#issuecomment-8234378188) supplies the remaining signs, a tighter enclosure $.274607<h_*<.274611$, the bound $-1<H_s'<0$ and $H_s=h_*-s/2+O(s^2)$. [Zequn Xie, #15592](https://github.com/OpenRSI-Foundation/physics-commons/issues/15592) gives a [second proof](https://github.com/zqxie77/physics-commons/blob/b158adf946cac70d1206707225f68ef7dfa21b24/solutions/zqxie77/PC-91463/submission/proof.md) using interval arithmetic. Its [acceptance notice](https://github.com/OpenRSI-Foundation/physics-commons/issues/15592#issuecomment-8244832374) confirms that the original question is answered.
- The contribution here is the **strict convexity** of the maximizing height in the stretch, the sharp speed and height intervals, and the quantitative endpoint laws in Section 6. The proof compares the two branches at equal rate. Sections 2–5 establish the analytic and interval bounds used for that comparison, including their own verification of unimodality. No competing verifier output is used as a premise.

## 2. A boundary equation that constructs the physical graph

In a rectangle $0<v<F,\ -H<z<H$ put

$$
x=\pi v/F,\quad q=\exp(-2\pi H/F),\quad
\langle f\rangle=\pi^{-1}\int_0^\pi f(x)\,dx.
$$

Here $x$ is an angle coordinate, distinct from the Cartesian coordinate in the force integral. Use functions symmetric under $x\mapsto\pi-x$. Define the sine multiplier $K_q$ by

$$
k_n(q)=\frac{1+q^n}{n(1-q^n)},\qquad n=1,3,5,\ldots.
$$

For a real solution in normalized $L^2(dx/\pi)$ of

$$
h=K_q g,\qquad C=\cosh h,\qquad m=\langle C\rangle,\qquad
g=C/m, \tag{1}
$$

take $F=\pi/m,\ H=-F\log q/(2\pi)$ for $0<q<1$. In particular the spatial average of $g$ is one.

Let $w$ be harmonic, zero on the vertical sides, even in $z$ and with trace $h$ at $z=H$. In the sine series multiply each top mode by $\cosh(n\pi z/F)/\cosh(n\pi H/F)$. Then

$$
w_z(v,H)=(\pi/F)g(x)=\cosh h(x).
$$

Indeed $\tanh(n\pi H/F)=(1-q^n)/(1+q^n)$. The series for $w$ is absolutely uniformly convergent by Cauchy–Schwarz. Take its conjugate $\beta$ with $\beta_v=-w_z,\ \beta_z=w_v$, zero on $z=0$. It too is continuous on the closed rectangle by the corresponding cosine series. The top derivative identity holds in $L^2$, so the top trace of $\beta$ is the integral of $-\cosh h$ plus a constant. This also follows by taking traces of the cosine series. The maximum principle gives $w>0$ inside. For instance integration against the negative part in the finite-energy mixed problem gives nonnegativity, and the top flux is positive.

Integrate the compatible derivatives of the horizontal projection $U=X+iY$,

$$
U_v=e^{i\beta}\cosh w,\qquad U_z=i e^{i\beta}\sinh w.
$$

The conjugacy equations give both compatibility and harmonicity of $U$. The surface $(X,Y,z)$ is conformal, with metric $\cosh^2 w\,(dv^2+dz^2)$, and minimal. The sides project to points. On top, $\beta$ decreases by $Fm=\pi$ and is antisymmetric about the midpoint, hence starts at $\pi/2$. The projected top is a unit upper semicircle from left to right, since the turning rate per unit length is $-1$. The bottom is its reflection. Translate to put the endpoints at $(\pm1,0)$.

The projection has Jacobian $\cosh w\,\sinh w>0$ inside. Its image is in the open disk by the harmonic maximum principle applied to linear projections. Each disk point has degree one by the boundary winding (the two constant sides add no winding). Preimages are compactly interior and each contributes $+1$, proving bijectivity. This gives a bounded minimal graph with the required traces. Uniqueness is also immediate by testing the difference of the equations against the positive part of the difference minus a positive offset, cut off at distance $\epsilon$ around the two exceptional points. The bounded fluxes give $O(\epsilon)$ errors and strict monotonicity of $p/\sqrt{1+|p|^2}$ gives comparison. At $z=0$, $X_v=\cosh w,\ Y_z=\sinh w,\ Y_v=X_z=0$. Thus the vertical conormal component is $1/\cosh w$ and its integral is exactly the width $F$. In particular

$$
2/F=\langle\cosh w(\cdot,0)\rangle,\qquad 0<F<2. \tag{2}
$$

### Why the different constructions agree

We give the needed strictness detail for the scaling argument of ZC §1. For any constructed height the graph has finite area, hence integrable gradient. Its divergence-free flux paired with the gradient of any other such graph of height $K$ integrates to $2K F(H)$. Integrate on concentric disks and pass to the limit by dominated convergence on the circle and integrability in the interior. The upper flux on a smaller disk is the force across its diameter by the divergence theorem. The identity applies also to height-scaled trials.

By pointwise convexity the area $E(H)$ is minimal against these trials. Its supporting line in height has slope $2F(H)$, and the trial $(K/H)u_H$ has that same area slope at $K=H$ by the pairing. With $r=H^2$, the scaled trial area is strictly concave in $r$ (integrate $\sqrt{1+r|\nabla u_H/H|^2}$) with slope $F(H)/H$ at $H^2$. At any other constructed height the area lies strictly below this tangent in $r$. Interchanging the two heights proves that $F(H)/H$ strictly decreases. Thus $q$ uniquely determines the physical height, and overlapping constructions necessarily give the same force and height. No uniqueness of an auxiliary complex fixed point outside its validated ball is needed.

## 3. A scalar test

Write $t=-\log q$, $d=2m/\pi-1$. Then $F=2/(1+d)$, $H=t/(\pi(1+d))$. Where $d'>0$ (here primes denote $q$ derivatives), $H'<0$ and

$$
W(q)=\frac{\pi}{L(H(q))}=\frac{d}{q d'}+\frac{td}{1+d},
\qquad
W'=\frac{1}{q(1+d)}-\frac{d}{q^2d'}-\frac{dd''}{q(d')^2}
       +\frac{td'}{(1+d)^2}. \tag{3}
$$

In particular $L$ as a function of height has derivative of the same sign as $W'$. We prove the following two facts.

* For $0<q\le 74/128$ the validated analytic family has $d'>0$. On $(0,3/16]$ we have $W'>0$, on $[13/64,74/128]$ we have $W'<0$, and on $[3/16,13/64]$ we have $W''<-5$. Section 5 gives the finite certificate.
* With $T=\pi F/(4H)$, so $q=\exp(-\pi^2/(2T))$, for $T\ge9$ we construct an analytic family with $H_T<0$ and $L_T>0$. This includes arbitrarily small heights.

The ranges overlap since $e^{-\pi^2/18}<74/128$. They cover all heights. At $q=0$ the finite construction has bounded $g$, and the series for $w(\cdot,0)$ is $O(\sqrt q)$ uniformly by (1) and the hyperbolic factors. Thus (2) implies $d(0)=0$ and $H\to\infty$. At $T\to\infty$, Section 4 gives $H\to0$ and $L\to\infty$. The analytic families agree by Section 2, including locally across the interval joins since the certificates use open neighborhoods. Their nonvanishing height derivatives permit local analytic inversion. These facts and (3) prove the underlying single-peak result. Section 6 uses additional derivatives of the same enclosures to prove the peak position theorem.

## 4. The long strip, including the limit of zero height

This section is analytic. It controls derivatives as well as the leading exponential scale.

### 4.1. The top kernel

Rescale both rectangle coordinates by $\pi/(2H)$ and center horizontally. The upper half now has $-T<x<T,\ 0<y<\pi/2$. On the top the outward derivative of $w$ is $(2H/\pi)\cosh h$, of total mass $\pi$. Use symmetry and write $\mu$ for its probability distribution on the right half, with density $(4H/\pi^2)\cosh h$ on $[0,T]$. Set

$$
p(v)=-\log(1-e^{-2v}),\quad \ell(x)=\log(2\cosh x),\quad
K(x,y)=-\tfrac12\log(4|\sinh(x-y)\sinh(x+y)|).
$$

The trace from a probability distribution with continuous density is

$$
h(x)=T+\int_0^T (K(x,y)+R_T(x,y))\,d\mu(y), \quad
R_T=\tfrac12\sum_{j\ge1}(-1)^j
\sum_{\sigma,\eta=\pm1}p(2jT+\sigma x+\eta y). \tag{4}
$$

To verify (4), the real harmonic kernel at depth $b$ below the top is $-\log|2\sinh(v+ib)|$, with $v$ horizontal displacement. Its outward derivative at the top is $\pi\delta_0$ (the approximate identity $b/(v^2+b^2)$ plus a smooth term tending to zero), and the bottom derivative is zero. Average sources at $\pm y$. For the reflected sources at $\pm2jT\pm y$ use the sign $(-1)^j$, removing the linear far field of each image by retaining only $\Re p(2jT+\sigma x+\eta y+ib)$. Away from corners this series and its derivatives converge locally by exponential decay. At $x=T$ the original linear term is $-T$, and the remaining terms cancel successively in pairs, also at positive depth. The same holds at $-T$. The integrated logarithmic singularities give continuous traces. Equivalently one may take each horizontal Dirichlet sine coefficient at positive depth, then pass to the top in the normal derivative. The direct kernel gives the prescribed density, and the adjacent images have vanishing integrated normal derivative in the limit (bound their corner contribution by integrating $O(b/(v^2+b^2))$ with area element at most $v\,dv$). The resulting scalar harmonic ODEs with zero bottom derivative give exactly the multipliers of (1) after scaling back. This verifies the equivalence without a corner regularity hypothesis.

### 4.2. Centering with the infinite-strip density

Put

$$
d\nu(y)=\frac{2}{\pi}\operatorname{sech}y\,dy\quad(y\ge0),\qquad
B=K+\ell(x)+\ell(y)-\log4,\qquad A=\ell-\log4.
$$

Both $A$ and every row of $B$ have zero $\nu$ mean. Indeed $\theta=\arcsin(\tanh x)$ gives the uniform probability measure on $[0,\pi/2]$. With $\phi$ the angle at $y$,

$$
B=-\tfrac12\log(4|\sin^2\theta-\sin^2\phi|)
=\sum_{j\ge1}\frac{\cos(2j\theta)\cos(2j\phi)}{j},
\qquad A=-\log(2\cos\theta).
$$

These $L^2$ expansions follow by taking real parts of the series for $-\log(1-r e^{2i\theta})$ and letting $r\uparrow1$ (use the sum and difference angles for $B$). Thus $\|B\|_{2\to2}=1/2$, and the row norms and $\|A\|_2$ are at most $\pi/\sqrt{12}<0.907$ by Parseval.

Seek $h=T-\ell+a+u$ with scalar $a$ and continuous $u$. Define

$$
b(y)=4e^{-2T}\cosh^2 y,\quad
f=e^u+b e^{-2a-u},\quad Z=\int_0^T f\,d\nu,\qquad
d\mu=f\,d\nu/Z\quad(0\le y\le T).
$$

Equation (4) holds if

$$
a=-\int A\,d\mu,\qquad
u(x)=\int(B(x,y)+R_T(x,y))\,d\mu(y). \tag{5}
$$

Choosing
$$
 H=2\pi e^{-T-a}/Z,\qquad F=4TH/\pi \tag{6}
$$
makes $d\mu=(4H/\pi^2)\cosh h\,dy$ exactly. Thus a real fixed point gives the required solution of (1).

### 4.3. Uniform complex neighborhood

Fix any real $T_0\ge9$ and allow $|T-T_0|\le3/4$. For analyticity use the fixed variables $x/T,y/T\in[0,1]$. For estimates write $\tau=\Re T$, $\omega=T/\tau$, $x=\omega X,\ y=\omega Y$, and $\epsilon=e^{-\tau}$. Thus $\tau\ge8.25$, $|\omega-1|\le1/11$, $\epsilon<1/3800$. Continue logarithms from real arguments, replacing $|x-y|$ inside the positive-displacement formula by $\omega|X-Y|$. Integrals against $\nu$ become integrals against
$d\nu_\omega(Y)=(2/\pi)\omega\,\operatorname{sech}(\omega Y)\,dY$.
On the full half-line these still have mass one and the two centered kernels still have zero means. This follows by real rescaling followed by analytic continuation in $\omega$ at fixed $X$. The logarithmic singularities are locally integrable uniformly, and the density decays exponentially. The same bounds justify holomorphic dependence of (5) on the fixed unit interval. More explicitly, the singular factors at the diagonal and corners split into parameter-independent real logarithms of distances in the unit interval plus analytic terms, with integrals over distances below $\delta$ uniformly $O(\delta(1+|\log\delta|))$.

The following bounds use the real $\nu$ measure for all norms, with the complex measure factor handled separately. First $|d\nu_\omega|\le1.01\,d\nu$, since $|\cosh(\omega Y)|^2\ge\cosh^2Y-Y^2/121$ and $Y^2\operatorname{sech}^2Y\le1/2$. Also $\|Y\|_2\le\sqrt{8/\pi}<1.6$ by exponential domination. We claim

$$
\|B(\omega\cdot,\omega\cdot)\|_{2\to2}<.67,\quad
\sup_X\|B(\omega X,\omega\cdot)\|_2<1.13,\quad
\|A(\omega\cdot)\|_2<1.06. \tag{7}
$$

For $A$ the change is bounded pointwise by $1.01Y/11$ using $|\tanh(\omega Y)|\le1.01$. For $B$ the derivative in $\omega$ at 1 lies between $m_0-1.6$ and $m_0$, where $m_0=\min(X,Y)$. Indeed subtract the linear parts in the derivatives of the logarithms. The two $\coth$ remainders are averaged and $0\le v(\coth v-1)\le1$, while each $v(1-\tanh v)\le.3$ for $v\ge0$ (use a tangent line to the exponential of slope $10/3$). The second derivative has modulus below $2.1$ since $v^2/|\sinh(\omega v)|^2\le1$ and $v^2/|\cosh(\omega v)|^2\le .51$. Hence the absolute change is at most

$$
 \max(m_0,1.6)/11+.009.
$$

The row norm of the maximum is at most $\sqrt{1.6^2+1.6^2}$ and its joint norm is below $1.65$, using
$\Pr(m_0>v)\le (4/\pi)^2e^{-2v}$ for independent draws $X,Y$ from $\nu$. In detail,
$
 \int_{1.6}^\infty 2v e^{-2v}\,dv=(1.6+1/2)e^{-3.2}=2.1e^{-3.2},
 \qquad \mathbb E[\max(m_0,1.6)^2]\le
 2.56+\frac{16}{\pi^2}\,2.1e^{-3.2}<2.698771.
$
The last upper bound is more than $.023399$ below $1.6499^2$. Bound the operator change by the joint norm of the change. These estimates give (7).

### 4.4. Truncation, reflected images and the contraction

Use the closed ball

$$
\|u\|_2\le.016,\qquad \|u\|_\infty\le.04,\qquad |a|\le.032
$$

on $0\le X\le\tau$, in the maximum of the three norms divided by their displayed radii. For the complex measures, both the omitted part $Y>\tau$ of $\nu_\omega$ and the measure $|b\,d\nu_\omega|$ on $[0,\tau]$ have total variation and Lebesgue density at most $1.30\epsilon$. For the latter use $(8/\pi)|\omega| e^{-2\tau}\cosh Y$ as a density bound. With $h_0=1.01\cdot1.041\cdot.016$ this gives

$$
 |Z-1|\le h_0+2.76\epsilon<.018,
$$

since $e^{.04}<1.041$ and $e^{.104}<1.11$. In computing the unnormalized centered integrals, the $e^u-1$ term costs the bounds (7) times $h_0$.

Here are details of the other costs. For the omitted part and the $b$ term combined use mass and density bound $2.76\epsilon$. Pointwise,

$$
 |B(\omega X,\omega Y)|\le1.1m_0+1.55+
 \tfrac12[p(|X-Y|)+p(X+Y)],\quad
 |A(\omega Y)|\le1.1Y+1.4 .
$$

For $B$, expand the real logarithms using $\ell(v)=v+\log(1+e^{-2v})$ and add the change bound above. The $p$ terms cost at most $1.24$ times the density bound because $\int_0^\infty p(v)\,dv=\pi^2/12$. Thus the three costs in order ($L^2$ for $B$, sup for $B$, scalar for $A$) are bounded by $2.76/3800$ times

$$
 4.55,\qquad 11.88,\qquad 11.58.
$$

Indeed use $m_0\le X$ for the first two ($\|X\|_2<1.6$ or $X\le\tau$). For $A$ use $\tau+1$ in place of $Y$ under the mass bound, by integrating the omitted exponential tail. Products of these affine bounds with $e^{-\tau}$ decrease from $\tau=8.25$.

For $R_T$ the nearest image costs at most
$$
 .65\epsilon\int_0^\infty p(v)(1.041 e^v+1.11)\,dv
$$
by setting $v=\tau-Y$ and using $|p(\omega d)|\le p(d)$ for $d>0$. The integral of $e^v p(v)$ is $2\log2$ by series summation. All other image terms together contribute below $.01\epsilon$ since the other three first-image distances are at least $\tau$, later distances at least $(2j-2)\tau$, and $p(v)\le2e^{-2v}$ there. Thus $2/3800$ suffices for both function norms of the image integral.

For clarity let $p_i=(.67,1.13,1.06)$, $c_i=(4.55,11.88,11.58)$, $b_i=(2,2,0)$, $r_i=(.016,.04,.032)$. The three output norms are bounded respectively by

$$
 (p_i h_0+(2.76c_i+b_i)/3800)/.982
 < (.0154,.0287,.0268)_i < r_i.
$$

For a unit variation in the scaled norm,
$
 \|\delta u\|_2\le.016,\qquad \|\delta u\|_\infty\le.04,\qquad
 \|-2\delta a-\delta u\|_\infty\le2\cdot.032+.04=.104.
$
At fixed $T$ the second summand of $\delta f$ is $b e^{-2a-u}(-2\delta a-\delta u)$. Its measure factor has mass and density at most $1.30\cdot1.11\epsilon<1.46\epsilon$ before applying the variation. The omitted tail is independent of $(a,u)$. Hence
$
 |\delta Z|\le h_0+1.46\cdot.104/3800<.01686252<.01699<.017 .
$
The margin to $.01699$ exceeds $.00012748$. Both image terms can be charged at the larger variation $.104$. For each output quotient the derivative of the denominator contributes at most $.017r_i/.982$, using the ball bounds already proved. The full scaled bounds are
$
 \frac{p_i h_0+(1.46 c_i+b_i)\cdot.104/3800+.017r_i}{.982r_i}
 < (.749724,.514739,.599499)_i < .75999 < .76.
$
The three margins to $.75999$ exceed $.010266,.245251,.160491$, respectively. This proves contraction. The parameter-dependent norm causes no problem since the sup norm and the scaled norm are uniformly equivalent. Iterates from zero converge uniformly on the complex disk, giving holomorphic solutions inside and real ones for real $T$. These small fixed points agree across disks by uniqueness in the same ball at each parameter.

### 4.5. Derivatives on the real axis

Put $E=-a-\log Z$. We have $|E|<.051$ on the disk. Cauchy's estimates give, with $S=-(\log H)_T=1-E_T$,

$$
 .932<S<1.068,\qquad |S_T|<.182 .
$$

By (6), $F_T=(4/\pi)H(1-TS)<0$ and
$$
 L=\frac4\pi\frac{T-1/S}{2-F}.
$$
The numerator factor $T-1/S$ has derivative $1+S_T/S^2>.79$, $2-F>1$, and
$(T-1/S)|F_T|\le8\cdot1.068\,e^{.051}T^2e^{-T}<.1$ for $T\ge9$. Hence $L_T>0$. Formula (6) gives the limits of $H$ and $L$ used in Section 3.

## 5. Finite interval certificate for the rest of the aspect ratios

This section specifies the bounds in [verify.cpp](verify.cpp). It uses only the C++ standard library. All approximations to functions are tested against the infinite-dimensional equation (1). The code uses a small predictor, then validates each parameter disk independently. The solver's convergence and the last digits of its floating-point answers are immaterial.

### 5.1. Analytic enclosures and the map being validated

Use $q=c+r\xi$ on $|\xi|\le1$. The norm in space is normalized $L^2(0,\pi)$ on symmetric functions. A Taylor model has coefficients $0,\ldots,P-1$, $P=8$, and a last slot bounding the norm of the holomorphic remainder after division by $\xi^P$. In scalar models the ordinary coefficients have real intervals, and the last slot represents a disk about zero. When taking norms use upper bounds. For positive arrays use the product $\star$ which sends every product of indices $i,j$ to $\min(i+j,P)$ and adds. This bounds products in any of the indicated compatible norms, by the triangle inequality even for the last slot. Write $|v|_1$ for the sum of a majorant's slots.

The predictor $g$ (temporarily an approximation) is a real-coefficient polynomial in $\xi$ of degree below $P$ with values
$$
 1+\sum_{j=1}^{54}g_j\cos(2jx).
$$
It has exactly mean one. The function called **predict** iterates an approximate projected normalized equation to choose these coefficients. The other free polynomial $\lambda$ is chosen from an approximate inverse average. The program checks $\lambda_0>\sum_{i>0}|\lambda_i|$.

For a mean-one argument $v$ write $Q_v f=f-v\langle f\rangle$ and use the mean-preserving map

$$
 \mathcal B(v)=v+\lambda Q_v\cosh(K_q v).
$$

A real fixed point solves (1). The differential at $g$ on mean-zero inputs is
$$
 (1-\lambda\langle\cosh(K_q g)\rangle)I
   +Q_g\lambda\sinh(K_q g)K_q . \tag{8}
$$
For any complex mean-one $g_0$, $\|Q_{g_0}\|=\|g_0\|_2$ by the orthogonal splitting into constants and mean-zero functions. Higher coefficients of $Q_g$ are rank-one with norms $\|g_i\|_2$. Write $G$ for this array (**gg**). Subscripts on function-valued Taylor models in this section refer to Taylor indices unless identified as spatial modes.

Let $\kappa$ bound $K_q$ from $L^2$ to $L^2$ and $\rho$ from $L^2$ to sup, slot by slot. For $\kappa$ use the positive model of $k_1$ since the power series of every $k_n$ is coefficientwise dominated by it, also after substitution of $c+r\xi$ with $c,r\ge0$. For $\rho_i$ take the square root of the sum of twice the squared multiplier bounds (orthonormal sines are $\sqrt2\sin nx$). For odd $n>N=383$ the constant multipliers use $2\sum_{n>N,\ {\rm odd}}n^{-2}\le1/(N+1)$ by midpoint convexity. We use $1/N$ under the square root and add $10^{-32}$ outside to cover nonconstant corrections. Indeed $c+r<5/8$ and $k_n-1/n$ has coefficient sum at most $2(5/8)^n/(n(1-(5/8)^n))$. Positive majorants for analytic functions of positive arrays can be formed by using the arrays as ordinary polynomials through degree $P$ and bounding the remainder at 1. This works since the positive series has no cancellations.

### 5.2. Approximating the spatial trace

Let $g_0^{\rm cos}=1$ and $g_j^{\rm cos}$ denote the predictor cosine coefficients. Its ordinary sine coefficients and the exact trace coefficients are
$$
 u_n=\sum_{j=0}^{54}\frac{4n\,g_j^{\rm cos}}{\pi(n^2-4j^2)},\qquad a_n=k_n u_n \quad(n\ {\rm odd}).
$$
The formula follows by product to sum. Write $K_qg=h_N+e_h$. Keep $(1-\chi_n)a_n$ in $h_N$ with
$$
 \chi_n=\min\left(1,\left(\frac{\max(0,n-127)}{258}\right)^2\right).
$$
The omitted coefficients are $b_n=\chi_n a_n$. The arrays **hsup** and **hslope** sum the retained absolute coefficients and their products by $n$, respectively. Thus they majorize $h_N$ and $h_N/\sin x$ in sup norm by $|\sin nx|\le n\sin x$.

Here are the three error norms, including how to reproduce the tails.

1. **herr** bounds $\|e_h\|_2$. Through $N$ sum $|b_n|^2/2$ at each slot. For the rest use Parseval on the predictor coefficient, subtracting the first $N$ sine contributions $|u_n|^2/2$ from its squared norm (**rest**), and multiply this remainder by $(1.001/(N+2))^2$ before taking the square root.
2. **sup** bounds $\|e_h\|_\infty$. Through $N$ sum absolute values, then add the square root of **rest** times $1.0021/(N+1)$ inside the root, by Cauchy–Schwarz.
3. **weighted** bounds $\|\sin x\,e_h\|_2$. Since $b_1=0$, the squared norm is $\sum_{n\ {\rm odd}} |b_n-b_{n+2}|^2/8$ by the cosine expansion. Difference the actual enclosures through $3N$ (use the triangle inequality for remainders). Beyond $N$ one may use $1/n$ for $k_n$ with the correction below. For $n\ge3N$, writing $V$ for the sum of the absolute cosine coefficients in a slot, the difference is at most $7V/n^3$ for the simplified coefficients. This follows by subtracting $4/(\pi(n^2-4j^2))$ at $n$ and $n+2$ with $j\le54$. Summing over even more terms, all integers from $3N$, gives the squared tail bound $49V^2/(40(3N-1)^5)$.

In these three estimates the part beyond $N$ from $k_n-1/n$ costs less than $10^{-38}$ in every slot, added separately. Use the geometric estimate above and $\sum_j |g_j^{\rm cos}|_1<200$ (the checked strip sum is stronger). This includes the parameter remainder, even when the polynomial input has zero last slot.

In the following formulas products of majorants use $\star$. Let $U,V,E,S,B$ denote **hsup**, **hslope**, **herr**, **sup**, **weighted**, respectively. The code uses the $L^2$ error majorants
$$
 \Delta_C=e^U E S e^S+B V\,\frac{\sinh U}{U},
 \qquad
 \Delta_S=E e^U e^S . \tag{9}
$$
Indeed the first variation of $\cosh h_N$ has a factor $\sinh h_N$, bounded after division by $\sin x$ by $V(\sinh U)/U$. The quadratic remainder uses one sup and one $L^2$ error. The second bound is the corresponding first-order Lipschitz estimate for $\sinh$. All functions of positive arrays here have positive power series, with the quotient interpreted by continuity.

### 5.3. Continuous integrals from the grid

Use $L_g=4096$ midpoints on $[0,\pi]$, storing half by symmetry. The integrands in this quadrature are $\pi$-periodic in the angle (a sine at odd frequency and $\sinh h_N$ are each antiperiodic). The predictor norms are exact in this quadrature since the frequencies of their squares are below $2L_g$. For the other functions take strip half-width $\sigma=8/N$. Let $z_*,w_*$ sum magnitudes over Taylor slots and spatial coefficients of $h_N,g$ respectively, weighted by $e^{n\sigma}$ for spatial frequency $n$. The code checks $z_*<20,\ w_*<200$.

For a $\pi$-periodic analytic function bounded by $M_*$ on this strip, the absolute quadrature error is at most $2M_* e^{-2L_g\sigma}/(1-e^{-2L_g\sigma})$. Shift the Fourier coefficient contours and sum the nonzero multiples of the grid frequency. For norms apply this to the product with the reflected conjugate and take a square root. The resulting additive norm error is at most $2M_*e^{-L_g\sigma}$. The argument works for vectors with the Euclidean norm by the same inner product bound.

In particular the code's allowance
$$
 \alpha=1000(1+w_*)\exp(z_*+95\sigma-L_g\sigma)
$$
is sufficient per slot for the mean of $C_N=\cosh h_N$ and the $L^2$ norm of $Q_g C_N$ computed with grid means. To see this, $C_N$ is bounded by $e^{z_*}$, and $C_N-g\langle C_N\rangle_{\rm grid}$ by $(1+w_*)e^{z_*}$. The ordinary coefficients have the same bounds by Cauchy. The last slot costs at most $P+1$ times as much by subtracting the preceding coefficients on the unit circle. Replacing the grid mean by the continuous mean costs at most the scalar quadrature error times the predictor norm, also covered by $\alpha$. The **rms** of last-slot pointwise bounds controls the grid norm uniformly in the disk.

With $\Lambda$ the absolute array of $\lambda$, the residual bound is thus
$$
 e=\Lambda(\operatorname{rms}_{\rm grid}(Q_g^{\rm grid} C_N)+\alpha+G\Delta_C),
$$
where a bare allowance in an array sum is applied to every slot. The diagonal part of (8) uses $|1-\lambda\langle C_N\rangle_{\rm grid}|+\Lambda(\Delta_C+\alpha)$ with the absolute value taken after subtraction.

### 5.4. The derivative and the fixed point test

The other term of (8) uses the columns
$$
 Y_n=Q_g\big[\lambda\sinh(h_N)k_n\sqrt2\sin nx\big],\qquad
 \beta_n=\langle\sqrt2\sin nx\rangle=\frac{2\sqrt2}{\pi n}.
$$
For each ordinary Taylor coefficient retain odd $n\le J=95$. A bound on the operator norm on mean-zero inputs is the square root of
$$
 \sum_{n\le J}\|Y_{n,i}\|_2^2-
 \left\|\sum_{n\le J}\beta_n Y_{n,i}\right\|_2^2 . \tag{10}
$$
This is exactly the squared Hilbert–Schmidt norm after right composition by the orthogonal projection off the constant, as is seen by extending the low-mode operator by zero and subtracting the contribution of the unit constant. It is important here that the constant is a unit vector in the full symmetric input space.

The code computes (10) with grid means and norms. The allowance **ali** adds at most the sum of per-column allowances $2\alpha|\lambda|_1 |k_n|_1$ to the norm. Indeed a column before parameter extraction has strip bound $\sqrt2(1+w_*)e^{z_*+J\sigma}|\lambda|_1 |k_n|_1$ with grid mean. Projecting the vector of columns in the input Hilbert space is contractive, so Section 5.3 applies to the vector norm in (10), even with the sum in place of the Euclidean norm of the strip bounds. Again the changes to continuous means are covered by the same allowance.

For modes above $J$, add $k_{J+2}(c)$ times the corresponding slot of $G\Lambda\sinh U$ and $10^{-9}$. In fact the constant multipliers decrease in $n$, and the positive-order multiplier sum there is at most $2(5/8)^{97}/(97(1-(5/8)^{97}))$, with $|G\Lambda\sinh U|_1<10^6$ checked. For the last slot one may use the whole operator bound $G\Lambda\sinh U\,\kappa$ in that slot. Add $G\rho\Lambda\Delta_S$ in all slots for the replacement of the true trace by $h_N$, using $L^\infty$ on the image of $K_q$ and $L^2$ on the multiplier error. Including the diagonal gives the array $J_*$ (**jnorm**).

The program searches for a positive array $y$ with
$$
 \begin{split}
 A_y&=e^U e^{S+\rho y},\\
 M_y&=\Lambda A_y\kappa(G\rho+2),\\
 e+J_* y+M_y y^2&<y\quad\text{slotwise},\\
 |J_*|_1+2|M_y|_1 |y|_1&<1 .
 \end{split} \tag{11}
$$
Here the 2 is in the constant slot. To verify this suffices, expand $\mathcal B(g+v)$ at $g$. The nonlinear change in $\cosh$ is bounded in $L^2$ by $A_y(\kappa y)(\rho y)$, and the extra change from $Q_{g+v}-Q_g$ is bounded by $y A_y\kappa y$. This gives the stated majorant for the remainder when $v$ has slot bounds $y$. Differentiating the map along a line in this ball gives the last Lipschitz bound in (11), by the same product estimates. The sup norm over the parameter disk of the spatial $L^2$ norm suffices for contraction. The set of holomorphic mean-zero corrections with the given slot bounds, continuous up to the disk boundary, is closed for this norm by Cauchy's formula. Thus there is a true analytic fixed point near the predictor. Conjugation symmetry gives reality for real parameters.

Finally the true mean differs from the grid mean of $C_N$ by at most
$\Delta_C+\alpha+A_y\kappa y$. The certificate encloses $d=2m/\pi-1$ using precisely this array. No numerical differentiation of equilibria is required.

### 5.5. Real sign tests and arithmetic

For $0\le q\le1/64$ use $c=0,r=1/32$. For the rest up to $30/64$ use intervals of length $1/64$ centered at $c$ with $r=1/64$. Use length and radius $1/128$ thereafter up to $74/128$. In every case $|\xi|\le1/2$ on the real interval. The code checks the derivative signs on closed dyadic subintervals (1024 per length $r/2$ up to $27/64$, increased to 4096 on $[5/64,6/64]$, and 128 per such length beyond $27/64$). For $v=\sum_{i<p}v_i\xi^i+\xi^p R$ it differentiates the polynomial exactly by interval operations and uses the following absolute error for derivative $j$ in $q$, with $b$ an upper bound on $|\xi|$:
$$
 r^{-j}\|R\|_\infty\sum_{l=0}^j
 \frac{j!}{(j-l)!}\frac{p!}{(p-j+l)!}
 \frac{b^{p-j+l}}{(1-b)^l}.
$$
This follows from Leibniz and Cauchy. Near zero divide out the known zero of $d$, shifting the Taylor coefficients and reducing $p$ by one. For $B_0=d/q$, the derivative of the first term of $W$ becomes
$$
 \frac{q(B_0')^2-B_0(B_0'+q B_0'')}{(B_0+q B_0')^2}.
$$
The coefficient of $t$ in $W'$ is positive, so in the subinterval touching zero only its finite lower bound for $t$ is needed. All other subintervals use both endpoints to enclose $t$. The verifier checks $d'>0$, the asserted signs of (3) and, on the crossing interval, the derivative of (3) as well as opposite signs in ordered subintervals there. On every crossing subinterval whose enclosure of $W'$ contains zero it also checks $0.27<t/(\pi(1+d))<0.28$, using a $10^{-6}$ inward margin.

The following details specify the trust assumptions of this finite check.

* Use IEEE 754 binary64, round to nearest, gradual underflow, correctly rounded elementary arithmetic and square root, no contraction or reassociation. The scalar balls **I** use midpoint and absolute radius. The radius includes $10^{-15}$ times the magnitude of the computed center for an arithmetic operation, and the helper **up** pads a bound upward by $10^{-15}$ times its magnitude and $10^{-290}$. The unit roundoff is $2^{-53}$. In particular a product radius before padding is $r_a(|b|+r_b)+|a|r_b+10^{-15}|{\rm fl}(ab)|$ with centers $a,b$. Each nonnegative contribution passes through at most five roundings before the padding, which leaves room also for rounding the final sum. Inversion uses a lower bound on $|a|-r_a>0$ and relative radius $10^{-15}+r_a/(|a|-r_a)$ times the magnitude of the computed inverse center. Endpoint extraction and square roots are padded as well. Tiny absolute padding covers subnormal errors. The compiler switches and replay are given in the README.
* The displayed balls for $\pi$ and $\sqrt2$ follow, for example, from Machin's formula with 14 terms of each alternating arctangent series and direct squaring, respectively. Sines on $[0,\pi/2]$ use the odd polynomial through degree 29 with error $<10^{-25}$. Exponentials for arguments of magnitude below 100 use degree 22 after division by 128, padding $10^{-20}$ before seven squarings. The logarithm scales by powers of two to $[1/2,1]$ and uses the odd series for twice the inverse hyperbolic tangent through degree 39 with argument at most $1/3$ and padding $10^{-19}$. Taylor-model exponential uses the through-degree-seven polynomial in the nonconstant part plus the exponential remainder bound $e^b b^8/8!$ for its magnitude sum $b$. Reciprocal uses the polynomial inverse through degree seven and divides the product residual by a lower bound on the denominator modulus. Only the untrusted predictor uses library trigonometric and hyperbolic functions.
* The auxiliary routine **check_strip** checks scalar margins in Section 4 with slack for conversion of the short decimals. The output in [check_output.txt](check_output.txt) shows rounded diagnostics. The tests use unrounded enclosures. In particular the positive and negative groups require margins above $.005$ in magnitude and the crossing group requires $W''<-5$. The first five controls try both incorrect one-sided signs throughout the crossing group, a derivative estimate reaching a Taylor disk boundary, and two insufficient strip majorants, $.08$ for the second exponent variation and $1.85$ for the integral coefficient. The latter two are rejected at the coefficient checks, before testing the final inequalities.

These calculations establish the finite assertion of Section 3. Together with the strip estimates this proves strict unimodality for every positive increment of the half-height.

## 6. How fast can the peak move?

We now strengthen the single-peak conclusion. Write $L_H,L_{HH},L_{HHH}$ for physical half-height derivatives throughout this section. The two arguments at the maximum have equal rate, with $x=H_s<h_*<y=H_s+s$. We compare the curvatures at these two different heights. In particular, a single trough alone would not justify the asserted convexity of $s\mapsto H_s$.

### 6.1. Additional derivative tests

Keep $q,t,d,W$ from Section 3. Primes in this subsection are $q$ derivatives. Define
$$
 v=(1+d)^{-1},\quad j=d'v^2,\quad k=-\pi H'=v/q+tj>0,
 \quad A=k'/k+2W'/W,\quad B=A+k'/k .
$$
Use the combinations
$$
 U=W''-AW',\quad
 V=W'''-(A+B)W''+(AB-A')W',\quad
 P_2=-U W^2-2\pi(W')^2.
$$
Applying $-(\pi/k)\partial_q$ to $\pi/W$ gives
$$
 L_H=\frac{\pi^2 W'}{kW^2},\quad
 L_{HH}=-\frac{\pi^3 U}{k^2W^2},\quad
 L_{HHH}=\frac{\pi^4 V}{k^3W^2},\qquad
 L_{HH}-2L_H^2=\frac{\pi^3 P_2}{k^2W^4}. \tag{12}
$$
The verifier checks the following signs on the same family of disks as in Section 5. The subscripts of $L$ always denote derivatives in $H$, even though we specify the intervals by $q$.

| Range in $q$ | Verified test | Consequence |
|---|---|---|
| $(0,1/64]$ | $qU>0$ | $L_{HH}<0$ |
| $[1/64,5/64]$ | $P_2<0$ | $L_{HH}<2L_H^2$ |
| $[5/64,27/64]$ | $L_{HHH}<0$ | $L_{HH}$ strictly decreases in height |
| $[3/16,27/64]$ | $P_2>0$ | $L_{HH}>2L_H^2$ |

For reproducibility, **shape** uses the Section 5.5 enclosures through derivative four of $d$. The local variable called **s** there is $t=-\log q$, independent of the stretch. With $a=d/d'$ one can check the code by the identities
$$
 \begin{aligned}
 j'&=d''v^2-2(d')^2v^3,\qquad
 j''=d'''v^2-6d'd''v^3+6(d')^3v^4,\\
 k'&=-v/q^2-2j/q+tj',\\
 k''&=2v/q^3+3j/q^2-3j'/q+tj'',\\
 W'''&=a'''/q-3a''/q^2+6a'/q^3-6a/q^4
            +tj''-3j'/q+3j/q^2-2dv/q^3 .
 \end{aligned}
$$
The derivatives of $a$ follow by differentiating $a d'=d$ three times. In particular the highest derivative term of $a'''$ is $-d\,d^{(4)}/(d')^2$.

For the first disk **tail_curvature** avoids divisions by $q$. With $B_0=d/q$ and $R=B_0/d'$ one has
$$
 \begin{aligned}
 W&=R+(qt)B_0v,\qquad q W'=q(R'-B_0v)+(qt)j,\\
 q W''&=qR''+(qt)j'-2j+B_0v,\\
 q A&=\frac{-v-2qj+(qt)qj'}{v+(qt)j}+2q W'/W .
 \end{aligned}
$$
The cell $(0,b]$ uses $0<qt\le-b\log b$ by monotonicity. Since the code checks $qA<0$, the lower bound for $W'$ from Section 5.5 suffices to bound $qU=qW''-(qA)W'$ from below on that cell. Thus a singular logarithm at zero requires no finite upper bound.

We have $L(\infty)=\pi$ by $d(0)=0$, $d'(0)>0$ and (3). Consequently there is a unique $h_\infty<h_*$ with $L(h_\infty)=\pi$, and $L<\pi$ for all $H>h_\infty$. At $q=26/64$ the code checks $W>1$, at $q=27/64$ it checks $W<1$. On each intervening cell whose enclosure of $W$ contains 1 it tests
$$
 .02505 < H < .02520,\qquad
 .98 < -\frac{\pi^2 C e^{-\pi H}}{2 L_H} < 1.01,
 \qquad C=2d'(0)\in(4.03,4.06). \tag{13}
$$
Likewise, on each possible zero cell of $W'$ in the minimum bracket, it checks
$$
 .29 < -\frac{L_{HHH}}{24L_{HH}} < .52. \tag{14}
$$
Both sets of possible cells are explicitly checked to be nonempty. The bounds on $C$ come from the first disk. These tests use inward slack in the code. A sixth negative control exchanges the two sides of the $P_2$ sign comparison.

### 6.2. Comparing the two slopes on a common level

For each $s>0$, $L(x)=L(y)<\pi$, so $h_\infty<x<h_*<y$. In particular $3/16<q(x)<27/64$ by the minimum and level brackets. Put $a=-L_H(x)>0,\ b=L_H(y)>0$. The implicit function theorem gives analytic dependence on $s$. Differentiating the level equation twice gives
$$
 H_s'=-\frac{b}{a+b},\qquad
 H_s''=\frac{b^2 L_{HH}(x)-a^2 L_{HH}(y)}{(a+b)^3}, \tag{15}
$$
where primes on $H_s$ now mean stretch derivatives.

If $q(y)\le5/64$, (12) and the table give
$L_{HH}(x)>2a^2$ and $L_{HH}(y)<2b^2$, proving $H_s''>0$. If $q(y)>5/64$, $L_{HH}$ is strictly decreasing throughout $[x,y]$ by the third-derivative test. We also know $L_{HH}(x)>0$. If $L_{HH}(y)\le0$, (15) is positive immediately. Otherwise put $\Delta=L(x)-L(h_*)=L(y)-L(h_*)>0$. Integrating the derivative of $L_H^2$ from the trough, we get
$$
 a^2=2\int_x^{h_*}L_{HH}(-L_H)\,dH < 2L_{HH}(x)\Delta,
 \qquad
 b^2=2\int_{h_*}^y L_{HH}L_H\,dH > 2L_{HH}(y)\Delta .
$$
These strict inequalities again give $H_s''>0$. This proves global strict convexity without any two-dimensional grid of pairs or steps.

### 6.3. Sharp limits and the two approach laws

As $s\downarrow0$, the straddling condition implies $H_s\to h_*$. Set $m_s=H_s+s/2$. By real analyticity the symmetric difference
$$
 \frac{L(m+s/2)-L(m-s/2)}s
 =L_H(m)+\frac{s^2}{24}L_{HHH}(m)+O(s^4)
$$
extends to an even analytic function of $s$ near $(h_*,0)$. Its derivative in $m$ there is $L_{HH}(h_*)>0$. Thus $m_s$ extends analytically and evenly, and (14) gives
$$
 H_s=h_*-\frac{s}{2}+\alpha s^2+O(s^4),
 \qquad \alpha=-\frac{L_{HHH}(h_*)}{24L_{HH}(h_*)}\in(.29,.52).
$$
Strict convexity and (15) now imply $-1/2<H_s'<0$ and $H_s>h_*-s/2$ for every $s>0$.

As $s\to\infty$, $L(y)\to\pi$ implies $x\to h_\infty$. To obtain the leading correction, (3) and analyticity at $q=0$ give
$$
 W=1+\pi H d'(0)q+O(q),\quad
 q=e^{-\pi H}(1+O(H e^{-\pi H})),\quad
 L(H)=\pi-\frac{\pi^2 C}{2}H e^{-\pi H}+O(e^{-\pi H}).
$$
Here $td/(1+d)=\pi H d$, $q\le e^{-\pi H}$ and $D=2d/(1+d)$, so $C$ is the same leading deficit coefficient as in ZC. Matching $L(x)=L(x+s)$ and using $L_H(h_\infty)<0$ first gives $x-h_\infty=O(s e^{-\pi s})$. Substituting this once more and applying (13) yields
$$
 H_s=h_\infty+\beta s e^{-\pi s}+O(e^{-\pi s}),\qquad
 \beta=-\frac{\pi^2 C e^{-\pi h_\infty}}{2L_H(h_\infty)}\in(.98,1.01).
$$

The image of $s\mapsto H_s$ is exactly $(h_\infty,h_*)$. Its derivative increases to zero, since a negative limiting derivative would contradict the finite limiting height. Both derivative endpoints are therefore sharp. In the original variables this also gives the exact common intervals of increase and decrease. At $0<H\le h_\infty$ every ratio has positive height derivative, and at $H\ge h_*$ every ratio has negative height derivative. At every height strictly between those two endpoints the derivative changes from positive to negative at precisely one stretch.
