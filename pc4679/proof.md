# Exact binary endpoints near a positive-volume set of spatial initial data

## 1. Statement

Fix **any** three positive masses and any designated pair, called 1 and 2. Use gravitational constant 1, center of mass and total momentum zero, and the ordinary Euclidean metric in the resulting twelve-dimensional phase space $X$ of initially distinct positions and their momenta. Write $H$ for physical energy and $\mathbf C$ for total angular momentum. Set

$$
\begin{aligned}
B_T &= \{x\in X\mid\text{the first forward singularity occurs by }T
                  \text{ and is a binary collision of 1 and 2}\},\\
A_T &= \{x\in X\mid\text{there is a binary endpoint of any pair in either
                       direction within time }T\},\\
d_T(x)&=\operatorname{dist}(x,A_T),\\
D_T(x)&=\operatorname{dist}\big(x,B_T\cap
                  \{H=H(x),\ \mathbf C=\mathbf C(x)\}\big).
\end{aligned}
$$

The singularity must be a finite endpoint of the collision-free solution and the third body must stay separate. Distances use initial data. In particular $d_T\le D_T$. No continuation past a singularity is counted.

**Theorem.** There is a positive twelve-dimensional Lebesgue measure set $S$ of complete, collision-free, spatial data with $H<0$ and $\mathbf C\ne0$ with the following properties.

1. For $x\in S$, every $\eta>0$ and all sufficiently large $T$,
   $$
   T^{-3/2}(\log T)^{-1/2-\eta}
   \ \lesssim_{x,\eta}\ d_T(x)\ \le\ D_T(x)
   \lesssim_{x,\eta}\ T^{-3/2}(\log T)^{1/2+\eta}.
   $$
   Thus the logarithmic exponent is $-3/2$ even with the two different optimization domains.
2. For each $x\in S$, there are $K,\rho_0>0$ such that whenever
   $0<\rho<\rho_0$,
   $$
   K/\rho\le T\le \exp(\rho^{-1/24}),
   \qquad
   \sup_{y\in B_X(x,\rho)}D_T(y)\le K/T .
   $$
   This supremum includes **every** initial state in an ambient open ball, including states off the invariant tori. The comparison point preserves the integrals of $y$. In particular the largest possible radius of a collision-free open ball contained in $B_X(x,\rho)$ is at most $K\exp(-\rho^{-1/24})$.

Here and below the masses remain fixed throughout every limit. The exponent $1/24$ is convenient and is not claimed optimal. The estimates also hold on a positive surface measure set at any prescribed negative energy. More precisely, there is a nonempty open interval $\mathcal I\subset(0,\infty)$ such that at every fixed $H_0<0$ and fixed vector $\mathbf C_0$ with $\sqrt{-H_0}\,|\mathbf C_0|\in\mathcal I$, the centers can be taken of positive induced measure on the regular eight-dimensional joint level.

**Scope.** Part 2 controls holes on all sufficiently small scales around each of many centers. It does not exclude a still smaller hole at a given distance from the center. It leaves open whether the closure of the binary endpoint data contains a nonempty open set, as asked in [PC-4679](https://openrsi.foundation/openrsi-physics/commons/p/PC-004679/).

## 2. The input supplied by the lunar construction

The two parts of the construction are proved in [lunar.md](lunar.md) and [kam.md](kam.md). We specify their interface here. The hierarchy parameter is chosen small once. It stays fixed when $T$ grows. Near the resulting tori we use the following coordinates.

* Work first on $H=-1$. Use inner Kustaanheimo–Stiefel (KS) regularization and reduce at angular momentum magnitude $C>0$ by rotations. There are four Hamiltonian degrees of freedom and a regular seven-dimensional zero level of the regularized Hamiltonian. The regularized time $s$ satisfies $dt/ds=r$, the inner separation. The collision set $Z$ is smooth of codimension three on this level. The vector field at a collision is not tangent to $Z$. In a whole neighborhood of the tori, the third body stays a positive distance from both inner bodies.
* Let $c$ be a positive constant multiple of $C$. There is an open parameter box in $(c,\alpha)$, $\alpha\in\mathbb R^3$, with a compact positive four-dimensional measure subset $E$. For parameters in $E$ the reduced flow is linear in angles $\theta\in\mathbb T^4$ on embedded tori, with velocity $\lambda(c,\alpha)(1,\alpha)$, $\lambda>0$. In this file angles are measured in turns. The factor $2\pi$ from radians is absorbed into $\lambda$. The translation is irrational. Each torus has a transverse intersection with $Z$.
* Including $c$ in both domain and range, the torus parametrizations $F(c,\alpha,\theta)$ extend to smooth local diffeomorphisms on an open parameter neighborhood times the entire angle torus. By shrinking about a support point and using compactness of the embedded torus one may take a single injective chart. Indeed any two colliding sequences over shrinking boxes would have limit angles equal by injectivity at the center, contrary to local invertibility. The extended chart stays on the regularized zero level. In it, $c$ remains an exact integral, and angles and parameters satisfy
  $$
  \dot\alpha=R_1,\qquad
  \dot\theta=\lambda(c,\alpha)(1,\alpha)+R_2 .
  $$
  On a parameter tube of radius $r_0$ around $E$, for all sufficiently small $r_0$,
  $$
  |R_1|+|R_2|\le \exp(-r_0^{-1/24} \,L)
  \tag{1}
  $$
  for **any fixed** $L>0$, with the threshold depending on $L$. In fact the power obtained in [kam.md](kam.md) is strictly greater than $1/24$. Smooth extension here does not assert invariance in the gaps of $E$.

For clarity about dimensions, fixing the angular momentum **vector** removes three dimensions, quotienting by its circle stabilizer removes one more, and fixing energy leaves seven. Varying $c$ gives eight. At ordinary initial data one can also vary the direction of the vector and the angle of the configuration about it, giving eleven. The outer nonradial ellipse provides a smooth moving frame. At fixed vector, nearby reduced initial data can therefore be lifted smoothly with that vector and close to any chosen initial lift. Collision is invariant under these rotations. Reconstruction over finite regularized times is valid by the smooth rotationally equivariant flow on the compact rotation fibers.

For general negative energy use the similarity
$$
(q,p,t)\longmapsto (a q,a^{-1/2}p,a^{3/2}t),\qquad a>0 .
$$
Energy scales by $a^{-1}$ and angular momentum by $a^{1/2}$. A neighborhood of a given regular initial datum is thus smoothly described by these reduced coordinates, three rotations and a scale. All initial coordinate changes used for distances are locally Lipschitz in both directions. They are made **away** from collision. No Lipschitz bound on physical momenta at impact is needed.

## 3. Uniform control of time and displacement

Shrink the parameter patch when needed. On its compact core the integral of the nonnegative function $r$ along any linear torus orbit of regularized length one has a strictly positive lower bound. Otherwise by compactness some unit segment would lie in $Z$, impossible by transversality of the vector field. Here one can first take parameters in $E$, then use continuity nearby. A uniform upper bound holds as well. Thus regularized lengths $s$ and physical durations $t$ satisfy
$$
m s-M\le t\le M s
\tag{2}
$$
with fixed positive constants on those tori and on trajectories staying sufficiently close to such linear segments on each unit interval. A compact interval of similarities is harmless. On a segment ending at the first hit of $Z$, $r$ is strictly positive before the hit. It has a quadratic zero at the hit by the oscillator equation in [lunar.md](lunar.md). The integral gives finite physical time, the inner separation tends to zero, and the physical collision-free orbit ends there.

Here is the estimate we will use repeatedly. Start within $O(\rho)$ in parameters of a fixed point of $E$. For regularized durations of either sign up to $M_1\exp(\rho^{-1/24})$, the trajectory differs from
$$
(c,\alpha,\theta+s\lambda(c,\alpha)(1,\alpha))
\tag{3}
$$
with its own initial parameters by less than $\exp(-L_1\rho^{-1/24})$ for any fixed $M_1,L_1$ and sufficiently small $\rho$. Indeed stop at the edge of a slightly wider parameter tube. Integration gives errors at most $|s|\sup |R_1|$ in parameters and $O((|s|+s^2)\sup |R|)$ in angles. Use (1) with a sufficiently large constant. The stopping boundary cannot be reached. The same estimates apply to the regularized continuation if needed to locate a hit. In particular (2) applies before the first collision. These arguments are uniform in the initial angles.

## 4. Aiming at an exact collision

Choose a transverse collision on one torus and use the implicit function theorem in the extended chart. Locally the collision points on each nearby parameter slice form a smooth arc
$$
(u(c,\alpha,b),w(c,\alpha,b))\in\mathbb R\times\mathbb R^3
$$
in lifted angle coordinates. Its projection $g=w-\alpha u$ is immersed at the chosen point, since the flow there is not tangent to $Z$. After permuting the last three coordinates, take $g_1=b$ on a small fixed interval and shrink the parameter patch. The arc exists even for extended slices, without requiring those slices to be flow invariant. Retain positive measure in $E$ by choosing a support point.

Write initial lifted angles as $(v,z)$, and $\beta=z-\alpha v$ modulo one. Suppose for an integer $n>0$ and some $b$ in the arc,
$$
\big\|\beta+n\alpha-g(c,\alpha,b)\big\|_{\mathbb T^3}\le h .
\tag{4}
$$
We can always take $h=2$ in the Euclidean torus metric. Hold $c,v,z,b$ fixed and vary $\alpha$ to $\alpha'$. At regularized time
$$
s'=\frac{n+u(c,\alpha',b)-v}{\lambda(c,\alpha')}
$$
the first coordinate of (3) is correct. To cover its small error for the actual flow, replace $n+u-v$ by $n+u-v+\xi$ in the numerator. In lifted angles, after choosing the integers in (4), the residual equations for an exact hit are
$$
\xi+e_0=0,\qquad
d+n(\alpha'-\alpha)+O(|\alpha'-\alpha|)+\alpha'\xi+e'=0 ,
\tag{5}
$$
where $|d|\le h$, the big-O term is a smooth difference independent of $\xi$, and the continuous errors $e$ are bounded by the estimate following (3). All lifts of initial angles are chosen in bounded sets.

If $n$ is large, the errors are $o(h)$, and the parameter variation is allowed within the tube, (5) has a zero with $|\alpha'-\alpha|\le 3h/n$. Indeed use the first equation to set the new $\xi$ equal to $-e_0$, and the second to set the new $\alpha'-\alpha$ equal to the negative sum of the other terms divided by $n$. This continuous map preserves the product of the closed ball of radius $3h/n$ and $|\xi|\le h/(4+4\sup|\alpha'|)$, so Brouwer's theorem applies. This argument goes through the gaps of the Cantor set. It does not round a frequency to a surviving torus.

Lift the initial datum at these parameters, retaining the same energy and angular momentum vector. Its initial displacement is $O(h/n)$. By (2) the physical time is at most a constant times $n$. If there is an earlier hit, stop there. Only the designated pair can collide in this neighborhood.

In particular for all $y\in B_X(x,\rho)$ centered at ordinary points over this patch of $E$, choose $n=\lfloor b_0 T\rfloor$ with $b_0>0$ sufficiently small and use $h=2$. For $T\ge K/\rho$ with $K$ sufficiently large all changes are $O(\rho)$, so §3 applies up to the asserted upper time. This proves part 2, including the bound on holes by testing their centers.

## 5. A metric estimate with parameter-dependent targets

We give the argument since treating the arc as independent of frequency would not justify the claimed exponent.

Fix $c$. In a small frequency cube extend the last two components $G(\alpha,b)$ of $g=(b,G)$ smoothly and periodically in $\alpha$ to a unit cube, agreeing on a smaller patch. Use a cutoff in lifted coordinates, taking the cube boundary outside the patch. Take $b$ in a closed interval $I_0$ of positive length strictly inside a unit interval. On the product of uniform $\alpha,\beta$ in unit three-tori, count $n\in[N,2N)$ with
$$
x=\beta+n\alpha,\qquad x_1\in I_0,\qquad
\|x_\perp-G(\alpha,x_1)\|_{\mathbb T^2,\infty}<h .
$$
Here $0<h<1/4$. Each event has probability $p=|I_0|(2h)^2$. Two events with gap $k>0$ have joint probability $p^2(1+O(1/k))$ for large $k$, uniformly in $h$. To see this, $x,\alpha$ are independent uniform. Fix $x_1,\alpha_1$, whence $x_1'=x_1+k\alpha_1$ is fixed as well. If both are in $I_0$, change $x_\perp$ to its uniform offset from $G(\alpha,x_1)$. For each offset, the second offset equals the first plus
$$
k\alpha_\perp+G(\alpha,x_1)-G(\alpha,x_1').
$$
As a function of $\alpha_\perp$ this is a covering of degree $k^2$ with Jacobian $k^2(1+O(1/k))$. Indeed the derivative perturbation is uniformly bounded, so the map is a local diffeomorphism homotopic to multiplication by $k$. Its pushforward density is $1+O(1/k)$. Finally $x_1,x_1'$ are independent uniform. This proves the assertion. For the finitely many smaller gaps bound joint probability by $p$.

The variance of the count is $O(Np+Np^2\log(2N))$. The probability of no hit is $O((Np)^{-1}+\log(2N)/N)$. Take $N=2^j$ and $h=N^{-1/2}j^{1/2+\eta}$. The series is summable. By Borel–Cantelli almost every $(\alpha,\beta)$ has a hit in every sufficiently late block. This remains true on restriction to the surviving parameters, since we discarded an ambient null set. Fubini applies to $c,v$ since $z\mapsto\beta$ preserves uniform measure. Equation (4) follows with a constant multiple of $h$. Use §4, for example with tube size $N^{-1/2}$, to obtain the upper estimate for $D_T$ by taking a dyadic block below a sufficiently small fixed multiple of $T$.

## 6. Lower bound against arbitrary initial perturbations

We need control of **all** contacts of a torus with $Z$. The extended parametrization is a smooth local diffeomorphism. The inverse image of $Z$ is a smooth codimension-three submanifold. By Sard's theorem applied to its projection onto $(c,\alpha)$, for almost every parameter its fiber $Z_{c,\alpha}$ is a compact smooth one-manifold. This includes almost every parameter in $E$. For each such parameter there is a constant $K_0$ so that any nearby extended-chart collision at parameter distance $d$ has angle distance at most $K_0d$ from $Z_{c,\alpha}$, by finitely many implicit function charts and compactness. No other pair can collide there.

For a fixed such torus the Haar measure of angles whose linear trajectories of length at most $N$ in either direction come within $h$ of this curve is $O((1+N)h^2)$. For each unit interval, the sweep of the compact curve is covered by $O(h^{-2})$ balls of radius $O(h)$ by its Lipschitz parametrizations, and each ball has volume $O(h^4)$. This also proves that almost every starting angle avoids exact contacts forever. By (2) the corresponding ordinary trajectories are complete. Set $N=2^j$ and $h=N^{-1/2}j^{-1/2-\eta}$. Summability gives eventual avoidance for almost every angle, also for durations up to any fixed integer multiple of $N$.

Suppose now that an arbitrary ordinary state within distance $d\le \epsilon h/N$ of such a center has an endpoint within physical time $N$. Its initial reduced coordinates, with its own energy normalization and angular momentum, differ by $O(d)$. Use (3) in a tube of size $N^{-1/2}$. The trajectory is controlled in both directions to regularized time $O(N)$ with constant chosen large enough by (2). Hence the alleged hit occurs in the chart within that duration. At the hit, parameter distance from the central torus is $O(d)+o(h/N)$ and angular distance from the central linear trajectory is $O((1+N)d)+o(h)$. The compact-fiber estimate would force an approach within $h$ for sufficiently small fixed $\epsilon$, a contradiction. This proves the lower bound for $d_T$, with no restriction on the perturbed integrals. Dyadic comparison gives both estimates for all large real $T$.

Intersect the full measure conditions for a countable sequence of positive $\eta$ decreasing to zero. The surviving parameters have positive measure, the angle exceptions are null, and the chart is locally invertible. Lifting and varying the scale as in §2 gives the asserted positive volume. Planar initial data can be removed as a null set.
For the joint-level assertion note that the parameter box in [kam.md](kam.md) can be a product. Its Diophantine exclusions depend only on $\alpha$. Restricting about a support point of the surviving frequency set, the same transverse arc is available for a whole interval of $c$ and a common positive measure set of $\alpha$. For each fixed $c$ the extended chart is locally invertible on the seven-dimensional level, and $Z$ still has codimension three there by [lunar.md](lunar.md), §6. Apply Sard on that slice, and use §5 for this fixed $c$. Restore the one rotation about the prescribed vector. Finally the $H=-1$ magnitude equals $\sqrt{-H_0}\,|\mathbf C_0|$ before rescaling. This proves the assertion with the corresponding magnitude interval. The unrestricted lower bound and full-ball estimate persist because the extended charts used for comparison still include neighboring values of $c$.

This completes the proof with the constructions in [lunar.md](lunar.md) and [kam.md](kam.md).
