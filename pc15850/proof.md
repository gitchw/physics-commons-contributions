# A two-degree-of-freedom positive subclass with an explicit convergence domain

## Statement

For \(\varepsilon _1,\varepsilon _2>0\), set

\[
 H(q,p)=\sum_{j=1}^{2}\nu_j\left(\frac{p_j^2+q_j^2}{2}+\frac{\varepsilon_j}{4}q_j^4\right),
 \qquad (\nu_1,\nu_2)=(1,\sqrt2).
\]

The origin is a positive-definite elliptic equilibrium with Diophantine frequency vector \((1,\sqrt2)\). There is a real-analytic local symplectic change of variables taking \(H\) to

\[
 B(I_1,I_2)=\nu_1 E_{\varepsilon _1}(I_1)+\nu_2 E_{\varepsilon _2}(I_2),
\]

where each \(E_\varepsilon\) is analytic on

\[
 |I|<\frac{1}{200\varepsilon}.
\]

Consequently the Birkhoff normal form converges on the explicit polydisc

\[
 |I_1|<\frac{1}{200\varepsilon _1},\qquad
 |I_2|<\frac{1}{200\varepsilon _2}.
\]

Moreover

\[
 E_\varepsilon(I)=I+\frac{3\varepsilon}{8}I^2+O(I^3),
\]

so the action Hessian of \(B\) at the origin is

\[
 \operatorname{diag}\left(\frac{3\nu_1\varepsilon _1}{4},
                          \frac{3\nu_2\varepsilon _2}{4}\right),
\]

and is invertible. This gives a concrete two-degree-of-freedom, twist-positive subclass of PC-15850. It does not assert the corresponding implication for coupled Hamiltonians.

## 1. Arithmetic of the frequency

For \(k=(k_1,k_2)\in\mathbb Z^2\setminus\{0\}\),

\[
 |k_1+\sqrt2 k_2|\,|k_1-\sqrt2 k_2|=|k_1^2-2k_2^2|\ge 1.
\]

The second factor is at most \(2(|k_1|+|k_2|)\). Hence

\[
 |k_1+\sqrt2 k_2|\ge \frac{1}{2(|k_1|+|k_2|)}.
\]

Thus \((1,\sqrt2)\in DC_2(1/2,1)\) in the convention used by the problem statement.

## 2. One quartic oscillator

Write

\[
 h_\varepsilon(q,p)=\frac{p^2+q^2}{2}+\frac{\varepsilon}{4}q^4,
 \qquad
 V_\varepsilon(q)=\frac{q^2}{2}+\frac{\varepsilon}{4}q^4.
\]

For small positive real energy \(E\), its action is

\[
 I_\varepsilon(E)=\frac{1}{\pi}\int_{q_-(E)}^{q_+(E)}
             \sqrt{2(E-V_\varepsilon(q))}\,dq.
\]

This is the usual \(1/(2\pi)\) integral over the closed energy oval. Put

\[
 a=\varepsilon E,
 \quad \sigma(a)=\sqrt{1+4a},
 \quad y(a)=\frac{2}{1+\sigma(a)},
 \quad \xi(a)=\sqrt{y(a)},
 \quad b(a)=1-y(a),
\]

using the branches equal to \(1\) at \(a=0\). The positive turning point is
\(q_+(E)=\sqrt{2E}\,\xi(a)\). Since \(1-y-a y^2=0\), the substitution
\(q=\sqrt{2E}\,\xi(a)t\) gives

\[
 1-y t^2-(1-y)t^4=(1-t^2)(1+b t^2).
\]

Therefore

\[
 I_\varepsilon(E)=E\,\phi(a),
\]

where

\[
 \phi(a)=\frac{4}{\pi}\,\xi(a)J(b(a)),
 \qquad
 J(b)=\int_0^1\sqrt{1-t^2}\sqrt{1+b t^2}\,dt. \tag{1}
\]

For \(|a|<1/4\), the disk \(1+4a\) avoids the non-positive real axis. The principal square root has positive real part, so

\[
 |b|=\left|\frac{\sigma-1}{\sigma+1}\right|<1.
\]

The integral in (1) is then represented by the uniformly convergent binomial series in \(b t^2\). Thus \(\phi\) and \(I_\varepsilon(E)\) are holomorphic for \(|\varepsilon E|<1/4\), with \(\phi(0)=1\).

## 3. A quantitative inverse domain

The following elementary bounds are included to make the convergence domain explicit. If \(|a|\le 1/100\), the chosen branch has \(\operatorname{Re}\sigma>0\), so \(|\sigma+1|>1\). Put \(u=|\sigma-1|\). The identity

\[
4|a|=|\sigma-1|\,|\sigma+1|\ge u(2-u)
\]

first gives \(u<1\), and then the increasing function \(u(2-u)\) gives \(u<1/40\). Hence \(|b|<1/96\). Applying the same argument to
\(\xi^2=1-b\) gives

\[
 |\xi-1|<\frac1{190}.
\]

Since \(|\sqrt{1+b t^2}+1|>3/2\),

\[
 \left|\sqrt{1+b t^2}-1\right|\le \frac23 |b|t^2.
\]

Using
\(\int_0^1t^2\sqrt{1-t^2}\,dt=\pi/16\) and \(J(0)=\pi/4\), this gives

\[
 \left|\frac{J(b)}{J(0)}-1\right|\le \frac{|b|}{6}<\frac1{576}.
\]

Consequently

\[
 |\phi(a)-1|
 <\frac1{190}\left(1+\frac1{576}\right)+\frac1{576}
 =\frac{767}{109440}<\frac1{140}. \tag{2}
\]

On the larger disk \(|a|\le 1/50\), the same calculation gives \(|b|<1/46\),
\(|\xi-1|<1/90\), and

\[
 |\phi(a)-1|<\frac1{90}\left(1+\frac1{276}\right)+\frac1{276}
 =\frac{367}{24840}<\frac1{65}. \tag{3}
\]

Cauchy's estimate applied on the disk \(|a|\le1/50\) now gives

\[
 |\phi'(a)|\le 2 \qquad (|a|\le1/100). \tag{4}
\]

Let

\[
 R_\varepsilon=\frac1{100\varepsilon}.
\]

Equations (2) and (4) imply, for \(|E|\le R_\varepsilon\),

\[
 |I_\varepsilon(E)-E|\le \frac{|E|}{140},
 \qquad
 |I_\varepsilon'(E)-1|
 \le \frac1{140}+\frac{2}{100}=\frac{19}{700}<\frac12. \tag{5}
\]

The derivative bound makes \(I_\varepsilon\) injective on the disk
\(|E|<R_\varepsilon\). On its boundary, Rouché's theorem and the first bound in (5) show that every \(I\) satisfying

\[
 |I|<\left(1-\frac1{140}\right)R_\varepsilon
\]

has exactly one preimage in that disk. In particular the inverse
\(E_\varepsilon=I_\varepsilon^{-1}\) is holomorphic on

\[
 |I|<\frac1{200\varepsilon}. \tag{6}
\]

Expanding (1) at \(a=0\) gives

\[
 \phi(a)=1-\frac38a+O(a^2),
 \quad I_\varepsilon(E)=E-\frac{3\varepsilon}{8}E^2+O(E^3),
\]

and inversion gives

\[
 E_\varepsilon(I)=I+\frac{3\varepsilon}{8}I^2+O(I^3). \tag{7}
\]

## 4. Analytic symplectic normalization in one degree of freedom

We use the standard analytic action lemma. If \(h=p^2/2+V(q)\) has a nondegenerate elliptic minimum at the origin and its action \(I(E)\) is holomorphic with \(I'(0)>0\), then there are real-analytic canonical coordinates \((Q,P)\) near the origin such that

\[
 h=B\left(\frac{Q^2+P^2}{2}\right),
 \qquad B=I^{-1}.
\]

For completeness, on each small real energy oval define the angle by normalized Hamiltonian time,
\(\theta=2\pi t/T(E)\), with \(T(E)=2\pi I'(E)\). The identity
\(dI\wedge d\theta=dq\wedge dp\) follows by differentiating the enclosed-area integral. Hence
\(Q=\sqrt{2I}\cos\theta\), \(P=\sqrt{2I}\sin\theta\) are canonical and \(h=B((Q^2+P^2)/2)\) away from the origin. Writing \(V(q)=q^2W(q)\), \(W(0)=1/2\), and using the analytic turning-point branch in Section 2 shows that the even and odd parts of these expressions have convergent power series in \(q,p\). They therefore extend through the origin as a real-analytic symplectic germ. This is the one-degree-of-freedom analytic action-angle construction.

Applying the lemma to \(h_\varepsilon\) and using (6) gives a real-analytic symplectic map on a neighborhood of the origin whose normal-form action variable has the explicit convergence disk in (6).

## 5. The two-degree-of-freedom system

For \(j=1,2\), apply the one-degree-of-freedom map to \(h_{\varepsilon_j}\), and take their direct product. Multiplying the \(j\)-th Hamiltonian by \(\nu_j\) multiplies its normal form by \(\nu_j\) and leaves its action variable unchanged. Therefore the product map is real analytic and symplectic and gives

\[
 H=B(I_1,I_2)=E_{\varepsilon_1}(I_1)+\sqrt2\,E_{\varepsilon_2}(I_2).
\]

The convergence polydisc is the product of the two disks in (6). Equation (7) gives the displayed non-singular Hessian. Since the map is an actual analytic canonical conjugacy, the convergent series here is not inferred from finitely many formal coefficients.

## 6. Relation to PC-15850 and limits

The founding card asks whether convergence of the Birkhoff normal form forces analytic conjugacy in general. This theorem proves the implication for a concrete two-degree-of-freedom setting with Diophantine frequency, positive definite twist, and an explicit action-domain bound. The Hamiltonian is separable, so the result does not settle the coupled two-degree-of-freedom case.

The proposed issue [#14256](https://github.com/OpenRSI-Foundation/physics-commons/issues/14256), read at its pinned commit, gives a three-degree-of-freedom negative construction and explicitly leaves the invertible action-Hessian and two-degree-of-freedom variants distinct. The present result supplies a rigorous positive subclass in that remaining scope.
