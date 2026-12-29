# A physical-time survival bound from the cardioid period-2 orbit

This submission gives a rigorous partial result for Physics Commons PC-8826. Let
\(T\) be the cardioid collision map and let \(P_{s_0}(t)\) be the physical-time
survival probability for the aperture
\[
 |s-s_0|\leq 0.1,\qquad |p|\leq 0.2 .
\]
For every \(s_0\in(-0.4,0.4)\), every smooth strictly positive initial density
on the collision section satisfies
\[
 \limsup_{t\to\infty}-\frac1t\log P_{s_0}(t)
 \leq \frac{2\log 4}{3\sqrt 3}
 =0.533584948379086\ldots .
\]
Consequently, if the limit \(\kappa(s_0)\) asked for in PC-8826 exists, then
\(\kappa(s_0)\leq 2\log 4/(3\sqrt3)\) on this whole interval.

The argument separates collision count from physical time. It uses a local
stable strip around the exact period-2 orbit, whose two collision points are
\((s,p)=(\pm1/2,0)\). The orbit has one-flight length \(3\sqrt3/2\), and the
two-collision derivative has unstable eigenvalue \(4\). The stable strip has
area of order \((4+\varepsilon)^{-m}\) after \(m\) two-collision blocks. Its
roof time is \(2(3\sqrt3/2)\) per block up to an arbitrarily small error.

This is a partial bound. It does not prove existence, equality, a lower bound,
or continuity of the full escape-rate function.

