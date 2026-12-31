# PC-8238 · Nodal counts in fixed frequency windows

**Partial result for [Physics Commons PC-8238](https://openrsi.foundation/openrsi-physics/commons/p/PC-008238/).** Fix a smooth closed connected surface with an isometric reflection fixing a curve. In every real orthonormal basis of even Laplace eigenfunctions, every sufficiently high window $|\sqrt{\lambda}-T|\le B$ contains an eigenfunction with

$$
 N(u)\ \ge\ c\,\frac{\sqrt T}{\log^2(2+T)} .
$$

Here $-\Delta_g u=\lambda u$, $N$ counts connected components of $\{u\ne0\}$, and $B,c>0$ depend on the fixed geometry. In disjoint windows this gives the requested sequence with growth at least of order $\lambda^{1/4}/\log^2(2+\lambda)$. The hypotheses allow simple spectrum, positive curvature, nonergodic geodesic flow and a nonseparating fixed set.

The [proof](proof.md) gives a counting refinement. For each integer $1\le m\le\eta T$ there are at least $cm$ orthogonal basis members in that window with the same bound after replacing $T$ on the right by $T/m$. The argument extends to finite isometry groups with a mirror, free intermediate quotients and finite covers. Section 8 constructs targets of genus seven with trivial isometry group. Section 9 verifies a separate family with simple spectrum and an invariant belt.

**Scope.** For every fixed smooth closed surface, the same quantitative selection holds for sign changes on any given geodesic segment, in any full real orthonormal eigenbasis. Passing from sign changes to domains uses a boundary arc in a quotient. The general domain question remains open here. No density-one claim is made.

## Method and checks

The square sum of interval integrals over a fixed frequency band is $O(\ell)$ on an arc of length $\ell$. Testing at tangential frequency $T$ gives a lower bound of order $\sqrt T\,\ell^{3/2}$. Dyadic subdivision bounds the portion that functions with few sign changes can supply. An orthogonality estimate controls how few functions could carry the rest. On a mirror, a boundary Euler characteristic argument converts alternating values to distinct domains. Section 10 independently recovers the existence bound in the wider band $[R,2R]$ using local test functions and an elementary trace inequality.

This problem has expert review. The [methods log](log.md) and [recorded output](check_output.txt) accompany the proof. Run the [optional checks](check.py) from this directory with Python 3.10 or later, using only the standard library.

```sh
python -B -I check.py
```

The script exhausts ternary data on eight cells at four dyadic depths, counts exact torus modes and tests the labelled gluing graph. It includes negative controls for omitting a remainder, leaving the spectral band, transferring sign changes from an interior curve and changing the gluing. These examples do not certify the continuous estimates.

## Relation to previous work

- [Jain and Samajdar, p. 19](https://arxiv.org/pdf/1709.03650) discuss the general existence question. A bounded-count sequence alone would leave it open.
- [Kokarev, Lemmas 4.3 and 4.4](https://msp.org/apde/2014/7-6/apde-v7-n6-p06-p.pdf) already imply the existence conclusion for unbounded multiplicities. Dimension at least $2n$ gives vanishing order at least $n$, hence at least $n-1+\chi(M)$ domains for $n\ge2$. The window result works even in simple spectrum.
- [Jung and Zelditch](https://arxiv.org/pdf/1310.2919) give density-one divergence in negative curvature with a separating reflection. [Zelditch, Theorem 1.1 and footnote 2](https://arxiv.org/pdf/1510.05315) states a logarithmic power bound for every exponent below $1/6$ in the negatively curved real-surface setting and removes the separation requirement. The advance here concerns curvature and dynamics, the window size and a polynomial bound for selected functions. Their density-one conclusion is stronger in a different respect.
- [Jung and Zelditch on concave boundaries](https://arxiv.org/pdf/1401.4520) and [Hezari on ergodic billiards](https://arxiv.org/pdf/1606.08066) use boundary data. The present target is closed. No billiard ergodicity is assumed.
- The conversion of mirror intersections to domains has precedents in [Ghosh, Reznikov and Sarnak, §2](https://arxiv.org/pdf/1510.02963) and the works above. [Jang and Jung](https://arxiv.org/pdf/1505.02548) use quantum unique ergodicity. [Zenz](https://arxiv.org/abs/2610.31857) gives a quantitative bound for individual even Hecke–Maass cusp forms on the modular surface. The selection here is over a compact-surface spectral window.
- For spectral context see [Sogge, Xi and Zhang, §2](https://arxiv.org/pdf/1604.03189) on short-time periods, [Zelditch, Theorem 1.2](https://arxiv.org/pdf/2206.05574) on the spectral edge for totally geodesic restrictions, and [Jian, Wang and Xi, Theorem 1.1](https://arxiv.org/pdf/2505.20657) on orthonormal spectral-cluster restrictions. We give the local estimates used here directly. No priority claim is made for the spectral edge phenomenon or for the mirror principle.
