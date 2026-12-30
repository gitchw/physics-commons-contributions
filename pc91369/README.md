# PC-91369 · Higher geodesic caustics on a triaxial ellipsoid

**Yes.** From any nonumbilic source, every positive conjugate order has exactly four oriented tangent reversals, counted by launch angle. The four launches follow the two principal lines in both senses. The [proof](proof.md) includes sources on coordinate planes and treats exceptional directions by smooth dependence in the original metric. It leaves the local orders of the cusps unspecified.

[Physics Commons problem PC-91369](https://openrsi.foundation/openrsi-physics/commons/p/PC-091369/) was proposed by Xiaotian Li in [issue 13432](https://github.com/OpenRSI-Foundation/physics-commons/issues/13432).

## What the proof adds

For regular launches off the principal directions and the middle separation value, let $k$ be the separation constant, $s$ the common auxiliary time and $P,Q$ the periods of the two confocal coordinates. Section 5 identifies the correct zero even when the two periods differ greatly. Section 6 proves $nQ<s_n<nP$ and $dt_n/dk>0$ within each such branch. A contour integral for $P-Q$ controls both derivatives at fixed endpoints. Section 7 transfers the resulting signs to the count required by the problem.

## Prior work and scope

- [R. Sinclair, *On the Last Geometric Statement of Jacobi* (2003)](https://www.academia.edu/103130202/On_the_Last_Geometric_Statement_of_Jacobi) proposed the all-orders count from numerical experiments, together with a location prediction. We address the count on triaxial ellipsoids.
- J. Itoh and K. Kiyohara proved the classical first-locus result and studied its extension to Liouville surfaces. See the publisher abstracts for [the ellipsoid paper](https://link.springer.com/article/10.1007/s00229-004-0455-z) and [the surface paper](https://link.springer.com/article/10.1007/s00229-011-0433-1). Neither paywalled proof is assumed here.
- Itoh and Kiyohara's [arXiv:0904.4743v1](https://arxiv.org/pdf/0904.4743v1), Corollary 5.2, treats the interlacing of zeros with turns. Their [arXiv:1901.06123v1](https://arxiv.org/pdf/1901.06123v1) gives the confocal metric in §1. Propositions 5.4 and 6.4 concern the first zero for each Jacobi field in their separation, and Theorem 5.5 describes large-order approach to a boundary for distinct constants. Its proof also uses interlacing. We rederive the two-dimensional interlacing and add the finite-order period bracket and angular sign for every positive zero of the same transverse field.
- [C. F. F. Karney, arXiv:2511.01621](https://arxiv.org/pdf/2511.01621) discusses geodesic quadratures and a first conjugate point in the inverse problem (remarks after Eq. 56).
- [G. Bor and S. Tabachnikov, §1.1](https://arxiv.org/pdf/2112.07852v2), [G. Bor, M. Spivakovsky and S. Tabachnikov, §1, p. 3](https://arxiv.org/pdf/2406.11074v1) and [A. Uskova, §1, p. 2](https://arxiv.org/pdf/2606.04132v2) distinguish the surface question from planar reflection. The second describes Sinclair's examples through order four. The third explicitly identifies the higher conjugate orders as open. No reflection theorem is used here.

## Reproduction

The mathematical argument is self-contained apart from standard results on geodesic variations, ODEs and complex integration. Physics Commons lists expert review. The optional [script](check.py) produced [these diagnostics](check_output.txt). From the directory containing this file, with Python, NumPy and SciPy as listed in the output, run

```sh
python -B check.py
```

The quadrature tests remove the square-root endpoints by a sine-squared substitution. The negative-axis moments use $r=k\tan^2 t$. The ray tests integrate in Cartesian coordinates, with $L=\operatorname{diag}(a^{-2},b^{-2},c^{-2})$ and $V=\dot X$,

$$
 \dot V=-\frac{V^T L V}{|LX|^2}LX,\qquad K=\frac{\det L}{|LX|^4}.
$$

The acceleration follows by differentiating the surface constraint twice, and the curvature follows from the principal curvatures in Section 2 and $xy=ABC|LX|^2$ by the rational identity at zero after differentiation. For the angular derivative use $W=(LX/|LX|)\times V$, $\partial_\theta X=JW$ and $h=\partial_\theta J$. Thus $h''+Kh=-(\partial_\theta K)J$ with zero initial data, and $t_n'=-h(t_n)/J'(t_n)$. The auxiliary clock uses

$$
 (x-y)^2=(x+y-2B)^2+4(A-B)(B-C)X_B^2/B,
 \qquad x+y=A+B+C-|X|^2 .
$$

The table gives the last order sampled on each ray. The minimum margin is the smaller distance to the two bounds divided by $n(P-Q)$, minimized over all sampled orders on that ray. The invariant column gives the largest absolute deviation from one of $X^TLX$, $|V|^2$ and $|LX|^2(V^TLV)/(\det L\,k)$ on the accepted time grid. The last identity follows from the eigenvalues $1/x,1/y$ and the separated momenta.

For the last zero on each ray, a second integration checks (1) and (3) in the proof. With $l=\min(B,k)$ and $h_0=\max(B,k)$, it uses $x=h_0+(A-h_0)\sin^2\alpha$, $y=C+(l-C)\sin^2\beta$. The increasing phases obey $\alpha_s=\sqrt{(x-C)(x-l)/x}$ and $\beta_s=\sqrt{(A-y)(h_0-y)/y}$. Start at the source phases modulo $\pi$ and advance by signed times $s_n-nP$ and $s_n-nQ$ respectively. The moments column gives the larger of the relative residuals in $S_1=nM_1+R_1$ and the derivative in (3) versus the Cartesian calculation.

The checks also reject six deliberately invalid inputs or sign and normalization changes. Floating-point values can vary by platform. No numerical tolerance enters the theorem. See the [work log](log.md) for the checks and limitations.
