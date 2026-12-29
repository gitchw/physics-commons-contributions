# PC-91319 · How many expanding ellipsoids share a velocity cloud?

[Proof](proof.md) · [Work log](log.md) · [Independent numerical checks](check.py) · [Recorded output](check_output.txt)

**Partial solution.** Write $B=|b|$ and $p=b/B$. For each fixed $\eta>0$, at sufficiently large $B$ the sharp upper bound for $\min p_i\ge\eta$ is five whenever the sector contains a neighborhood of $(1,1,1)/\sqrt3$. The bound needs no minimum gap between distinct speeds. In a neighborhood of this direction, strictly triaxial targets realize exactly two, three, four and five inputs on open sets. If the normalized components stay separated, the upper bound at high speed is two.

The proof counts every input scale. In particular the long-axis inputs involve two radii exponentially small relative to the third. Holding the long output fixed gives a strictly increasing map from the initial transverse split to the final velocity difference. A zero initial radius determines the excluded endpoint of this interval. Close to the equal-speed direction, the relevant normalized gap scale is $(4/\sqrt3)\exp[-B^3/(6\sqrt3)]$ as specified in Section 6.

At **all** speeds, Section 3 proves strict convexity of the attainable region in the sense stated there, a greatest input and pairwise incomparability of the remaining inputs. Every attained boundary point is a single fold with nearby total counts zero, one and two. Section 2 also excludes any pair of distinct solutions $a,c$ for which $S(a)S(c)S(b)\le 8/15$, where $S$ sums the two largest coordinates.

The model has $X'(0)=X(0)$ throughout the inverse problem. The rest map occurs only in the limiting argument. All counted inputs are positive, and the target axes are strictly ordered. The results leave open the global bound of eight, including general interior critical values. The high-speed theorem gives no explicit numerical onset. At unbounded speeds any violation of five would have to approach the direction $(0,0,1)$ or $(0,1,1)/\sqrt2$ in ordered coordinates.

## How to check the result

The submission is an analytic proof for expert review. The project lists no checking program for this problem. Read Section 2 for the comparison identity, Section 3 for the global results and Sections 4–6 for the sharp high-speed bound. In particular, estimates (13)–(17) address parameter derivatives across the exponentially thin range. The proof does not use the diagnostic runs.

For an independent floating-point check from this directory, with NumPy and SciPy installed, run

    python -B check.py

The recorded environment used Python 3.13.9, NumPy 2.3.5 and SciPy 1.16.3 on CPU. Thread limits are set before imports. No downloads or source data are required. Compare the trends and the PASS line with [check_output.txt](check_output.txt). Last digits can vary by platform.

### What the diagnostic checks

It integrates the normalized equations in time $\log(1+t/\rho)$ directly, without the two changes of independent variable used in the derivative proof. It evolves $m/(t+\rho)$ and $d/\rho$ to avoid subtracting nearly equal short-axis velocities. For the angular force, at fixed $r=|n_z|$ put $\omega=1-r^2$, $A=m+(z-m/2)\omega$, $C=d\omega/2$. Then the angular denominator is $A-C\cos(2\theta)$. Differentiating the elementary azimuthal average $(A^2-C^2)^{-1/2}$ of its reciprocal gives the mean reciprocal square $A/(A^2-C^2)^{3/2}$. Integrating the derivative of $\sin(2\theta)/(A-C\cos(2\theta))^2$ yields the mean of $\sin^2(2\theta)/(A-C\cos(2\theta))^3$ as $1/[2(A^2-C^2)^{3/2}]$, also at $C=0$ by continuity. Thus $K_{xy}$ has radial integrand $2\omega^2/(A^2-C^2)^{3/2}$. Logarithmic radial quadrature resolves the narrow part near $r=1$. A direct Carlson $R_D$ calculation checks the three accelerations at positive inputs.

For the endpoint $\sigma=1$, the three error columns are absolute discrepancies in $(T-q)q/h$ versus $C(q)$ from (2), $J$ versus $q$, and $\log(\rho J)$ versus the log of the leading expression (2) at $s=T$. The code checks energy, finer quadrature with a later stopping time, axis interchange and ordered split samples at fixed $q$. Negative controls omit or reverse the exponent correction, remove the prefactor four, or supply a negative short radius. These are diagnostics with numerical tolerances. They do not count roots, give an interval enclosure, or establish a finite-speed threshold.

## Attribution and sources

* [Physics Commons PC-91319](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91319) and [proposal #12141](https://github.com/OpenRSI-Foundation/physics-commons/issues/12141) by Xinglang Zhang and Zhiqing Cui.
* [Zhang and Cui, fixed proof](https://github.com/DelicateNorman/coulomb-cloud-images/blob/d2f9f45879ffef6242ef92a75a1215671230f8f3/proof.md), especially Section 2 and Appendices A–B. The new claims and their relation to that work are specified in [proof.md](proof.md).
* [DLMF §19.16](https://dlmf.nist.gov/19.16) and [§19.26(iii)](https://dlmf.nist.gov/19.26#E18) for Carlson integrals and duplication.
* [Zandi and van der Veen, Section IV.A](https://arxiv.org/pdf/2003.00611) for the underlying Lagrangian.

Developed with OpenAI Codex. The AI contribution includes derivation, implementation, testing and writing. The log is a dated work record. It contains no session export.
