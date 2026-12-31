# PC-7709 · Logarithmic kinetic shells in connected double wells

**Partial result for [Physics Commons PC-7709](https://openrsi.foundation/openrsi-physics/commons/p/PC-007709/).** For every $p>0$ we give a smooth three-dimensional two-center well with a regular Fermi energy **above** its internal saddle and a sharp kinetic shell of scale

$$
 h^{-2}(\log(1/h))^{-1/p},\qquad h=\hbar\downarrow0.
$$

The order is attained with both signs on explicit sequences. The classical periodic set has measure zero. The dimensions of its resonant families stay the same as $p$ varies. A longitudinal frequency approaching resonance to infinite order controls the logarithmic factor.

[Proof and formulas](proof.md) gives a uniform action integral with $O(h^{-2+\eta})$ remainder for some $\eta>0$ in (1), then an elementary phase profile in (2) including the transition close to a jump. Both include particle number, total one-body energy and kinetic energy. The leading kinetic correction exceeds the smooth gradient scale along fixed-phase sequences. The proof does not resolve all lower-order terms or classify general mixed, chaotic or bifurcating systems.

## Model and method

Two equal-depth longitudinal wells are combined with transverse oscillator frequencies $a,b$ that are coprime positive integers. The classical allowed region is connected and the longitudinal motion can cross the barrier. Section 8 gives a finite-escape version. The occupation is strict at fixed $\mu>1$, with spin multiplicity two.

The proof compares longitudinal quadratic forms with oscillator forms at a fixed energy. The error at the minima is small **relative to the flat action excess**, which permits a sharp count even next to shell coincidences. Exact transverse multiplicities then reduce the problem to a weighted staircase. Away from the resonance a discrepancy estimate controls the other levels, including a bound for the excluded saddle window.

[Burke](https://arxiv.org/abs/2202.05361) motivates the multi-index problem. [Okun, Cancio and Burke](https://arxiv.org/abs/2304.11115) discuss the slab case. [Taylor](https://ems.press/journals/jst/articles/14297847) gives related examples of slow Weyl remainder decay on manifolds. Section 9 of the proof details the distinction and the [smooth trace input](https://arxiv.org/pdf/0905.0919).

## Reproducing the diagnostic checks

Run the following in this directory with Python, NumPy and SciPy available.

~~~sh
python -B check.py
~~~

[Recorded output](check_output.txt) includes the versions used. The script sets single-thread numerical limits, takes no data files and writes only to standard output. Last digits can depend on the numerical libraries.

* Exact rational tests check spin, degeneracy, the strict endpoint and both transverse polynomial sums. Negative controls change the filling rule, spin, displacement sign and near-jump prediction.
* For $p=1$, $(a,b)=(1,2)$ and $\mu=3/2$, the program constructs the inverse well numerically. It diagonalizes the longitudinal operator on a box with even and odd trigonometric bases of sizes $6n$ and $8n$ per sector. It evaluates kinetic expectations from the basis momenta and fills the transverse pairs individually. Each row uses $h=\mu/(n+2+\mathrm{phase})$. The shift ratio compares $h(j+1/2)-e_{2j}$ with $f(e_{2j})$ for $j=\lfloor0.22/h\rfloor$.
* For $n=16$ a second solver uses full-interval finite differences, potential-energy expectations, and transverse row counts. It compares Richardson extrapolations at three resolutions to the spectral calculation. Both numerical solvers use the same well interpolation and box.
* The last test evaluates the first moving jump using the log of the action integral. For $1-\theta=h$ the crossing is at $f(E)=h^2$ and the predicted limiting ratio $E/w$ is $1/2$.

These are finite numerical diagnostics. The proof is analytic and independent of floating-point thresholds. The problem has no official checking program. See the [method log](log.md) for source checks, tests and limitations.
