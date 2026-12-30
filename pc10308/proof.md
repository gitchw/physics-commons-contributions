# Entropy-envelope lower bound for PC-10308

## Statement

Let \(\Omega\subset\mathbb R^2\) be bounded and \(C^2\). Let
\[
 F_\varepsilon(v;U)=\int_U\left(\varepsilon |D^2v|^2+
  \frac{(1-|\nabla v|^2)^2}{\varepsilon}\right)\,dx.
\]
Assume \(u_k\to u\) strongly in \(W^{1,3}_{\mathrm{loc}}(\Omega)\), \(\varepsilon_k\downarrow0\), and
\[
 \sup_k F_{\varepsilon_k}(u_k;U)<\infty
\]
for every \(U\Subset\Omega\). Assume \(|\nabla u|=1\) almost everywhere and put
\(m=R\nabla u\), where \(R\) is counterclockwise rotation by \(\pi/2\). Suppose
\(\nabla u\notin BV_{\mathrm{loc}}\). The non-\(BV\) assumption is not needed for the
lower bound, but it places the statement in the open part of PC-10308.

For a circle entropy \(\Phi\in C^{1,1}(\mathbb S^1;\mathbb R^2)\), write
\[
 \frac{d}{d\theta}\Phi(e_\theta)=a(\theta)Re_\theta.
\]
For a jump triple \(z^-,z^+,n\in\mathbb S^1\) with
\((z^+-z^-)\cdot n=0\), define
\[
 C(\Phi)=\sup
 \frac{3\,|n\cdot(\Phi(z^+)-\Phi(z^-))|}
 {|z^+-z^-|^3},
\]
where the supremum is over distinct admissible triples. The universal sequence-based
normalization is defined in `ERRATA.md`. The equivalence with `C(\Phi)\le1` is proved
there and is not assumed in this proof. In this file, normalized means membership in that
universal class.

Let `S_m` denote the approximate jump set of `m`, and let
\[
 \mu_\Phi=\operatorname{div}\Phi(m),\qquad
 \mathscr J_m:=\frac13 |m^+-m^-|^3\,\mathcal H^1\!\restriction S_m.
\]
Let \(E_m\) be the least positive Radon measure dominating \(|\mu_\Phi|\) for every
normalized circle entropy. Then
\[
 \boxed{E_m=\mathscr J_m.}
\]
Consequently, for every \(U\Subset\Omega\),
\[
 \mathscr J_m(U)\le \liminf_{k\to\infty}F_{\varepsilon_k}(u_k;U). \tag{1}
\]
This proves the entropy lower-bound part of PC-10308 once the concentration theorem
quoted below is available. It does not prove a recovery sequence at a non-\(BV\) limit,
so it does not claim the full \(\Gamma\)-limit.

## 1. The calibrated entropy

Fix an oriented orthonormal frame \((\xi,\eta)\). For \(v\in H^2\), put
\[
 p=\nabla v\cdot\xi,\qquad q=\nabla v\cdot\eta,
\]
and define
\[
 \Sigma_{\xi,\eta}(\nabla v)
 =2p\left(1-q^2-\frac{p^2}{3}\right)\xi
 -2q\left(1-p^2-\frac{q^2}{3}\right)\eta. \tag{2}
\]
The restriction to \(|\nabla v|=1\) is a circle entropy after composing with \(R\).
The choice of the factor \(2\) matches the normalization in \(F_\varepsilon\).

In the coordinates of the frame, write
\[
 H=D^2v,\qquad W=1-|\nabla v|^2.
\]
A direct differentiation, using \(p_\eta=q_\xi\), gives
\[
 \operatorname{div}\Sigma_{\xi,\eta}(\nabla v)
 =2W(v_{\xi\xi}-v_{\eta\eta}). \tag{3}
\]
For every \(\varepsilon>0\),
\[
 \left|\operatorname{div}\Sigma_{\xi,\eta}(\nabla v)\right|
 \le \frac{W^2}{\varepsilon}
       +\varepsilon(v_{\xi\xi}-v_{\eta\eta})^2. \tag{4}
\]
In two dimensions,
\[
 (v_{\xi\xi}-v_{\eta\eta})^2
 =|H|^2-2\det H-4v_{\xi\eta}^2.
\]
Therefore
\[
 \left|\operatorname{div}\Sigma_{\xi,\eta}(\nabla v)\right|
 \le \frac{W^2}{\varepsilon}+\varepsilon|H|^2
       -2\varepsilon\det H. \tag{5}
\]

The determinant term disappears in the limit on compact subsets. Indeed,
\[
 \det H
 =\partial_\xi(v_\xi v_{\eta\eta})
   -\partial_\eta(v_\xi v_{\xi\eta}).
\]
For \(\zeta\in C_c^1(\Omega)\),
\[
 \left|\varepsilon\int\zeta\,\det H\,dx\right|
 \le \varepsilon\|\nabla\zeta\|_\infty
       \|\nabla v\|_{L^2(\operatorname{supp}\zeta)}
       \|H\|_{L^2(\operatorname{supp}\zeta)}. \tag{6}
\]
Along an energy-bounded sequence, \(\|\nabla u_k\|_{L^2}\) stays bounded by strong
\(W^{1,3}\) convergence and
\(\varepsilon_k\|D^2u_k\|_{L^2}=O(\sqrt{\varepsilon_k})\). Thus (6) tends to zero.

Let \(\lambda\) be a weak-* limit on \(U\Subset\Omega\) of the energy measures
\[
 \lambda_k=\left(\varepsilon_k|D^2u_k|^2+
  \frac{(1-|\nabla u_k|^2)^2}{\varepsilon_k}\right)dx
\]
along a subsequence realizing the local liminf. The cubic growth in (2), strong
\(L^3\) convergence of the gradients, and (5)–(6) imply
\[
 |\operatorname{div}\Phi_{\xi,\eta}(m)|\le \lambda
 \quad\text{on }U. \tag{7}
\]
The inequality is in the Radon-measure sense. It follows by testing against smooth
functions of absolute value at most one and then taking the dual definition of total
variation. Hence every \(\Phi_{\xi,\eta}\) in (2) is normalized.

## 2. Jump density of the calibration

At an approximate jump, the divergence constraint gives
\[
 (m^+-m^-)\cdot n=0. \tag{8}
\]
Choose an angle \(\theta\) so that \(n=e_\theta\), and write
\[
 m^\pm=c\,e_\theta\pm s\,Re_\theta,\qquad
 c^2+s^2=1,\quad s\ge0.
\]
For the calibration whose frame angle is \(\alpha\), substituting the two traces into
(2) gives
\[
 \left|n\cdot\bigl(\Phi_\alpha(m^+)-\Phi_\alpha(m^-)\bigr)\right|
 =\frac83s^3\,|\cos 2(\theta-\alpha)|
 =\frac13|m^+-m^-|^3\,|\cos2(\theta-\alpha)|. \tag{9}
\]
The calculation uses
\(\cos^4 t-\sin^4 t=\cos2t\). In particular, every calibration has
\(C(\Phi_\alpha)\le1\), and the value is \(1\) when \(\alpha=\theta\).

## 3. Concentration input and equality of measures

The current version of Tan, Wang and Wu, arXiv:2612.40268v2, proves the following
concentration theorem. If the two fixed Jin–Kohn entropy productions are locally finite
Radon measures, then \(S_m\) is countably one-rectifiable and every \(C^{1,1}\) circle
entropy satisfies
\[
 \mu_\Phi
 =n\cdot\bigl(\Phi(m^+)-\Phi(m^-)\bigr)
   \,\mathcal H^1\!\restriction S_m. \tag{10}
\]
It also proves that the productions of the two fixed Jin–Kohn entropies are finite
under the hypotheses inherited from bounded Aviles–Giga energy. The calibration estimate
above supplies the same finiteness directly for the present sequence.

For a normalized \(\Phi\), (10) and the definition of \(C(\Phi)\) give
\[
 |\mu_\Phi|\le \mathscr J_m. \tag{11}
\]
This proves \(E_m\le \mathscr J_m\).

Conversely, take a countable dense set of frame angles \(\alpha\). At
\(\mathcal H^1\)-almost every point of \(S_m\), (9) and density of the angles imply
\[
 \sup_{\alpha\in\mathbb Q\pi}
 \left|n\cdot\bigl(\Phi_\alpha(m^+)-\Phi_\alpha(m^-)\bigr)\right|
 =\frac13|m^+-m^-|^3.
\]
The countable supremum of the measures \(|\mu_{\Phi_\alpha}|\) therefore equals \(\mathscr J_m\).
Since each calibration is normalized, \(E_m\ge \mathscr J_m\). Together with (11),
\[
 E_m=\mathscr J_m.
\]

Finally, (7) holds for every calibration. Taking the countable supremum and using
\(E_m=\mathscr J_m\) gives (1). The argument is local, so no boundary trace is used. The same
proof applies in a periodic cell whenever the compact set is kept away from the cell
boundary.

## 4. What remains open

The proof identifies the exact entropy lower-bound measure after the concentration theorem.
It does not construct \(u_\varepsilon\) with
\[
 \limsup_{\varepsilon\downarrow0}F_\varepsilon(u_\varepsilon)
 \le \mathscr J_m(\Omega)
\]
for a non-\(BV\) limit. Conti and De Lellis prove this recovery inequality under
\(\nabla u\in BV\). Ambrosio, De Lellis and Mantegazza provide non-\(BV\) finite-energy
limit fields, which shows why the BV recovery theorem cannot simply be extended by density.
Kohn's survey discusses the fold lower-bound mechanism and places it alongside the separate
Kohn–Müller branching model. Neither source supplies the missing non-\(BV\) recovery
sequence for PC-10308.

## References

1. Z. Tan, Y. Wang and Y. Wu, *Concentration of entropy productions for the planar
   eikonal equation*, arXiv:2612.40268v2, 26 December 2026.
   https://arxiv.org/abs/2612.40268
2. C. De Lellis and F. Otto, *Structure of entropy solutions to the eikonal equation*,
   J. Eur. Math. Soc. 5 (2003), 107–145.
   https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/JEMS.pdf
3. L. Ambrosio, C. De Lellis and C. Mantegazza, *Line energies for gradient vector fields
   in the plane*, Calc. Var. 9 (1999), 327–355.
   https://sites.pitt.edu/~lewicka/3020/Am_Del_Mant.pdf
4. S. Conti and C. De Lellis, *Sharp upper bounds for a variational problem with singular
   perturbation*, Math. Ann. 338 (2007), 119–146.
   https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/Glim_MathAnn.pdf
5. R. Ignat and B. Merlet, *Entropy method for line-energies*, 2010.
   https://www.math.univ-toulouse.fr/~rignat/entropy_IM.pdf
6. R. V. Kohn, *Energy-driven pattern formation*, ICM survey.
   https://math.nyu.edu/~kohn/papers/kohn-icm.pdf
