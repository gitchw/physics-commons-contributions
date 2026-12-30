# PC-10308 erratum

## Scope of the correction

The original `proof.md` used the quantity
\[
 C(\Phi)=\sup_{(z^-,z^+,n)}
 \frac{3\,|n\cdot(\Phi(z^+)-\Phi(z^-))|}{|z^+-z^-|^3}
\]
and then called `C(\Phi) <= 1` the normalization. The problem statement instead defines normalization by a universal local lower bound against the Aviles–Giga energy for **every** admissible approximating sequence. The implication between these two formulations must be proved.

The notation is also corrected. Let `S_m` denote the approximate jump **set** of `m`, and let
\[
 \mathscr J_m:=\frac13 |m^+-m^-|^3\,\mathcal H^1\!\restriction S_m
\]
denote the cubic jump **measure**. This avoids using one symbol for both an underlying set and a measure. The standard restriction operator is written as `\restriction`.

## Correct normalization theorem

For a circle entropy `\Phi`, let `\mathcal U` be the class for which, on every bounded `C^2` domain, every compactly contained open set `U`, and every sequence
`u_k in H^2` converging strongly in `W^{1,3}` to `u` with finite local liminf energy,
\[
 |\operatorname{div}\Phi(R\nabla u)|(U)
 \le \liminf_{k\to\infty}F_{\varepsilon_k}(u_k;U).
 \tag{E1}
\]
The production is required to be a Radon measure whenever it appears in (E1).

Assume the concentration theorem of Tan, Wang and Wu, arXiv:2612.40268v2. Their Theorem A assumes local finiteness of the two fixed Jin–Kohn productions and concludes that `S_m` is countably one-rectifiable and every `C^{1,1}` circle entropy has the jump formula
\[
 \operatorname{div}\Phi(m)
 =n\cdot(\Phi(m^+)-\Phi(m^-))\,
   \mathcal H^1\!\restriction S_m. \tag{E2}
\]
A bounded-energy sequence supplies the two local finite productions by the Jin–Kohn calibration estimate below. Under these hypotheses,
\[
 \boxed{\mathcal U=\{\Phi:C(\Phi)\le1\}.} \tag{E3}
\]
Consequently the least positive measure dominating the variations of all universally normalized productions is
\[
 \boxed{\bigvee_{\Phi\in\mathcal U}|\operatorname{div}\Phi(m)|=\mathscr J_m.} \tag{E4}
\]

## Necessity from a single jump recovery

Fix a unit normal `n`, put `\tau=Rn`, and choose `c^2+s^2=1` with `s>0`. Let
\[
 m^\pm=c,n\pm s\,\tau,
 \qquad \ell=|m^+-m^-|=2s.
\]
On a disk, with coordinates `t=x\cdot n` and `y=x\cdot\tau`, define
\[
 u_\varepsilon(x)=-c y+\varepsilon\log\!\cosh\!\left(\frac{s t}{\varepsilon}\right).
 \tag{E5}
\]
Then `u_epsilon` is smooth, has no imposed boundary trace, and converges strongly in `W^{1,3}` to
`u_0=-c y+s|t|`. Its gradient is
\[
 \nabla u_\varepsilon
 =s\tanh(st/\varepsilon)\,n-c\,\tau,
\]
so `R nabla u_epsilon` converges to `m^-` on `t<0` and `m^+` on `t>0`.

The only nonzero Hessian entry is
`u_{\varepsilon,tt}=s^2\varepsilon^{-1}\operatorname{sech}^2(st/\varepsilon)`. Therefore, per unit length of the interface,
\[
 \begin{aligned}
 \int_{\mathbb R}\left[
  \varepsilon u_{\varepsilon,tt}^2+
  \frac{(1-|\nabla u_\varepsilon|^2)^2}{\varepsilon}
 \right]dt
 &=2s^3\int_{\mathbb R}\operatorname{sech}^4 r\,dr\\
 &=\frac83s^3=\frac13\ell^3. \tag{E6}
 \end{aligned}
\]
On every compact subsegment of the diameter, the energy measures converge to
`(ell^3/3) H^1 restricted to the segment`.

If `Phi` belongs to `mathcal U`, apply (E1) to (E5) on a compact neighborhood of a segment. The production of the limit is the single-wall measure
\[
 |n\cdot(\Phi(m^+)-\Phi(m^-))|\,\mathcal H^1\!\restriction\{t=0\}.
\]
Comparison with (E6) gives
\[
 3|n\cdot(\Phi(m^+)-\Phi(m^-))|\le|m^+-m^-|^3.
\]
The normal and the two traces were arbitrary, hence `C(Phi) <= 1`. This proves the necessary implication in (E3). It is the missing argument in the original proof.

## Sufficiency from calibration and concentration

For an oriented orthonormal frame `(xi,eta)`, let `p=nabla v dot xi`, `q=nabla v dot eta`, and use the polynomial calibration
\[
 \Sigma_{\xi,\eta}(\nabla v)=
 2p\left(1-q^2-\frac{p^2}{3}\right)\xi
 -2q\left(1-p^2-\frac{q^2}{3}\right)\eta. \tag{E7}
\]
Its restriction to the unit circle, after composing with `R`, is a circle entropy. Direct differentiation gives
\[
 \operatorname{div}\Sigma_{\xi,\eta}(\nabla v)
 =2(1-|\nabla v|^2)(v_{\xi\xi}-v_{\eta\eta}). \tag{E8}
\]
The pointwise estimate and the Hessian identity used in the original proof remain valid,
\[
 |\operatorname{div}\Sigma_{\xi,\eta}(\nabla v)|
 \le\frac{(1-|\nabla v|^2)^2}{\varepsilon}
 +\varepsilon|D^2v|^2-2\varepsilon\det D^2v. \tag{E9}
\]
After testing with a compactly supported function, the last term tends to zero because the determinant is a divergence and
\[
 \varepsilon\left|\int \zeta\det D^2v\right|
 \le \varepsilon\|\nabla\zeta\|_\infty
       \|\nabla v\|_2\|D^2v\|_2=O(\sqrt\varepsilon).
\]
Thus each rotated calibration is a universal local lower bound.

At a jump with normal angle `theta`, the calibration with frame angle `alpha` has density
\[
 |n\cdot[\Phi_\alpha]|
 =\frac13|m^+-m^-|^3|\cos 2(\theta-\alpha)|. \tag{E10}
\]
A countable dense set of `alpha` gives the full density `ell^3/3`. The same calibration estimate makes the two Jin–Kohn productions locally finite for every bounded-energy sequence. Tan–Wang–Wu Theorem A then applies and gives (E2) for every circle entropy, including any `Phi` with `C(Phi) <= 1`. Equation (E2) and the definition of `C` imply
\[
 |\operatorname{div}\Phi(m)|\le\mathscr J_m.
\]
The calibrations and the dense angle set give `mathscr J_m` itself as the least measure dominating their variations. Since the calibration lower bound gives `mathscr J_m <= liminf F`, every `C(Phi) <= 1` belongs to `mathcal U`. This proves the sufficient implication in (E3) and the equality (E4).

## What is and is not claimed

The corrected result is an exact equivalence between the universal sequence-based normalization and the chord condition `C(Phi) <= 1`, conditional on the stated concentration theorem. It also supplies the single-jump recovery needed for the reverse implication. It does not construct a non-BV recovery sequence for the full cubic measure, so it does not settle the non-BV Gamma-limsup problem.

No finite-`N` entropy-family minimax constants are asserted here. The earlier exploratory constants were not accompanied by a proof of the required quantifiers over fixed versus field-dependent families, and they are withdrawn rather than presented as a theorem.

## Source attribution

The concentration input is Theorem A of Tan, Wang and Wu, *Concentration of entropy productions for the planar eikonal equation*, arXiv:2612.40268v2.
The structure and jump-trace framework is due to De Lellis and Otto. The polynomial calibrations and the BV energy normalization follow the Jin–Kohn and Ambrosio–De Lellis–Mantegazza line-energy calculations. The single-wall profile (E5)–(E6) is written out here to establish the normalization implication directly.
