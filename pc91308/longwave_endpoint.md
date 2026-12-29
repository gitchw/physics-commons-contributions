# Uniform exclusion of the long-wave vertical-frequency endpoint

## Theorem

For \(0<h<1\), let \(\sigma_{N,k}(h)\) be the spectral abscissa of PC-91308 restricted to a single vertical Fourier mode \(e^{ikz}\), with all allowed streamwise residue classes and all \(y\)-periods retained. Let \(\sigma^0_{N,k}(h)\) be the same quantity with the one-material-period condition in \(x\). Set
\[
 q_{N,k}=k/N.
\]
For every sequence \(N_j\to\infty\) and integers \(k_j\) with \(q_{N_j,k_j}\to0\),
\[
 \limsup_{j\to\infty}\sigma_{N_j,k_j}(h)\le0,
 \qquad
 \limsup_{j\to\infty}\sigma^0_{N_j,k_j}(h)\le0.
\]
Thus, at every fixed contrast, no sequence whose rescaled vertical frequency tends to zero can supply a positive limiting growth rate, even when the streamwise phase is allowed to vary over all residues.
Equivalently, with the zero floor included as in the definition of \(s_N\),
\[
 \lim_{\delta\downarrow0}\ \limsup_{N\to\infty}
 \sup_{|k|\le \delta N}\sigma_{N,k}(h)=0,
\]
and the same identity holds for \(\sigma^0_{N,k}(h)\). This is an asymptotic uniform endpoint statement, without an explicit modulus in \(\delta\).

The proof uses the layer compactness already established in the pinned Zhang–Cui note. The new point is that the full magnetic-energy identity forces the limiting horizontal field to remain divergence-free. A weighted maximum-principle argument then excludes positive spectrum on the resulting \(q=0\) line cylinder.

## Proof

Assume that the first limsup is positive. Passing to a subsequence, choose eigenfields \(B_j\) and eigenvalues \(\lambda_j\) with
\[
 \operatorname{Re}\lambda_j\ge c>0,
 \qquad \|B_j\|_{L^2}=1,
\]
where the norm is taken on the rescaled \(X,Y\) period cell and the single \(z\)-Fourier mode. Write \(B_j=(B_{h,j},B_{z,j})\). The magnetic-energy identity is
\[
 \operatorname{Re}\lambda_j\|B_j\|_2^2
 =
 \operatorname{Re}\int U'(y)\,B_{x,j}\overline{B_{y,j}}
 -
 \int \eta_{N_j,h}|\nabla\times B_j|^2 ,
 \qquad U(y)=\sin y .
\]
It follows that
\[
 c\le \tfrac12\|B_{h,j}\|_2^2,
\]
so the horizontal component has a norm bounded below independently of \(j\). The same identity and \(0<\eta_{N_j,h}\le N_j^{-2}(1+h)\), after rescaling, give the uniform curl bound used in the frequency-separation and layer-compactness argument.

The rescaled divergence constraint is
\[
 D_j B_{x,j}+\partial_Y B_{y,j}+i q_{N_j,k_j}B_{z,j}=0,
\]
where \(D_j=\partial_X+i\alpha_j\) and \(\alpha_j\) is the streamwise residue. Since \(\|B_{z,j}\|_2\le1\) and \(q_{N_j,k_j}\to0\),
\[
 D_j B_{x,j}+\partial_Y B_{y,j}\longrightarrow0
 \quad\hbox{in }L^2.
\tag{1}
\]

The fixed-contrast localization theorem in the pinned note applies to this sequence. After passing to a subsequence and centering at one of the two zeros of the shear, \(\alpha_j\), \(\lambda_j\), and the local horizontal fields converge to parameters \(\alpha\), \(\lambda\), and a nonzero \(H^1\) line field \(b_h=(b_x,b_y)\). The coefficient converges to
\[
 a(X,Y)=1+h\cos(X+Y),
\]
and the shear to \(V(Y)=gY\), \(g\in\{-1,1\}\). Equation (1) passes to the limit as
\[
 D b_x+\partial_Y b_y=0.
\tag{2}
\]
The limiting horizontal equation is therefore the \(q=0\) planar induction equation on \(\mathbb T_X\times\mathbb R_Y\).

### A line-cylinder maximum principle

By (2), choose a stream function \(\psi\) with
\[
 b_h=(\partial_Y\psi,-D\psi).
\]
The Hodge potential can be chosen with at most polynomial growth in \(Y\). Indeed its \(Y\)-derivative is \(b_x\in H^1\), and the \(X\)-Sobolev trace at \(Y=0\) is bounded, so
\[
 \sup_X|\psi(X,Y)|\le C(1+|Y|^{1/2}).
\]
In the physical quasi-periodic representation, the planar eigen-equation gives
\[
 \lambda\widetilde\psi=-gY\partial_X\widetilde\psi
       +a(X,Y)(\partial_X^2+\partial_Y^2)\widetilde\psi+c,
\]
with a spatial constant \(c\). If \(\alpha\ne0\), quasi-periodicity forces \(c=0\). If \(\alpha=0\) and \(\lambda\ne0\), subtracting \(c/\lambda\) from the stream function removes it. Writing the resulting amplitude again as \(\psi\), the equation is
\[
 \lambda\psi=L\psi,\qquad
 L=-gY D+a(X,Y)(D^2+\partial_Y^2).
\tag{3}
\]

Set \(w=|\psi|^2\). Since \(w\) is periodic in \(X\), a direct calculation from (3) gives
\[
 Lw=2\operatorname{Re}\lambda\,w
       +2a\bigl(|D\psi|^2+|\partial_Y\psi|^2\bigr).
\tag{4}
\]
For \(\varepsilon>0\), let
\[
 \chi_\varepsilon(Y)=\exp\!\bigl[-\varepsilon(1+Y^2)^{1/2}\bigr].
\]
The polynomial growth of \(\psi\) makes \(F=\chi_\varepsilon w\) attain a maximum on the cylinder. At a maximum, \(F_X=0\), \(F_{YY}\le0\), and \(F_Y=0\). Applying \(L\) to \(F\), using (4), and discarding the nonnegative gradient term gives
\[
 2\operatorname{Re}\lambda
 \le a(X,Y)\left[
    2\left(\frac{\chi_\varepsilon'}{\chi_\varepsilon}\right)^2
    -\frac{\chi_\varepsilon''}{\chi_\varepsilon}
 \right]
 \le (1+h)(3\varepsilon^2+\varepsilon).
\]
Letting \(\varepsilon\downarrow0\) yields \(\operatorname{Re}\lambda\le0\), contradicting \(\operatorname{Re}\lambda\ge c\).

The one-period assertion has \(\alpha_j=0\) throughout and uses the identical argument. Therefore both limsups are at most zero.

## Relation to the endpoint result

At exactly \(q=0\) on each finite torus, the horizontal and vertical blocks can be treated directly by the compact-torus maximum principle and the divergence-form energy identity. The theorem above is stronger in the order of limits: it also excludes positive limiting growth when \(q=k/N\) tends to zero along expanding tori, while retaining every streamwise phase.
