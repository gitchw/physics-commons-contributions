# Exact exclusion of the zero vertical-frequency sector

## Statement

Fix an integer \(N\ge 1\) and \(0<h<1\). Let
\[
  u=(\sin y,0,0),\qquad
  \eta=N^{-2}\bigl(1+h\cos N(x+y)\bigr)
\]
on the \(2\pi\)-periodic three-torus. Consider the induction operator
\[
 {\cal L}B=\nabla\times(u\times B)
       -\nabla\times(\eta\nabla\times B)
\]
on periodic \(H^2\) fields with \(\nabla\cdot B=0\) and zero spatial mean.

Restrict to the vertical-frequency-zero sector, meaning fields independent of \(z\). Every eigenvalue \(\lambda\) of this restriction has \(\operatorname{Re}\lambda<0\) for a nonzero field. Consequently the spectral abscissa of this sector is at most zero. The same assertion holds after imposing
\[
 B(x+2\pi/N,y,z)=B(x,y,z).
\]
The result is uniform in the contrast range \(0<h<1\) and does not use a truncation or a numerical approximation.

## Proof

Write \(U(y)=\sin y\). Since \(0<h<1\),
\[
  \eta(x,y)=N^{-2}\bigl(1+h\cos N(x+y)\bigr)
\]
is smooth and satisfies \(0< N^{-2}(1-h)\le \eta\le N^{-2}(1+h)\).

For a \(z\)-independent field write \(B=(B_\parallel,b)\), where \(B_\parallel=(B_x,B_y)\) and \(b=B_z\). The two blocks are invariant under the induction operator.

### The vertical component

A direct curl calculation gives
\[
  \partial_t b=-U(y)\,\partial_x b+\nabla_{x,y}\!\cdot
       \bigl(\eta\nabla_{x,y}b\bigr).
\]
If \(b\) is a nonzero eigenfunction with exponent \(\lambda\), multiply by \(\overline b\), integrate over the two-torus, and take real parts. Periodicity and the fact that \(U\) is independent of \(x\) give
\[
 \operatorname{Re}\lambda\,\|b\|_2^2
   =-\int_{\mathbb T^2}\eta\,|\nabla_{x,y}b|^2\,dx\,dy\le 0.
\]
Equality implies that \(b\) is constant. The zero-mean condition then gives \(b=0\), so every nonzero vertical eigenmode has strictly negative real part.

### The horizontal components

The zero-mean, divergence-free planar field \(B_\parallel\) has a periodic stream function \(\psi\) with
\[
 B_\parallel=(\partial_y\psi,-\partial_x\psi).
\]
For the one-period restriction the stream function can be chosen with the same \(x\)-period by its Fourier construction. The magnetic vorticity is
\[
 (\nabla\times B)_z=-\Delta_{x,y}\psi.
\]
Taking the \(z\)-component of the vector potential identity, or expanding both curls, shows that equality of the planar fields is equivalent to
\[
 \partial_t\psi=-U(y)\partial_x\psi+\eta\,\Delta_{x,y}\psi+c(t),
\]
where \(c(t)\) is spatially constant. For an eigenmode with \(\lambda\ne0\), replace \(\psi\) by \(\phi=\psi-c/\lambda\). Then
\[
 \lambda\phi=L\phi,\qquad
 L=-U(y)\partial_x+\eta(x,y)\Delta_{x,y}.
\]
If \(\lambda=0\), the same equation with a constant right-hand side is handled below.

Let \(w=|\phi|^2\). A pointwise calculation gives
\[
 Lw=2\operatorname{Re}(\overline\phi\,L\phi)
       +2\eta|\nabla\phi|^2
    =2\operatorname{Re}\lambda\,w+2\eta|\nabla\phi|^2.
\]
At a maximum of \(w\) on the compact two-torus, the drift term vanishes and the diffusion term is nonpositive, hence \(Lw\le0\). If \(\operatorname{Re}\lambda>0\), this contradicts the displayed identity. If \(\operatorname{Re}\lambda=0\), the strong maximum principle applied to \(Lw\ge0\) makes \(w\) constant, and the identity then gives \(\nabla\phi=0\). Thus \(\phi\) is constant. Since \(\lambda\ne0\), the eigen-equation forces \(\phi=0\), and therefore \(B_\parallel=0\).

For \(\lambda=0\), the equation is \(L\psi=-c\). At a maximum and a minimum of the real and imaginary parts, the maximum principle forces \(c=0\). The strong maximum principle then makes \(\psi\) constant, so the horizontal field vanishes.

Combining the two invariant blocks, a nonzero zero-mean \(z\)-independent magnetic eigenfield cannot have nonnegative real exponent. This proves the claim.

## Scope

This theorem addresses exactly the \(q=0\) endpoint. It does not compare the \(q\ne0\) sectors, does not establish equality of the full and one-period spectral abscissae, and does not interchange any \(N\to\infty\) and \(h\to0\) limits.
