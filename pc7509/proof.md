# Analytic band bound for the Robinson triangle dual graph

## Setup

Let \(\Gamma=(V,E)\) be the edge-adjacency graph of an infinite Robinson triangle tiling. Every triangle has three edges and the tiling is edge-to-edge, so \(\Gamma\) is 3-regular. Let \(A\) be its adjacency operator and \(L=3I-A\).

The Robinson vertex atlas contains a legal local arrangement of five triangles around one tiling vertex. Consecutive triangles in that arrangement share an edge, and the tile graph therefore contains a simple cycle of length five. The Robinson substitution is primitive. The matrix printed in arXiv:2209.01443 is

\[
M=\begin{pmatrix}
1&1&0&0\\
0&1&1&1\\
0&0&1&1\\
1&1&0&1
\end{pmatrix},
\qquad
M^2=\begin{pmatrix}
1&2&1&1\\
1&2&2&3\\
1&1&1&2\\
2&3&1&2
\end{pmatrix}>0.
\]

For a primitive finite-local-complexity substitution tiling, every finite legal patch is relatively dense. Hence the 5-cycle patch has a finite graph-distance repetitivity radius. Fix one such radius and call it \(R\). Thus every \(v\in V\) is within graph distance at most \(R\) of some 5-cycle \(C_v\).

## Theorem

With this \(R\),

\[
\operatorname{spec}(L)\subset
\left[0,6-\varepsilon_R\right],
\qquad
\varepsilon_R=\frac{1}{304(R+1)2^R}.
\]

Moreover, \(0\in\operatorname{spec}(L)\).

### Proof of the upper band edge

For finitely supported complex \(f\), put

\[
g_{\{u,w\}}=f(u)+f(w).
\]

Since every vertex has degree three,

\[
\langle f,(A+3I)f\rangle
 =\sum_{\{u,w\}\in E}|f(u)+f(w)|^2
 =\sum_{e\in E}|g_e|^2=:Q(f).
\tag{1}
\]

For every \(v\), choose a path \(P_v\) of length \(r_v\le R\) from \(v\) to a selected vertex \(x_v\) on the selected 5-cycle \(C_v\). Telescoping along the path gives

\[
|f(v)|^2\le (R+1)\left(|f(x_v)|^2+
  \sum_{e\in P_v}|g_e|^2\right).
\tag{2}
\]

Orient a 5-cycle as \(x_0,x_1,x_2,x_3,x_4,x_0\). If \(g_i=f(x_i)+f(x_{i+1})\), then

\[
2f(x_0)=g_0-g_1+g_2-g_3+g_4.
\]

The same identity after a cyclic shift and Cauchy–Schwarz give, for every cycle vertex,

\[
|f(x)|^2\le \frac54\sum_{e\in C_v}|g_e|^2.
\tag{3}
\]

We now overcount edge usage. In a graph of maximum degree three, an edge belongs to at most \(2^{R+2}\) of the paths \(P_v\), because any such \(v\) lies within distance \(R\) of that edge. A fixed edge belongs to at most \(16\) simple 5-cycles. A fixed 5-cycle has at most \(15\,2^R\) vertices within distance \(R\), since a radius-\(R\) ball around one vertex has fewer than \(3\,2^R\) vertices. Therefore a fixed edge is used in the cycle term of (3) for at most

\[
16\cdot 15\,2^R=240\,2^R
\]

of the selected cycles. Summing (2) and using (3) yields

\[
\begin{aligned}
\|f\|_2^2
&\le (R+1)\left(4\,2^R+\frac54\cdot240\,2^R\right)Q(f)\\
&=304(R+1)2^R Q(f).
\end{aligned}
\tag{4}
\]

Consequently,

\[
Q(f)\ge \varepsilon_R\|f\|_2^2.
\]

By density of finitely supported vectors this is the quadratic-form inequality

\[
A+3I\ge \varepsilon_R I.
\]

Since \(L=3I-A\),

\[
L\le (6-\varepsilon_R)I.
\]

The standard Laplacian identity \(\langle f,Lf\rangle=\sum_{\{u,w\}}|f(u)-f(w)|^2\) gives \(L\ge0\). This proves the claimed spectral enclosure.

### Proof that zero is in the spectrum

Finite-local-complexity tilings by finitely many bounded prototiles have Euclidean Følner patches. Take all tiles meeting a disk of radius \(n\). The number of tiles is of order \(n^2\), while the number of edge-adjacency edges crossing the boundary is of order \(n\), because tile areas are uniformly bounded above and below and tile diameters are uniformly bounded. For the normalized indicator \(\mathbf 1_{F_n}/\sqrt{|F_n|}\),

\[
\left\langle \frac{\mathbf 1_{F_n}}{\sqrt{|F_n|}},
 L\frac{\mathbf 1_{F_n}}{\sqrt{|F_n|}}\right\rangle
=\frac{|\partial_EF_n|}{|F_n|}\longrightarrow0.
\]

The operator is nonnegative, so its spectral bottom is zero. Hence \(0\in\operatorname{spec}(L)\).

## What this does not prove

The estimate is an infinite-volume statement. It does not identify a bounded component of \(\mathbb R\setminus\operatorname{spec}(L)\) inside \((\min\Sigma,\max\Sigma)\). It also does not convert finite-patch gaps, IDS plateaus, or the CompSpec resolution output into an internal gap.

The prior paper arXiv:2209.01443 proves locally supported modes at \(E=2\) and \(E=4\), with IDS jumps at least \((65-29\sqrt5)/20\). The T1 computations in arXiv:2407.20353 remain evidence and a convergent approximation framework. The 2026 certified computation paper arXiv:2612.19076 applies its demonstrations to different Penrose operators, including rhombic magnetic models, and does not prove an internal gap for this triangle edge-dual T1 operator.
