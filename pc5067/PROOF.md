# Interval proof record

## 1. Equations and scale

For three unit masses and G = 1,

    rdd_i = sum_{j != i} (r_j-r_i) / |r_j-r_i|^3.

The initial section is

    r1=(-1,0), r2=(0,0), r3=(1,0)
    rdot1=rdot3=(vx,vy), rdot2=(-2vx,-2vy).

The energy is E = 3(vx^2+vy^2)-5/2. The row-5 energy enclosure is

    E = [-1.788535298463655141631980 +/- 2.07e-25].

## 2. Validated integration

For each pair difference R=(X,Y), set D=X^2+Y^2 and F=D^(-3/2). The Taylor coefficients of F use

    2 D F' + 3 F D' = 0.

The coefficients of the three Cartesian trajectories, first derivatives, and cubic parameter jets are propagated with interval arithmetic. A step is accepted only when the weighted coefficient tail and tube radius satisfy the inequalities implemented in flow.cpp. Every arithmetic operation in the accepted run is an Arb operation with outward rounding.

The main run uses 333 accepted steps, order 126 for the cubic jet, and 352-bit arithmetic. The independent replay uses 374 accepted steps, order 120, 416-bit arithmetic, a different mesh factor, and a fixed 3-4-5 rotation of the component axes. The two final determinant intervals overlap.

## 3. Periodic point

Let A=-r3 and B=(r1-r2)/2. The three scalar Euler half-twist constraints are

    A dot B = 0,  A dot Adot = 0,  A cross Bdot = 0.

Their interval residual at the catalogue centre is

    (2.761, -3.298, 3.864) 10^-99.

The interval Krawczyk matrix has determinant

    [-126.082234460884 +/- 3.70e-13].

The contraction norm is below 10^-20 and the image lies within 10^-86 of the centre box of radius 10^-85. The period enclosure is

    T = [20.74906500893344501968952686 +/- 3.76e-27].

The strict-sign crossing tracker obtains

    2123123213212312321231232132123123.

The pair-distance tube remains above 0.004 in the accepted run. This is a certified lower bound from this implementation and is reported conservatively.

## 4. Return map and twist

The local canonical section coordinates are formed from the Jacobi vectors A and B and their velocities. The event time is solved as a cubic jet by the implicit function theorem. Reversal maps are composed to obtain the half-period and full-period reduced return maps. The code checks symplectic identities through degree two and inverse jets through degree three.

The full-period linear map has

    cos(2 pi omega1) = [0.4774742069287922885732 +/- 9.07e-24]
    cos(2 pi omega2) = [0.9999644666448957688555 +/- 4.27e-23].

Both pairs are elliptic and distinct. The order-four lattice test has lower gap 0.0084301073664.

The cubic nonresonant normal form gives

    D =
    [[-1.998273995187019 +/- 6.24e-17,
      -0.3037542675188113 +/- 3.78e-17],
     [-0.3037542675188113 +/- 3.78e-17,
      -185.8931612973893 +/- 4.80e-14]]

and

    det(D) = [371.3732034486432706 +/- 3.88e-17].

The matrix is negative definite because its first diagonal enclosure is negative and its determinant enclosure is positive. The half-period map gives one half of every entry and one quarter of the determinant. The interval enclosures overlap after this scaling.

## 5. KAM interpretation and limits

Kapela–Simó use the same reduced four-dimensional symplectic return-map setting. The elliptic multipliers, order-four nonresonance, and nonzero cubic twist satisfy the local hypotheses of the cited KAM criterion. Thus invariant tori of positive measure accumulate on this periodic point on the fixed-energy, zero-angular-momentum level.

This package does not certify every catalogue orbit. It does not provide a torus radius, a long-time stability estimate, or an official Physics Commons checker verdict. The final result is offered for expert review.