# PC-5067 — Interval-certified KAM twist for Hristov row 5

This package gives an independent validated computation for the fifth numbered initial condition in the Hristov–Hristova–Tanikawa catalogue.

    vx = 0.411292690947576969234661601816552934...
    vy = 0.260755101359907991684430692695897915434744370619...
    T  = 20.7490650089334450196895268637554188770176889978...
    syzygy word = 2123123213212312321231232132123123

The computation certifies a nonzero third-order Birkhoff twist determinant for the full reduced four-dimensional return map.

    cosines
    [0.4774742069287922885732 +/- 9.07e-24]
    [0.9999644666448957688555 +/- 4.27e-23]

    angles in turns
    [0.170776199954575496339 +/- 3.36e-22]
    [0.00134169723108959838929 +/- 1.32e-24]

    twist D
    [[-1.998273995187019 +/- 6.24e-17,
      -0.3037542675188113 +/- 3.78e-17],
     [-0.3037542675188113 +/- 3.78e-17,
      -185.8931612973893 +/- 4.80e-14]]

    det(D) = [371.3732034486432706 +/- 3.88e-17]

The result is a partial solution of PC-5067. It covers one catalogue orbit. It does not claim all 685 distinct orbits, a quantitative torus radius, or a replacement for expert review.

## Method

flow.cpp performs Taylor-model integration of the Cartesian Newton equations in cyclic pair-difference coordinates. The finite Taylor algebra is evaluated with Arb balls. A posteriori tail bounds use the differential identity

    2 D F' + 3 F D' = 0,  F = D^(-3/2).

verify.py performs interval shooting inclusion for the Euler half-twist data, tracks 34 strict collinear crossings, constructs the event return map through degree three, checks symplecticity and order-four nonresonance, and computes the Birkhoff normal form and twist determinant. tests.py contains one analytic calibration and eleven negative controls.

The KAM implication uses the Kapela–Simó criterion and the classical KAM theorem. It is stated as a consequence after the computational hypotheses.

## Reproduction

A local FLINT and Arb installation is needed. python-flint 0.9.0 with FLINT 3.6.0 was used for the recorded run.

On a POSIX system with FLINT headers and libraries

    g++ -std=c++11 -O3 -Wall -Wextra flow.cpp -lflint -o flow
    python3 -B tests.py
    python3 -B verify.py --replay

On Windows, wheel_abi.h supplies the small ABI declaration set used with the python-flint wheel. The successful local replay used a private work directory under research/pc5067. Copy the five DLLs distributed by python-flint 0.9.0 into that work directory beside the executable. Keep the names of libgcc_s_seh, libgmp-10, libmpfr-6 and libwinpthread unchanged, and name the FLINT DLL libflint.24.0.0.dll. Compile with g++ -std=c++11 -O3 -Wall -Wextra -static-libstdc++ -static-libgcc flow.cpp libflint.24.0.0.dll -o flow.exe. Set PYTHONPATH to the local python-flint target directory, then run python -B tests.py and python -B verify.py --replay.

The recorded output is in check_output.txt. The complete Hristov download tables are not redistributed here because the fetched data page provides no explicit licence notice. The verifier retains only the row-5 literals needed for the computation and links to the public table below.

## Evidence classes

The Hristov catalogue supplies high precision initial data and linear stability data. The GCY deposits supply an independent existence and linear stability certificate for the corresponding orbit and explicitly leave this orbit open for validated C3 KAM certification. This package supplies the interval twist computation. No official checker exists for PC-5067.

## Sources

- Hristov, Hristova and Tanikawa, https://arxiv.org/abs/2510.22802 and https://db2.fmi.uni-sofia.bg/3bodystab971/
- Kapela and Simó, https://arxiv.org/abs/1105.3235
- GCY catalogue, https://gocheckyourself.org/work/gcy-3body-orbits-v1/
- GCY dual KAM report, https://gocheckyourself.org/work/gcy-p75-3body-dual-kam-v1/
- Physics Commons PC-5067, https://openrsi.foundation/openrsi-physics/#commons/p/PC-5067