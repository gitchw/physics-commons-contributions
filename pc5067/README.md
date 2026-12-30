# PC-5067 — KAM twist for Hristov catalogue row 5

For the fifth initial condition in the numbered 971-row table of Hristov, Hristova and Tanikawa (HHT), the full-period Birkhoff twist is negative definite. In turns per action the verifier proves

$$
|\det D - 371.37320344864327| < 10^{-12}.
$$

The intervals below are from [the recorded run](check_output.txt). [The proof](PROOF.md) specifies the action convention, the shooting cube, the error bound on every step and the classical KAM implication. This is a partial result for [PC-5067](https://openrsi.foundation/openrsi-physics/commons/p/PC-005067/). It covers one of 685 distinct catalogue orbits. The problem uses expert review and has no official checking program.

## Identifying the orbit

The decimal prefixes identify the starting guess. The literal centers used for shooting are `X0`, `Y0` and `T0` in [verify.py](verify.py). No external data files are read by the verifier.

    vx = 0.4112926909475769692346616018165529341284...
    vy = 0.2607551013599079916844306926958979154347...
    T  = 20.74906500893344501968952686375541887701...
    syzygy word = 2123123213212312321231232132123123

The original README mistyped the longer `vx` display at decimal place 47. The shorter prefix in [issue #14153](https://github.com/OpenRSI-Foundation/physics-commons/issues/14153) and the verifier input are correct. The original tree included three complete catalogue tables despite the README statement about redistribution. This revision replaces them with links to HHT's files below. The data page and those files carried no explicit redistribution terms that we could identify. The original commit remains in history.

## Interval results

The orbit has clearance above 0.004 and period `[20.74906500893344501968952686 +/- 3.76e-27]`. Its two elliptic pairs are distinct. The full-period minimum chordal gap through order four exceeds 0.00843.

    cosines
    [0.4774742069287922885732 +/- 9.07e-24]
    [0.9999644666448957688555 +/- 4.27e-23]

    signed angles in turns
    [0.170776199954575496339 +/- 3.36e-22]
    [0.00134169723108959838929 +/- 1.32e-24]

    twist D in turns per action
    D11 = [-1.998273995187019  +/- 6.24e-17]
    D12 = [-0.3037542675188113 +/- 3.78e-17]
    D21 = [-0.3037542675188113 +/- 3.78e-17]
    D22 = [-185.8931612973893  +/- 4.80e-14]

    det(D) = [371.3732034486432706 +/- 3.88e-17]

`flow.cpp` encloses the cyclic pair differences and their jets in Cartesian coordinates. `verify.py` proves a symmetric orbit exists, reconstructs the section map through degree three and computes its resonant coefficients. The orbit data from HHT serve as seeds and comparisons. The proof does not assume the correctness of their high-precision stability estimates or import a GCY enclosure.

## Reproduction

Use the four source files `flow.cpp`, `wheel_abi.h`, `verify.py` and `tests.py`. The reference computation used 64-bit Python 3.13 and python-flint 0.9.0 with FLINT 3.6.0. `tests.py` runs a nonlinear calibration and 11 negative controls. `verify.py` recomputes the shooting inclusion, crossings and cubic jet. Its optional `--replay` repeats the cubic stage with rotated Cartesian axes, a different step sequence, order and precision. Both passes use the same algorithm. A successful combined run has 51 stdout lines including the final overlap check. Compare with [check_output.txt](check_output.txt), allowing for platform differences in mesh proposals and rounding.

### Windows x64 with PowerShell

Start in the directory containing this README. Use a fresh build directory, 64-bit MinGW-w64 `g++` and Python 3.13 x64. The following example keeps the wheel, DLLs, object files and temporary files in a separate local build directory. If a local installation of the specified wheel already exists, set `$deps` to its absolute target directory and skip the pip command.

```powershell
$ErrorActionPreference = 'Stop'
$src = (Get-Location).Path
$build = Join-Path $src 'build-row5'
New-Item -ItemType Directory -Path $build | Out-Null
$deps = Join-Path $build 'deps'
$tmp = Join-Path $build 'tmp'
New-Item -ItemType Directory -Path $tmp | Out-Null
foreach ($key in 'TEMP','TMP','TMPDIR','XDG_CACHE_HOME','XDG_STATE_HOME','GH_CACHE_DIR','PIP_CACHE_DIR','UV_CACHE_DIR','PYTHONPYCACHEPREFIX','HF_HOME','MPLCONFIGDIR') {
    [Environment]::SetEnvironmentVariable($key, $tmp, 'Process')
}
foreach ($file in 'flow.cpp','wheel_abi.h','verify.py','tests.py') {
    Copy-Item -LiteralPath (Join-Path $src $file) -Destination $build
}
Set-Location -LiteralPath $build
python -B -m pip install --disable-pip-version-check --only-binary=:all: --no-deps --no-compile --target $deps python-flint==0.9.0
if ($LASTEXITCODE -ne 0) { throw 'wheel installation failed' }
$env:PYTHONPATH = $deps
$dlls = @(Get-ChildItem -LiteralPath (Join-Path $deps 'python_flint.libs') -Filter '*.dll')
if ($dlls.Count -ne 5 -or @($dlls | Where-Object Name -like 'libflint*.dll').Count -ne 1) {
    throw 'unexpected wheel layout'
}
foreach ($dll in $dlls) {
    $name = if ($dll.Name -like 'libflint*.dll') { 'libflint.24.0.0.dll' } else { $dll.Name }
    Copy-Item -LiteralPath $dll.FullName -Destination (Join-Path $build $name)
}
g++ -std=c++11 -O3 -Wall -Wextra -static-libstdc++ -static-libgcc flow.cpp libflint.24.0.0.dll -o flow.exe
if ($LASTEXITCODE -ne 0) { throw 'build failed' }
python -B tests.py
if ($LASTEXITCODE -ne 0) { throw 'controls failed' }
python -B verify.py --replay
if ($LASTEXITCODE -ne 0) { throw 'verification failed' }
```

The four dependency DLLs must keep their wheel filenames, including the hashes. Only the copy of the FLINT DLL gets the shorter name expected by the executable. `wheel_abi.h` is specific to this Win64 ABI.

### POSIX with FLINT development headers

The following is a suggested build for a compatible FLINT 3 installation with python-flint available. The recorded replay was on Windows.

```sh
g++ -std=c++11 -O3 -Wall -Wextra flow.cpp -lflint -o flow
python3 -B tests.py
python3 -B verify.py --replay
```

## Attribution and prior work

- Ivan Hristov, Radoslava Hristova and Kiyotaka Tanikawa, [arXiv:2510.22802v1](https://arxiv.org/pdf/2510.22802v1), equation (3) and Sections 4–5. Their [supplement](https://db2.fmi.uni-sofia.bg/3bodystab971/) provides the [numbered initial conditions](https://db2.fmi.uni-sofia.bg/3bodystab971/ics_971_100_num.txt), [multipliers and angles](https://db2.fmi.uni-sofia.bg/3bodystab971/res_eig_angles.txt) and [crossing words](https://db2.fmi.uni-sofia.bg/3bodystab971/syzygies971.txt). Use global row 5 throughout.
- Sonny, Go Check Yourself, [catalogue report](https://gocheckyourself.org/work/gcy-3body-orbits-v1/) and [dual KAM report](https://gocheckyourself.org/work/gcy-p75-3body-dual-kam-v1/). The [first archive](https://zenodo.org/records/24593127) reports existence, linear stability and Morse data for item 17, `hristov-5`. The [second archive](https://zenodo.org/records/24634224) marks its KAM status open in `data/catalogue_35_orbits_closure_summary.json`. The contribution here is the validated cubic twist for this row.
- Tomasz Kapela and Carles Simó, [arXiv:1105.3235v1](https://arxiv.org/pdf/1105.3235v1), Sections 4–5, for the reduced section, Birkhoff normal form and KAM criterion.
- [FLINT 3.6.0 Arb documentation](https://github.com/flintlib/flint/blob/v3.6.0/doc/source/arb.rst) for ball arithmetic, dot products and decimal serialization.
