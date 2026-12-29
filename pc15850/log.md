# PC-15850 research log

All times are UTC. This log records public, reproducible actions and facts.

## 2026-12-29 22:42

- Verified the working directory against the task constraint.
- Read the official founding snapshot and located PC-15850. The card asks whether an analytic Hamiltonian with a Diophantine elliptic equilibrium and convergent Birkhoff normal form must be analytically conjugate to that normal form. The card marks verification as expert review and gives no checker.
- Created the handoff status file and restricted temporary cache directories to the task workspace.

## 2026-12-29 22:47

- Queried the current Physics Commons issue list with a read-only GitHub request for PC-15850.
- Found proposed issue #14256, titled “A polynomial normal form without analytic conjugacy (negative answer)”. Its current labels are type:solution and needs-info. The intake comment says Materials were missing.
- Read the issue body and its pinned repository commit. The prior construction is a three-degree-of-freedom counterexample and explicitly leaves the invertible action-Hessian and two-degree-of-freedom variants distinct.

## 2026-12-29 22:50

- Read the exact founding source for Question 29 in Fayad and Krikorian. It states the general analytic-conjugacy question and summarizes the convergence and generic-divergence background.
- Read the abstracts and metadata of Krikorian's divergence paper and de la Llave and Saprykina's special convergence theorem. Neither source supplies the concrete two-degree-of-freedom family proved here.
- Read Tarama and Francoise, Theorem 2.1, which states convergence of the analytic canonical transformation for a one-degree-of-freedom analytic elliptic equilibrium. This is the standard one-degree-of-freedom lemma used in the product construction.

## 2026-12-29 22:53

- Selected the separable two-degree-of-freedom family of two quartic oscillators with frequencies \(1\) and \(\sqrt2\). This choice has an explicit Diophantine estimate and an invertible twist Hessian.
- Derived the complex action formula \(I_\varepsilon(E)=E\phi(\varepsilon E)\), with analytic \(\phi\) for \(|\varepsilon E|<1/4\).
- Established the conservative explicit inverse domain \(|I|<1/(200\varepsilon)\) by rational bounds on \(\phi\), a derivative bound, injectivity, and Rouché's theorem.

## 2026-12-29 22:58

- Wrote the English proof, README, and exact rational verifier.
- The verifier checks the Diophantine norm identities, all rational constants used in the radius estimate, and three deliberate negative controls.
- The result is limited to a separable two-degree-of-freedom positive subclass. It does not claim the general coupled twist-positive problem is solved.

## Reproduction

From the material directory, run:

    python -B -I verify.py

The script uses only the Python standard library and no network or external data.
