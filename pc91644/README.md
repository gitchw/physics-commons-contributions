# Bell locality of higher-dimensional Werner states for arbitrary POVMs

**Partial result for [Physics Commons PC-91644](https://openrsi.foundation/openrsi-physics/commons/p/PC-091644/).** For every d ≥ 3 let w = 1 − 1/d. In the problem's visibility convention, one copy of the Werner state has a Bell-local model throughout each interval below.

| Measurement menu | Guaranteed upper endpoint of the local interval starting at zero |
|---|---:|
| Arbitrary finite POVMs on both sides | w (1 + 9/(4000000 d)) |
| All projective settings on one fixed side, arbitrary finite POVMs on the other | w (1 + 1/(60 d)) |

The first interval covers at least 3/2000000 of the distance from w to 1, uniformly in dimension. This answers [Dave Goel's Open Question 7.3, v4](https://raw.githubusercontent.com/david44hello/paper_werner-isotropic-steering-bell/1f74c5ca56bb01301c67dafd6bf6b5002b6b3a5d/paper/werner_isotropic_steering_bell_v4.pdf#page=24). The second covers at least 1/90 of that distance. Both models keep every trial and use the same local dimension d as the question.

The two lower bounds leave the ordering of the exact thresholds open beyond the inclusion of measurement classes. A positive answer to PC-91644 still requires a finite POVM violation at a visibility with a universal projective model.

## How to read and check the result

1. [Proof](proof.md) gives the construction, the occupation estimate in §3, the error cancellation in §§4–5, and the rational constants in §6.
2. Run the following command from this directory with Python 3.10 or later. Only the standard library is used.

   ```console
   python -B verify.py
   ```

3. Compare the printed lines with [check_output.txt](check_output.txt). The [script](verify.py) checks the scalar bounds with rational arithmetic and tests finite examples and deliberately flawed variants. Each REJECT line is an expected negative control. One separately labeled floating-point diagnostic checks the complex update. The script exits unsuccessfully on a failed check.
4. [Research log](log.md) records the literature comparison and checks in UTC.

The problem uses expert review. The tests do not certify the analytic argument over every finite menu. OpenAI Codex assisted with research, proof development, writing and testing.
