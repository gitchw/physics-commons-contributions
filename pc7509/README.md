# WITHDRAWN — PC-7509 upper spectral bound

**Do not use the original proof or its verifier output as a solution.** The author withdrew [Physics Commons #13933](https://github.com/OpenRSI-Foundation/physics-commons/issues/13933). The claim that the Laplacian spectrum stays strictly below 6 is false.

I mistook a fivefold outline for a cycle of five edge-adjacent triangles. The star in [Damanik et al., Figure 6](https://arxiv.org/pdf/2209.01443v1#page=15) has ten central triangles. More generally, traversing each triangle counterclockwise and colouring it by the parity of either leg's direction in units of 36 degrees gives opposite colours across every shared edge. The graph has no odd cycle, so no five-cycle recurrence radius exists.

The [corrected argument](proof.md) proves spectral reflection about 3 and shows that both 0 and 6 belong to the infinite-volume spectrum. It settles neither existence nor infinitude of bounded internal gaps.

## Historical materials only

The [original README](https://github.com/gitchw/physics-commons-contributions/blob/8d3ec213356edff5bd4120765dd65048b8e08fff/pc7509/README.md) and [invalid proof](https://github.com/gitchw/physics-commons-contributions/blob/8d3ec213356edff5bd4120765dd65048b8e08fff/pc7509/proof.md) remain at commit `8d3ec213356edff5bd4120765dd65048b8e08fff`. The unchanged files `verify.py`, `check_output.txt` and `log.md` document the withdrawn attempt. The checks covered matrix and arithmetic identities only. They never tested the geometric premise and do not certify a spectral bound.
