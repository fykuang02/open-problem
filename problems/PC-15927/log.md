# PC-15927 research record

28 December 2026, UTC. Selected notes.

- 11:38–11:44. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015927/) and [#7548](https://github.com/OpenRSI-Foundation/physics-commons/issues/7548). Checked [Chen](https://arxiv.org/abs/2103.09186) and [the Frobenius setting](https://arxiv.org/abs/2105.09960). Retained the signed paths and added static label qubits to the pure product state.
- 11:48–11:51. At constant ratio of trail length to time the scalar approximation only controls a mean error. For the exact echo, the derivative depends on which edges are active. Bounding the largest rectangular sum before averaging the labels gives the required dimension-free gradient estimate. Checked the label sums and all sixteen edge patterns on two short paths with `python -B -I -X utf8 check.py`. The example tests identities, not the asymptotic crossing.
