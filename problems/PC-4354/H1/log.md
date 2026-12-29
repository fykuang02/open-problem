# Research and verification log

**30 December 2026, China Standard Time.** Physics Commons [PC-4354](https://openrsi.foundation/openrsi-physics/commons/p/PC-004354/), [H1](https://openrsi.foundation/openrsi-physics/hubbard-2d/H1/). The block calls for expert review. No finite-size fit, benchmark verdict or formal proof is claimed.

## Development

* Started from the distinction between a canonical ground state at one count and a minimizer of the shifted Hamiltonian over all counts. We studied what the Lehmann weights of the normalized spatial pair field can imply without assuming convex finite-size energies. We also developed an earlier working argument on linked charge sectors.
* Used two copies with different contact counts to bound the finite convexification cost. A fragment can wrap around the torus. The proof keeps those wrap bonds until their endpoints separate. Rejoining then costs zero in expectation.
* Bounded the full output of the commutator on a low-energy subspace by a rotation and a second double commutator. Selected a phase by a fixed smooth function before passing to the thermodynamic limit. The support estimate uses moments of fixed order before sending the moment index to infinity.
* Reduced the interaction to six modes for the plane-wave fields. Kept the number-changing terms in the Hermitian quadrature. Derived separate bounds for arbitrary normalized two-body orbitals, using antisymmetrized Majorana products and local odd operators.
* In the linked-window proof, measured a common slope and projected the destination vectors. Replaced both first neighbors to link the chain to the exact source. For arbitrary orbital shapes we truncated large singular values solely in constructing the shift. We returned to the original pair operator for every transition.
* Separated averages over all origins from measurements at a fixed site. Added a Gaussian average of the rotation inequality to give an explicit energy-density penalty for variational states under the corner hypothesis.

## Review and replication

Three parallel reviews examined (i) the charge-sector construction and arbitrary-orbital truncation, (ii) convexification, slope, limit and diagnostic estimates and (iii) the operator algebra and finite certificates. We clarified the input subspace, the dependence of the half-width constants, the links incident to both replaced neighbors, the use of real balanced trial energies, the meaning of distance and the restriction of the polynomial bound to real roots.

Each of the following scripts was run in a separate working directory from the manuscript, with and without the Python optimization flag. The two modes produced identical output for each script. See [the captured output](check_output.txt).

* **verify.py** uses exact arithmetic for the occupation-basis polynomial identity and its real-root bound, the discrete momentum identities, a complex-coefficient test and the scalar comparisons.
* **audit_matrix.py** uses a different order of the spin orbitals, Kronecker products and a parity-dependent diagonal congruence. It tests all 128 leading principal minors for the two signs and computes the characteristic polynomial independently. It also computes Laurent constant terms for the Fourier identities.
* **audit_clifford.py** represents products by ordered sets of Majorana indices with Gaussian integer coefficients. Thirty real directions and 435 pairwise sums suffice for every quadratic coefficient of a complex skew matrix on six orbitals. It checks all three local parities for each direction or sum. The volume-independent bounds in [FULL](FULL.md) require the analytic argument.

The optional stronger coefficient in [RESPONSE](RESPONSE.md) uses [the H3 energy trials](../H3/submission/wang/TRIAL.md) and the [H13 lower theorem](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower). The trial at filling $3/4$ derives from [Jiewen Wang's strip](https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H13-energy-bounds/density/strip16x4_n3-4.npz). The review repeated the 84-prime H3 calculation against the stored integer norm and energy, a reverse check at another modulus, and the half-filling comparisons. We checked the scope of the stated H13 theorem against its definitions. We did not rebuild the Lean project. The checks reproduced in this H1 directory use those three energy numbers as inputs only in the optional comparison.

OpenAI Codex (GPT-6) assisted with research, drafting, implementation and review. The [timestamped excerpts](trace/session.jsonl) and [manifest](trace/manifest.json) cover selected steps of the main session. Some entries record intermediate attempts. The excerpts exclude the private conversation, parallel sessions and unrelated work.
