# H6 · Independent review and a shift of one field boundary

This note reviews [the cooling argument](../h6/PROOF.md) of 30 December 2026 for [PC-4354 H6](https://openrsi.foundation/openrsi-physics/hubbard-2d/H6/). It relies on the two-field data of [Xiao Huang, #9451, revision a9416299](https://github.com/xiaohuang-6/pc-4354-h6-l5-dressed-0245/tree/a9416299d5095362c8142459847914a8b165cf0d). It uses the same Hamiltonian, nearest-neighbor singlet normalization, even square tori and spin sectors as the cooling argument. No changes to the base certificates are required.

* [Audit](AUDIT.md) gives the scope of the review, the independent field cover and checks of the analytic interfaces.
* [Field perturbation](SHIFT.md) improves the lower endpoint from $0.24471$ to **$0.244707$** at the same exponent $0.2500002$. A simpler perturbation already gives $0.244709$. Both are partial results for the next $0.20$ milestone.

## Reproduction

Place this directory alongside the local [h6](../h6/README.md) folder with both the original pinned inputs and the output of the base calculation. After the main calculation, run the following from this directory.

~~~text
python -BS check_inputs.py
python -BS verify_shift.py
~~~

The two programs use the Python standard library. Checks are explicit and remain active with Python optimization. The [metadata and direct Fock check](inputs.txt) and the [field and endpoint check](verified.txt) record the output. Decimal values are display aids only.

[check_inputs.py](check_inputs.py) compares the tagged source blobs to the local Git tree manifest, reads all 15 field cells, checks combinatorial assumptions about the field rows and checks the added on-site thermal expression by direct multiplication. [verify_shift.py](verify_shift.py) accepts the computed [temperature bounds](../h6/bounds.json) and [two sharper residuals](../h6/peak.json) as **inputs**. It rechecks their consequences with direct geometry, uses [field.py](field.py) to compute a chemical-potential correction from the original vectors without the upstream CAR tables, and uses [thermal.py](thermal.py) for the two three-site matrices. All new Schur complements and comparison tests use exact fractions.

The separate exploratory script `shift.py` is outside the proof and may be omitted. This review did not repeat the large base contractions. They still have to be run as specified in the base calculation for a full reproduction. The analytic input and the argument that the finite calculations have the intended physical meaning are written mathematics. Neither is formally proved by the programs.
