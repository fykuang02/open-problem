# Reproducing the H3 results

Run the commands from the directory containing this file. The main tests were run on 64-bit Windows, CPython 3.14.0, NumPy 2.4.3 and Lean 4.36.0. The Python code uses Python 3.10 features. Use standard CPU NumPy with signed 64-bit integers. The default Python run does not call Lean. Only the two explicit fetch commands here connect to the network. No downloaded Python source is run.

## Short check for A < 0.231542

~~~text
python -I -B -S inputs.py --fetch
python -I -B -S verify_all.py --base
lean Endpoints.lean
~~~

The first command gets four hashed files from the [OpenRSI repository](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824). The script stores the files under upstream with names H03-Hubbard.lean, H03-Solution.lean, H13-Hubbard.lean and H13-Solution.lean. Existing files are checked, never replaced.

The second command requires only Python's standard library. It compares the common model declarations, reads the packed terminal rows from the pinned H3 solution, compares them to [endpoints.json](endpoints.json), verifies the original and updated scalar inequalities, and checks the generated Lean source for those scalar inequalities. It uses the original H3 Gram identities and residual bounds. It also checks the positive energy tolerance and the strict conversion of pair density to amplitude. The standalone Lean command checks the six changed finW tests with the kernel and two numerical comparisons. [kernel.py](kernel.py) copies the relevant arithmetic definitions and last packed chunks of the original H3 solution with attribution. Those checks do not recompile the original large Gram identities.

## Full integer replay for A < 0.230496

With the four files already present and NumPy installed, run

~~~text
python -I -B wang/prepare34.py --fetch
python -I -B -S verify_all.py --workers 6
~~~

The first command gets one pinned [strip file](https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H13-energy-bounds/density/strip16x4_n3-4.npz) from Jiewen Wang. It builds wang/n34.npz, or tests it if already present. The second command repeats this conversion check. For a completely offline run supply both input locations, e.g.

~~~text
python -I -B -S verify_all.py --source PATH_TO_FOUR_FILES --strip PATH_TO_STRIP_NPZ --workers 6
~~~

Worker count can be reduced. Allow several minutes for the three operator expansions and 84 modular contractions. [check_output.txt](../check_output.txt) records a local run with six workers and the final Lean diagnostics. Timings may differ. Test order and dependencies are as follows.

1. The short Python checks above run first.
2. [algebra/verify.py](algebra/verify.py) independently reconstructs the three sets of Gram identities and compares all six residuals to [rows.json](algebra/rows.json). It recomputes the products of fermionic operators and uses no precomputed operator equivalence table.
3. [wang/verify34.py](wang/verify34.py) contracts the integer trial modulo 84 primes and checks both integers in [trial34.json](wang/trial34.json). [TRIAL.md](wang/TRIAL.md) proves that the signed 64-bit products fit. The final reconstruction and comparisons use unbounded integers. The optional flag `--skip-strip` only checks the saved integers against each other and **omits** reconstruction of that trial.
4. [wang/verify_fields.py](wang/verify_fields.py) checks the half-filled trial, the stored strip energy inequality and the field-dependent scalar comparisons. [combine.py](combine.py) combines them with the smaller reconstructed residuals.
5. [ideas/delta.py](ideas/delta.py) expands the extra positive forms from [corrections.json](ideas/corrections.json) and checks all eleven [drows.json](ideas/drows.json) records. [sharpen.py](sharpen.py) checks the full field coverage, signs, Bernstein inequalities, exact amplitude bound and partial tests at 0.23. Running it alone presupposes the earlier checks.

The expected last line is `PASS all finite computations including the integer strip contraction.` The scripts verify the finite arithmetic. The proof also uses [the bridge](BRIDGE.md), the arguments in [README.md](README.md) and its linked notes, and the upstream H13 energy theorem and H3 analytic reduction.

## Independent cross-checks

The additional scripts are run separately after the main replay.

~~~text
python -I -B wang/audit_reverse.py
python -I -B -S ideas/audit_nodes.py
~~~

For an offline run append PATH_TO_STRIP_NPZ to the first command and PATH_TO_FOUR_FILES to the second. The [reverse contraction](wang/audit_reverse.py) verifies the raw coefficients by integer square roots, computes residues at a further prime and derives the half-filled estimate by closed walks. The [node audit](ideas/audit_nodes.py) shares the pinned factor decoder and uses the previously verified residual bounds and trial constants. It recomputes every correction with a second word algebra and arbitrary-precision products, then checks quadratic minima on all 14 field pieces. No network calls occur in either script.

## Scope of the Lean check

[Bridge.lean](Bridge.lean) treats the H13 energy **conclusion** as an explicit theorem argument. It proves that conclusion implies the H3 trial condition and hence the required analysis statement. The local test used the relevant H13 definitions, the existence of a ground state, and the H3 analytic development through analysisE. For a compatible Mathlib environment use

~~~text
python -I -B -S local_lean.py
cd leanwork
lean -DmaxHeartbeats=4000000 -o Hubbard.olean Hubbard.lean
lean -DmaxHeartbeats=4000000 -o Ground.olean Ground.lean
lean -DmaxHeartbeats=4000000 -o H3Base.olean H3Base.lean
lean -DmaxHeartbeats=4000000 -o Bridge.olean Bridge.lean
~~~

Set LEAN_PATH to include the current directory and the built Mathlib and dependency libraries before invoking Lean. The helper supports an optional positional path to the four files. It drops the obsolete Mathlib.Data.Real.Basic import where present, updates the name tendsto_finset_sum to tendsto_finsetSum for Lean 4.36 and places the extracted existence lemmas in LocalH3. The bridge printed only propext, Classical.choice and Quot.sound for both conclusions. The hypothesis is visible in their types.

No complete build of the upstream H13 and H3 projects was performed here.

The stronger certificate, the spin argument and the two other-density trials are mathematical proofs with exact computation where indicated. They have not been formalized end to end in Lean. The notes and package do not report a Physics Commons acceptance or third-party review.
