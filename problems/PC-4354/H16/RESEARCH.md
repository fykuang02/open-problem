# H16 research record · 2026-12-26

This record describes the mathematical choices and verification scope of the local draft. The proofs are in [PROOF.md](PROOF.md) and [INSERTION.md](INSERTION.md).

## What changed

The [H16 catalogue](https://openrsi.foundation/openrsi-physics/hubbard-2d/H16/) lists a single-charge bound for $U/t\ge12$ on large even tori. For more than one charge, localizing on all unmatched paths at once brings in edges joining distinct paths. Those edges require special attention in the case with two formal endpoints. The proof used here instead marks one component before localization. The other components are summed over, leaving exactly one free background charge sector. No extra positivity condition on a box is needed.

The small change in coupling requires an estimate linear in the number of removed sites. A constant improvement per path would fail for long paths. Inserting pairs from a maximum matching first makes the remaining sites independent, so each remaining insertion is at full degree. This reduces the one-site test to a single geometry with a bounded collective orbital coefficient. The rational trial coefficients were selected with exploratory numerical calculations. Only the subsequent integer sign tests enter the result.

## Inputs and verification

The reference is [Bai's PC-90655 directory](https://github.com/wwwbxy123/physics-commons-solutions/tree/a3376d31fcf539d5010167232508d6ebc1b2d8d1/pc-90655). SHA-256 values for the input files used locally are below.

~~~text
9513356edb0b239c9a32efe89d9cc82bd9ffaabe2986b779a3fe2bbc10d62b5a  PROOF.md
ec946e68aab1d717f4865f9ee3d8f9dc186000170b34d8a0ce7c25c2e5b31fc5  certificate.json
c46cb9aef4e95f26fed0ba3ad321f0a84514aa81de538fa147c271051a5caac7  verify.py
9ce8a386a61228498edd964d88053b2722974feb5901275f8ae1c109c9feb0ed  verify_box.cpp
b5ded85c5c38eb208c2cd431258e994c875d13b7f6b4063c27963c102c28b840  iv.hpp
dddc335660ad8a0c7bef4fb678d391edba539040a229645662097affb741cc71  schur_cert.hpp
~~~

To reproduce the analytic stage only, run the following Python code in that directory with python-flint 0.9.0 installed.

~~~python
import verify as v
v.ctx.threads = 1
v.ctx.prec = 192
info = v.verify_analytic(v.load_strict_json("certificate.json"), v.build_geometry())
for key in ("n_dim_ids", "n_ric", "min_sl", "n_poly_pts", "min_poly_sl",
            "S_L_ub", "Delta0", "slope_lb"):
    print(key, info[key])
~~~

The local run gave a minimum Riccati slack greater than $9.82\cdot10^{-12}$, minimum polytope slack greater than $0.0040603$, upper estimate on $S_L$ below $2.083604$, reference gap above $0.230593$ and slope above $0.474055$. We use the original rounded gap $0.23$ and slope $0.474$.

## Full box replay

The replay used the pinned upstream functions to rebuild the analytic input and all 2799 box instances at 192 bits. The worker source, both headers, certificate, proof and Python driver were compared byte for byte to the pinned public files. We used Windows x86-64 with Python 3.14, python-flint 0.9.0 and Zig 0.14.1 as the C++17 compiler. The executable was built from the unmodified upstream worker during the initial checks. The full run reused that executable and recomputed every instance. There is no dependence on stored decisions from the original submission.

The following is the equivalent build command run in the pinned upstream source directory.

~~~text
zig c++ -O2 -std=c++17 -frounding-math -ffp-contract=off -mno-fma -msse2 -fno-vectorize -fno-slp-vectorize -I. verify_box.cpp -o pinned.exe
~~~

The upstream driver normally invokes g++ directly. For this independent replay a separate launcher substituted the compiled worker, retained its per-box output, and used the upstream interval conversion and sign tests. The binary's SHA-256 in this run was

~~~text
e9998ab3dcf13ec00e60bf00685aa4a434b3cc6f6427a1ce8c8c67e17152dc31
~~~

A rebuild can have a different binary hash. Both the worker rounding self-test and the mathematical checks must pass. The full-replay input used the original sector lists in stride-12 groups for $Q_0$ and stride-6 groups for $Q_1$. Each group was sent to a new worker in its default mode with the in-process geometry cache enabled. The prior two single-box spot checks, run without the cache, are excluded from the full set.

To independently recompute those groups with the supplied launcher, install python-flint 0.9.0, provide the trusted pinned directory with LF line endings and the binary built from it, and run the following from this H16 directory, substituting the two paths.

~~~text
python -I -B check_boxes.py --rerun PATH_TO_PC_90655 PATH_TO_WORKER --jobs 2
~~~

Alternatively run the upstream driver as documented in [README.md](README.md). It builds its own binary. The arithmetic and verdicts matter more than bitwise agreement across compilers.

[box_records.txt](box_records.txt) contains the worker rows sorted by instance ID, with LF endings. The three 16-digit hexadecimal fields encode the certified margin, error bound and Barta ratio as binary64 words. A separate check decodes them as exact rational numbers. It requires all IDs in order, positive margins and Barta ratios, nonnegative errors, correct sector flags and 2799 well-formed rows. This record check by itself cannot establish the box inequalities. Only rebuilding the matrices and running the worker can do that.

The run finished at 13:58 UTC in 1436.52 seconds. All 18 workers exited with code zero and empty standard error. All **2799** individual records passed, including 1400 in $Q_1$ and 1399 in $Q_0$. The smallest margin was
$$
\frac{2251538755224601}{590295810358705651712}>3.81425\cdot 10^{-6}
$$
at ID 1292. There were 2414 split cases, 1140 flagged $Q_0$ cases with $r=6$ and 57751738 PCG iterations. These counts and the extremal values at the precision displayed in the upstream report agree with that report. See [check_output.txt](check_output.txt) for the full summaries.

## Independent checks of the new steps

The [local checks](check_output.txt) cover both endpoints for the single-site sign test and all 19 pair geometries. In the second site implementation the inserted modes come first, the spins are interleaved, and the negative of the site matrix uses the double commutator
$$
-2M=\mathcal P_x\big([Y,[Y,H_{\rm loc}]]-2Y(uD_x-V+\rho I)Y\big).
$$
A congruence by $\sqrt5$ on odd collective occupations clears the radical after writing $\sqrt{20}=2\sqrt5$. The verifier checks that every coefficient of $\det(\lambda I+A)$ is strictly positive for each resulting real symmetric block $A$ of the scaled negative matrix. This excludes all nonpositive eigenvalues of $A$, since any such eigenvalue would yield a nonnegative real root. A stricter test adds $10^{-5}$ to $\rho$ at both endpoints.

The pair diagnostic uses a second scalar proof by monotonicity and compares the expansion with direct CAR operations on seven small environments. The matching test compares the multiplicity of marked paths and the move and deletion formulas against explicit pairs of injections. The six-site Fock test also checks the kinetic form and the sign from reordering the spectator modes. None of the finite diagnostics replaces the general path or operator argument.

## Limits

The result concerns the minimum over all spin sectors at fixed particle number. It neither proves neutral spectral gaps nor controls general fluxes. The remaining route to smaller coupling is to improve both insertion estimates or reoptimize the reference inequalities. A new threshold would require fresh sign checks. Nothing here asserts the milestones at $U/t=10$ or $8$.
