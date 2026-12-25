# Ordered-side audit at \(r=79107/50000\)

**Verdict** — No blocking issue found. This audit assumes the Green-integral enclosures and the standard ferromagnetic comparison and pressure results listed in the certificate. It concerns the upper endpoint alone. All paths below refer to the original certificate unless otherwise indicated.

## Independent replay

Run these commands in the directory containing this note with assertions enabled.

~~~text
python -B audit.py
python -B compare.py
~~~

The first script reads only the witness weights. The Green upper numerators and local parameters are transcribed separately. It builds the spin orbits by group generators, constructs the Fourier terms by Laurent multiplication and eliminates the 54 even vertices of the deleted comparison graph before eliminating its 38 odd ones. It enumerates all 128 interior configurations for each of 3,236 shell representatives and uses an integer Walsh transform for every conditional moment numerator. The residuals are exact rational numbers.

Each signed numerator starts with a single upward rounding of \((R-H_C)Z_I \xi^d/\max(Z_I\xi^d)\) on a \(2^{-50}\) grid. The corner factors and all subsequent transforms use arbitrary-precision integers with common positive denominators. Rounding the final upper bounds upward to the certificate's \(2^{40}\) display scale yields a largest integer of **−42,997**, at source class 105. All 3,670,016 tests passed. The original checker also passed, giving −42,131 under its own rounding rules. See [independent output](result.txt).

The second script verifies the crossing matrix identity and exhausts 576 possible exterior neighbour counts on a retained star. It then imports the original rows module to compare the results. All 262,144 orbit indices and all three free-graph sums agree. The maximum deviation of the published rounded residual from the exact one is at most \(522\times10^{-15}\), within its declared \(28287\times10^{-15}\) budget. See [comparison output](comparison.txt).

## Mathematical checks

* **Local inequalities** (`upper/proof.md` lines 25–47, `upper/rows.py` lines 60–185). Translation identities hold after unconditional averaging. The spectral contribution has constant \(+c_0J\), nearest-neighbour term \(-2Jg\), and the negative Fourier polynomial, with the zero mode added separately. For transported spins put \(D=\operatorname{diag}(1,-1)\), \(U=M^{1/2}\), \(T=M^{-1/2}DM\). Columns are indexed by the spin in the same half. Then \(U^\top T=DM\) inserts the opposite spin. The double transport gives \(T^\top T=MDM^{-1}DM=M^3/(r^2-1)\), whose entrywise quotient by \(M\) is \(c_0-\sigma_p\sigma_{\theta p}\). This verifies the minus sign on the shared-port term. Dividing the shell law by \(Z_I\) recovers the deleted graph up to normalization. GKS first gives \(\langle\chi_A\chi_T\rangle_D\ge\langle\chi_A\rangle_D\langle\chi_T\rangle_D\). Monotonicity and \(\langle\chi_A\rangle_D\ge0\) allow the smaller free comparison on the right.
* **Mixture and source signs** (`upper/proof.md` lines 52–98, `upper/check.py` lines 20–97). Resolving each positive two-component field into the two columns is a pointwise identity. The resulting statement after summing the field labels is exactly the joint marginal of the shell and the corner labels. In the augmented spin law the other seven source coefficients depend only on spins outside the chosen ball. After removing the central source factor, the conditional measure inside the ball is a ferromagnet in arbitrary fixed fields. The plus exterior and positive remaining source fields dominate. The numerator is decreasing and the denominator increasing. This gives the required lower odds after integration with the same unnormalized weight. There is no comparison at fixed field label. The recomputed floor at scale \(10^9\) is 78,616,624. Uniformity within each source orbit and the signs of the shifts imply \(\sum_C p_CS_C\ge0\).
* **Signs and rounding** (`upper/rows.py` lines 188–266, `upper/check.py` lines 100–212). The two halves of the original symmetry lookup have consistent low-bit order. Orbit averaging uses the stabilizer factor \(48/|\mathcal O|\). The Python object conversions precede the large coefficient multiplications. The original update forms the right-hand array before the in-place subtraction. Its use of floor division on a negated integer implements a ceiling for either sign. The overflow tests cover both products and sums. The independent computation avoids fixed-width field arithmetic entirely.
* **Pressure and infrared argument** (`analytic.md` lines 7–30). The pressure inequalities use the increasing finite-box magnetization and the finite-box sandwich on bulk sites. Right continuity follows by fixing the small plus box first. For \(q>0\), exponential tilting on \(M\ge a\) contributes at least \(ha\) to the limiting pressure difference for \(0<a<\sqrt q\). The reflected angle-field maximizer gives a true absolute-value bound even if individual rotated bonds become negative. The second derivative contributes \(4/\tan^2(2\alpha)+2(1-g)=c_0-2g\). The shell count and inverse-square bound control the omitted low Fourier modes uniformly. The positive lower bound on \(q\) therefore implies the claimed non-strict upper endpoint.

## Two optional wording improvements

1. At `upper/proof.md` line 79, identify the restored law explicitly as the **\((b,c)\) marginal** of the spin law with the corner decompositions inserted. The displayed mixture already summed out the other spins. The marginal identity is sufficient for the second conditioning argument.
2. At `upper/proof.md` line 35, specify the column convention above and give the two matrix products. This removes the possibility of reading the transported spin as being on its own side of the plane. Neither clarification changes the bounds or the code.
