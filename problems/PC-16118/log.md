# PC-16118 · Research and verification

The fluctuating-exchange model of Claeys, Lamacraft and Herzog-Arbeitman fixes the rate convention. In particular their equation (13) concerns a perturbative calculation of the instantaneous diffusion coefficient. Here the limiting coefficient is obtained for arbitrary positive exchange variance rate, using the integrated second moment and the small-momentum Fourier propagator. The argument makes no prediction for the derivative beyond its Cesàro behavior.

The key observation is that the bond current is an approximate swap gradient. A ramp of antisymmetric two-site products can have small gradient error even while its Hilbert-space norm diverges. Applying left multiplication by the swap twice then gives an exact local cancellation. A weak divergence estimate works for both the time-uniform Fourier comparison and a second-moment estimate after changing the cutoff. The clean limit at fixed time and the joint diffusive limit are distinct.

The numerical check constructs the two-site action directly by matrix multiplication, embeds the complete generator on six spins, and separately permutes individual two-body strings for long ramps. The finite-ring Fourier evolution is used only to test the energy bound. It does not measure the asymptotic coefficient. The argument concerns noise-averaged infinite-temperature dynamics with all spin components conserved.

The extensions bound the difference from clean propagation via the number of nonidentity letters, and control long-range exchange currents by summing radial differences with the left endpoint fixed. A complete antisymmetric two-letter subspace on six sites was used to check the radial form and the commutator source. Higher onsite dimensions were also checked by direct partial traces. An initial version of the radial check retained a test momentum from the ramp sweep. Restoring the allowed six-site momentum recovered agreement with the direct calculation. The long-range exclusion requires positive nearest-neighbor swap noise.

## Spatial disorder

An additional argument treats the noisy chain with spatially varying couplings. Independent readings checked the gradient projection by a labelled particle extension, the identification of the infinite-volume dynamics, and the two coefficient bounds. An independent shorter argument for strictness of the harmonic upper bound uses two adjacent gaps. An isolated adjacent-pair gradient with a nonconstant coefficient cannot belong to the closed gradient space because the gap-two coefficient would have to agree with both neighbors. The full energy minimization gives the sharper square-root multiplier in §12.

We used the same ergodic environment for every interaction range. A stationary mixture would not in general give one deterministic coefficient. The moment statement in the random medium does not retain the one-sided homogeneous error bound. The nearest-neighbor cell test includes the limiting constant current as a separate basis vector. Its smallest trial space attains the algebraic lower bound exactly because the modulated adjacent-pair test is absent. We initially expected strictness even there and corrected the check to assert equality at span one and strictness for the tested untuned example from span two onward. The span-two through span-four sequence has no assumed variational monotonicity. The shape cutoff test and finite distance minimization are independent of the full six-site propagation.

Literature context specific to the extension includes [a non-gradient exclusion homogenization problem](https://arxiv.org/abs/2404.12234) and [random classical Heisenberg exchanges](https://arxiv.org/abs/2304.05423). The latter lacks the uniformly positive temporal swap noise used here. No claim of literature priority is made.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
