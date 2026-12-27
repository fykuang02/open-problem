# H14 proof audit and reproducibility

## Original proof

No substantive gap was found in the following arguments within their stated hypotheses.

| Step | Check and scope |
|---|---|
| [Two quadratures](LOCALIZATION.md) | The conditional distributions come from sequential instruments. The second instrument can disturb the first. The integrated commutator bound increases its root mean square from $1/L$ to at most $5/L$. The sum of variances is at most $26/L^2$. The correction from $i[X,Y]$ is bounded separately. Both spin means are repaired within branches before taking an average of squared moduli. |
| [Exact spin counts](RECOVERY.md) | Random offsets are retained in the outcome labels. The five constraints on aggregate means leave at most five unresolved rectangles at a depth. Integer intervals need only contain the support of the final independent product. The global mean need not be the center of each frozen piece. Both channel denominators are bounded on the whole torus. Projection preserves pair weights in expectation, even though it destroys a nonzero pair mean. |
| [Triangle](DISTANCE.md) | The upper bound uses the low-index charge condition in the sliding-box variance estimate. The twisted trials preserve charge, and their total energy cost is $O(L)$. The charge projection is made on the compression inside the energy window. The pure-vector argument there matches only two linear observables. Normal subtraction has a uniform vanishing bound and is applied afterwards. |
| [Extrema](TWIST.md) | The omitted disk and the distant region have opposite nonzero Fourier coefficients before normalization. Eleven squared lengths require interval bounds. The chord estimate covers the infinite remainder. The explicit dimer example has exact counts and lies at least $1/6$ per site above the ground energy. |

The field controlling $P-\lambda R$ changes the finite-system minimization. Even if its energy **per site** goes to zero, its gain in total energy can be much larger than the level spacing. The trial states in the old window proof have an $O(kL)$ total energy error. Estimating their weight outside a window of width $w_L$ gives $O(kL/w_L)$. This does not bound the weight outside the ground space without a different estimate. The new results leave the original field-selected theorem intact.

## Independent routes in the extension

- [INFINITE](INFINITE.md) uses a local completely positive variation, central observables and conditioning. It distinguishes the modulus from its second moment at phase coexistence. The algebraic ground-state inequality uses $H-\mu N$ on the full algebra and the original $H$ on number-conserving observables.
- [PROFILES](PROFILES.md) gives a second proof of the charge-constrained triangle. Finite lists of modes are localized before taking the volume limit. The [reverse construction](PROFILE_RECOVERY.md) preserves both individual spin counts even when cell densities equal zero or two. Fourth moments control pure superpositions. [COROLLARY](COROLLARY.md) identifies when the saturation implication can fail in the broader window class.
- [SPECTRUM](SPECTRUM.md) uses the actual initial eigenenergy, the two shifted momentum sectors and both pair norms. The return-channel estimate allows negative individual energy differences. The result concerns the **positive part** of their sum. The additional neutral sum in [ZERO_FIELD](ZERO_FIELD.md) has no negative differences. A zero sum is allowed in a degenerate ground space.
- [LOCAL_TEST](LOCAL_TEST.md) uses fixed box sizes before taking the large-box limit. Its last section shows why inferring the lower endpoint from a single sequence of growing observation boxes can fail. [QUASIMODE](QUASIMODE.md) bounds the width of spectral support without bounding its center by a vanishing total excitation energy.

## Integer checks

From this directory run the following with Python 3.10 or newer.

~~~text
python -I -B -S check_all.py
~~~

[check_all.py](check_all.py) executes each checker once in isolated mode and once with optimization enabled, requires identical output and compares it to [check_output.txt](check_output.txt). The checks use integers and exact rational arithmetic, without third-party dependencies. Failure of an arithmetic test raises an exception even under optimization.

| Checker | What can be reproduced |
|---|---|
| [verify_local.py](verify_local.py) | Local CAR matrices, norms, Gaussian, count and channel constants |
| [verify_twist.py](verify_twist.py) | Dimer Gram matrices, rational annulus enclosures and tail |
| [verify_contact.py](verify_contact.py) | Dimer rotations and density-energy curvature constants |
| [verify_box.py](verify_box.py) | Cut counts, singleton assignment, square-root polynomial error and local recovery |
| [verify_spectrum.py](verify_spectrum.py) | Full six-mode matrices, weighted row certificate, $6\times6$ Fourier transform, charged-sector constants |
| [verify_profiles.py](verify_profiles.py) | Five-site Fock space, truncation and graph tests, profile recovery constants, neutral hopping commutators |
| [verify_quasimode.py](verify_quasimode.py) | Incidences, double commutator constants, filter integrals and autocorrelation |
| [verify_packing.py](verify_packing.py) | Eight-point bound, independent Taylor and half-angle enclosures, attaining configuration |

These are finite algebra certificates and regression tests. The graph and finite-lattice examples alone are not proofs for arbitrary sizes. The accompanying analytic arguments justify the volume limits, variational statements and arbitrary-state bounds. No checker evaluates the full finite H14 ground space, bounds its low-momentum spectrum from below, or certifies uniqueness of the limiting local pair weight. These missing physical inputs prevent an unconditional conclusion for the original periodic ground states.
