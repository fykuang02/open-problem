# H9 · A reversal at fixed one-body density in a projected-pair comparison

**Partial result for [Physics Commons PC-4354, H9](https://openrsi.foundation/openrsi-physics/hubbard-2d/H9/).** On one periodic $16\times16$ Hubbard lattice, we optimized three number-projected Gaussian states with the same update budget. Releasing the orbital directions reverses the order of the stripe and coexistence **starts**. A relative phase on one determinant reverses that order again at the final checkpoint, preserving the entire one-body density matrix. The uniform paired start remains energetically far above both. By the time of the first reversal, the coexistence start has already lost most of its long-distance pair signal.

[Integer certificate](CERTIFICATE.md) · [All 256 momenta](main/momenta.csv) · [Checkpoints](main/measurements.csv) · [Every step](main/history.csv) · [Phase data](main/phase.csv) · [Methods](METHODS.md)

![Comparison of optimization schedules, connected pair signal and phase crossing](comparison.png)

The first panel uses a linear scale within $|10^3(e_C-e_S)|\le1$ and a logarithmic scale outside. Two half-steps count as one horizontal unit. The middle panel omits $S$, whose connected signal is zero at the displayed precision. The last panel changes one relative phase at the final checkpoint.

## What changes the order

Use nearest-neighbor hopping $t=1$, $t'=0$, $U=8$, $V=256$ and $112+112$ particles throughout. Let $S,D,C$ refer to the filled vertical stripe, uniform $d$-wave and coexisting seeds. We use real orbitals with a two-row cell along the stripes and the full 16 sites across them. At level 1 all runs take 12 projected energy-gradient steps along four common one-body generators. At level 2 each continues for 48 steps using the full real orbital gradient within the standing-wave sectors. Step size is 0.06 at both levels. No seed-dependent optimizer, early stopping, stochastic samples or endpoint selection is used.

| Stage | $e_S$ | $e_D$ | $e_C$ | $e_C-e_S$ | $e_D-e_S$ |
|---|---:|---:|---:|---:|---:|
| Initial | −0.544331281 | −0.068945289 | −0.493648292 | +0.050682988 | +0.475385992 |
| Level 1, step 12 | −0.578229811 | −0.074533377 | −0.569901194 | +0.008328617 | +0.503696435 |
| Step 15 | −0.585884012 | −0.075139870 | −0.585714006 | +0.000170006 | +0.510744142 |
| Step 16 | −0.586376660 | −0.075308601 | −0.586435602 | −0.000058942 | +0.511068060 |
| Level 2, step 60 | −0.587630197 | −0.077773864 | −0.588168129 | −0.000537932 | +0.509856333 |

The values are floating-point evaluations of projected trial states. A separate [integer calculation](CERTIFICATE.md) verifies the ordering at all four noninitial rows on dyadically frozen orbital sets. The per-site energy radius is below $10^{-7}$ for every frozen state. The phase control uses an additional exact orthogonalization of norm below $2^{-44}$ at $C_{60}$. These enclosures concern the fixed states only. They give no bound on variational bias.

At step 15 the coexistence start already has the smaller variance per site, $0.71285$ versus $0.71576$, while its energy is still higher. The sign change on the next step therefore cannot be read from the variance ordering. Along the main run the final half-gradient norms in the orbital metric are $0.0150$, $0.2060$, $0.1111$ for $S,D,C$. These are finite budgets. We make no claim to have isolated three local minima.

## The states at the two levels

Here $v=\mathrm{Var}(H)/V$, $P$ is the uniform pair intensity, and $Q$ averages the connected pair correlator over the 159 displacements with squared minimum-image distance at least 32. The charge and full-spin powers use the Fourier sums divided by $V$, with $q_c=(\pi/4,0)$ and $q_s=(7\pi/8,\pi)$. The [tables](main/momenta.csv) also include longitudinal spin and both raw and connected pair spectra. All numbers in this section use finite Fourier projection in double precision. Only the energy comparisons in the certificate have rigorous arithmetic enclosures.

| Start, step | $v$ | $P$ | $Q$ | $N(q_c)$ | $S(q_s)$ |
|---|---:|---:|---:|---:|---:|
| $S$, 0 | 1.291392 | 0.00074152 | 0 | 3.01998 | 15.95390 |
| $D$, 0 | 4.387637 | 0.00811992 | 0.00750360 | 0.23851 | 0.66767 |
| $C$, 0 | 1.728793 | 0.00783202 | 0.00717768 | 2.64237 | 15.19911 |
| $S$, 12 | 0.825286 | 0.00074721 | 0 | 2.69578 | 18.57785 |
| $D$, 12 | 4.345409 | 0.00432436 | 0.00367910 | 0.22358 | 0.66193 |
| $C$, 12 | 0.864600 | 0.00109036 | 0.00037655 | 2.82956 | 18.51389 |
| $S$, 60 | 0.630118 | 0.00075000 | 0 | 2.68657 | 18.70554 |
| $D$, 60 | 4.319021 | 0.00174933 | 0.00106292 | 0.21490 | 0.65801 |
| $C$, 60 | 0.628841 | 0.00075339 | 0.00000367 | 2.68732 | 18.70134 |

In a strictly spin-separated stripe determinant the two spin sectors factorize and the connected signal vanishes. This holds for the ideal separated trajectory and the explicitly separated dyadic stripe controls. The floating-point values for $S$ are rounded to the displayed precision. For $C$, $Q$ drops to $4.726\times10^{-5}$ at step 15 and $2.152\times10^{-5}$ at step 16. Both $S$ and $C$ have charge and spin peaks at the prescribed stripe momenta and their negatives. The uniform run peaks at $(\pi,\pi)$ in both spectra. The [one-point audit](checks.csv) separately tests the Fourier amplitudes of the actual site densities. This matters since nonzero structure factors alone do not establish an inhomogeneous seed.

## A one-parameter intervention

The projected $C_{60}$ has one leading paired Slater component of squared weight $p\simeq0.977058707$. Write it as $\sqrt p\,|\phi\rangle+\sqrt{1-p}\,|\chi\rangle$. Change only the first amplitude to $e^{i\theta}\sqrt p$. In every configuration in $\chi$, **both** spin sectors have an orbital outside the selected determinant's span. All cross one-body matrix elements vanish. Thus kinetic energy, both local profiles, all one-body coherences and the pair background stay fixed. Double occupancy can change through a two-body matrix element. The [certificate](CERTIFICATE.md) proves this decomposition and evaluates the energy independently.

For $x=1-\cos\theta$, the numerical energy difference per site is
$$
 e_{C(\theta)}-e_S\simeq -0.000537931960+0.001065835398\,x .
$$
The integer check locates the crossing in $0.504<x<0.506$. Numerically the first positive angle is $1.05262$ radians. At $\theta=\pi/2$ the changed state is still pure. The same real, time-reversal-even observables would also follow from deleting the real interference term.

| $\theta$ | $e_{C(\theta)}-e_S$ | $v$ | Double occupancy/site | $10^6Q$ | $S(q_s)$ | $N(q_c)$ |
|---|---:|---:|---:|---:|---:|---:|
| $0$ | −0.000537932 | 0.628841 | 0.05029370 | 3.671 | 18.701344 | 2.687320 |
| $\pi/2$ | +0.000527903 | 0.636656 | 0.05042693 | 4.303 | 18.701308 | 2.687468 |
| $\pi$ | +0.001593739 | 0.643890 | 0.05056015 | 4.934 | 18.701271 | 2.687615 |

At $\theta=0$, the kinetic part of $e_C-e_S$ is $-0.0001769994$ and the interaction part is $-0.0003609326$. The phase test isolates an interference contribution large enough to reverse their sum without altering the kinetic part. The intervention is performed after optimization. It can take the state outside the projected-Gaussian family. It does not identify a phase transition or prove that uniform long-distance pairing lowers the energy.

## Budget and initialization controls

The same three seeds are used in every row. Crossing means the first recorded step with $e_C<e_S$. All energies are computed on the same lattice.

| Schedule | Steps | Crossing | Final $e_C-e_S$ | Final $Q_C$ |
|---|---:|---:|---:|---:|
| [Restricted throughout](restricted/measurements.csv) | 60 | none | +0.002094708 | 0.00003360 |
| [Main](main/measurements.csv) | 12 + 48 | 16 | −0.000537932 | 0.00000367 |
| [Half step, double count](half/measurements.csv) | 24 + 96 | 33 | −0.000540356 | 0.00000373 |
| [Full orbital directions from the start](full/measurements.csv) | 60 | 22 | −0.001081272 | 0.00000444 |

Elapsed steps alone did not produce the observed inversion in the restricted run. Halving the integration step moves the crossing to a slightly later scaled time. Opening the full gradient immediately changes the final gap by about a factor of two. This dependence prevents an interpretation as a converged splitting.

The three trajectories can have different invariant symmetries. In exact arithmetic the uniform paired start has only $(k\uparrow,-k\downarrow)$ pairs. Translation symmetry of the gradient and orthogonality of nonzero-momentum generators protect this sector. Likewise a strictly unpaired determinant has no first-order gradient in a pair direction. Equal update counts therefore cannot establish that distinct trajectories explore comparable low-energy subspaces. This symmetry restriction is especially costly for $D$.

Indeed on the entire fixed-$m$ span of configurations made only of $(k\uparrow,-k\downarrow)$ pairs, compression of total double occupancy is
$$
 \Pi\sum_i n_{i\uparrow}n_{i\downarrow}\Pi
 =\frac{m(m-1)\Pi+\Pi B^\dagger B\Pi}{V},
 \qquad B=\sum_k c_{-k\downarrow}c_{k\uparrow}.
$$
In momentum space, removing two particles belonging to distinct pairs leaves two specified partners, forcing their exact restoration under the compression. This contributes $m(m-1)$ ordered choices, each with coefficient $1/V$. Removing a complete pair permits any zero-momentum replacement and gives the positive square. Thus even an arbitrary superposition in this sector has $e\ge e_{\rm free}+8m(m-1)/V^2\simeq-0.09211639$, where $e_{\rm free}$ sums the 112 lowest one-particle hopping levels per spin. This argument allows a much wider set of paired amplitudes than one geminal. It excludes no state with general correlations outside that subspace.

## Relation to the open comparison

[Xiao Huang, accepted H2 #9337](https://github.com/OpenRSI-Foundation/physics-commons/issues/9337) already compared three $16\times16$ starts at two budgets using Jastrow-correlated variational Monte Carlo. Its improved uniform start reached $-0.698063(499)$, well below all three energies here. Its uncorrelated bond-centred stripe, $-0.587631$, is close to our final stripe. The [H9 page](https://openrsi.foundation/openrsi-physics/hubbard-2d/H9/) cites a much closer competition among far lower-energy states. Our contribution is a controlled and numerically certified **mechanism for order reversal** in a restricted family. The result does not resolve the ordering near the best known energies. In particular, the nominal winner of the expanded calculation has become overwhelmingly stripe-like.

## Reproduction

Python with NumPy and SciPy suffices. For the submission checks we used NumPy 2.4.3 and SciPy 1.17.1. The programs set BLAS thread counts to one before importing NumPy in the optimization and measurement path. Run the following in a scratch copy of this directory because the audit rewrites checks.csv. No network or random samples are needed. Small Fock tests use fixed pseudorandom seeds for basis choices.

~~~console
python -B verify.py
~~~

[The recorded checks](check_output.txt) cover the two small Fock tests, the frozen-state certificate and the alternate projection contour. The figure can be regenerated with `python -B plot.py` if Matplotlib is available.

To regenerate all measured tables and optimization histories, run in a **copy** of this directory, keeping the certified inputs in place. The final two commands generate and check a separate set of dyadic inputs. Different eigensolver bases inside degenerate subspaces may change individual bytes.

~~~console
python -B run.py main
python -B run.py restricted
python -B run.py half
python -B run.py full
python -B phase.py
python -B audit.py
python -B freeze.py fresh
python -B certify.py fresh
~~~

The small-lattice checks independently act on 14,400 physical configurations. See [methods and checks](METHODS.md) for the projection, gradients, variance, pair subtraction and error tests.
