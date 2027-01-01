# PC-4354 H19 · Long-wave spectral weight and charge amplitudes at large momentum order

Partial result for [H19](https://openrsi.foundation/openrsi-physics/hubbard-2d/H19/). Use the torus Hamiltonian at repulsion eight and hopping one, density tending to $7/8$, and any fixed-total-number states approaching the minimum energy density. This includes all exact ground states at that total count. Use the normalization $W_L(q)=\langle|V^{-1}\sum_i e^{iq\cdot i}(n_i-7/8)|^2\rangle$.

For **nonzero** allowed momenta let $Q=\limsup_L |q_L|$ in radians with lattice spacing one. We obtain
$$
 Q\le0.046 \quad\Longrightarrow\quad
 2\limsup_L\sqrt{W_L(q_L)}<0.22428+0.22Q\le0.2344 .
$$
In particular the long-wave ceiling drops from 0.2278 to 0.22428. The sum of $W_L(q)$ over any shrinking disk has upper limit strictly below 0.04586253. That mass vanishes unless the energy as a function of density is affine across $7/8$. The all-wave-vector milestone of 0.14 remains open.

A second bound applies at any distance from the origin. For the character order
$$
 J_L=\min\{j\ge1:j q_L=0\pmod{2\pi}\},
$$
we obtain
$$
 J_L\ge64\ \text{eventually}\quad\Longrightarrow\quad
 2\limsup_L\sqrt{W_L(q_L)}\le0.231062836876.
$$
For example on $L$ divisible by four the axial index $L/2-1$ is coprime to $L$ and gives a momentum approaching $(\pi,0)$. A mode exactly at $(\pi,0)$ has order two and is excluded. In the small disk both bounds apply since a nonzero torus character of order $J$ has $|q|\ge 2\pi/J$. Use the smaller ceiling. The total-weight estimate above concerns shrinking disks only.

## Relation to earlier work

* Our previous [H19 result #10620](https://github.com/OpenRSI-Foundation/physics-commons/issues/10620) bounded one long-wave mode. The contact-interval formula for one mode also appears in our [H17 result #10623](https://github.com/OpenRSI-Foundation/physics-commons/issues/10623). Here we use two simultaneous contact restrictions, a six-field certificate, and spatially weighted inequalities. The sum over a shrinking disk can include a diverging number of modes.
* Xinyi Bai's [#10485](https://github.com/OpenRSI-Foundation/physics-commons/issues/10485) reports $a\le0.23446$ for all $J\ge5$ and a verified $2b\le 0.234422$. We reuse the H19L data with attribution and derive a bound for $J\ge64$ using spin-resolved contractions, a separate residual estimate and discrete angular control. Both the momentum range and the trial energies differ. We compare the explicit reported ceilings only. We do not claim the best possible specialization of Bai's verifier.

## Proofs and checks

* [Main argument](h19/README.md) gives the energy inputs, the long-wave result, the contact-set argument and the first disk estimate. It inherits the H13 energy assumptions specified there.
* [Six fields](h19/SIX.md) and [the first strip estimate](h19/DISK.md) give the ingredients for a disk of radius 0.038.
* [Weighted refinement](h19audit/WEIGHTED.md) proves the 0.046 statement above by applying the six-field inequality with spatial weights. [Independent checks](h19audit/REVIEW.md) address the endpoint choices, geometry and pseudospin estimates.

* [Order at least 64](../h19local/README.md) uses the [local channel argument](../h19l_review/README.md) and has [separate algebra checks](../h19l_review/ARROWS.md). This part uses the same energy at density $7/8$ but has independent operator tests.

See the [input ledger](INPUTS.md) and [research and replay record](LOG.md) for both bounds.

Run the finite tests from the reproduction sections of the [main argument](h19/README.md) and [independent checks](h19audit/REVIEW.md). The proof of the thermodynamic statements is analytic. The finite parts have [base](h19/checks.txt) and [supplementary](h19audit/checks.txt) transcripts. To reproduce the second bound use a clean copy of [h19local](../h19local/README.md#reproduction) and the three pinned files in the input ledger.
