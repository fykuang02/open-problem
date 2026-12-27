# Shelving a synthetic Rydberg chain while its labels are still exchanging

[PC-2680](https://openrsi.foundation/openrsi-physics/commons/p/PC-002680/) · Feng-Yuan Kuang, Huazhong University of Science and Technology · Partial theoretical result

A population readout can report the correct histogram but assign the wrong levels to the atoms. This is particularly serious for a string correlation. I propose storing the two sublattices of an alternating synthetic chain in succession, with a phase sequence designed for the **moving** shelving basis. For a dipolar line I bound the error of any specified two-site probability distribution independently of the line length and the number of internal levels. This requires parallel shelving, sufficient storage modes, phase control and an ideal final sorter. I give a three-label test with explicit timings and a way to include measured imperfections. No new experiment is reported.

## 1. What would be measured

[The review, p. 47](https://arxiv.org/pdf/2503.01465) contrasts spatially resolved and multistate detection. [Krebs et al., Appendix A](https://arxiv.org/html/2612.15348v1) use alternating S and P levels and single-state brightness. Their pair exchange scale $J/(2\pi)=1.89$ MHz motivates a quantitative example below. I use angular frequencies and $\hbar=1$. The following are required operations, not demonstrated specifications.

1. At the target time stop synthetic hopping. Randomize phases independently at each real site and for each level, by independent equiprobable signs. Forget these signs. In the instantaneous limit the ensemble is exactly diagonal in the label basis, with its full equal-time joint distribution intact. A shot still reports all levels at all sites. Only the bounds averaged over this deliberate randomization use the classical mixture.
2. A minimal test uses $S_1,P,S_2$ and three long-lived distinguishable tags $s_1,p,s_2$. In pass one transfer $P$ to $p$. In pass two transfer both $S_j$ to $s_j$. Use resonant rotations of common angular Rabi frequency $\Omega$ for time $T=\pi/\Omega$ in each pass. For a longer ladder transfer **all** P levels to their individual tags in parallel, then all S levels. The rotational phases are fixed in a resonant frame. Separate drives or effective Raman paths with the required matrix elements must be calibrated. A shared final state would destroy the identification.
3. Remove any unshelved atom as an erasure. For a line of tweezers, use a transverse row of output traps per input site. For three levels, coherently sort the tag $p$ to row 1, then $s_2$ to row 2, leaving $s_1$ at row 0. An explicit ideal primitive swaps the mode (tag, home) with (bright storage state, vacant output) for one selected tag, acting identically at all sites and leaving previous outputs isolated. Transfer the remaining tag to a bright state and image once, preserving the real-site coordinate. Zero or multiple counts in a column are flagged. The corresponding $K$-level version needs $K$ orthogonal storage modes and $K$ output bins per atom. This scaling can be costly. One cannot assume a ground hyperfine manifold of unbounded size.

Coherent spatial splitting was demonstrated for [neutral-atom qubits](https://arxiv.org/abs/1809.09197), and [NaCs molecule work](https://arxiv.org/abs/2401.13659) gives multistate tweezer readout precedents. Neither supplies the parallel shelving instrument assumed here. A three-level calibration should precede scaling to tens of levels. In particular the physical Rydberg-to-tag couplings, loss rates, and transport selectivity must be established for a chosen atom.

## 2. Finite-time exchange during both passes

On each real bond let the unwanted Hamiltonian exchange $P_a S_b$ with $S_b P_a$, with complex matrix element $J_{ij}^{ab}$ and its conjugate. The different unordered pairs act in orthogonal blocks. Write $h_{ij}=\max_{ab}|J_{ij}^{ab}|$. Ignore interactions involving stored levels, spontaneous decay, and other couplings for now.

During pass one, apply local signs to **all S** levels at a given atom. During pass two, apply them to **all remaining P Rydberg** levels. The signs commute with the simultaneous drive in each pass. Restore the original sign frame at the pass boundary. The second sequence protects even the sector leaked by imperfect P transfer. In the interaction picture of the ideal drive, each exchange operator has coefficients in the span of

$$
 1,\quad \cos(\Omega t),\quad \sin(\Omega t),\qquad 0<t<T
$$

using the local time in the current pass. Indeed the driven Rydberg member appears twice, once in a bra and once in a ket on opposite sites. Its two amplitudes are $\cos(\Omega t/2)$ and $\pm i\sin(\Omega t/2)$. Conjugation by the completed preceding pass is time independent. A bond picks up the product of the endpoint signs. A single midpoint echo integrates the constant to zero but misses the cosine.

Use $q=2^m$ colors of real sites, indexed by residues modulo $q$. During part $j$ of the pass let the sign on color $a$ be $(-1)^{a\cdot j}$ with the binary inner product. The static Hadamard idea is standard ([Leung et al.](https://arxiv.org/abs/quant-ph/9904100)). Here **each part must have equal integrals of all three functions**, even though the storage basis changes. The following split achieves this with at most $4q-3$ constant intervals in a pass.

Set $\theta=\Omega t-\pi/2$ and $L=\pi/2$. For $s=jL/q$ let $g=L-s$ and

$$
 b=\arccos\frac{g}{2L\sin(g/2)},\qquad u=b-g/2,\quad v=b+g/2.
$$

Use the continuous value at $g=0$. Define $A_j$ by $|\theta|\le u$ or $|\theta|\ge v$. On the positive half its length is $s$ and its integral of $\cos\theta$ is $1-\sin v+\sin u=s/L$. As $s$ increases the sets are nested. Indeed $[u,v]$ has average cosine $1/L$ and so straddles $\arccos(1/L)$. Widening it at fixed average requires moving both ends outwards by strict monotonicity of cosine. At full width it is $[0,L]$. Take part $j$ to be $A_{j+1}\setminus A_j$ up to endpoints. The sine in the centered coordinate cancels by symmetry. Thus all three integrals are equal across parts. On each half there are two pieces per part, with the innermost gap closed at the final step, and the two halves meet with the same color pattern. This proves the interval count.

Hadamard orthogonality now cancels the full first-order operator for every different-color bond, for arbitrary exchanges in the specified blocks. Identical colors need no pulses relative to each other. On a line with $h_{ij}\le J/|i-j|^3$ the sum of norms incident to a site is bounded by $h=2\zeta(3)J$ and its same-color part by $h/q^3$.

## 3. A distributional guarantee for arbitrary input populations

Consider a one-site projection $Q$ onto a specified ideal output tag, pulled back by the ideal drive. For the actual interaction-picture propagator $U$, put $x=4hT$. If $x<1$,

$$
 \|U^\dagger Q U-Q\|\le\delta=\frac{x}{q^3}+\frac{x^2}{1-x}.
$$

In the time-ordered nested commutators, successive nonzero bonds must touch the union of the preceding support. At step $l$ that support has size at most $l$, so summing norms costs at most $2lh$. The ordered time simplex over both passes has volume $(2T)^k/k!$ at order $k$. This gives $x^k$ before using first-order cancellation. For the first order only the same-color part survives, proving the inequality. No product of independent bond error probabilities is used.

For a basis input with correct tag $Q$, $Q|\psi\rangle=|\psi\rangle$. The probability of any wrong tag or erasure at that site is at most $\delta^2$, since the error amplitude has norm $\|(Q-U^\dagger Q U)|\psi\rangle\|$. Couple an ideal sample of all input labels to the actual output conditioned on those labels. By a union bound on any specified $k$ sites, their total variation error is at most $\min(1,k\delta^2)$. Phase randomization in step 1 makes the coupling valid for arbitrary original states. Without it the single-site probability error is at most $\delta$ for this projector and one cannot generally square the error on a coherent input.

For $q=4$ and $J/\Omega=0.005$, the two-site total variation bound is 0.001710 rounded up. At the same ratio and $q=2$ it is 0.004188. These are **exchange-only tolerances**. The first ratio would demand $\Omega/(2\pi)=378$ MHz at the example coupling. Increasing the spacing to weaken exchange is a more conservative first calibration, though that changes the simulated Hamiltonian too. The array estimate gives no useful bound at the much larger ratio in the pair example below.

There is a straightforward way to budget additional coherent errors. If the actual toggled interactions differ by a sum of two-site terms with integrated incident norm bounded at each site by $\eta$, replace the first-order bound by $x/q^3+2\eta$ and sum the higher orders with $x+2\eta$, provided the latter is below one. Here $\eta$ must bound the **integral of the maximum** incident norm over sites, so the ordered-simplex estimate uses a common time profile. The same argument permits local Hamiltonian errors. In particular a finite switching window of total duration $t_g$ within the two passes on which the toggled interactions are uncontrolled but keep their norm contributes at most $2ht_g$ to $\eta$ if the ideal drive frame is otherwise maintained. A separate classical tag sorter with worst marginal error $e$ per selected site adds at most $ke$ to the distribution bound. Loss during the interacting stage or imperfect initial dephasing requires separate channel characterization. Assigning independent final losses to these processes without a test would be unjustified.

## 4. A pair test distinguishing ramp errors from counting errors

For two colors, change relative signs at fractions

$$
 0.101608172,\quad 0.351608172,\quad 0.648391828,\quad 0.898391828
$$

in each transfer. On a single pair initially in $P S_1$, decompose into exchange parity $\pm$. After fixing the phase of the swap, for each sign interval $y=\pm1$ of the first pass the Hamiltonian on the Rydberg and tagged components is

$$
 H_\pm=\begin{pmatrix}\pm yJ&\Omega/2\\\Omega/2&0\end{pmatrix}.
$$

If $b_\pm$ are the final tagged amplitudes for initially unit Rydberg amplitude in each normalized parity block, the probability of **both** correct tags is $|b_++b_-|^2/4$. In pass two the already tagged P is inert and an untagged P cannot acquire its missing tag. This is why the first-pass formula suffices for this input. There is no small-$x$ assumption in this pair calculation.

[check.py](check.py) multiplies the exact constant Hamiltonian propagators, integrates the moments analytically and evaluates the bounds. See [output](check_output.txt). At $J/\Omega=0.0945$ (1.89 MHz exchange and a hypothetical 20 MHz shelving drive, **not** a measured shelving rate) the two-label failure probabilities are

| Sequence | Exchange-induced failure |
|---|---:|
| No sign changes | 0.0305782 |
| Single midpoint | 0.00889975 |
| Four switches | $1.94\times10^{-7}$ |

At this drive the shortest interval is only 2.54 ns. This is a demanding control target. For the protected pair a first-order amplitude cancellation gives $O((J/\Omega)^4)$ error probability. Doubling the ratio from 0.01 to 0.02 increases the computed error by about 16.

A useful experiment interleaves $PS_1$, $S_1P$, $PS_2$, $S_2P$, same-label and isolated-atom controls, then coherent input superpositions with randomization enabled and disabled. Record the entire joint output table including erasures, with matched total duration and single-site calibrations, for all three sign schedules across a spacing scan. Label swaps distinguish exchange from a mere count deficit. The paired error versus $J/\Omega$, the coherent phase sensitivity, and the one-site table after transport separately test the assumptions. The measured error budget and the ability to furnish all tags in parallel remain open.
