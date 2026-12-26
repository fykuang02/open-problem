# PC-11158 · One bath observable per spin can suffice after generic perturbations

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011158/). Partial negative result for the fully frequency-resolved Davies convention. The order of limits matters.

## Setting and bound

Start with any finite-range qubit Hamiltonian on an $n$-site square grid. Independently perturb every one-site Pauli coefficient and every nearest-neighbor two-site Pauli product coefficient uniformly in $[-\delta,\delta]$, $0<\delta=\delta_n\le1$, in fixed energy units. Include the perturbation when bounding the incident interaction norm sum by $J\ge1$ and term support sizes by $r$. Both bounds and range are fixed. Use independent local couplings $Z_i$ alone with fixed positive-temperature detailed-balance rates bounded below by $\gamma_0 e^{-\beta|\omega|}$ at every frequency (e.g. heat-bath rates up to a constant). Resolve the exact perturbed frequencies at each finite size. The Hamiltonian part including any Lamb shift commutes with the energy.

With probability at least $1-e^{-c n}$ over the perturbations, for **every** encoding and subsequent decoding of a qubit, the Bell entanglement fidelity at time $t$ satisfies
$$
 F_e\le (1+\exp[-c' n\delta^{a}t])/2,\qquad
 a=2+4Jr\beta/\log 2 .
$$
Constants are size and perturbation independent, at fixed range, $J,r,\gamma_0,\beta$. This excludes diverging storage at fixed small error even for $\delta=n^{-\alpha}$ with $0\le\alpha\le 1/a$, irrespective of the fate of the encoded degeneracy.

## Gap splitting

The squared Vandermonde of the pair sums $E_j+E_k$, $j\le k$, is symmetric in the energies and polynomial in the entries of the Hamiltonian. Its nonvanishing gives simple levels and simple ordered nonzero gaps. The top homogeneous term in the random coefficients is nonzero, as seen using only a nearest-neighbor snake path.

Indeed, construct such a chain while maintaining distinct diagonal expectations $a_j$ of the end observable $A=Z+X$. Start with one spin in a nonzero $Z$ field. Append a spin in field $h Z$ for a generic $h>0$. Gaps are old differences plus $0,\pm2h$. Apart from finitely many excluded $h$, the only repetitions in nonzero gaps come from an unchanged spectator. Add $\eta A\otimes(Z+X)$. First energy derivatives at zero are $s a_j$ on level $(j,s)$ with $s=\pm1$. Thus gaps flipping the new spin alone split by distinct $2a_j$ up to sign, and gaps of the old chain alone split by opposite nonzero derivatives. New end expectations start at $s$ with derivatives $s a_j/h$ by nondegenerate first-order perturbation theory (only the opposite spin at the same old level contributes). Choose $\eta$ small and nonzero to continue. Hence even translating by the initial Hamiltonian leaves a nonzero polynomial, which vanishes with probability zero. Compare [Huang on generic gaps](https://pirsa.org/22030110) and [Davies gap comparison](https://arxiv.org/abs/2510.07267). No lower bound on gap spacings is asserted.

## Uniform fluctuations for a single noise axis

Let $B_i$ contain $i$ and all supports incident on it, using a fixed range ball with size and overlap multiplicity bounded by $b$. In the computational basis consider the single-spin flip amplitude at $i$ on each word on $B_i$. Condition on all randomness except the one-site $X$ coefficients. Every such amplitude is an affine function of the $i$th remaining coefficient with slope one and depends on no other remaining variable. The probability any word has modulus below $\epsilon=2^{-b-2}\delta$ is at most $2^b\epsilon/\delta\le1/4$. By conditional independence and Hoeffding, at least $n/2$ sites are good (every word passes) except with exponentially small probability.

For any eigenvector $u$, set $v_i=1-\langle Z_i\rangle_u^2$. On $B_i$ choose the word $w$ of most likely individual signs. Its probability is at least $1-\sum_{j\in B_i}v_j/2$ by the union bound. Thus the trace norm distance of the reduction to $|w\rangle\langle w|$ is at most $\sqrt{2\sum_{B_i} v_j}$. For the one-site matrix unit $M_i$ taking the chosen sign to its opposite, $[H,M_i]$ has support in $B_i$, norm at most $2J$, zero expectation in $u$ and expectation of modulus at least $\epsilon$ in $w$ at good sites. Summing gives
$$
 \sum_i v_i\ge n D\delta^2,\qquad D=2^{-2b-4}/(16 b J^2).
$$
The good-site event works for all eigenvectors simultaneously.

## Transition energies and erasure

At each commutation step only terms meeting the current support contribute. After $l$ steps each term in the expansion has support size at most $1+l(r-1)$. Thus $\|\operatorname{ad}_H^m Z_i\|\le(2Jr)^m m!$. In any eigenvector the spectral weight of $Z_i$ beyond energy distance $\Omega=4Jr m$ is at most $4^{-m}$, by dividing the squared commutator norm by $\Omega^{2m}$. Take $m=\lceil\log_2(\sqrt{2/D}/\delta)\rceil$. The total off-diagonal weight inside that window is at least $nD\delta^2/2$. The rate out of every eigenlevel is at least
$\lambda=\gamma_0 nD\delta^2 e^{-\beta\Omega}/2\ge c'n\delta^a$.

For simple nonzero gaps each corresponding jump has rank one. In a quantum trajectory the branch with a first nonzero-frequency jump is separable from the reference thereafter. The trace in the branch with none is at most $e^{-\lambda t}$ by the differential trace loss bound, including the trace-preserving zero-frequency evolution. Even after recovery separable branches have Bell overlap at most half their weight. This proves the claim.

## Scope

The first-jump argument parallels [my PC-6969 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/9222). The new step replaces complete local operator families by a single fixed axis and derives quantitative escape from the static perturbations, including when their strength vanishes. This does not give a size-uniform derivation of the fully secular generator from a fixed microscopic coupling. A finite frequency resolution can group transitions and destroy the rank-one argument. Other spins, restricted perturbations, other baths and the general existence question remain open. [Three-dimensional protection](https://arxiv.org/abs/2605.10943) and [long-range models](https://arxiv.org/abs/2610.37765) have different assumptions.

The test examines a weakly perturbed Ising chain, checks the conditional good-site bound eigenstate by eigenstate and computes actual heat-bath escape rates. It is a finite check only.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
