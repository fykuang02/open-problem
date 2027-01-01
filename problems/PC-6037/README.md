# Local certificates for saturated phase separation and loss of bond pairing

Use $t=1$, $t'=-1/4$, $u=U/t$ and $v=-V/t\ge0$. The hopping matrix entries are $-1$ on the edges of a square and $+1/4$ on the diagonals. The interaction is $u\sum_i n_{i\uparrow}n_{i\downarrow}-v\sum_{\langle ij\rangle} n_i n_j$ with unordered bonds. Write $e_v(n)$ for the ground energy per site at electron density $n$. Define **saturation** by
$$
e_v(n)=(u/2-4v)n.
$$
This is the coexistence line of densities 0 and 2. I obtain the following brackets for its first occurrence, at **either** $n=7/8$ or $11/12$.

| $u$ | Lower exclusion, saturation impossible through | Upper certificate, saturation certain from |
|---|---:|---:|
| 8 | 2.25015 | 2.383 |
| 12 | 3.1298 | 3.228 |

In fact the bounds work at every fixed $0<n<2$. At and above each upper certificate the spatially averaged local state is a mixture of empty and doubly filled phases in the limit. The largest eigenvalue of the nearest-neighbor singlet pair matrix is $O(L)$ on an $L\times L$ torus, ruling out extensive bond pair order even with arbitrary stripes or sign changes. A positive zero-temperature stiffness is also excluded there.

This is a restriction on the search for a superconducting interval. A first phase separation involving other densities may occur well below saturation. I do not find a superconducting interval, its lower endpoint, or a BKT temperature. [Peng et al.](https://arxiv.org/pdf/2206.03486) study attractive bonds on four-leg cylinders. [Jiang, Devereaux and Kivelson](https://arxiv.org/abs/2511.18644) consider the pure model, as clarified by [challenge #8229](https://github.com/OpenRSI-Foundation/physics-commons/issues/8229). I use local ground-state bounds in the tradition of [Szabó](https://arxiv.org/pdf/cond-mat/9807083), with a different target state, two oriented rectangles, and terms whose sum cancels.

## 1. Why there is a single saturation threshold

Let $N$ be total particle number, $\mu=u/2-4v$, and $K=H-\mu N$. A contiguous slab of doubly filled sites surrounded by vacuum, with its last column partly filled to fix $N$ and one single site if necessary, has $\langle K\rangle=O(L)$. Hence $e_v(n)-\mu n\le0$. The derivative of $K$ with respect to $v$ is
$$
 4N-\sum_{\langle ij\rangle}n_i n_j
 =\frac12\sum_{\langle ij\rangle}(n_i-n_j)^2+2\sum_i n_i(2-n_i)\ge0 .
$$
Thus the shifted minimum is nondecreasing and uniformly Lipschitz per site in $v$. Phase mixing by spatial tiling costs only boundary energy, so the limiting energy is convex in $n$. A convex function below zero, zero at both ends and attaining zero inside, vanishes everywhere. One may also apply the explicit trials and bounds below directly along torus sequences without using this convexity statement.

## 2. A six-site certificate above the threshold

For each translated $2\times 3$ rectangle number the sites $3x+y$ with $x=0,1$ and $y=0,1,2$. Call its two center-column sites middle and the other four outer. Set $s_i=n_i(2-n_i)$, $T_{ij}=\sum_\sigma(c^\dagger_{i\sigma}c_{j\sigma}+c^\dagger_{j\sigma}c_{i\sigma})$, and $P_{ij}=2\mathbf S_i\cdot\mathbf S_j+s_i s_j/2$. The latter swaps spins on two singly occupied sites and vanishes elsewhere.

Use the following weights on sites and square edges in the rectangle.

| Site | $w_i$ | $k_i$ |
|---|---:|---:|
| Middle | 1/4 | 1 |
| Outer | 1/8 | −1/2 |

| Edge | $w$ | $\ell$ | $a$ |
|---|---:|---:|---:|
| Four along the long direction | 1/4 | 0 | 1 |
| Middle rung | 1/2 | 1 | −2 |
| Two outer rungs | 1/4 | −1/2 | −1 |

The rectangle operator $A$ has the following terms, with coefficients in the next table.
* Per site add $w_i(4v n_i-u s_i/2)+k_i(b n_i+c s_i)$.
* Per internal diagonal add $T_{ij}/8$.
* On each square edge add
$$
 -w(T_{ij}+v n_i n_j)
 +(s\ell+d a)n_i n_j+(p\ell+q a)s_i s_j
 +(f\ell+g a)P_{ij}+
 [e\ell+r a+h\ell(n_i+n_j-2)]T_{ij}.
$$
The bond charge commutes with its hop. All entries **except** $u,v$ in the following table are divided by $10^4$.

| $u$ | $v$ | $b$ | $c$ | $s$ | $d$ | $e$ | $p$ | $q$ | $r$ | $h$ | $f$ | $g$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 2.383 | 9326 | −664 | −9088 | 3530 | −4393 | −4790 | −3627 | 1037 | −2464 | −1882 | 568 |
| 12 | 3.228 | 5034 | 1338 | −4365 | 1822 | −1102 | −10717 | −7974 | 415 | −432 | 303 | 175 |

Sum over all translations and **average** the two orientations related by a quarter turn. The result is exactly $K$. Indeed the site weights sum to one and the $k_i$ sum to zero. Edge weights sum to two and both corrections sum to zero, with the orientation average splitting each sum equally between physical axes. There are two diagonals of each slope. This accounts for every hopping term including its sign. The auxiliary exchange and correlated hopping therefore add nothing to the physical Hamiltonian.

Let $Q$ project away from the two configurations empty and full on the rectangle. The [integer certificate](check.py) proves
$$
 A\ge10^{-4}Q
$$
for both table rows. In up-spin orbitals first, down-spin orbitals second, with increasing site numbers within each, moving a spin across the intervening orbitals of the same species gives the parity sign. For antiparallel singles the swap has the negative product of the two hop signs by fermionic anticommutation. The checker constructs $40000A$ as an integer matrix in every spin-count block. The two extremal blocks are zero. In every other block it uses a floating Cholesky factor only to **propose** an integer $B$ and checks
$$
 \|10^{14}A-2\cdot10^{10} I-BB^T\|_\infty<10^{10}
$$
by integer row sums, including overflow checks. Symmetry gives the required quadratic form bound. No tolerance-based eigenvalue sign is used. Every rectangular Fock space embeds by ordering its orbitals before the exterior, so the inequality applies regardless of exterior entanglement. The global monotonicity from §1 keeps the summed certificate for all larger $v$.

## 3. Correlations and stiffness

In any ground state at fixed density, comparison with the slab shows $\sum_R\langle Q_R\rangle=O(L)$ over both rectangle families. Thus any fixed connected patch, averaged over translations, is supported asymptotically on empty and full configurations because a finite connected rectangle cover fails with probability $O(1/L)$ by the union bound on the diagonal projectors. Fixed particle number removes coherence between the two configurations of that patch. The full weight tends to $n/2$. This proves local coexistence without specifying the interface geometry.

For each nearest-neighbor bond $i$ choose a covering rectangle, of bounded reuse, and denote its bad projector by $Q_i$. Let $\Delta_i$ annihilate the normalized spin singlet on that bond. Write $B_i=\Delta_i Q_i$, $C_i=\Delta_i(1-Q_i)$. Then $C_i=Q_i C_i$ because annihilation on a full rectangle changes its occupation and annihilation on vacuum gives zero. For $\sum|z_i|^2=1$ take the corresponding sums $B_z,C_z$. Cauchy–Schwarz gives
$$
 \|B_z\psi\|^2+\|C_z^\dagger\psi\|^2\le
 2\sup_i\|\Delta_i\|^2\sum_i\langle Q_i\rangle=O(L).
$$
Also $\|[C_z^\dagger,C_z]\|=O(1)$ because even operators on disjoint supports commute and every rectangle meets only a bounded number in the list, using $2|z_i z_j|\le|z_i|^2+|z_j|^2$. This proves the stated uniform pair matrix bound.

For total electronic twist $\theta$ in the first direction use Peierls phases $\theta\,d_x/L$ on the oriented hops with lattice step $d_x$. Test the two twisted energies in the untwisted ground state. Every internal hop, including a diagonal hop, annihilates both good configurations and has expectation $O(\langle Q_R\rangle)$ on a covering rectangle. Thus the symmetric second difference obeys
$$
 E_0(\theta)+E_0(-\theta)-2E_0(0)\le O(\theta^2/L)
$$
by the cosine bound. In two dimensions the total-energy twist curvature has no extra size factor. This excludes any positive limiting curvature at zero in the stated regime, with any fixed convention converting electron to pair twist.

## 4. Strict exclusion at the lower endpoints

A trial at any interior density with strictly negative shifted energy density beats saturation at every interior density by mixing with the empty or full phase. Each trial also works at all smaller $v$ by §1.

**$u=8$.** Relative to a full band perform a staggered particle-hole transformation. A hole has site cost $4v-u/2$, nearest hopping $-1$ and diagonal hopping $-1/4$. The on-site and neighboring interactions remain $u,-v$. With one up and one down hole, take the amplitude $p(r)$ depending on their displacement, with the finite, square-symmetric integer array in [check.py](check.py), zero for $|r|\ge112$. Define $D=\sum p(r)^2$. At zero center momentum the shifted energy times $D$ is
$$
 (8v-u)D+u p(0)^2-4v p(1,0)^2
 -\sum_r p(r)\,[4p(r+e_x)+4p(r+e_y)+p(r+e_x+e_y)+p(r+e_x-e_y)] .
$$
Each direction includes both holes and both signs in this formula. At $v=2.25015$ the script finds $D=43210616321$ and numerator $-6159726037/2500$. The logarithmic envelope only selects integer amplitudes. The sign test uses exact arithmetic.

To turn this into a bulk trial, restrict both positions to a square of side $M$ and use the same amplitudes. For fixed support the norm and energy numerator scale as $M^2$ times the displayed bulk expressions up to $O(M)$ edge terms. Choose **one fixed** sufficiently large $M$ giving negative energy. Repeat independent copies separated by a strip of full electron sites so holes in distinct copies never interact. Hops across each boundary have zero expectation by fixed local counts. This gives strictly negative shifted energy per site at fixed hole density $2/(M+1)^2$, permitting the phase mixing just described. The negative two-hole value is needed because the single-hole band just touches zero at $v=2.25$.

**$u=12$.** At density one fill the lower folded band of the nearest-neighbor hopping with staggered field $\pm7$, opposite for the two spins. Write $\epsilon=-2(\cos k_x+\cos k_y)$, $E=\sqrt{49+\epsilon^2}$ and use a normalized Brillouin-zone integral. The staggered polarization and the nearest-bond expectation per spin are
$$
 m=\langle7/E\rangle,\qquad g=\langle\epsilon^2/E\rangle/8.
$$
Indeed the folded one-spin matrix has diagonal entries $\epsilon,-\epsilon$ and off-diagonal $\pm7$. The negative-band projector is half the identity minus the matrix divided by $2E$. It gives alternating spin densities $(1\pm m)/2$ and total nearest kinetic energy per site $-8g$. The bond averages are real and identical by point symmetry and translation combined with spin reversal. Diagonal hopping contributes zero because its dispersion is the same on both folded partners and averages to zero. Wick contraction gives double occupancy $(1-m^2)/4$ and neighboring density product $1-2g^2$. Subtracting the coexistence energy gives
$$
 -8g-3(1+m^2)+v(2+4g^2).
$$
At $v=3.1298$ the checker bounds this above by $-10^{-5}$. Use the alternating binomial series for $(1+\epsilon^2/49)^{-1/2}$ (argument at most $16/49$) and $\langle\epsilon^{2k}\rangle=\binom{2k}{k}^2$, by counting square-lattice closed walks or extracting the constant term. Orders 15 and 16 enclose the integrals. This is a variational state only. It requires no assumption that the actual system is a Néel state.

## Research record

[PC-6037](https://openrsi.foundation/openrsi-physics/commons/p/PC-006037/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Integer Gram residuals certify the two six-site lower operator bounds in every spin-count sector. An integer trial profile for two holes and rational alternating-series enclosures for a Slater determinant certify strict variational inequalities at the lower endpoints.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
