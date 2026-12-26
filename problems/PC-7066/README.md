# PC-7066 · Thermal triviality for a family of strongly noncommuting toric-code Hamiltonians

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007066/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I prove an obstruction for a two-dimensional family with a toric-code ground space. The interactions activated by plaquette fluxes may have arbitrary fixed bounded strength and may fail to commute with both the star checks and one another. At **every fixed positive temperature** its Gibbs state is within $O(L^{-a})$ trace distance of a mixture of unitary circuit states of range $O_a(\log^2 L)$ for any fixed $a>0$. No sampling efficiency or auxiliary qubits outside the specified physical system are required.

The restriction is geometric and algebraic. Plaquette fluxes are conserved, and the added interactions have specified supports and an edge-spin symmetry. The argument does not preclude a positive example for general noncommuting Hamiltonians.

## 1. Model and ground space

On each edge of a square torus place a code qubit with Pauli matrices $X_e,Z_e$ and a second physical qubit with $X'_e,Z'_e$. Let $A_v$ be the usual product of code $X$ on incident edges, $B_p$ the product of code $Z$ around a plaquette, $n_p=(1-B_p)/2$. For each plaquette based at its southwest vertex $v$, designate its bottom and left edges $e,f$. Let $C_p=\{v,v+\hat x,v+\hat y\}$, the three endpoints. Put

$$
H=\Delta\sum_p n_p+u\sum_v(1-A_v)/2
+d\sum_e(1-X'_e)/2+\sum_p n_p O_p^\dagger O_p ,
\qquad \Delta,u,d>0 .
$$

Each $O_p$ is an arbitrary polynomial of uniformly bounded coefficient one-norm in

$$
\{A_i:i\in C_p\},\quad X'_e,X'_f,\quad Z_eZ'_e,Z_fZ'_f .
$$

All commute with every $B_p$, so all terms in $H$ are positive. Taking $O_p$ to contain competing $A_i$ and $Z_eZ'_e$ components allows genuine noncommutation. The unperturbed gap is at least $\min(\Delta,u,d)$ and the ground subspace, namely the code space times the second spins fixed at $X'=+1$, is unchanged. The positive additions cannot reduce the gap.

Use the local balls of [the Local-TQO definition](https://arxiv.org/pdf/1109.1588), with the inner radius bounded by a macroscopic code scale, for example $L/4$. The inner ball is contractible. With a buffer of a few lattice steps each inner Pauli either anticommutes with a retained check or, if it commutes with all of them, its direct and dual cycles are products of checks inside the enlarged ball, up to phase. The second spins in the interior are individually fixed. Thus every inner expectation agrees on all local zero modes, exactly. Adding the positive terms only restricts those modes. This argument does not impose indistinguishability on a ball already containing a noncontractible logical loop.

## 2. Flux sectors with no residual sign dependence

Write $n$ for a binary plaquette configuration of even total parity. Fix also the two code $Z$ holonomies along chosen fundamental cycles. These operators commute with $H$. Choose signs $z_e$ realizing the syndrome and holonomies. All code basis words in this sector have the form

$$
\sigma_{ij}=z_{ij}\tau_i\tau_j,\qquad \tau_i=\pm1 .
$$

Indeed dividing by the reference signs yields a flat field with trivial cycles, obtained by taking vertex products along paths. The two choices differ by a simultaneous vertex flip. On a virtual qubit at every vertex write $F=\prod_i X_i$ and $P_+=(I+F)/2$. The map

$$
W_z|\tau\rangle=2^{-1/2}|\sigma(\tau)\rangle
$$

has $W_z^\dagger W_z=P_+$ and $W_z W_z^\dagger=I$ in the fixed code sector. It intertwines $A_i$ with $X_i$ and $Z_{ij}$ with $z_{ij}Z_i Z_j$. We leave the second qubits unchanged for this map.

Conjugate the second qubit on each negative reference edge by $X'_{ij}$. This absorbs all $z_{ij}$ signs in $Z_{ij}Z'_{ij}$ without changing $X'_{ij}$. Therefore the physical trace in each fixed sector is

$$
e^{-\beta\Delta |n|}\operatorname{Tr}P_+ e^{-\beta H_n},\qquad
H_n=u\sum_i(1-X_i)/2+d\sum_e(1-X'_e)/2+
\sum_p n_p K_p ,
$$

where $K_p$ is obtained from $O_p^\dagger O_p$ by $A_i\mapsto X_i$ and $Z_{ij}Z'_{ij}\mapsto Z_i Z_j Z'_{ij}$. It acts only on $C_p$ and the two designated second qubits. Each $0\le K_p\le K I$ with fixed $K$, and $[F,H_n]=0$. Crucially $K_p$ depends on neither the other fluxes nor the holonomies. This gives four equal copies per even configuration. The final one-qubit sign corrections are local.

## 3. Why all interacting components are small

Temporarily allow every $n$, dropping both parity conditions. Give $n$ weight proportional to $e^{-\beta\Delta |n|}\operatorname{Tr} e^{-\beta H_n}$. Conditional on all other bits the probability of an active plaquette lies between

$$
p_-=\frac1{1+e^{\beta(\Delta+K)}}\quad\text{and}\quad
p_+=\frac1{1+e^{\beta\Delta}}<\frac12 .
$$

This follows by eigenvalue monotonicity on adding $0\le K_p\le K I$. No operator monotonicity of the exponential is needed. Conditioning on fewer bits preserves the bounds by averaging. Exposing bits sequentially with common independent uniforms therefore dominates the active set from above by independent sites at density $p_+$.

Two different activation supports can overlap only if their southwest vertices differ by $\pm\hat x,\pm\hat y,\pm(\hat x-\hat y)$. This is the triangular lattice. By [subcritical exponential decay for triangular site percolation](https://arxiv.org/abs/0812.1384), the probability of a component of diameter exceeding $R$ is at most $C L^2 e^{-\gamma R}$ for $R$ below a fixed fraction of $L$. Indeed an arm to radius of order $R$ can be tested within an embedded patch, then one takes a union bound. Constants may depend on temperature. Conditional on $n$, the unprojected Gibbs state factorizes across these components, the untouched vertices and the remaining second spins.

Call a vertex isolated if it lies in no active triple. Its virtual state is

$$
\frac{I+\tanh(\beta u/2)X}{2}
=(1-r)|+\rangle\langle+|+r I/2,\qquad
r=1-\tanh(\beta u/2)>0 .
$$

Independently mark it a root with probability $r$, resolving the maximally mixed term into computational-basis vectors. Other isolated vertices take $|+\rangle$. Resolve each interacting component and the remaining second spins into arbitrary pure-state decompositions.

In a square of side $R$ there are at least $c_1 R^2$ separated vertices whose three incident activation tests involve disjoint sets of plaquettes. Under the dominating independent process, each such vertex is isolated and root-marked with probability $r(1-p_+)^3$, using independent marks on all vertices in advance. The true process can only add roots under this coupling. Thus the probability that some such square has no root is at most $C L^2 e^{-c_2 R^2}$. With $R=C_a\log L$ both failures have total probability $O(L^{-a})$ for suitable $C_a$.

## 4. Restoring the two parity conditions

A naive conditioning step could in principle give a small denominator. The physical ensemble is exactly obtained by retaining even $n$, mapping each virtual pure vector $\psi$ through $W_z$ on its vertex factors, and multiplying its sampling weight by $\|W_z\psi\|^2=\langle\psi|P_+|\psi\rangle$ before normalization. This follows by linearity, since the thermal operator commutes with $P_+$. Whenever there is at least one root, the global flip sends that fixed bit to its orthogonal partner. Then the weight multiplier is exactly $1/2$.

Condition on all flux bits except one. The probability of even parity is at least $p_->0$ because either outcome for that last bit has at least that probability. Hence the total retained weight is at least $(p_--O(L^{-a}))/2$, uniformly positive at fixed temperature for large $L$. Each multiplier is at most one, so the mapped ensemble assigns probability $O(L^{-a})$ to bad samples. Dropping them and renormalizing changes trace distance by at most that probability.

## 5. Encoding each good sample with physical unitary gates

For fixed root bits the map $\sqrt2 W_z$ on the remaining variables is injective on the computational basis. It sends a vertex string to edge differences with prescribed signs. A forest implements it without discarding a qubit.

1. Grow a simultaneous breadth-first forest from all roots. Every vertex has distance $O(R)$ to a root. Assign the bit of each nonroot vertex to its parent edge. All other code edges start at zero in binary notation.
2. Prepare each pure virtual component on the assigned edges and its second qubits. These registers are disjoint and each has diameter $O(R)$. One parallel layer of block unitaries suffices under the stated maximum-diameter circuit convention. Root values are fixed classical data. Isolated nonroots and remaining second qubits use one-qubit gates.
3. On each nonforest edge compute the exclusive-or of the two original endpoint bits and its reference bit. Use the stored endpoint bits as controls, or classical constants for roots. Then work from deepest leaves to roots. On each parent edge add the still unchanged parent value and its reference bit to the child bit already there. Bounded degree gives a constant number of disjoint gate layers per level. Apply the local second-spin sign corrections.

This acts coherently also on inputs entangled with the second spins. The depth is $O(R)$ and maximum gate diameter $O(R)$, giving the claimed range. Arbitrary gates on a bounded-diameter block are used here. I do not claim efficient decomposition of arbitrary such gates into a polylogarithmic number of two-qubit layers.

## 6. Scope and checks

[Hastings](https://arxiv.org/abs/1106.6026) proved the commuting two-dimensional obstruction. [Zhou et al.](https://arxiv.org/abs/2503.02928) give the contrasting fermionic toric-code example in three dimensions. Here the conditional trace comparison and the overlap geometry allow arbitrary-strength noncommuting blocks at every fixed positive temperature. Terms that move plaquette flux, or leave a connected quantum system on inactive sites, fall outside the proof.

Run `python -B -I -X utf8 check.py` with NumPy. It diagonalizes two overlapping noncommuting activation blocks, checks sign removal and conditional probability bounds, and exhausts a two-root forest encoding on a small torus. These finite tests check the local algebra. The asymptotic estimate uses the percolation argument above.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
