# A two-rung spectral diagnostic of bulk period doubling

[PC-2075](https://openrsi.foundation/openrsi-physics/commons/p/PC-002075/). In the **one-fermion sector** an adjacent pair of clock projectors recovers a signed local Floquet autocorrelation from energy-resolved static correlations. At a period-doubled Ising fixed point the resulting bulk witness is 1. On an exactly isospectral ladder with a single flipping impurity it is $1/L$ for any even observation count. I give a robustness estimate under approximate dressed spin reversal. The witness targets local period doubling, without assuming that every source of a subharmonic response is a stable time crystal.

## Selecting one orientation without twisting the ladder

Use the clock construction of [Ippoliti and Long](https://arxiv.org/abs/2509.04410) with $L\ge3$, unit hopping scale and zero flux. Set
$$
S=\sum_j |j+1\rangle\langle j|\otimes u_j,\qquad
H=1-(S+S^\dagger)/2,\qquad
U_j=\langle j|S^L|j\rangle ,
$$
with cyclic indices and spin dimension $D$. For a Hermitian one-site spin probe $O_j$ of norm at most one define the two local operators
$$
A_j=n_j O_j,\qquad B_j=n_{j+1}\,u_j O_j u_j^\dagger.
$$
Measure the static **two-energy** spectral weights $\operatorname{Tr}(B_j P_E A_j P_F)$, where $P_E$ is the whole eigenspace projector of $H$. They are Fourier coefficients of $\operatorname{Tr}(B_j e^{-itH} A_j e^{isH})$ with independent times. Equivalently one can use energy-resolved initial states and ordinary dynamical cross spectra. Data only at $s=t$ need not resolve both energies. This is a matrix-element diagnostic, beyond the spectral form factor of the ladder studied by [Ippoliti](https://arxiv.org/abs/2606.30635).

For $m\ge0$ use $F_m=T_{mL+1}(1-H)$ where $T_k(\cos x)=\cos(kx)$. The measured moment is
$$
C_j(m)=\frac4D\sum_{E,F} T_{mL+1}(1-E) T_{mL+1}(1-F)\operatorname{Tr}(B_jP_E A_jP_F).
$$
Unitarity gives $2F_m=S^{mL+1}+S^{-(mL+1)}$. Between input $j$ and output $j+1$ the second term vanishes identically, since $1\ne -1$ modulo $L$. Hence $2\langle j+1|F_m|j\rangle=u_j U_j^m$ and
$$
C_j(m)=D^{-1}\operatorname{tr}(O_j U_j^m O_j U_j^{-m}).
$$
Using the same rung twice at order $mL$ would have mixed the two orientations. The neighboring-rung prescription needs no choice of eigenvectors in a degenerate static spectrum. It also does not require a current measurement.

## Resolution and robustness

For integer $M\ge2$ define
$$
W_j(M)=\frac{M C_j(0)+2\sum_{m=1}^{M-1}(M-m)(-1)^m C_j(m)}{M^2},
\qquad W(M)=L^{-1}\sum_j W_j(M).
$$
With normalized spin Hilbert–Schmidt norm $\|X\|_2^2=\operatorname{tr}(X^\dagger X)/D$, this is the squared norm of $M^{-1}\sum_{m=0}^{M-1}(-1)^m U_j^m O_j U_j^{-m}$. Thus it lies in $[0,1]$. The large-$M$ limit picks out exactly the local quasienergy-difference weight at $\pi$. At a circular distance at least $\delta$ from $\pi$ the finite-$M$ weight multiplier is at most $1/(M^2\sin^2(\delta/2))$ by the geometric sum. More generally one adds the local weight inside that window. An ordinary localized phase with no macroscopic local spectral mass near $\pi$ has vanishing witness in the corresponding limit.

Suppose a normalized dressed spin $Z'_j$ satisfies
$\|U_j Z'_j U_j^\dagger+Z'_j\|_2\le\epsilon_L$ and
$|\operatorname{tr}((Z'_j)^\dagger O_j)|/D\ge c>0$. By telescoping, moving conjugations to the dressed spin in the inner product costs at most $m\epsilon_L$ on term $m$. Thus
$$
W_j(M)\ge [c-(M-1)\epsilon_L/2]_+^2 .
$$
A positive density of such probes suffices. For example an exponentially small defect permits $M$ growing as any power of $L$. This uses an explicit testable hypothesis about the driven phase, in the spirit of the dressed spin description of [von Keyserlingk, Khemani and Sondhi](https://arxiv.org/abs/1605.00639). It is not a proof that generic perturbations maintain localization.

The largest polynomial degree is $(M-1)L+1$. Relative to a full normalized sector trace one multiplies the two-rung signal by $4L$. With exact projectors and energy errors bounded by $\xi$ after clipping to $[0,2]$, the derivative bound $|T_k'|\le k^2$ gives an error at most $8((M-1)L+1)^2\xi$ in the witness: replace one polynomial at a time in the trace and use $\|A_j\|_{\rm HS},\|B_j\|_{\rm HS}\le\sqrt D$. This is a sufficient resolution bound for spectral postprocessing. It does not bound the cost of acquiring the two-energy data.

## Isospectral control

Index the spins $0,\ldots,L-1$. For $j<L-1$ choose staircase gates
$u_j=X_j\exp(-iJ_j Z_j Z_{j+1})$ and set $u_{L-1}=X_{L-1}$. The clock still traverses a ring. The spin couplings have one open seam. In the frame starting at 0 the circuit is
$$
U_0=\left(\prod_j X_j\right)\exp\left(-i\sum_{j=0}^{L-2}J_j Z_jZ_{j+1}\right).
$$
Indeed, each earlier flip commutes with the later diagonal factors. Each domain-wall assignment has two spin configurations related by global reversal. Generic incommensurate couplings give cat eigenstates of the two signs, local magnetizations zero, squared long-distance $Z$ correlation one, and the two eigenphases separated by $\pi$. All cyclic frames map every $Z_j$ to $-Z_j$ under a full traversal. For $O_j=Z_j$, $W(M)=1$. Sitewise basis rotations of the gates rotate the exact dressed operators accordingly.

For the comparator take $u_0=X_0$ and $u_j=\exp(-iJ_{j-1}Z_j)$ for $j>0$. Its spectator bits take precisely the domain-wall values of the first circuit, and the impurity contributes the same two signs. The cycles have the same eigenvalues with multiplicities. Their static spectra agree because an eigenvalue of $U_0$ gives all $L$ roots for $S$ by the one-step eigenvector recursion, then $H$ takes one minus the real part. Yet the second system has only one reversing $Z$ and $L-1$ static probes. Hence
$$
W(M)=1/L+(1-1/L){\bf1}_{M\ \mathrm{odd}}/M^2 .
$$
This separates extensive subharmonic order from a localized source of identical quasienergy pairing. A finely tuned extensive array of independent flips can also pass a local autocorrelation test. To infer a phase one must check stability or spatial order in addition. The static ladder itself need not oscillate at a fixed subharmonic frequency in real time.

## Reproduction

Run `python -I -B -X utf8 check.py` with NumPy for [output.txt](output.txt). The program builds both ladders with $J_j=\sqrt{j+2}/3$, diagonalizes the static matrices and evaluates their filtered blocks at $M=7$. The formulas for the witness do not require incommensurability.
