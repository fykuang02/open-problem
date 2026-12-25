# PC-8324 · Autonomous times from linear to exponential with locally equivalent qubit bonds

**Partial result.** Fix fractional tolerance $0<\epsilon<1$. On an open path of $N=2m$ **qubits**, every prescribed sequence
$$
N\le F(N)\le e^{cN}
$$
can be realized with simultaneous OTOC relaxation time $\Theta_\epsilon(F(N))$, for some $c>0$. All weights are one, the choices of probe are the same throughout, and all two-spin Hamiltonian terms in all families are unitarily equivalent by single-spin rotations on that bond. There are only two bond choices. Both coupling coefficients are bounded below uniformly in size. The independent rotations for different bonds need not agree at a shared spin.

We use [the card's](https://openrsi.foundation/openrsi-physics/commons/p/PC-008324/) infinite-temperature specified-probe criterion with late values given by the finite-chain infinite-time Cesàro averages $b_j$. All $b_j$ are close to 2. We prove a lower bound for the first simultaneous entry and an upper bound for a full pre-return interval of length $\Omega_\epsilon(F(N))$. The qubit example oscillates through this interval. A second version, with a fixed finite control at the source, stays within tolerance throughout $[T,MT]$ for any preassigned constant $M>1$, $T=\Theta_{\epsilon,M}(F(N))$.

## Position relative to previous work

[Challenge #2962](https://github.com/OpenRSI-Foundation/physics-commons/issues/2962) shows that sign reversals can delay the driven problem. Every Hamiltonian below is time independent.

[Qian and Yu, #4376](https://github.com/OpenRSI-Foundation/physics-commons/issues/4376), [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/34159b4307ee0bbd52af39c56f8f79db00b20e23/problems/PC-008324-weighted-front/proof.md), derive graph constraints and a static linear example using a Majorana path. Their arbitrary dilation shrinks active coefficients and uses a passive tensor factor at each site. We use their path reduction. Here spatial arrangements of the same two bond types set an effective tunneling scale with no small size-dependent bond coefficient. Earlier [edge-state OTOC work](https://arxiv.org/abs/2210.15302) observes oscillations at inverse edge gaps in a Floquet chain. Our quantitative claim concerns the simultaneous finite-chain criterion and the range of prescribed times with identical bond spectra.

Graph constraints are discussed in [the tutorial](https://arxiv.org/abs/2202.07060), [sparse graphs](https://arxiv.org/abs/1805.08215), [operator paths](https://arxiv.org/abs/1905.03682), [all-to-all bounds](https://arxiv.org/abs/2005.07558) and [thermal bounds](https://arxiv.org/abs/2611.20958). The distinction from [entanglement scrambling](https://arxiv.org/abs/1906.02219) matters for this integrable construction.

## Static chain

Fix sufficiently small $0<r<10^{-3}$ depending on tolerance. Take $2k\le m-1$ with $mr^{2k}\le r^2$. Let odd $u_j=r$. Among even bonds $j=2i$ choose $u_j=1$ at $i=1,\ldots,k$ and $i=m-k,\ldots,m-1$, and $r$ elsewhere. Set
$$
H=\sum_{j=1}^{N-1}\frac{u_jY_jX_{j+1}+(1+r-u_j)X_jY_{j+1}}{1+r},
\quad W=X_1,\qquad V_j=X_j\ (j<N),\quad V_N=Z_N.
$$
The two Pauli products commute and have a common positive eigenvector, so each term has norm one. Swapping $X,Y$ on both ends by a rotation about $(X+Y)/\sqrt2$ interchanges the bond types. A single-site operator commuting with a bond must commute with both axes there, hence is scalar. The dynamics does separate into Majorana sectors.

For the optional controlled version also allow $u_1=qr$, $1\le q\le2$. The qubit result uses $q=1$. Write $\gamma_j=Z_1\cdots Z_{j-1}X_j$. Then $Y_jX_{j+1}=i\gamma_j\gamma_{j+1}$ and $X_jY_{j+1}$ commutes with every $\gamma_l$ (for $l=j+1$ there are two local sign changes). Thus in the orthonormal Majorana basis the commutator evolution reduces, up to diagonal phases, to hopping with bonds $2u_j/(1+r)$. For its probabilities $p_l(t)$ starting at 1 the squared commutators satisfy
$$
C_j(t)=4\sum_{l>j}p_l(t)\ (j<N),\qquad C_N(t)=4p_N(t).
$$
Indeed the anticommuting strings remain mutually orthogonal after multiplication by the probe. Every measured projector excludes site 1 and includes site $N$ in this hopping basis.

## Inverse hopping estimate

Remove the prefactor $2/(1+r)$ and group odd and even hopping sites. The odd-row, even-column block $B$ is lower bidiagonal, with diagonal $(qr,r,\ldots,r)$ and subdiagonal $u_{2i}$. Put $\kappa=r^{2k+1}$. In $D=q\kappa B^{-1}$ the bottom-left entry is $(-1)^{m-1}$. Let $a_j$ count strong subdiagonal positions strictly before $j$, and $b_i$ those at or after $i$. Direct triangular substitution gives
$$
|D_{ij}|=\begin{cases}
r^{a_j+b_i}q^{\mathbf1_{j>1}},&j\le i,\\
0,&j>i .
\end{cases}
$$
The sums of $r^{2a_j}$ and of $r^{2b_i}$ are each at most $1+r^2/(1-r^2)+mr^{2k}\le1+3r^2$, by counting the first or last $k$ positions separately. Therefore
$$
\|D-(-1)^{m-1}e_m e_1^T\|_{\rm op}
\le 2\sqrt{(1+3r^2)^2-1}\le8r .
$$
Its leading singular value $s$ lies in $[1,1+8r]$, and the next is at most $8r$ by restricting to $e_1^\perp$. The leading right and left unit vectors, up to signs, lie within $12r$ of $e_1,e_m$ respectively, by projecting the two singular equations onto the orthogonal complements. Inverting identifies these with the odd and even singular vectors of $B$ for its **smallest** singular value $q\kappa/s$.

With the prefactor restored, these vectors form an exact invariant doublet with frequency
$$
\Omega_q=\frac{2q\kappa}{(1+r)s}.
$$
Replacing the initial endpoint by the odd vector costs at most $12r$ in Hilbert norm for all times. Replacing the two resulting amplitude vectors by their signed endpoints costs at most another $24r$. Projected probabilities differ by at most twice this norm error. Simultaneously for every $j,t$,
$$
|C_j(t)-4\sin^2(\Omega_q t)|\le300r,\qquad |b_j-2|\le300r .
\tag{1}
$$
The second estimate follows by long-time averaging. No approximation of the oscillation phase is needed for (1).

## Timing and a longer interval

Take $q=1$ and $300r\le\min(\epsilon,1-\epsilon)/10$. At $\Omega_1 t\le\sqrt{1-\epsilon}/4$ the upper bound in (1) is below $(1-\epsilon)b_j$. Throughout $|\Omega_1t-\pi/4|\le\epsilon/8$ all targets meet the tolerance by (1) and $|(4\sin^2 x)'|\le4$. This interval precedes the first edge return. Take
$$
k=\left\lceil1+\tfrac12\log_{1/r}F(N)\right\rceil .
$$
Then $mr^{2k}\le r^2$, $2k\le m-1$ for large $N$ when $c\le\log(1/r)/4$, and $\kappa^{-1}=\Theta_r(F(N))$. Thus even at identical single-bond spectra there is an exponential range of possible times. The largest constant in the order estimate can depend strongly on tolerance.

For a broader interval put a finite register at the source, diagonal in $Q$ equal sectors selecting the midpoints $q$ of a uniform partition of $[1,2]$. Only the first bond is controlled, and has norm one. The probes act trivially on this register. Extra idle registers may equalize local dimensions. The first bond is fixed across all size scalings in this version. The normalized trace averages (1) over sectors. Set $x=2\kappa t/(1+r)$ and $A=100/\epsilon$. On $A\le x\le MA$ replacing $qx/s$ by $qx$ costs at most $64rMA$ in the squared commutator. Midpoint averaging of $4\sin^2(qx)$ differs from the integral by at most $4MA/Q$ by the derivative bound. The integral differs from 2 by at most $2/A$. Choosing $Q\ge100MA/\epsilon$ and reducing $r$ until $64rMA\le\epsilon/10$ and the preceding smallness conditions hold proves the extended interval including the Cesàro error. The lower bound still applies for $2x\le\sqrt{1-\epsilon}/4$. Here the sector averaging uses a conserved finite register. The pure qubit statement is the earlier one.

## Checks and scope

Run **python -I -B -X utf8 check.py** with NumPy and SciPy for [output.txt](output.txt). A direct six-spin evolution checks all probes independently of the hopping derivation, and scaled inverses test the doublet estimate without resolving exponentially small eigenvalues by subtraction. This addresses the static single-source question. There is no claim about generic dynamics, relaxation of other probes or the fastest externally driven protocol. Later returns occur.
