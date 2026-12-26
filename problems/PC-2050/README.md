# PC-2050 · Counting the quartet and testing dimer order on a Majorana edge

**Partial result.** For the uniform four-consecutive-Majorana interaction of either sign on rings of length $2N$ with $N$ even, the periodic ground space has dimension **exactly four**. Every periodic eigenvalue has multiplicity divisible by four. The antiperiodic minimum lies strictly lower and has multiplicity **one** if $4\mid N$, **two** otherwise. These facts extend to a cone of longer-range, reflection-symmetric interactions below. Thus the exact periodic quartet need not pick out the bottom of the spectrum as special.

I give a size-dependent order test as well. A single positive dimer matrix element $m_N$ controls **every** fixed-support parity-even operator connecting the two mixed sectors. At $N=2\bmod 4$ a second, staggered channel is allowed. Their product obeys an exponential constraint in terms of the gap. The results do not determine whether the periodic excitation gap stays open or whether $m_N$ stays positive in the thermodynamic limit.

## 1. Hamiltonian and boundary convention

Take $\{\gamma_i,\gamma_j\}=2\delta_{ij}$ for $1\le i,j\le2N$ and extend by $\gamma_{j+2N}=\eta\gamma_j$, with $\eta=+1$ periodic and $\eta=-1$ antiperiodic. Write
$$
 q_j=-i\gamma_j\gamma_{j+1},\qquad
 H_\eta=-\sum_{j=1}^{2N}\sum_{r=1}^R J_r q_j q_{j+2r},
 \qquad J_1>0,\quad J_{r>1}\ge0 .
$$
Use even $N\ge6$ with $N>2R$. Translation preserves the interaction and reflection reverses both oriented dimers, leaving the sum invariant. The nearest term is $+J_1\sum_j\gamma_j\gamma_{j+1}\gamma_{j+2}\gamma_{j+3}$. The sign change $\gamma_{4j}\mapsto-\gamma_{4j}$ fixes the boundary condition and changes $J_r$ to $(-1)^r J_r$. This follows by counting reversed sites in the two dimers. The single-coupling model therefore has identical spectra for either sign. Order statements for the opposite sign use the correspondingly transformed operators, multiplying $q_j$ by a repeating pattern of two plus and two minus signs. This changes a uniform sequence on one dimer sublattice to an alternating one.

[Song et al., Sec. VII](https://arxiv.org/pdf/1604.08151) motivate the interaction-only edge. [Hsieh, Halász and Grover](https://arxiv.org/pdf/1604.08591) give general translation constraints including periodic parity pairing. [Rahmani et al., Secs. II and III](https://arxiv.org/pdf/1505.03966) discuss a four-state picture and finite-size degeneracy in a chain also allowing hopping. The following count uses the extra structure at zero hopping. It is important here to count the full Majorana Fock space before fixing the parity.

## 2. Two different boundary tests

Pair Majoranas in order, using $\gamma_{2j-1}=(\prod_{l<j} Z_l)X_j$ and $\gamma_{2j}=(\prod_{l<j} Z_l)Y_j$. Let
$$
 A=\prod_{j\ \mathrm{odd}}Z_j,\qquad B=\prod_{j\ \mathrm{even}}Z_j,\qquad
 P=AB,\qquad C=\prod_j X_j .
$$
Then $q_{2j-1}=Z_j$, $q_{2j}=X_j X_{j+1}$ except $q_{2N}=-\eta P X_NX_1$. In sector $P=-\eta$ the spin problem is untwisted and equals the restriction of
$$
 K=-\sum_{j,r} J_r\left(Z_j Z_{j+r}+U_j U_{j+r}\right),
 \qquad U_j=X_j X_{j+1} .
$$
All spin indices wrap modulo $N$. For $P=\eta$ modify $U_N$ by a minus sign.

In the $Z$ basis of $K$, the $r=1$ moves flip pairs $j,j+2$. These moves connect each fixed $(A,B)$ sector since they generate every pair flip on either sublattice. All other moves preserve $A,B$ and have nonpositive entries. Perron–Frobenius gives a unique strictly positive ground vector in each of the four sectors. A one-spin translation interchanges the two mixed sectors $(-,+),(+,-)$, including their entire spectra.

**Periodic.** The $P=-1$ restriction is exactly the sum of these mixed sectors. All its eigenvalues have even multiplicity and its ground multiplicity is two. One-Majorana translation is a cyclic permutation of $2N$ generators with determinant $-1$. It is implemented on the full matrix algebra by a unitary and sends $P$ to $-P$ while preserving $H_+$. Indeed it preserves the defining Clifford relations and is invertible, so defines an automorphism of the finite full matrix algebra, which is inner. Thus the full spectrum is doubled again. The argument does not require an excitation gap bounded away from zero.

**Antiperiodic.** First analyze $K$ without restricting $P$. In the $X$ basis its $r=1$ diagonal-in-$Z$ terms connect every fixed $C$ sector by nearest-neighbor pair flips. The remaining flips have nonpositive signs. Each $C$ sector has a unique strictly positive minimum in this basis, invariant under $P$, since $P$ simply permutes the configurations while preserving $C$. Thus the global minimum lies entirely in $P=+$ and is strictly below the minimum in $P=-$. In the antiperiodic problem the $P=+$ restriction uses precisely $K$. The $P=-$ twist cannot lower its minimum below that of $K$ restricted to $P=-$, by replacing each amplitude in the $Z$ basis by its absolute value and dropping every hopping sign. In particular
$$
 E_{\mathrm{anti}}=\min\operatorname{spec}K < \min\operatorname{spec}K|_{P=-}=E_{\mathrm{per}} .
$$
If $4\mid N$, the two operators $A,B$ preserve each $C$ sector. In the $X$ basis their permutations force each $C$-sector minimum to be in $(+,+)$. But this latter sector has a simple minimum by the $Z$-basis argument. Consequently the global minimum is unique. If $N=2\bmod4$, either $A$ or $B$ interchanges the two $C$ sectors, proving exact doubling. This proves the count in both cases.

## 3. A positive amplitude for a local order parameter

Work in the periodic $P=-$ sector. Name the normalized positive ground vectors in $(-,+)$ and $(+,-)$ respectively $u,v$, and their joint projector $\Pi$. Spin translation acts by interchange. Since $U_j$ changes both sublattice signs,
$$
 \Pi q_{2j}\Pi=m_N\sigma^x,\qquad m_N=\langle v,U_j u\rangle>0,
$$
independently of $j$, with Pauli matrices in the $(u,v)$ basis. For $4\mid N$, $C$ preserves the two sectors and fixes both positive vectors. Thus $\Pi q_{2j-1}\Pi=0$. For $N=2\bmod4$, $C$ interchanges $u,v$, so
$$
 \Pi q_{2j-1}\Pi=(-1)^{j-1} z_N\sigma^z,\qquad z_N=\langle u,Z_1u\rangle .
$$
The periodic $P=+$ formulas follow by translating by one Majorana. In particular the coherent combinations $(u\pm v)/\sqrt2$ have opposite dimer expectation $\pm m_N$ on just the even bonds. If $\limsup m_N>0$, local subsequential limits of these states and their translates give distinct infinite-volume ground states with a local translation-breaking order parameter. For this assertion take limits of all finite-support expectations by compactness and use the local ground inequality $\langle O^\dagger[H,O]\rangle\ge0$, which passes to the limit because the interaction range is fixed.

### Why a vanishing amplitude rules out other local mixing probes

For each fixed support diameter $b$, a constant $c_b$ independent of $N$ satisfies
$$
 |\langle v,O u\rangle|\le c_b\|O\| m_N
$$
for every parity-even Majorana observable supported in that diameter. It suffices to work with the corresponding finite spin interval, translating the cut away from the support. The constant may depend on the couplings.

Write $D(s)$ for the diagonal part of $K$ in the $Z$ basis. For any elementary allowed flip $F=X_jX_{j+2}$ consider the maximum $\rho$ of $u(Fs)/u(s)$ over the mixed sector. At a maximizing $s$ subtract the eigenvalue equations at $Fs$ and $s$, each divided by its own amplitude. All flips $G$ commute, hence
$$
 D(Fs)-D(s)=\sum_G t_G
 \left(\frac{u(GFs)}{u(Fs)}-\frac{u(Gs)}{u(s)}\right)
 \le J_1(\rho^{-1}-\rho),
$$
where $t_G\ge0$, with $t_F\ge J_1$, and $\rho\ge1$. Each other difference is nonpositive by maximality. Since $|D(Fs)-D(s)|\le 8\sum_r J_r$, both $\rho$ and the analogous ratio for $v$ are uniformly bounded by $1+8\sum_r J_r/J_1$.

A Pauli word giving a nonzero matrix element must flip an odd number of sites on each sublattice. Multiplying its flip pattern by one nearby $U_j$ leaves even subsets on both sublattices. Each is a product of a bounded number of elementary flips by pairing sites along its sublattice inside a slightly enlarged interval. Drop phases by positivity and apply the ratio bound successively. This bounds the word's matrix element by a constant times $\langle v,U_j u\rangle$. A fixed interval has only finitely many Pauli words, each coefficient bounded by $\|O\|$, proving the claim. It applies to the off-diagonal channel and does not rule out diagonal order.

## 4. An excitation-gap test for the two amplitudes

Let $\Delta_N$ be the periodic gap above the quartet. For $N=2\bmod4$,
$$
 |m_N z_N|\le C_0\exp[-c_0 N\min(\Delta_N,1)]
$$
with constants depending on the fixed couplings and range, in fixed energy units. In particular a polynomial lower bound on **both** amplitudes along any such subsequence would force $\Delta_N=O(\log N/N)$ there.

Choose $U_j$ and $Z_1$ a distance at least $N/3$ apart for large $N$. Their compressions have commutator norm $2|m_N z_N|$. Average the Heisenberg evolution of $U_j$ under $K$ against a centered Gaussian of time variance $\tau^2$, obtaining $U'_j$. Compression is unchanged and the off-block norm from the two ground vectors to their orthogonal complement is at most $\exp(-\Delta_N^2\tau^2/2)$. This uses the Fourier transform of the Gaussian and preservation of $P$ by the observable. States of $K$ with $P=+$ play no role. It follows by inserting $\Pi+(1-\Pi)$ that
$$
 2|m_N z_N|\le \|[U'_j,Z_1]\|+2 e^{-\Delta_N^2\tau^2/2}.
$$
By the [finite-range Lieb–Robinson estimate, Theorem 2.3](https://arxiv.org/pdf/1004.2086), the integrand commutator has norm at most $C e^{-cN}$ for times up to $aN$ in absolute value for some $a>0$. Outside this window bound it by two, giving an additional Gaussian tail at most $4e^{-a^2N^2/(2\tau^2)}$. Take $\tau^2=N/\min(\Delta_N,1)$ to conclude.

## 5. Reproduction and remaining question

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The program independently constructs the original Clifford interaction, checks the twisted spin matrices and tests the exact counts and energy order for three choices of couplings through $N=10$. It then computes the two matrix elements and the gap above the quartet for the shortest-range positive coupling through $N=18$. See [output](check_output.txt) and [log](log.md). For example, at $N=18$ the gap is approximately 0.92346 and $m_N$ is approximately 0.82858 at $J_1=1$. Extrapolating these small rings would not distinguish a very small positive gap from a closing one. Neither a stable thermodynamic phase nor a central charge is inferred from these counts.
