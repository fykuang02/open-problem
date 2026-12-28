# PC-11834 · From alternating four-point reconstruction to static six-point tests

Take [the specified XXZ chain](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11834) with open ends, $\Delta=0.55$, field $0.001 Z_1$ and $A=Z_j$ at the quarter-chain site. Use a real orthonormal energy basis in the zero-magnetization sector. Write $\tau=D^{-1}\operatorname{Tr}$, $E$ for basis diagonal extraction, $\|X\|_2^2=\tau(X^\dagger X)$ and $B(z)=e^{izH} A e^{-izH}$. The defect $d_{2k}(z)$ is the exact trace $\tau((B(z)A)^k)$ minus the sum over noncrossing partitions in the problem. Each block uses the cyclic sum with all its indices distinct and normalization $1/D$. Chain length $L$ is implicit. All times below are fixed before taking the chain limit.

## Results

1. **Without an ETH assumption** the success set $\{t\in\mathbb R:d_6(t)\to0\}$ is either the whole line or has no finite accumulation point. In the former case convergence is uniform on every bounded time interval, including every fixed derivative. The same alternative holds at fourth order.
2. Suppose $d_2(0)\to0$ and $d_4(t)\to0$ on **any** real set with a finite accumulation point. These reconstruction conditions force both lower controls in [#7749](https://github.com/OpenRSI-Foundation/physics-commons/issues/7749), including concentration of the complex diagonal of $B(t)A$. No separate eigenstate delocalization assumption is needed. Under these conditions six-point reconstruction holds for every fixed time if and only if the following **static, finite-support** tests all hold, one for each $n\ge1$:

$$
s_n=\limsup_{L\to\infty}\|E(A\,\operatorname{ad}_H^{2n}(A)\, A)\|_2=0,\qquad
\operatorname{ad}_H X=[H,X].
$$

3. Let $V=X_{j-1}X_j+Y_{j-1}Y_j+X_jX_{j+1}+Y_jY_{j+1}$, $a=\limsup_L\|E(V^2 A)\|_2$. Under the same lower conditions the first term is

$$
\limsup_{L\to\infty} d_6(t)=48 a^2 t^4+O(t^6).
$$

If $a=0$ the left side is $O(t^8)$. If the first failing test is $s_n>0$, the leading term is $3s_n^2 t^{4n}/((2n)!)^2$. Failure of even one test precludes convergence to zero at every sufficiently small nonzero fixed time.

4. The extra condition is genuine. We construct real traceless involutions and Hamiltonians, even with simple spectra, for which all orders up through five reconstruct at the two insertion times while $d_6(\pi)\to12/125$. This is a matrix example outside XXZ.

This is partial progress. The lower conditions and the static hierarchy remain to be established or refuted for the given Hamiltonian. The nonzero boundary field matters for the diagonal map even when it does not occur explicitly in a fixed local commutator.

## Uniform analyticity of restricted sums

Let $\lambda=2(2+0.55)=5.1$. At step $q$ of a nonzero nested commutator a term has support contained in an interval of at most $q$ sites before the step. At most $q+1$ interactions touch it, including the boundary field when applicable. Each has norm at most $2.55$. Thus

$$
\|\operatorname{ad}_H^q(A)\|\le\lambda^q(q+1)!,
\qquad
\|B(z)\|\le(1-\lambda|\operatorname{Im}z|)^{-2}
$$

in the open strip $|\operatorname{Im}z|<1/\lambda$. Real-time conjugation does not affect the norm. The bound holds after sector restriction.

For any word, an unrestricted cyclic sum with specified index equalities is bounded in modulus by the product of its operator norms. For each required equality insert a separate random diagonal unitary at the first vertex and its adjoint at the second. Use independent uniform phases on all diagonal entries, and independent unitaries for different equalities. The mean normalized trace imposes exactly the required equalities and has the claimed bound. Inclusion-exclusion for pairwise distinct indices now costs a constant depending only on word length. This proves local uniform boundedness of the holomorphic defects on the strip, independently of sector dimension.

Every subsequence has a further subsequence converging uniformly on compact subsets to an analytic function by Montel's theorem. Success on a set with a finite accumulation point forces every such limit to vanish by uniqueness. Cauchy's formula gives convergence of derivatives. Conversely if success fails somewhere, one nonzero subsequential analytic limit already contains the entire success set in its discrete zero set.

## Recovering the lower controls from two reconstructions

Set $F=E(A)=E(B)$, $d=\|F\|_2$, $p=D^{-1}\sum_{ij}|A_{ij}|^4$. Tracelessness gives $d_2(0)=d^2$. Let $C_q$ denote one restricted block sum. For length four put $U=B-F$, $W=A-F$. Removing adjacent repeats and then the two possible opposite repeats gives exactly

$$
C_4(B,A,B,A)=\tau(UWUW)-\tau(E(UW)^2)-\tau(E(WU)^2)
 +D^{-1}\sum_{ij}(U_{ij}W_{ji})^2 .
$$

The two noncrossing pairings both contribute $(\tau(BA)-d^2)^2$ to reconstruction and singletons vanish. At zero time put $c=\tau(FAFA)$ and $q_4=\tau(F^4)$. Expanding $\tau((A-F)^4)=1+2c-3q_4$ and using $E((A-F)^2)=I-F^2$ gives

$$
d_4(0)=-p-2c+6q_4-2d^4,\qquad
p\le |d_4(0)|+4d^2 .
$$

For the bound use $|c-q_4|\le d^2-q_4$ by $2|F_iF_j|\le F_i^2+F_j^2$ on off-diagonal pairs. Analytic uniqueness extends the fourth-order hypothesis to zero, hence $p\to0$.

Write $c(z)=E(B(z)A)$ and $u(z)=c(z)-\tau(B(z)A)I$. We have $E(AB(z))=c(-z)$. Uniformly on compact subsets the fourth-order formula implies

$$
d_4(z)=\tau(u(z)^2)+\tau(u(-z)^2)+o(1).
$$

Indeed every trace error with an inserted $F$ is $O(d)$ by trace Cauchy–Schwarz, and $E(UW)=c(z)-F^2$. The remaining entrywise correction is bounded by $\sqrt p\,\|U\|^2$ by Cauchy–Schwarz and $D^{-1}\sum|U_{ij}|^4\le\|U\|^4$. At real times the two squares can cancel. **At purely imaginary times both diagonals are real**, since $c_i(z)=\sum_j e^{iz(E_i-E_j)}|A_{ij}|^2$. Thus $\|u(iy)\|_2\to0$ for every $|y|<1/\lambda$.

To return to the real axis, the scalar function $K(z)=\tau(u(z)u(-z))$ is locally uniformly bounded and holomorphic. It vanishes in the limit on the imaginary interval by the preceding norm estimates. Therefore it converges locally uniformly to zero, and $K(t)=\|u(t)\|_2^2$. This proves the desired concentration uniformly on compact real intervals. Conversely the lower controls at all fixed times imply both reconstructions by the same algebra.

## Static tests and short-time coefficient

The finite theorem of [#7749, proof](https://github.com/QingyunQian/OpenProblemHunter/blob/2c4a413570ec4e1fa9a3171a32c5c6dd257ad22b/problems/PC-011834-result/proof.md) gives in a real energy basis

$$
d_6(t)=3\|g(t)\|_2^2+O(d+\|u(t)\|_2+\sqrt p),
\qquad g(z)=E(A B(z) A).
$$

Its proof isolates the three opposite repeated vertices of the six-cycle after noncrossing inversion. We use this reduction as an input. For real times the defect is real since reversal and cyclic relabeling preserve the alternating word and permute its noncrossing partitions. By the preceding section the error tends to zero on compact real intervals, with no rate inferred. At small finite sizes this error may dominate. The diagonal $g$ is even by transposition in the real basis, and has zero trace by cyclicity and $A^2=I$. Consequently for $|t|<1/\lambda$,

$$
g(t)=F+\sum_{k=1}^m\frac{(-1)^k t^{2k}}{(2k)!}
 E(A\,\operatorname{ad}_H^{2k}(A)\, A)+R_m(t),\qquad
\|R_m(t)\|_2\le\sum_{k>m}(2k+1)(\lambda |t|)^{2k}.
$$

Each test operator fits on $[j-2k,j+2k]$ for sufficiently large $L$. If every test passes, first take $L\to\infty$ at fixed $m$ and then $m\to\infty$. This proves reconstruction near zero and hence everywhere by analyticity. If $s_n$ is the first nonzero limsup, the two triangle inequalities give

$$
\left|\limsup_L\|g(t)\|_2-\frac{|t|^{2n}s_n}{(2n)!}\right|
\le\sum_{k>n}(2k+1)(\lambda |t|)^{2k}.
$$

This proves necessity and the stated leading term, without assuming a thermodynamic limit for any test.

For the first coefficient write $H=H_0+V$, so $[H_0,A]=0$ and $\{V,A\}=0$. Direct multiplication gives

$$
\operatorname{ad}_H^2 A=2[H_0,V]A+4V^2 A,\qquad
A(\operatorname{ad}_H^2 A)A+\operatorname{ad}_H^2 A=8V^2 A.
$$

The diagonal of a commutator with $H$ vanishes in any energy basis. Thus $s_1=8a$ and $3(8/2)^2=48$. The test uses just three sites,

$$
V^2 A=4 Z_j-2(Z_{j-1}+Z_{j+1})
 +2(X_{j-1}Z_jX_{j+1}+Y_{j-1}Z_jY_{j+1}).
$$

At zero boundary field a spin-flip eigenbasis kills every odd test operator here because spin reversal sends $A$ to $-A$ and fixes $H$. At the stated field reversal does not commute with $H$. No uniform continuity of eigenprojectors in that field is assumed.

## Why the extra tests cannot follow from lower-order algebra

The following construction separates the hypotheses in the same real, involutive matrix class. It has no XXZ locality assumption.

Let $C$ be the symmetric $6\times6$ matrix on indices $0,\dots,5$, zero on the diagonal, +1 between 0 and any other index, and on distinct nonzero indices +1 for difference $\pm1$ modulo 5 and $-1$ otherwise. Its rows are orthogonal with squared length 5. Put $T=(C/\sqrt5)\oplus X$ with the last block the swap of labels 6 and 7. Let $h=\operatorname{diag}(0,\ldots,7)$ and $T(t)=e^{ith}Te^{-ith}$. Write $b_a=(T T(t) T)_{aa}$. Then $\sum b_a=0$, and by summing the pairs of differences $1,\dots,4$,

$$
b_0(t)=\frac{2}{5\sqrt5}(4\cos t-3\cos 2t-2\cos 3t+\cos 4t).
$$

Use copies indexed by $(k,\sigma,\ell)$, $1\le k\le K$, $\sigma=\pm1$ and $\ell\in\{1,\dots,n\}^8$, with $n$ a power of two. A copy carries $H=kI+h$ and $A=\sigma T$. These are real matrices, $A^2=I$ and $\tau(A)=0$. At each interior energy $r=8,\ldots,K+1$ all eight labels occur with $k=r-a$. Split that energy into two groups $\eta=\pm1$ by keeping, for each label $a$, the copy with $\sigma=\eta\epsilon_a$, where $\epsilon_0=1$ and all other $\epsilon_a=-1$.

Within each group choose the orthogonal basis with column $(d,m)$ and row $(a,\ell)$ given by

$$
O_{a\ell,dm}=(W_8)_{ad}\,(U_a)_{\ell m}.
$$

Here $W_s$ is a normalized Walsh matrix and $U_a$ acts by $W_n$ on tensor coordinate $a$ and by identity elsewhere. The block diagonal product of $U_a$ followed by label mixing proves orthogonality. Leave edge energies unmixed. In an interior energy the original same-energy block of any copy-wise word is diagonal since each copy has distinct levels. The new diagonal averages over its eight labels. It follows that

* $F=0$ everywhere. The diagonal of $B(t)A$ is the same for every interior state, since the two signs cancel. Hence $\|u(t)\|_2\to0$ as $K\to\infty$, the edges occupying fraction $7/K$.
* The diagonal of $A B(t) A$ in group $\eta$ is $\eta\sum_a\epsilon_a b_a/8=\eta b_0/4$. The opposite biases cancel in its trace and survive squaring.
* Every interior-to-interior entry of $A$ is bounded by $1/n$. Indeed for a nonzero summand the initial and final labels differ and the copy sum produces an entry of $U_a^T U_b$ bounded by $1/n$ for $a\ne b$. At most eight label pairs are compatible with the two energies and each has label coefficient of modulus $1/8$. Edge rows and columns contribute at most $14/K$ to $p$ by unit row and column norms. Thus $p\le n^{-2}+14/K$.

Taking both parameters to infinity makes all proper-word errors of lengths through five vanish by the estimates of #7749 for words in $A,B(t)$. Nevertheless

$$
\lim d_6(t)=3 b_0(t)^2/16,\qquad
\lim d_6(\pi)=12/125 .
$$

The result can use simple spectra. In the chosen final basis add different diagonal shifts in $(0,1/K)$ to the levels. This preserves $F,p$ and changes $B(t)$ by at most $2|t|/K$ in operator norm, hence leaves all the displayed limits unchanged. The example demonstrates an independent constraint on higher correlations even with vanishing entry participation. It gives no conclusion about the value of that constraint for the interacting spin chain.

## Context and reproduction

[Pathak](https://arxiv.org/pdf/2510.05887) studies lower orders numerically in integrable systems. [Boundary scrambling](https://journals.aps.org/prxquantum/abstract/10.1103/6n9v-b3b7) solves higher OTOCs in a different model. The [charge-conserving full ETH study](https://arxiv.org/abs/2612.28959) considers charge-changing probes and nonintegrable examples. [Multi-trace ETH](https://arxiv.org/abs/2611.00197) concerns other index structures. The present argument uses neither ensemble as an input.

Run `python -B -I -X utf8 check.py` from this directory. It checks the fourth-order identity by direct distinct cycles, tests the XXZ site identity exactly and checks the separating construction. The problem uses expert review. These tests supply no official machine verdict.
