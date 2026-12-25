# PC-4238 · Obstructions to white noise in shallow Clifford circuits and arbitrary-depth non-Clifford Ising steps

**Relation to concurrent work.** [Qingyun Qian, #5507](https://github.com/OpenRSI-Foundation/physics-commons/issues/5507), [proof at 70a276f](https://github.com/QingyunQian/OpenProblemHunter/blob/70a276f60d18c8f3663b8b157fe8ab54350892f6/problems/PC-004238-result/proof.md), excluded the resonant Clifford choice $g=1,h=2$ at step $\pi/4$ for every step-count schedule via a moving Pauli pair and a suitable noise sequence. Our [local research log](log.md) records the self-duality calculation at 12:32:18 UTC and the fixed-support $g=2,h=1$ example at 12:34:47 UTC on 23 December 2026, before the public posting of #5507 at 12:46:29 UTC. This records independent local development without any claim about when the other proof was found. The Clifford score formula and statistical-test strategy overlap. After reading #5507 we added the non-Clifford theorem below. It allows arbitrary interaction angles, covers **every** admissible uniform Pauli noise sequence for the specified resonance, and treats extremely small centered scores separately.

**Arbitrary-depth result (§3).** Take a fixed first-order step of size $\theta>0$, $g\theta=\pi/2$ and arbitrary fixed $h\ne0$. Use the centered score. For every positive step count and every noise sequence with $\epsilon\le c/n$ and $\liminf \epsilon K>0$, the normalized discrepancy has positive lower limit. If $\epsilon K\to\infty$ it diverges. This includes non-Clifford $ZZ$ gates, for example $\theta=\pi/8$. No $\epsilon^2 K\to0$ assumption is needed. The transverse-field rotation remains resonant. The existential problem over other steps and models is open.

Use the notation of [the question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4238). At given random outer layers, $p_0$ is the ideal readout law and $p$ averages over faults. The law $u$ is uniform on all bit strings. Write $\Delta$ for the outer-layer mean TV from the mixture $\bar F p_0+(1-\bar F)u$ divided by $\bar F$, the ratio of averaged linear cross-entropy scores. Our examples use the mixed-field Hamiltonian $\sum_j(Z_j Z_{j+1}+g X_j+h Z_j)$ on periodic rings. Section 3 treats a particular step for every depth growth condition.

**Partial result.** Consider arbitrary deterministic Clifford circuits on the periodic or open line, of depth $d$ in nearest-neighbor layers, with a noiseless product of independent Haar one-qubit gates at the input and another at the output. Allow one-qubit Clifford gates in the interior. Suppose at least one two-qubit layer occurs, and the first bounded number $R$ of layers together touch every site by a two-qubit gate. After each two-qubit gate, independently on both outgoing wires, apply the identity with probability $1-\epsilon$ and each of $X,Y,Z$ with probability $\epsilon/3$. This specifies the ambiguity pointed out in [challenge #4755](https://github.com/OpenRSI-Foundation/physics-commons/issues/4755).

For each fixed $c>0$ take $\epsilon=c/n$ and $d=o(\log n)$. The averaged total variation discrepancy in the question, **even before dividing by the score**, has
$$
 \liminf_{n\to\infty}\mathbb E\,{\rm TV}(p,\bar F p_0+(1-\bar F)u)
 \ \ge\ \frac{1-e^{-2c/3}}4 .                                   \tag{1}
$$
This holds for the usual centered or uncentered ratio of averaged scores. In particular the normalized discrepancy cannot vanish. The conclusion also holds if there is a bounded initial segment of untouched sites at each end, by an $o(1)$ adjustment to the estimate.

This includes first-order product formulas on even rings with $g=h=1$ and step $\pi/4$, with even and odd $ZZ$ layers and single-qubit field rotations. In this case each Pauli rotation through parameter $\pi/4$ is Clifford. Any diverging $o(\log n)$ number of steps has $\epsilon K\to\infty$ and $\epsilon^2 K\to0$ for $K$ two-qubit gates. Thus the obstruction holds even in a many-fault regime for Trotterization of the indicated mixed-field Hamiltonian. It concerns a special resonant step and does not assume chaos of its discrete dynamics. It leaves other steps, general non-Clifford dynamics and the existential question open.

For background see [Dalzell, Hunter-Jones and Brandão](https://arxiv.org/abs/2111.14907) and [the fixed-circuit comparison](https://arxiv.org/abs/2405.07720). The calculation below uses no average over the interior circuit.

## 1. The exact score and a universal support identity

Modulo phases label Pauli strings by $P\in\mathbb F_2^{2n}$, write $|P|$ for the number of nonidentity sites, and let $T$ be the symplectic bijection induced by the ideal interior Clifford circuit. Let $v(P)$ count all noisy outgoing wires on which the forward Pauli is nontrivial, with multiplicities in time. Put $\lambda=1-4\epsilon/3$, positive for large $n$. Each such encounter multiplies its coefficient by $\lambda$. Then
$$
 C=2^n\mathbb E\sum_z p_0(z)^2=\sum_P 3^{-|P|-|TP|},\quad
 C'=2^n\mathbb E\sum_z p_0(z)p(z)=\sum_P3^{-|P|-|TP|}\lambda^{v(P)} .
$$
Indeed parse the output probability in parity characters on measured subsets. Parseval gives the sum of products of their moments. Each measured Pauli axis has independent isotropic second moment $I_3/3$, so averaging the local bases keeps equal Pauli strings and gives $3^{-|TP|}$. The random product input similarly gives $3^{-|P|}$ for the squared incoming expectation. Clifford signs cancel. Consequently $0<\bar F=(C'-1)/(C-1)\le C'/C\le1$ for the centered convention, with the middle ratio used for the uncentered one.

Under weights $3^{-|P|-|TP|}/C$ the input support has **mean exactly $n/4$**, independent of $T$. To prove this define $f_z(P)=z^{|P|}$, and take the orthonormal Fourier transform with kernel $2^{-n}(-1)^{[P,Q]}$ for the Pauli commutator pairing. At one site, summing over the three nonzero Paulis gives 3 for a zero test and $-1$ otherwise. Thus
$$
 \widehat f_z=((1+3z)/2)^n f_{(1-z)/(1+3z)} .
$$
For $G(z)=\sum_P f_z(P)f_{1/3}(TP)$, Fourier orthogonality and symplectic invariance give $G(z)=((1+3z)/2)^n G((1-z)/(1+3z))$. At the fixed point $z=1/3$ the argument's derivative is $-1$, giving $2G'=3nG/2$. The mean is $zG'/G=n/4$ there.

Each initially occupied site which has not yet met a two-qubit gate remains occupied until that first encounter. At every gate touching one or two such sites, at least one output is nontrivial. Each gate can thus account for at most two initially occupied sites and $v(P)\ge |P|/2$. By concavity on $[0,n]$,
$$
 1-\lambda^{v(P)}\ge1-\lambda^{|P|/2}
 \ge \frac{|P|}{n}(1-\lambda^{n/2}).
$$
Averaging gives $1-\bar F\ge (1-\lambda^{n/2})/4$. With $O(1)$ uncovered end sites, replace $|P|$ in the count by $(|P|-O(1))_+$, which affects the averaged lower bound by $o(1)$.

## 2. A local statistical test

Choose $M\ge c_0 n/(2d+1)$ output sites at pairwise distance greater than $2d$, including across the periodic seam. At these sites record signs $Y_i\in\{-1,1\}$. Let $u_i$ be their ideal conditional means given the two random layers, and $v_i$ the noisy means. In each joint experiment (random layers and then a draw from one of the output laws), $u_iY_i$ are independent across the chosen sites. Their backward cones share no gates or input sites. Product input, independent local randomness and unital adjoints on unused sites give the assertion also for the noisy experiment.

For an ideal draw,
$$
 \mathbb E u_iY_i=\mathbb E u_i^2\ge \tau,\qquad
 \tau=3^{-(2d+1)} .
$$
Indeed each of the three output Paulis pulls back to a Pauli of weight at most $2d+1$, and random-axis averaging averages the three second moments. For a noisy draw $|v_i-u_i|\le C_0\epsilon(d+1)^2$ by the probability of a fault anywhere in its backward cone and the sign range. This is $o(\tau)$, so the corresponding mean is at least $\tau/2$ for large $n$. A uniform draw gives mean zero. In every case the variance of the sum is at most $M$.

Use the event $\sum_i u_iY_i>M\tau/4$. Since $M\tau^2\to\infty$, Chebyshev gives probability tending to one under the noisy law and zero under the uniform one. The event is allowed to depend on the known outer layers. The distance of the joint laws is the mean conditional TV since the outer distribution is the same. Therefore the desired TV is at least $1-\bar F-o(1)$.

Since $\lambda^{n/2}\to e^{-2c/3}$, the score bound and test prove (1).

## 3. A family with arbitrary interaction angles and unrestricted step counts

Take even rings and $s=s(n)\ge1$ identical first-order steps. Each applies $\exp(-i\theta Z_jZ_{j+1})$ on even and odd perfect matchings followed by the single-site field rotations. One may absorb the fields into the gates of the second matching since the noise is covariant under single-site rotations. The $X$ rotation at $g\theta=\pi/2$ is a Pauli up to phase. It flips both ends of every $ZZ$ interaction and commutes with those layers as a global flip. Single-site $Z$ phases can also be moved to the final layer, changing sign when passing a flip. The resulting product of local unitaries is absorbed into the Haar readout identically for the ideal and noisy circuits. We therefore analyze the $ZZ$ matchings alone, with depolarizing noise after each. Set
$$
 m=2s,\quad K=ns,\quad p_f=2\epsilon/3,\quad
 \lambda=1-2p_f,\quad a=\lambda^m.
$$
We prove the arbitrary-depth result stated at the beginning, with $0<\lambda<1$ for all large $n$. The step $\theta=\pi/4$, $g=2,h=1$ of the first draft is included.

### 3.1. Scores in computational matrix units

Let $W$ denote the tensor product of the single-qubit superoperator with Pauli eigenvalues $1,1/3,1/3,1/3$. For the ideal and noisy channels $\mathcal U,\mathcal N$, the same Haar second moments as in §1 give
$$
 C'=\operatorname{Tr}(\mathcal U^\dagger W\mathcal N W),\qquad
 C=\operatorname{Tr}(\mathcal U^\dagger W\mathcal U W).
$$
The trace is on operator space. In the normalized Pauli basis the formula sums products of the corresponding two transfer matrix entries, with weights $3^{-|P|-|Q|}$ for input $P$ and output $Q$. It does not require a permutation of Paulis.

Use instead the orthonormal matrix units $|z\rangle\langle z\oplus A|$, where $A$ is a subset of sites. All four superoperators preserve $A$. Call sites in $A$ active. On an active site the local $W$ is $(1/3)I$ on the two off-diagonal units and each noise map is $\lambda I$. On an inactive site $W$ acts by
$$
 W_0=\frac13\begin{pmatrix}2&1\\1&2\end{pmatrix},
$$
and the noise by a classical bit flip of probability $p_f$. A $ZZ$ gate contributes a phase only across an active-inactive edge, namely $\exp(-2i\theta y_i y_j)$ where $y_i=(-1)^{z_i}$. Consequently, conditional on $A$ and the signs on its active sites, all inactive-site contractions are separate.

Here is the exact local factor. On an inactive site let $\phi_k$ be $2\theta$ times its matched neighbor's sign if active in matching $k$, zero otherwise. Let $b_k$ be independent signs with minus probability $p_f$ on this inactive site. Define
$$
 U=\sum_{k=1}^m\phi_k,\quad
 V=\sum_{k=1}^m\phi_k\prod_{l<k}b_l,\quad
 b=\prod_{k=1}^m b_k,\qquad \rho=3/5 .
$$
The inactive-site weight $w_i$ is the expectation over these histories of
$$
 \frac{10}{9}\begin{cases}
 \cos U\cos V+\rho\sin U\sin V & b=+1,\\
 (4/5)\cos U\cos V & b=-1 .
 \end{cases}                                                     \tag{2}
$$
Indeed summing ideal and noisy initial signs $y,y'$ uses the phase $e^{iUy-iVy'}$ with weights $W_0(y,y')W_0(y,by')$. For $b=+1$ their sum is $10/9$ and normalized sign correlation is $3/5$. For $b=-1$ their sum is $8/9$ and the signs are independent. With no active neighbor the result is $w_0=1+a/9$. In particular $|w_i|\le w_0$ because at fixed history the phase has unit modulus.

The sector contribution to $C'$ is therefore
$$
 C'_A=(2a/9)^{|A|}\mathbb E_{y_A}\prod_{i\notin A}w_i,             \tag{3}
$$
with independent fair active signs. For $C_A$ replace $a$ by one and $w_i$ by $(10/9)g_i$ with $g_i=\cos^2 U+\rho\sin^2 U\in[\rho,1]$.

### 3.2. Damping the score

After dividing (2) by $10/9$, its absolute value at any history is at most $\sqrt{g_i}$ by Cauchy–Schwarz. A history without any flips gives $g_i$ exactly. The absolute ratio of the averaged weight to its ideal value is at most $1+mp_f(\rho^{-1/2}-1)$ by a union bound. Sites with no active neighbor have ratio at most one. At most $2|A|$ inactive sites have an active neighbor. Therefore
$$
 |C'_A|\le C_A\exp(-2m\epsilon|A|/3),
$$
using $a\le\exp(-4m\epsilon/3)$ and $\rho^{-1/2}\le3/2$.

For an additional site $i\notin A$ the ideal sector satisfies $C_{A\cup\{i\}}\ge(\rho^2/5) C_A$. The new active factor replaces an inactive factor at most $10/9$, and the ratios of the at most two other changed factors are at least $\rho$, pointwise in the old and new signs. Under ideal weights normalized by $C$, every single-site conditional active probability is thus at least $p_*=\rho^2/(5+\rho^2)$. The same lower bound holds conditioned on any earlier choices by averaging. Generating sites by successive uniform random numbers couples $|A|$ from below by a binomial variable. We obtain
$$
 C'/C\le \exp[-n p_*(1-e^{-2m\epsilon/3})].                      \tag{4}
$$
For very large total damping a second estimate is important. Summing (3) with $|w_i|\le w_0$ gives $C'\le(1+a/3)^n$, while $C\ge(10/9)^n$ just from the empty active set. Thus for $a\le1/6$,
$$
 (C'-1)/(C-1)\le C_* n a(19/20)^n                                \tag{5}
$$
with an absolute constant $C_*$, by the mean value theorem.

### 3.3. Positivity even for very small centered scores

Signed terms in (2) make this a separate issue. If $a\ge 8/25$, the probability of no flips at an inactive site is $(1-p_f)^m\ge\sqrt a$. Its ideal contribution is $g_i$ in units of $10/9$, while all other histories contribute at worst $-\sqrt{g_i}$. Since $\sqrt{8/25}>1/(1+\sqrt\rho)$, every $w_i$ is positive. Thus $C'\ge w_0^n>1$.

Suppose $0<a<8/25$. Join active sites at circular distance at most two. Distinct connected components have disjoint affected inactive neighborhoods. Divide by $w_0^n$ in (3). The result after summing is a partition sum over sets of mutually nonadjacent components. A component with $k$ sites has real weight of absolute value at most $u^k$, where $u=2a/(9w_0)$. For a singleton the weight is at least $-C_1 u p_f^2$. To see this, its two neighbors give one factor for each matching parity. Their values are independent of the sign of the single active site by simultaneous reversal of both phases. They differ by at most $C_2 p_f$ since one may couple the even-time history with the odd-time history by cyclically shifting the independent noise list from $(b_1,\ldots,b_m)$ to $(b_2,\ldots,b_m,b_1)$. The final parity agrees and the signs before the paired slots agree whenever $b_1=+1$. If the two factors have opposite signs each then has modulus at most this difference. This proves the singleton estimate after normalization.

For a vertex subset $S$ let $Z(S)$ be the partition sum restricted to components entirely in $S$, keeping their original weights and graph. We show by induction that for every $i\in S$
$$
 Z(S)/Z(S\setminus\{i\})>r,\qquad r=1/w_0 .
$$
The empty configuration gives $Z(\varnothing)=1$. Separate the term with $i$ absent and sum over the possible components containing $i$. A component of size $k$ has closed neighborhood of size at most $2k+3$ because the first site covers five positions and each connected addition adds at most two. Its remaining partition sum divided by $Z(S\setminus\{i\})$ is positive and at most $r^{-2k-2}$ by the inductive deletion bounds. At most $k2^{k-1}$ such components contain $i$. A connected configuration has at most one cyclic gap larger than two, so one can list its sites cyclically starting after that gap and using successive spacings one or two. If no such gap exists, start at any site and use the same enumeration. The position of $i$ in the list and the $k-1$ spacings determine the set. With $v=u/r^2$ the ratio is thus at least
$$
 1-C_1 u p_f^2 r^{-4}
    -r^{-2}v\big[(1-2v)^{-2}-1\big].
$$
The final subtracted term is smaller than $0.9(1-r)$ throughout the range. Dividing it by $1-r$ gives $2w_0^4[(1-2v)^{-2}-1]$, increasing in $a$ and below $0.9$ at $8/25$. The singleton cost is $o(1-r)$ uniformly since $p_f=O(1/n)$ and $u=2(1-r)$. This proves the strict induction for large $n$. It gives $C'=w_0^n Z([n])>1$. Together with (4), we now have $0<\bar F\le C'/C$ at all depths.

### 3.4. Readout and the very-low-score regime

Ignoring the absorbed final rotations, the single-site $Z$ operator survives every matching and is only multiplied by $\lambda$ per layer of noise. A bounded test is the product of one output sign, the $Z$ component of its measurement axis and the $Z$ component of its initial Bloch vector. Its expectations are $1/9$, $a/9$ and zero under ideal, noisy and uniform readout by axis averaging. Hence
$$
 \Delta\ge |a-\bar F|/(18\bar F).
$$
For $a\le1/6$ equation (5) makes the right side diverge uniformly. For $a>1/6$ and $\epsilon K\to\infty$, (4) implies $\bar F\to0$ since $nm\epsilon=2K\epsilon$. The same test gives divergence.

For the remaining claim with just $\liminf\epsilon K>0$, it suffices to treat subsequences with bounded $\epsilon K$. Then $a\to1$ while (4) bounds $\bar F$ away from one. The test again gives a strictly positive lower limit. This proves the asserted dichotomy over all schedules. In particular for any prescribed $c>0$ one may use $\epsilon=(c_1/n)\min(1,\sqrt n/s)$ with $0<c_1\le c$, which has $\epsilon^2 K\le c_1^2/\sqrt n$ and $\epsilon K=c_1\min(s,\sqrt n)$.

## 4. Verification

Run `python -I -B -X utf8 check.py`. The tests enumerate weighted Paulis, check the support identity, and compare the general-angle sector formula against direct noisy Pauli transfer with several non-Clifford angles. These finite computations are separate from the uniform estimates.
