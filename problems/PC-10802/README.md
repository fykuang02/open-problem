# Polynomial equilibration at a pinned end of an interacting spin front

**PC-10802 · partial result.** On a periodic qubit lattice, consider the following translation-invariant range-five Hamiltonian, with a fixed $\lambda>0$:
$$
 H=\sum_i P^1_{i-1}X_iP^0_{i+1}
      +\lambda\sum_i |11011\rangle\langle11011|_{i,\ldots,i+4}.
$$
Number the sites from a chosen $01$ bond so that the first one is site 1. In a computational word call the one of each $01$ a start. Require consecutive start spacings of 2 immediately **before** this start and $M$ immediately after it. Assume $M\to\infty$ with volume and $M\ge5$. The other spacings can be arbitrary. Fix the start set. For every state in this space, every window of duration $T\ge1$, and a fixed region contained in $1,\dots,b$ with $b<M-1$, the mean trace distance to the **finite-volume** temporal state obeys
$$
 \frac1T\int_{t_0}^{t_0+T}\frac12\|\rho_S(t)-\omega_S\|_1\,dt
 \le C_b(1/T+1/M).                                               \tag{1}
$$
Constants do not depend on the exterior state, its spectrum, $N$ or the initial window time. For example take $M=N-2-3\lfloor N/6\rfloor$, one interval of length two and the other intervals of length three. Use a product state with just one leading one per interval. On $S=\{2\}$ the initial trace distance is at least $1-O(1/M)$, by the proof below. Both $T$ and the required size threshold can therefore be taken linear in $1/\epsilon$. This example has a positive density of active spins, and a specially arranged long interval. It does not establish equilibration for a typical start set.

## 1. Microscopic reduction and interactions

The only flip is $100\leftrightarrow110$. It preserves every start. This local term does not commute with its neighbor: on $1000$ only one order of the two rightward moves is possible. Between consecutive starts at distance $m$ the word is $1^k0^{m-k}$, $1\le k\le m-1$, and flips change $k$ by one on this path. The diagonal term counts a gap of one zero with at least two ones on each side. Thus a length-two interval is inert and suppresses both incident interactions. On two neighboring length-three intervals the interaction is $\lambda n_i n_{i+1}$ with $n_i$ the projection onto $k=2$. The length-three part is an interacting transverse chain with a diagonal density coupling and induced longitudinal fields. The long interval remains coupled to it.

In particular, writing $D=M-1$ and denoting path adjacency on $1,\ldots,D$ by $A_D$, the exact restriction is
$$
 A_D\otimes I+I\otimes H_{\rm out}+\lambda|D\rangle\langle D|\otimes F,   \tag{2}
$$
where $F$ projects onto a following interval with at least two leading ones. No diagonalization or small-coupling assumption on the exterior will be used. The interaction in (2) changes the energy when the front reaches the last position and $F$ generally fails to commute with $H_{\rm out}$.

Here is a spectral check against free-mode interpretations. For $N\ge13$, with $\tau$ normalized full trace and $H_c=H-\tau(H)I$,
$$
 N^{-1}\tau(H_c^3)=3\lambda/128+633\lambda^3/16384>0.
$$
Indeed write $H=A+\lambda V$ with $A$ the flips. Odd numbers of flips cannot return to a word. The diagonal of $A^2$ counts flippable sites. Thus the two coefficients before multiplication by $3\lambda,\lambda^3$ are respectively the per-site covariance of the flip count with $V$ and the third cumulant per site of $V$ under fair independent bits. Connected triples of length-five windows suffice since a disconnected family has zero joint cumulant. Their start offsets lift uniquely relative to an anchored window to the line for $N>12$: build along a spanning tree with steps at most four and any triangular loop has absolute displacement at most twelve. The lifted union occupies at most thirteen sites. The pair computation uses even smaller unions. Hence both constants can be evaluated at $N=13$ by the exact integer enumeration in the script.

A sum of independent binary-mode energies has a spectrum symmetric about its mean, contrary to this identity. This includes a full quadratic fermion Fock spectrum and independently truncated ordinary harmonic modes, while unrestricted free bosons cannot have a finite full space. The interacting sector in the example also has nonzero third centered moment for large $N$. Under its uniform configuration law the diagonal energy in units of $\lambda$ is a sum of products of adjacent independent occupation indicators, with fair bits on the short active intervals and one endpoint event of probability $1/D$ on the long interval. The covariance with the flip count, which varies only at the two ends of the long path, is $O(1)$ since all terms except the incident one are independent of the long coordinate. The third cumulant from the short-interval bonds alone is extensive and positive: for $Y_i=n_i n_{i+1}$ with fair bits the single-bond third cumulant is $3/32$, a repeated bond and a neighbor give $(1-2/4)\operatorname{Cov}(Y_i,Y_{i+1})=1/32$, and three successive bonds give $1/16-2/32-1/64+2/64=1/64$. All disconnected terms vanish and the incident end adds $O(1)$. These checks exclude independent two-level mode sums. The proof uses a propagating part of the dynamics in a constrained sector; it does not postulate chaotic dynamics.

## 2. Uniform occupation estimate for the first positions

Let $P_b$ project onto $k\le b$. On the free positive half-line with Dirichlet site zero, the sine transform diagonalizes the adjacency with energy $2\cos\theta$. For any exterior-valued unit vector with sine transform $v(\theta)$, Plancherel in time gives at fixed $k$
$$
 \int_{\mathbb R}\left\|\sqrt{2/\pi}\int_0^\pi
     e^{-2it\cos\theta}\sin(k\theta)v(\theta)\,d\theta\right\|^2dt
 = 2\int_0^\pi \frac{\sin^2(k\theta)}{\sin\theta}\|v(\theta)\|^2d\theta
 \le 2k^2 .                                                       \tag{3}
$$
The last step uses $|\sin(k\theta)|\le k\sin\theta$. The integral is finite at both edges. The factor generated by $H_{\rm out}$ on the exterior preserves these norms.

Extend (2) onto the half-line by decoupling the bond $(D,D+1)$ and retaining the boundary perturbation. The difference from the free half-line plus exterior has norm at most $1+\lambda$ and is supported in positions $D,D+1$. For $d=D-b$ and $0\le t\le d/16$, free propagation from these positions to $P_b$ has operator norm at most
$$
 \sum_{r\ge d}(2t)^r/r!\le 2(e/8)^d
$$
by the range of each power and the adjacency norm. Duhamel with the **free propagator on the left** bounds the difference after projecting to $P_b$ by $2t(1+\lambda)(e/8)^d$. This holds for any incoming state, including one already at the far end. Using $(a+b)^2\le2a^2+2b^2$ and (3), the integrated probability in $P_b$ on every window of length at most $d/16$ is bounded by a constant depending only on $b,\lambda$. Start each window from its actual state. Convexity treats mixtures. Splitting arbitrary windows into such pieces proves a mean probability bound $C_{b,\lambda}(1/T+1/M)$, enlarging constants for bounded $M$.

## 3. Local coherences and the actual infinite-time average

Write $p_k$ for the instantaneous front probabilities. The part with $k\ge b$ gives exactly $(\sum_{k\ge b}p_k)|1^b\rangle\langle1^b|$ on the prefix. For $k<b$ and $l>b$ at least one traced-out bit differs, hence those cross terms vanish. The only possible cross term between the early and late parts couples $k<b$ to $l=b$. Its trace norm before adding the adjoint is at most $\sqrt{p_b\sum_{k<b}p_k}$ by purification and Cauchy–Schwarz. Thus the prefix trace distance to all ones is at most $2\sum_{k\le b}p_k$. The same holds on any subregion by contraction. Part 2 controls its window mean. Taking an infinite-time mean at fixed size by convexity bounds the temporal state's distance to all ones by $O_{b,\lambda}(1/M)$. The triangle inequality proves (1) and the asserted initial deviation.

## Context and reproduction

Compare the [two-excitation result #2623](https://github.com/OpenRSI-Foundation/physics-commons/issues/2623), [finite-time gap bounds](https://arxiv.org/abs/1110.5759), [the local autocorrelation criterion](https://arxiv.org/abs/2610.16351), and [Hamiltonian clock walks](https://arxiv.org/abs/0802.0886). The special ingredient here is the size-independent bound at a pinned end, robust to the interacting far boundary and applied anew on each short window. The estimate need not hold for a site at a fixed fraction of the long interval.

Run `python -I -B check.py` with NumPy. It verifies the trace certificate, the exact interacting sector and an endpoint bound on finite path averages.
