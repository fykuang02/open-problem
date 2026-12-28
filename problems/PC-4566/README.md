# PC-4566 · Arbitrarily weak flag randomization destroys the drift transition

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-004566/) · Partial result

Does a conserved-label example become a bulk measurement transition if the moving labels are randomized continually? For the following homogeneous family the answer is **no**. The interval entropy has an exact square-root law for every $0<p<1$, even with arbitrarily weak randomization. The limit is independent of the initial product state. The prefactor and a singular crossover explain why small systems can look extensive.

The family has finite $q=2K$, independent measurements of neighboring pairs, and spreading of every outcome projector. The result excludes this mechanism in a class of circuits. It leaves the requested example with an interior volume-to-area transition open.

## 1. One gate ensemble and one measurement throughout

A site has a $K$-valued flag and a data qubit. On the active bonds of every brickwork layer apply

$$
|f,x\rangle |g,y\rangle\longmapsto(-1)^{xy}|g,y\rangle |f,x\rangle .
$$

Independently on each output, with probability $\eta\in(0,1]$ apply a uniform random permutation to the flag, otherwise identity. Also apply a uniform random data Pauli on each output. All gates are known to the observer. The signed swap is a permutation with phases in both time and the reshuffled direction, and the local output rotations preserve dual unitarity. Label randomization uses reversible gates. There is no feedback or first-layer preparation.

Write $\gamma_{j,1}=Z_{<j} X_j$, $\gamma_{j,2}=Z_{<j}Y_j$ for data Majoranas with the Jordan–Wigner convention on a long open chain. For each active bond $(j,j+1)$ use a fresh Bernoulli($p$) mask. If measured, jointly read the two output flags $f,g$ and all the commuting signs

$$
 B_a=i\gamma_{j,a}\gamma_{j+1,a},
 \qquad a\in\{1,2\}\ \text{with}\ G_a(f,g)=1 .
$$

Here $G_1,G_2$ are fixed nonempty binary $K\times K$ matrices whose union is full. The product of the flag projector with $\prod_{a:G_a(f,g)=1}(1+s_aB_a)/2$ defines one projector of a single two-site projective measurement. The strings cancel outside this bond. No outcome is postselected. Both matrices may be selective, for example complementary. Every outcome contains a singleton $B_a$ term with nonzero coefficient. The fermionic swap permutes Majoranas, the Pauli dressings change signs, and the two ends move apart under later layers. After $n$ layers that term has data weight $2n+2$ from the intervening parity string. Distinct Pauli terms remain distinct. Thus even a rank-two data outcome spreads.

Take chain length to infinity before late time, at fixed interval length $\ell$, then let $\ell$ grow. Use entropy in bits and average the two origins of the brickwork. All gate, mask and Born randomness is included.

## 2. Exact statement

For species $a$, put $G=G_a$. The following $2K$-state stochastic matrix $P$ acts on pairs $(v,f)$ with $v=\pm1$.

1. Draw $g$ uniformly. With probability $p G(f,g)$ for $v=+1$, or $p G(g,f)$ for $v=-1$, change to $(-v,g)$. Otherwise keep $(v,f)$.
2. With probability $\eta$ replace the resulting label by a uniform one, leaving the direction fixed.

Let $\pi$ be uniform on these states, $\Pi$ the matrix with each row $\pi$, and $v$ the column of velocities. Define

$$
 \sigma_a^2=2\langle v,(I-P+\Pi)^{-1}v\rangle_\pi-1 .
$$

**Theorem.** The local trajectory state in the late-time limit has the same law for every initial product state (at fixed brickwork parity). For all the allowed filters, $0<p<1$, $\eta>0$,

$$
\overline S_\ell
 =\sqrt{2/\pi_{\rm circ}}\,(\sigma_1+\sigma_2)\sqrt\ell+o(\sqrt\ell),
 \qquad 0<\sigma_a<\infty .
\tag{1}
$$

Here $\pi_{\rm circ}=3.14159\ldots$ distinguishes the circle constant from the stationary law. A finite-$\ell$ formula appears below. The same leading entropy holds in either origin separately since shifting an interval by one changes entropy by at most $2\log_2 q$.

## 3. Why the spatial walk applies

A measurement of one $B_a$ joins its two outgoing legs into a pair with known sign, and connects the two incoming legs to each other. An unmeasured species follows its swapped rays. This elementary rule does not require a Gaussian input. Start without assigning any pairs at the bottom. Each known pair stands for a signed Majorana bilinear stabilizing the conditioned state. Upon measuring a new pair, untouched pairs commute with it. If both measured ends had known different partners, the product of the two old stabilizers commutes with the measured one. Multiplication by the latter gives the pair of former partners. If one or both partners were unknown, retain only the new and untouched pairs. Repeating an already known pair leaves it intact. These rules inductively certify every path joining two final legs without hitting the initial boundary. Data and flag entanglement at the input is allowed.

Flag histories for this path calculation have a classical marginal. All flag dynamics is by permutations and all flag readouts are diagonal. Distinct initial label strings end as orthogonal flag strings. Summing data signs with their Born probabilities gives exactly the distribution obtained by sampling initial flags in their computational basis and following the random permutations. This argument applies on every finite region needed for the paths. The data signs do not affect the routing.

Each directed ballistic line thus carries a classical flag process. With probability at least $1-(1-\eta)^t$ it has been randomized in $t$ steps. In a fixed final spacetime window the limiting labels are independent across rays, uniform at one time on each ray, with the symmetric transition $(1-\eta)I+\eta{\bf1}{\bf1}^T/K$ along a ray in either time direction. The masks are independent. In the same limit each final flag in a fixed interval has been measured somewhere on its own ray, except with probability bounded by $\ell(1-p)^t$ at time $t$. Such flags are in known pure basis states.

Follow a path from the top horizontally to the right. At every vertex it continues to the right, either straight on a ballistic ray or reversing its vertical direction at a measured pair. Set $v=+1$ for downward motion into the past and $v=-1$ for upward. At each crossing the opposite ray is new. In light-cone coordinates $x+t,x-t$ the path increases one coordinate strictly and keeps the other fixed at each step. The fixed coordinate labels the current ray and the increasing coordinate supplies a fresh opposite ray. At a downward step the current flag is on the left output of the gate, at an upward step on the right output. Thus the turn rule and subsequent label update are precisely $P$. For a leftward path exchange $G$ and $G^T$. No independence of different paths is assumed.

The turn matrix before the label update is symmetric, with off-block entries $pG(f,g)/K$ between $(+,f)$ and $(-,g)$. Both factors of $P$ are doubly stochastic. Since $p<1$, staying in the same direction and refreshing gives positive probabilities between all labels there. A nonempty $G$ connects the two directions. The chain is irreducible and aperiodic. Its velocity has zero mean. Transposing the filter exchanges directions by a relabeling, so the asymptotic variance is unchanged.

## 4. Return distances, a maximum identity and the spin entropy

The top left leg of a last-layer bond launches a rightward path, and the right leg a leftward path. Write $v_0=+1$ with uniform label, $S_k=\sum_{j=0}^{k-1}v_j$. The top return distance $T$ in lattice sites is the number of visited gates up to return. In these coordinates

$$
\{T\ge k\}=\{S_1>0,\ldots,S_k>0\}.
$$

The first and last half bonds combine into one horizontal step, so immediate reflection gives $T=1$. With a stationary start the event on the right already forces $v_0=+1$ and its probability is half the launched probability. Reverse the stationary string of $k$ velocities. Strict positivity of all prefixes becomes a strict new running maximum at step $k$. Each such increase has size one. Let $\widetilde S$ be the sum process of the stationary reversed chain $P^T$, including $\widetilde S_0=0$. Summing over $k$ gives the exact identity

$$
 D_\ell(G):=\mathbb E\min(T,\ell)
 =2\,\mathbb E\max_{0\le j\le\ell}\widetilde S_j .
\tag{2}
$$

For completeness, $b=(I-P+\Pi)^{-1}v$ satisfies $(I-P)b=v$ and $\pi b=0$. The sum process is the martingale with differences $b(X_{j+1})-Pb(X_j)$ plus the bounded boundary term $b(X_0)-b(X_n)$. Ergodicity gives limiting variance $\langle b,b\rangle_\pi-\langle Pb,Pb\rangle_\pi=2\langle v,b\rangle_\pi-1$. It is positive because vanishing would force $b$ constant on every successor set, hence constant within each direction and then across directions by an allowed turn. This contradicts $(I-P)b=v$. Reversal gives the same scalar variance. The bounded increments and convergence of the predictable variance by the ergodic theorem give the martingale functional central limit theorem. The $L^2$ maximal inequality gives uniform integrability of the scaled maximum. The Brownian maximum has mean $\sqrt{2/\pi_{\rm circ}}$ at unit variance by reflection. Therefore

$$
 D_\ell(G)\sim 2\sigma_a\sqrt{2\ell/\pi_{\rm circ}} .
$$

In particular every top path returns almost surely, since $\Pr(T=\infty)\le D_\ell/\ell\to0$. The mean length is infinite.

**An exterior pair fixes the parity issue.** In the stationary infinite-depth diagram, for one species let $N_j$ count top pairs crossing the cut $(j,j+1)$. Its expectation is infinite by summing the return tails over left launches, one every two sites. All $N_j$ are either infinite or finite together. In the latter case $N_j-N_{j-1}$ is $+1$ at a launch to the right and $-1$ at a return. Thus $N_{j+2}=N_j$ also as an extended random variable. The diagram is ergodic under a two-site horizontal shift. It is a factor of independent ray processes (group one ray of each orientation per two sites) and independent vertex masks, both Bernoulli shifts in this direction. So $N_j$ is almost surely constant for each parity, necessarily infinite. Removing the finitely many pairs touching an interval leaves a pair spanning the entire interval with both ends outside.

This last fact matters for arbitrary spin inputs. A spanning pair acts as the full data parity on the interval and kills every odd local Pauli expectation. Even local operators are spanned by even Majorana monomials with both Jordan–Wigner tails canceled. Such a monomial must use both or neither ends of each known pair to commute with its stabilizer, so the only surviving ones are products of wholly internal pairs. The reduced data state is exactly the normalized projector of those independent signed internal stabilizers. Its entropy is $\ell$ minus their number, or half the number of Majorana ends paired outside.

These statements pass from the infinite-depth drawing to actual trajectories. For fixed $\ell$, finitely many finite paths certify all the partners and one spanning pair almost surely. Truncate their search to increasing finite boxes. The stationary success probabilities tend to one, and in each fixed box the physical flag and mask distribution converges as above. A finite open chain can contain that box before taking its size limit. On success the data signs of the internal pairs are uniform conditional on the routing and final flags. Indeed multiplying the final random data Paulis by any prescribed product Pauli preserves their law and permutes the final measurement outcomes, with their Born probabilities. It conjugates the output by the prescribed Pauli. Conjugation can implement all sign patterns on independent commuting Pauli generators by nondegeneracy of the binary Pauli commutation form. This proves convergence of the local state law, including for non-parity inputs. Entropy is bounded at fixed $\ell$, so averaging is valid.

Each species contributes half a bit per escaping end. Summing over distances to either edge and averaging origins gives

$$
 \overline S_\ell=\frac14\sum_{a=1}^2
 [D_\ell(G_a)+D_\ell(G_a^T)] .
\tag{3}
$$

Equations (2)–(3) prove (1) without a first-passage independence assumption.

## 5. An apparent volume law at weak refresh, $q=6$

Take $K=3$. Mark two of the left flag values and one of the right ones. Set $G_1=1$ for equal mark status and $G_2=1-G_1$. Each active measurement reads precisely one bilinear. Put $\delta=1/3$. For the first walk let $h=+1$ for marked, $-1$ otherwise, with side determined by current direction. In stationarity $\mathbb E[h\mid v]=\delta v$. A turn keeps the mark before refresh. Its probability is $p(1-\delta v h)/2$. Thus

$$
\mathbb E[v'\mid v,h]=(1-p)v+p\delta h,\qquad
\mathbb E[h'\mid v,h]=(1-\eta)h+\eta\delta\mathbb E[v'\mid v,h].
$$

Summing the correlations with $v_0$ from time zero, with initial correlations $1,\delta$, gives

$$
\sigma_1^2=\frac{2}{1-\delta^2}
  \left(\frac1p+\frac{\delta^2(1-\eta)}{\eta}\right)-1.
$$

For $G_2$ reverse the mark convention on the right. Both sides now have weights $w=(2/3,1/3)$. Let $R_\eta=(1-\eta)I+\eta{\bf1}w$ and $A=\operatorname{diag}(1-2pw_i)$. A velocity times a function of the mark propagates by $AR_\eta$. Hence

$$
\sigma_2^2=2 w (I-AR_\eta)^{-1}{\bf1}-1.
$$

For fixed interior $p$ this stays bounded as $\eta\downarrow0$ since $\max_i|1-2pw_i|<1$. The first variance grows as $1/(4\eta)$.

There is a more informative joint limit. In the **already stationary** formula (3) send $\eta\downarrow0$ and $\ell\to\infty$ with $\eta\ell\to0$. With probability at least $1-\eta\ell$ a stationary string of length $\ell$ contains no label refresh. This bound applies equally to its reversal. On no refresh the first walk keeps $h$ fixed with probabilities $1/2,1/2$ and is a two-direction irreducible chain with conditional mean velocity $\delta h$. The second walk at fixed mark has zero mean. By the ergodic theorem, the running maximum divided by length tends to the positive part of the corresponding mean, also for reversed stationary chains. The normalized maximum is bounded by one. The transposed filters exchange signs with the same averaged positive part. It follows that

$$
 \lim_{\ell\to\infty,\ \eta\ell\to0}\frac{\overline S_\ell}{\ell}=\frac{\delta}{2}=\frac16,
 \qquad
 \lim_{\eta\downarrow0}\lim_{\ell\to\infty}\frac{\overline S_\ell}{\ell}=0 .
$$

The whole stationary crossover on the scale $\eta\ell\to u\in(0,\infty)$ has a simple description. Let $H(t)$ be a stationary symmetric two-state process on $\{+1,-1\}$ that switches at rate $u(1-\delta^2)/2$. Then

$$
\lim_{\ell\to\infty,\ \eta\ell\to u}
 \frac{\overline S_\ell}{\ell}
 =\delta\,\mathbb E\max_{0\le t\le1}\int_0^t H(s)\,ds .
$$

Indeed the number of refreshes in a stationary forward string converges to a Poisson variable of mean $u$. Conditional on any fixed count their rescaled locations converge to ordered independent uniform times. Almost surely the limiting spacings are positive, so every intervening block has diverging length. At fixed mark the velocity chain mixes geometrically, with terminal velocity of asymptotic mean $\delta h$ in the first species. At each refresh the newly drawn mark has mean $\delta v'$ conditional on the outgoing velocity $v'$. Thus its limiting transition probabilities are $(1+\delta^2 h h')/2$ from old mark $h$ to new mark $h'$. Thinning the Poisson events by this constant switch probability gives the stated process. The law of large numbers on each block gives uniform convergence in probability of its rescaled partial sums to a line of slope $\delta h$, for either entrance velocity. This follows by bounding the initial finitely many partial sums separately and applying the ergodic theorem thereafter. Conditioning on finitely many refreshes, these estimates apply successively to every block. Large counts are negligible by tightness. The same integral law holds on reversing the velocity string because the limiting stationary mark process is reversible. Opposite launches give the reflected process with identical maximum law. The second species has zero limiting slope on every block. Substitution in (2)–(3) and boundedness of the normalized maximum prove the formula.

This noncommutation concerns the label refresh rate after the physical late-time limit. It does not supply a measurement-rate critical point.

## 6. Relation to earlier work

* [Yu and Qian, #3808](https://github.com/OpenRSI-Foundation/physics-commons/issues/3808) obtain a drift transition from densities fixed at preparation. [Ma's challenge, #5978](https://github.com/OpenRSI-Foundation/physics-commons/issues/5978) separates that preparation rate from the bulk rate. Here label refresh is part of every layer. The argument shows why any positive refresh in this family forces balanced stationary walks, and quantifies the misleading finite-length drift regime.
* [Claeys, Henry, Vicary and Lamacraft](https://arxiv.org/abs/2207.00025) already find square-root behavior with restricted dressed swaps. [Ippoliti and Khemani](https://arxiv.org/abs/2010.15840) study spacetime-dual entanglement dynamics. [Yao and Claeys](https://arxiv.org/abs/2404.14374) use persistent walks for temporal barriers. Here the observable is spatial interval entropy with spreading projectors and nonconserved flags. [Majorana loops](https://arxiv.org/abs/2305.18559) are an established method.
* [Kumar et al.](https://arxiv.org/abs/2310.03078) study boundary spectra numerically. [Sun and Chen](https://arxiv.org/abs/2503.00396) consider thermofield-double entanglement in a restricted loop model. [Qian's separate proposal #4136](https://github.com/OpenRSI-Foundation/physics-commons/issues/4136) concerns unrestricted Haar gates and a finite-size lower bound. None of those more general settings is resolved by this calculation.

Run `python -B -I -X utf8 check.py` for [finite exact checks](check_output.txt) of the local gate, all nonempty two-label filters, the maximum identity and the six-dimensional example. [Code](check.py) · [Research record](log.md).
