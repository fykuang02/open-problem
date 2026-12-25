# PC-4544 | A microscopic point process of spin-memory defects in the interacting XXZ chain

**Partial result for [PC-4544](https://openrsi.foundation/openrsi-physics/commons/p/PC-004544/).** In a joint strong-disorder, large-length and long-time limit one can separate the effects of isolated resonances from continued growth of thermal regions. I give an explicit spatial law, including its prefactor, for order-one losses of local spin memory. With high probability every such loss occurs in a two-site cluster throughout a superpolynomial time window. The resulting length is for this observable deep in strong disorder. Critical scaling and the mechanism at the transition remain open.

## Statement and quantitative prediction

Use an open spin-$1/2$ chain with $Z_i=2S_i^z$, $n_i=(1+Z_i)/2$ and
$$
 H=\sum_i b_i n_i+\sum_{i<L}\left[
 \tfrac12(S_i^+S_{i+1}^-+S_i^-S_{i+1}^+)+Z_iZ_{i+1}/4\right],
 \quad b_i\ {\rm iid\ uniform\ on}\ [-W,W].
$$
Measure the infinite-temperature loss of spin memory
$$
 M_i(T)=1-\frac{1}{T\,2^L}\int_0^T{\rm Tr}\,[Z_i(t)Z_i]\,dt .
$$
Write $d_j=b_j-b_{j+1}$. Define
$$
 F(d)=\frac18\left(\frac1{1+(d-1)^2}+\frac2{1+d^2}
                    +\frac1{1+(d+1)^2}\right).
$$
For any fixed $0<h<3/8$, let $a_h>0$ solve $F(a_h)=h$. The function is even and strictly decreasing on the positive axis. Indeed the derivative has sign opposite to $d(2d^8+6d^6+13d^4-4d^2+12)$, whose parenthesis is positive.

**Theorem.** For $L\le W^{1+1/20}$, with probability tending to one as $W\to\infty$, simultaneously for all
$$
 W^{1/8}\le T\le \exp\left((\log W)^2/10000\right),
$$
$$
 \{i:M_i(T)>h\}=\bigcup_{j:\,|d_j|<a_h}\{j,j+1\}.
 \tag{1}
$$
With the same high probability the displayed pairs are separated from one another by at least one unmarked site. The law of the entire threshold pattern, constant in $T$ throughout this window on the good event, differs by $o(1)$ in total variation from placing independent dimers on each bond with probability $a_h/W$ and taking their union. One may enforce (1) for any fixed finite list of thresholds using the same detunings.

In particular, on $L/W\to\ell>0$ finite, dimer left endpoints rescaled by $1/W$ converge to a Poisson process on $[0,\ell]$ of intensity $a_h$. The number of affected sites tends in law to twice a Poisson variable of mean $\ell a_h$. The probability of no losses above $h$ tends to $\exp(-\ell a_h)$. Thus the length giving void probability $q$ has leading scale $W|\log q|/a_h$ in this limit. For $h=1/4$ the radius is the positive root of $a^6-a^4+a^2-2=0$, about $1.16328$.

## 1. Local exclusion of competing denominators

All estimates below are uniform in the indicated lengths. Set
$$
 m=\lfloor(\log W)/500\rfloor,\quad g=W^{1/4},
 \qquad B_i=[i-4(m+2),i+4(m+2)]\cap[1,L].
$$
For each $B=B_i$, consider all nonzero vectors $v\in\{-1,0,1\}^B$, identifying $v$ and $-v$. Except with probability $o(1)$ the following hold for every $i$.

1. At most one such vector has $|v\cdot b|<g$.
2. For every vector other than a nearest-neighbor exchange $\pm(e_j-e_{j+1})$, and every integer $k$ with $|k|\le 2|B|+4$, one has $|v\cdot b+k/2|\ge W^{-1/10}$.
3. Neither end bond has $|d_j|<g$.

For the first event two distinct vectors have a nonsingular two-column minor with absolute determinant at least one. Conditioning on the other fields gives joint probability at most $g^2/W^2$. For the second a single nonzero component bounds the small-interval probability by $W^{-1-1/10}$. The failure probabilities are bounded in total by
$$
 C\left[L\,9^{8m+17}g^2/W^2+
 L(m+1)3^{8m+17}W^{-1-1/10}+g/W\right]=o(1).
$$
The half-integer shifts capture all differences of diagonal Ising energies for flips supported in the block. These estimates include complicated many-spin near-degeneracies without assuming independence of many-body levels.

## 2. Local elimination to growing order

Here are details to control time and volume errors. For each site separately work in its block $B$, and put $D=\sum_{j\in B}b_j n_j$. Leave the Hamiltonian entirely outside $B$ unchanged, and include **all** bonds meeting $B$, even the crossing ones, in $zV$. The auxiliary parameter $z$ is set to one after the construction.

Expand operators in tensor products of $1,Z,S^+,S^-$ and use the sum of absolute coefficients as norm. It dominates operator norm and is submultiplicative, since each one-site product expands with total coefficient mass at most one. On a word the commutator $[D,\cdot]$ has eigenvalue $v\cdot b$ where $v$ records raising and lowering signs. Projections onto subsets of words are contractions.

At step $j=1,\ldots,m$, write the current Hamiltonian minus the unchanged exterior as $D+A(z)$ with $A(0)=0$. Take $F_j$ to be the part of the degree-$j$ coefficient of $A$ supported wholly inside $B$ with $|v\cdot b|\ge g$. Conjugate by $\exp(z^j S_j)$ where $[D,S_j]=F_j$ by coefficientwise division on those words only. The generator is anti-Hermitian, supported inside $B$, and $\|S_j\|\le\|F_j\|/g$. This removes exactly $F_j$ at degree $j$, leaves earlier degrees unchanged, and commutes with the exterior Hamiltonian. All terms at degree $r$ are sums of words of interval span at most $r+1$ sites, by induction from overlapping commutators. In particular the low orders crossing out of $B$ stay near its boundary. The projection does not enlarge any word.

For the quantitative remainder let $R=g/(C_0 m^2)>1$, and let $U$ denote the sum of coefficient norms of $A$ weighted by $R^r$ at degree $r$. Initially $U\le C mR$. One step gives
$$
 U_{\rm new}\le U+C U^2/g\qquad (U/g\le1).
$$
Indeed subtracting $z^jF_j$ costs no norm increase. All higher commutators with $D$ start with that very term and at least one further bracket, while all new brackets with $A$ have at least one factor $R^j\|S_j\|\le U/g$. The exponential series with commutator norm factor two gives the estimate. Taking $C_0$ sufficiently large ensures $U\le 2CmR=O(g/m)$ for all $m$ steps by induction. At $z=1$ the product of rotations differs from the identity in operator norm by $O(m^2/g)$, using $\sum_j\|S_j\|\le O(1/R)$ as a loose bound. Terms of degrees two through $m$ have combined norm $O(g/(mR^2))=O(m^3/g)$, and degrees above $m$ have norm at most $O(g R^{-m-1})$.

Truncating after $m$ therefore changes $M_i(T)$ by
$$
 O(m^2/g+TgR^{-m-1}).
 \tag{2}
$$
The first error comes from rotating the measured operator in both occurrences in the trace, and the second from Duhamel's formula. Since $\log R=(\log W)/4-O(\log\log W)$, (2) is $o(W^{-1/8})$ throughout the window. This argument uses one block at a time. No simultaneous global diagonalization or assumption of a localized phase enters.

## 3. Exact local reduction and time averaging

In the retained interior only diagonal words and flips with the unique exceptional vector $\pm v$ from step 1 can survive. If no retained flip changes site $i$, its spin commutes with the truncated Hamiltonian. Otherwise $v$ touches $i$, with support $S$ of span at most $m+1$. Every retained word touching $S$ lies within distance $2m$ of $i$, hence inside $B$. Every word there flips $\pm v$ or is diagonal. Terms touching $S$ commute with all remaining terms taken outside this collection. Indeed the latter are diagonal on their common spectators, while crossing words and the unchanged exterior cannot reach these spectators. Thus one may discard the remaining terms for $Z_i(t)$.

For fixed spectator occupations there is just one coupled pair of configurations on $S$, with all others frozen. This follows because the nonzero entries of $v$ prescribe every initial and final bit of the flip. The diagonal splitting is $v\cdot b+k/2+O(m^3/g)$ and the off-diagonal entry has magnitude $O(m^3/g)$ unless the flip is a neighboring swap. In the former case step 1 bounds the transition probability by $O((m^3 W^{1/10}/g)^2)$ at **all** times, using the two-level formula. This is $o(W^{-1/8})$.

For a neighboring swap the bare coupling is $1/2$, with correction $O(m^3/g)$. The bare splitting up to sign is $d_j+(Z_{j-1}-Z_{j+2})/2$ on the spectator bits. Boundary swaps were excluded in step 1. For splitting $x$ and coupling magnitude $u$ the transition probability averaged over $[0,T]$ is
$$
 \frac{2u^2}{x^2+4u^2}
 \left(1-\frac{\sin(T\sqrt{x^2+4u^2})}{T\sqrt{x^2+4u^2}}\right).
$$
For $u$ close to $1/2$ the oscillating correction is uniformly $O(1/T)$, and the prefactor is uniformly Lipschitz in both parameters. No small shift is multiplied by the full observation time. Half of product inputs have opposite bits, and a swap then changes the $Z$ correlation by two. The four equiprobable spectator choices therefore give precisely $F(d_j)$ to error $O(1/T+m^3/g)$.

Every other bond incident on $i$ has $|d_j|\ge g$ and contributes at most $O(g^{-2})$ to the candidate loss. We have proved
$$
 \max_i\sup_T\left| M_i(T)-\max_{j:\ i\in\{j,j+1\}}F(d_j)\right|
       =O(W^{-1/8})
$$
on the good event, with empty maximum zero. The statement here about the other bonds uses the neighboring-swap case. If there is no such flip at $i$, both incident detunings are at least $g$ since every small-detuning incident swap survives at degree one.

## 4. Spatial law and interpretation

The density of each detuning is bounded by $1/(2W)$. The probability that any $F(d_j)$ lies within $C W^{-1/8}$ of $h$ is $O_h(LW^{-1-1/8})=o(1)$ by strict nonzero slope at $\pm a_h$. This proves (1). Two hits within distance two cost $O_h(L/W^2)$ in total by conditioning on shared fields. The single-bond probability is $a_h/W-a_h^2/(4W^2)$.

For a direct total variation estimate, partition the sites into groups of $\lfloor\sqrt W\rfloor$ consecutive sites and discard intergroup bonds. The cost in either law is $O_h(L/W^{3/2})$. Groups are now independent. Within a group of $r$ sites, the expected number of ordered distinct hit pairs is $O_h(r^2/W^2)$ in both laws. Thus the law differs by at most this order, up to constants, from one obtained by assigning each singleton its marginal mass and the rest to the empty pattern. Summing the errors over groups and replacing marginal probabilities costs $O_h(L/W^{3/2}+L/W^2)$. The claimed Poisson limit follows from the independent bond law by the binomial limit on disjoint intervals.

**Role of the mechanisms.** A microscopic coarse graining in this regime must reproduce both the factor of two in the defect count and the Ising-shifted intensity. Treating each large local memory loss as an independently growing thermal region fails this test. On lengths of order $W$, a competing mechanism that produces three consecutive sites above the same threshold with nonvanishing probability during these windows is excluded. Thermal regions below this diagnostic's sensitivity, much rarer seeds, and growth at later times or weaker disorder remain possible. This test gives no critical disorder or verdict on Berezinskii–Kosterlitz–Thouless scaling.

The problem and competing pictures are discussed in the [review](https://arxiv.org/abs/2403.07111), [resonance-flow analysis](https://arxiv.org/abs/2605.05445), [large-deviation study](https://arxiv.org/abs/2510.18545) and [isolated inclusion simulations](https://arxiv.org/abs/2506.04834). The method draws on the quasi-local conservation approach of [De Roeck et al.](https://arxiv.org/abs/2308.08462) and two-state resonance physics as in [Ghosh and Žnidarič](https://arxiv.org/abs/2112.12987). A related [PC-4546 research draft](https://github.com/fykuang02/PC-4546/tree/v1) treats one-cut number entropy on fixed polynomial windows. The additional steps here are a growing elimination order, simultaneous control of competing detunings and a spatial probability law for a different observable.

Run `python -I -B check.py` with NumPy and SciPy. The checks integrate the exact finite-system spectral formula for an isolated resonant exchange and for the fully interacting six-site chain, and test the radius and single-bond intensity. See `output.txt`. These finite examples test normalizations and do not establish the long-time window.
