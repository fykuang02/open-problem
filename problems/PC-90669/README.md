# PC-90669 · Strong-Ising bounds uniform in the quench time

For the infinite XXZ Néel quench of [#5252](https://github.com/OpenRSI-Foundation/physics-commons/issues/5252) use the Hamiltonian
$$
 H=\sum_i[(S_i^+S_{i+1}^-+S_i^-S_{i+1}^+)/2+
 \Delta(S_i^z S_{i+1}^z-1/4)] .
$$
Write $S_m(t)$ for the entropy in nats on $m$ consecutive sites. There are absolute constants $C,v,\Delta_0$ such that for $\Delta\ge\Delta_0$ and **all** times
$$
 S_m(t)\le\log 2+(m-1)h(d_\Delta+C/m),\qquad
 d_\Delta=\frac1{2\Delta^2}+\frac C{\Delta^3},                    \tag{1}
$$
where $h$ is binary entropy capped at $\log 2$ for arguments above $1/2$, and the argument is taken on the nonnegative axis. In addition
$$
 \limsup_{m\to\infty} S_m(t)\le 2 S_{\lceil v|t|\rceil+1}(t)+C.   \tag{2}
$$
In particular every Euler-scale subsequential entropy density at $t=\zeta m$ is bounded by
$$
 \min(1,2v\zeta)\,h(d_\Delta),\qquad
 h(d_\Delta)=\frac{2\log\Delta+\log2+1}{2\Delta^2}
               +O(\Delta^{-3}\log\Delta).
$$
The same envelope controls saturation (factor one) and growth per unit time (factor $2v$) using upper limits in the respective orders. There is no assumed relaxation or string hypothesis. These are upper bounds. Neither the limiting values nor the sharp quasiparticle rate of [Alba and Calabrese](https://arxiv.org/abs/1712.07529) are established.

The idea is to count defects **after an interval unitary**. Bare measured spin defects include virtual fluctuations even in low-energy states. The interval rotation subtracts these without changing the entropy, and the time-uniform coefficient follows from local energy alone. For context see the [quasiparticle proposal](https://arxiv.org/abs/1608.00614) and [Rényi growth analysis](https://arxiv.org/abs/2203.17264).

## 1. Energy constraint and interval rotation

Use first an even periodic ring with more sites than the interval. The initial state with spins alternating up and down is invariant under translation by one followed by global spin reversal. Each bond energy is related to its neighbor by this symmetry. Conservation gives the exact initial expectation $-\Delta/2$ per bond at all times. Set $\lambda=1/\Delta$. On the interval use
$$
 D=\tfrac12\sum_{i=1}^{m-1} Q_i,\qquad V=\sum_i V_i ,
$$
where $Q_i$ projects onto parallel adjacent spins and $V_i$ is the first term of the displayed Hamiltonian. The unrotated interval state has expectation zero for $D+\lambda V$.

In the computational basis with diagonal entries $D_x$, split $V=V_0+V_\perp$ by equal and unequal $D$ values of its two indices. Define $A_{yx}=V_{yx}/(D_y-D_x)$ when unequal and zero otherwise. This is anti-Hermitian, with $[A,D]=-V_\perp$. Each summand acts on at most four consecutive sites, since exchange changes only two exterior bonds. Nonzero energy denominators have modulus at least $1/2$. Thus all local norms are absolutely bounded. Taylor expansion gives
$$
 e^{\lambda A}(D+\lambda V)e^{-\lambda A}
 =D+\lambda V_0+\lambda^2 W+O(m\lambda^3),\qquad
 W=[A,(V+V_0)/2].                                               \tag{3}
$$
This is an operator norm remainder uniform in $m$. The integral remainders use the third nested commutator of $D$ and second of $V$ conjugated by unitaries. Each has $O(m)$ bounded nonzero terms by connected overlaps at fixed order.

Let $\sigma$ denote the interval state rotated by $e^{\lambda A}$ and write $d=m^{-1}\sum_i\operatorname{Tr}\sigma Q_i$. An exchange preserving $D$ needs at least one adjacent exterior defect for $m\ge3$. Each defect can enable at most two exchanges. Thus $\operatorname{Tr}\sigma V_0\ge-Cmd$, by bounding off-diagonal contributions by the average of the two diagonal probabilities.

For the second-order term,
$$
 \left|\operatorname{Tr}\sigma W+m/4\right|\le C(1+m\sqrt d).       \tag{4}
$$
To see this group by the bond of the summand of $A$. Each group has bounded norm and fixed range. On an alternating configuration far from the ends, a bond exchange creates two defects and has energy denominator one. The diagonal contribution to $[A,V]/2$ is $-1/4$ from undoing the same exchange, and $V_0$ annihilates the alternating configuration locally. No other exchange can undo the first. In a fixed larger neighborhood with a spare untouched site, projection onto its two alternating strings also kills the off-diagonal entry between them. Thus the projected group equals $-1/4$ times that projection. If the probability outside the projection is $e$, the expectation error is at most $C\sqrt e$ by Cauchy–Schwarz applied to the two cross blocks and the complement. The union bound gives $e$ at most the sum of local defect probabilities. Each bond is counted a bounded number of times. Summing by Cauchy–Schwarz and allowing $O(1)$ end groups proves (4).

Taking the expectation in (3) now gives
$$
 (1/2-C\lambda)d\le\lambda^2(1/4+C\sqrt d+C/m)+C\lambda^3.
$$
First use $d\le1$ to deduce $d=O(\lambda^2)$, then substitute to obtain $d\le\lambda^2/2+C\lambda^3+C\lambda^2/m$. Dephase $\sigma$ in the computational basis. The first spin and the parallel-bond indicators determine the string, so subadditivity and concavity give (1) after passing from $m$ to $m-1$ in the mean and enlarging $C$ for short intervals. This argument is independent of the exterior state.

## 2. From a density bound to a rate bound

We include the locality argument because the elementary bound using all interaction norms would grow with $\Delta$. Put the commuting diagonal part of $H$ into the interaction picture. Every rotated $V_i(s)$ is supported on at most four consecutive sites and has norm at most $1/2$, uniformly even for large $\Delta$. The final diagonal unitary enlarges the support of any observable by at most one site on each side.

Here is the needed propagation estimate. In the dynamics with the bounded, time-dependent terms $V_i(s)$, deleting a bounded number of terms a distance $r$ from the support of a norm-one observable changes its evolved operator by at most $C\exp(C|t|-c r)$, independently of the size of that support. Indeed the Duhamel difference integrates commutators of the deleted local terms with the observable evolved from the terminal time. For a fixed probe $B$ (possibly on many sites), the commutator supremum over norm-one operators on a small set $X$ obeys the initial bound $2\|B\|{\bf1}_{X\cap{\rm supp} B\ne\varnothing}$ plus
$$
 2\sum_{Z\cap X\ne\varnothing}\int_0^{|t|}\|V_Z(s)\|\,C_B(Z,s)\,ds .
$$
Here $C_B$ is the same commutator supremum. This follows by differentiating the commutator, using Jacobi and removing its homogeneous commutator evolution by a unitary. Either time orientation is allowed with the same norm bounds. Iteration from a local deleted term counts overlapping chains of four-site terms with bounded branching. To reach $B$ takes at least $r/4-O(1)$ steps. The series is bounded by the tail of $\sum_k(C|t|)^k/k!$, hence the stated exponential estimate after integration.

Let $A$ be the interval and $F_r$ both exterior portions at distance at least $r$. On large finite rings cut twice midway through the separating buffers. Omit the interaction-picture terms crossing those cuts and the corresponding diagonal bonds at the final step. The remaining dynamics factors, so a product input gives independent $A,F_r$. For tests on $A\cup F_r$ the omitted final diagonal bonds have no effect and all other diagonal terms enlarge the test by at most one. The preceding estimate, trace duality and comparison of marginals thus give
$$
 \|\rho_{A F_r}-\rho_A\otimes\rho_{F_r}\|_1
 \le C e^{C|t|-cr}.
$$
This holds also when the two exterior fronts meet, stopping at the last nonempty shell, and constants cover short buffers.

For any integer $R\ge1$, expand $I(A:F_{R+1})$ from the farthest shells inwards. Each increment is $I(A:F_r\setminus F_{r+1}\mid F_{r+1})$. Its shell has dimension at most four. In the product comparison state the increment vanishes. By [Winter's conditional entropy continuity bound, Lemma 2](https://arxiv.org/abs/1507.07775), applied to the shell conditioned on the farther sites with or without $A$, the increment is at most $C\min(1,\exp((C|t|-cr)/2))$. Here one may use the elementary binary entropy bound $O(\sqrt\epsilon)$ at trace distance $\epsilon$. Summing gives a uniform constant if $R=\lceil v|t|\rceil+1$ with $v$ large enough.

Purity of the entire ring gives $2S(A)=I(A:A^c)$. Adjoining the two near buffers of length $R$ increases mutual information by at most twice their joint entropy, at most $4S_R(t)$ by subadditivity and the spin-flip translation symmetry. Let the ring grow first at fixed $m,t$, using finite-time local convergence from the same commutator argument. This proves (2), in fact also its bound for each finite $m$.

## Checks

Run `python -I -B -X utf8 check.py` with SymPy. It checks the generator, the row bound for resonant exchanges and the vacuum block of (3) on five through seven sites, including the different end denominators. The extra untouched site matters for eliminating off-diagonal terms. The asymptotic bounds use the proof above.
