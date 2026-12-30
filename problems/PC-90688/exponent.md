# The logarithmic energy exponent from annulus prediction

Assume either [set of spin inputs](transfer.md) or its [averaged-collar variant](collar.md). With the corresponding compact prediction operator $T$, the logarithmic energy exponent exists. More precisely there is $E\in[1,2]$ such that
$$
 h(r)=r^{-2E+o(1)},\qquad
 2^{-E}=|\lambda|\quad\text{for a nonzero eigenvalue $\lambda$ of $T$}.
$$
This is an implication of the stated spin inputs. The existence conclusion is also claimed by [Goel, Proposition 3.6](https://hexagonmath.org/pdf/2612.03280v2#page=10) under the preprint construction of the critical theory. We do not assert priority for existence. No identification of $E$ as the *smallest* nontrivial even conformal dimension is needed here.

The sequence of projection norms $a_j$ in either proof satisfies
$$
 c 2^{-2j}\le a_j\le C\sqrt{h(2^j)}\le C'2^{-j}
$$
by the transfer argument and Lebowitz. Also $\sqrt{h(2^j)}\le C a_j$. In the sharp-shell proof this follows from $\sqrt{h(2^j)}\le a_{j-1}$ and (5) there. In the averaged proof use the two-ball estimate at radii $t 2^{j-2}$, $1\le t\le3/2$, and monotonicity to give $\sqrt{h(2^j)}\le a_{j-2}$, then (5).

Define
$$
 E=\inf\{D\in\mathbb R:\sup_{j\ge3} 2^{Dj}a_j=\infty\}.
$$
The bounds give $1\le E\le2$. For every $D<E$, the weighted norms are bounded, and so $\liminf_j -j^{-1}\log_2 a_j\ge E$. For every $D>E$ avoiding the spectral moduli in the sense that $2^{-D}\notin\{|\lambda|:\lambda\in\operatorname{spec}(T)\}$, there are infinitely many records of $2^{Dj}a_j$. The argument of [§3](transfer.md#3-a-bound-on-the-gaps-between-records) uses only this fact, monotonicity of $a_j$, the compactness at records and the spectral gap about $2^{-D}$. Therefore it gives (5) there at this $D$, proving $\limsup_j-j^{-1}\log_2 a_j\le D$. Sending $D$ down to $E$ proves the assertion for $a_j$ and hence for $h$ by monotonicity between dyadic radii. By [the bond comparison](directions.md) the same exponent holds for all individual bonds uniformly in orientation and direction.

Suppose $2^{-E}$ were absent from the spectral moduli. Choose $\eta>0$ with no moduli in $[2^{-(E+\eta)},2^{-(E-\eta)}]$ by compactness. Set $D=E+\eta/2$. At every limiting record orbit, the initial vector of norm one lies in the finite-dimensional space of spectral values larger in modulus than $2^{-(E-\eta)}$, by the same projection argument. In particular that space is nonzero. The spectral radius formula on its inverse gives a fixed integer $L$ for which
$$
 \|T^L u_0\|>2\cdot2^{-(E-\eta/2)L}
$$
uniformly over these initial vectors. Thus at every sufficiently large record $j$ we have $a_{j+L}\ge2^{-(E-\eta/2)L}a_j$. Starting at any such record, take the next record to be the **latest maximum** of $b_i=2^{Di}a_i$ up to index $j+L$. Its index $j'$ satisfies $j<j'\le j+L$ and
$$
 b_{j'}\ge b_{j+L}\ge 2^{(D-E+\eta/2)L}b_j
                 \ge 2^{(D-E+\eta/2)(j'-j)} b_j .
$$
Iteration contradicts the already proved logarithmic exponent of $a_j$. This proves the spectral assertion. No diagonalizability, simplicity, sign of an eigenvalue or stationarity at a finite scale was assumed.


## Uniform estimates between any two scales

We include the argument from [the independent review, §7](REFEREE.md). For every $\eta>0$ there are positive $c_\eta,C_\eta$ such that for all sufficiently large integers $R\ge s$,
$$
 c_\eta(R/s)^{-2E-\eta}\le h(R)/h(s)
              \le C_\eta(R/s)^{-2E+\eta}.                      \tag{8}
$$
This does not follow just by dividing two logarithmic asymptotics, since the errors in those asymptotics may be large compared to $\log(R/s)$.

Set $\rho=2^{-E}$ and choose $0<q_-<\rho<q_+<1$ avoiding the spectral moduli of $T$. For $q_-$, the weighted norms $q_-^{-j}a_j$ tend to infinity, so [the record argument](transfer.md#3-a-bound-on-the-gaps-between-records) gives
$a_j\ge c q_-^{j-i} a_i$ for all $j\ge i$.

For $q=q_+$ the numbers $b_j=a_j q^{-j}$ tend to zero. If their ratios $b_j/b_i$ for $j\ge i$ were unbounded, choose such ratios tending to infinity and replace each $j$ by a maximizer on the entire tail starting at $i$. Since $a_j\le a_i$, $b_j/b_i\le q^{-(j-i)}$, so $j-i\to\infty$. For every fixed integer $t$, eventually $b_{j+t}\le b_j$. The sequence $f_{j+t}/a_j$ then has norm at most $q^t$. This applies at the preceding shift as well, so either compactness proof gives a two-sided orbit $u_{t+1}=Tu_t$ with $\|u_0\|=1$ and $\|u_t\|\le q^t$ for all integers $t$. The spectral projection onto moduli below $q$ kills $u_0$ by the backward bound, exactly as in the record argument. On the complementary finite-dimensional space, the inverse powers have norm at most $C(q+\delta)^{-m}$ for some $\delta>0$. The forward bound implies $\|u_0\|\le C(q/(q+\delta))^m\to0$, a contradiction. Hence $a_j\le C q_+^{j-i}a_i$. Taking $q_\pm$ arbitrarily close to $\rho$ and using monotonicity and $a_j\asymp\sqrt{h(2^j)}$ proves (8).

By [the comparison in arbitrary directions](directions.md), any two individual bonds at distance $s$ have covariance uniformly comparable to $h(s)$. Also $M(s)\asymp \sqrt{h(s)}$ by the two-ball estimate, (8) and [the exterior estimate](transfer.md). Thus the energy part of (P) allows any $D>E$ with a bounded constant. In applying the forest estimate one should still choose $2<D<5/2$.

Finally, $L=\lim_j s_{2^{j+1}}/s_{2^j}$ exists by the spin inputs, so $g(r)=r^{-p+o(1)}$ with $p=6-2\log_2 L\in[1,2]$ by dyadic multiplication and $s_r\asymp r^3\sqrt{g(r)}$. Equations (1)–(2) of [the bubble note](bubble.md) and $h\lesssim g^2$ yield $p\le E\le\max(p,3-p)$.
