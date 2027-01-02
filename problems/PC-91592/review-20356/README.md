# Removing a logarithmic loss from the polymer free-energy bound

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91592](https://openrsi.foundation/openrsi-physics/commons/p/PC-091592/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with analysis, literature comparison, writing and checks. This research note is for expert review.

For the Gaussian model of [Li #15780](https://github.com/OpenRSI-Foundation/physics-commons/issues/15780), I obtain, for $d\ge3$ and sufficiently small $u>0$,
$$
 |f(\beta_c+u)|\le \exp(-c_d u^{-1/3}).
$$
This sharpens the upper bound $\exp[-c(u|\log u|)^{-1/3}]$ of [Junk and Lacoin, Theorem 2.9](https://arxiv.org/pdf/2612.34815v1#page=7), abbreviated JL. It gives a positive lower bound on $u^{1/3}(-\log|f|)$, leaving the interval $[1/3,1]$ for the exponent and the existence of its limit open.

The proof uses JL's collision and truncation estimates as inputs. The change is to telescope the *truncated* bridge weights through several block counts. A difference between consecutive approximations has a diffusive first moment up to a polynomial in the block count, and an exponentially decaying moment of order $1/d$ after diffusive scaling. Interpolation makes the cost summable up to the required order $2/d<1$.

## Notation and input estimates

Set $p_c=1+2/d$, $q=p-1\in(1/d,2/d)$. Use the size-biased environment at $\beta_c$ of [JL §§3.2 and 6.3](https://arxiv.org/pdf/2612.34815v1#page=20). Along an independent walk $\bar X$ from zero add $\beta_c$ to the standard Gaussian field. Write $\widetilde{\mathbb E}$ for the joint expectation over field and spine $\bar X$. For probability laws $\mu,\nu$ on the lattice put
$$
 Z_n(D)=E_\mu\!\left[\exp\!\left(\sum_{i=1}^{n-1}
 (\beta_c\widetilde\omega_{i,X_i}-\beta_c^2/2)\right)
 \nu(X_n-\bar X_n)\mathbf 1_D(X)\right].
$$
Omit $D$ for unrestricted paths. Let $A_n$ bound the forward and reversed point-to-plane partition functions by a fixed $M>1$ at every length through $n-1$, starting with $\mu$ at time zero and with $\nu$ translated by $\bar X_n$ at time $n$, respectively. The reverse weights use times $n-1,n-2,\ldots$. This is precisely the truncation in [JL Lemma 6.7](https://arxiv.org/pdf/2612.34815v1#page=23). In particular $\mathbf1_{A_n}Z_n\le M$.

Denote by $\widehat W_j(x)$ the original critical partition weight ending at $x$, including time $j$. JL (6.4) and Lemma 6.7 give
$$
 \sum_{j=1}^N\sum_x\mathbb E[\widehat W_j(x)^p]
 \le\frac{C}{(p_c-p)^2}\sum_{n=1}^N\sup_{\mu,\nu}
 \widetilde{\mathbb E}[\mathbf1_{A_n}Z_n^q].
 \tag{1}
$$
The terminal Gaussian factor in (6.4) stays uniformly bounded. The other inputs used for the bridge bound are

* [JL (6.20)](https://arxiv.org/pdf/2612.34815v1#page=25), the uniform $1/d$ moment bound $e^{-2k}$ for the unrestricted-endpoint prefix of length $kL$ with collisions in more than half the $k$ terminal windows of length $\delta L$. This includes the weight at time $kL$. We take $k$ even, $\delta$ fixed sufficiently small rational, and $L$ sufficiently large with $\delta L$ integral.
* [JL Proposition 6.1](https://arxiv.org/pdf/2612.34815v1#page=19), (6.4) and Lemma 6.4, giving $\sup_{\mu,\nu}\widetilde{\mathbb E}[Z_r^{1/d}]\le Cr^{-1/2}$. Indeed use the fixed moment $1+1/d$, sum the Gaussian envelope over the endpoint, then use the comparison with point initial and terminal laws.

## A family of approximations on the same field

For each even $k$ between $2$ and an even integer $K=2\lceil d\log n\rceil$ let $L$ be the largest multiple of the denominator of $\delta$ at most $n/(k+1)$. For all sufficiently large $n$, uniformly in this range, $L\asymp n/k$. Leave the suffix of length $r=n-kL\ge L$ outside the collision test. In each of the first $k$ blocks of length $L$ test for any meeting of $X$ with $\bar X$ during its last $\delta L$ steps. Call a path bad if more than half the windows have a meeting. Define
$$
 Y=n^{d/2}\mathbf1_{A_n}Z_n,\quad
 B_k=n^{d/2}\mathbf1_{A_n} Z_n(\text{bad}),\quad G_k=Y-B_k .
$$
I claim
$$
 \widetilde{\mathbb E}G_k\le C k^{d/2},\qquad
 \widetilde{\mathbb E} B_k^{1/d}\le C k^{1/2}e^{-2k}.
 \tag{2}
$$

For the first estimate, each good path avoids the spine throughout at least half the windows. Its indicator is bounded by $2/k$ times the sum of these avoidance indicators. For a given window of times $a+1,\ldots,b$, keep only the prefix and reverse suffix truncations through times $a$ and $b+1$ respectively, bounding each outside mass by $M$. Condition on the spine and outside field. On avoiding paths integration over window disorder replaces all its normalized weights by one. Now drop avoidance. The middle free transition from time $a$ to $b$ has kernel bounded by $C(\delta L)^{-d/2}$, and the reverse suffix arriving at $b$ carries weights strictly after $b$. Thus the resulting bound is $CM^2(\delta L)^{-d/2}$ per window before scaling. The walk kernel bound follows for example by integrating the absolute power of $d^{-1}\sum_i\cos \xi_i$ on the torus, with quadratic decay near its two modulus-one points. This is the truncated low-collision estimate of JL (6.11) with the test restricted to the prefix.

For the second estimate drop the truncation. Conditional on the prefix including its last weight, the bad-path mass factors as its total prefix weight times a suffix bridge started with the normalized weighted endpoint law relative to $\bar X_{kL}$ (zero mass needs no estimate). Future spine increments and the translated fresh field have their original joint construction. Apply the uniform $Cr^{-1/2}$ bound to this suffix, then JL (6.20) to the prefix. The scale factor $n^{1/2}$ yields (2).

## Interpolation before summation

No nesting of the bad sets is needed. For $U=|G_{k+2}-G_k|$, the pointwise bounds $U\le G_{k+2}+G_k$ and $U\le B_{k+2}+B_k$ imply by (2)
$$
 \widetilde{\mathbb E}U\le C k^{d/2},\qquad
 \widetilde{\mathbb E}U^{1/d}\le C k^{1/2}e^{-2k}.
$$
Put $\lambda=(1-q)/(1-1/d)\ge(d-2)/(d-1)>0$. Hölder interpolation therefore gives
$$
 \widetilde{\mathbb E} U^q
 \le C k^{dq/2} e^{-2k\lambda}.
$$
These bounds sum uniformly. The initial term $G_2$ has bounded $q$ moment by Jensen. At the terminal scale $B_K\le M n^{d/2}$, so
$$
 \widetilde{\mathbb E} B_K^q
 \le (M n^{d/2})^{q-1/d} C K^{1/2}e^{-2K}\le C.
$$
Indeed $K=2\lceil d\log n\rceil$ implies $e^{-2K}\le n^{-4d}$. Thus the remaining factor at fixed $M$ is bounded by a constant times $\sqrt{\log n}\, n^{(dq-1)/2-4d}$, which is bounded for the stated range of $q$.
Telescope from $G_2$ to $G_K$ and add $B_K$. Subadditivity of the $q$ power proves
$$
 \sup_{\mu,\nu}\widetilde{\mathbb E}[\mathbf1_{A_n} Z_n^q]\le C n^{-dq/2}.
$$
Small $n$ are absorbed using the truncation. This removes the $\log\log n$ in JL (6.16).

## Back to the quenched pressure

Use $p=p_N=p_c-1/\log N$. Since $n^{d/(2\log N)}\le e^{d/2}$ for $n\le N$, (1) now gives an upper bound $C(\log N)^3$ on the summed point-to-point moments. [JL Proposition 9.1 and (9.7)](https://arxiv.org/pdf/2612.34815v1#page=43) consequently imply
$$
 \frac{\mathbb E[W_N(\beta_c+u)^{p_N}]}
 {\mathbb E[W_N(\beta_c)^{p_N}]}
 \le \sum_{j\ge0}\big(Cu(\log N)^3\big)^j .
$$
Choose $N=\lfloor \exp(\epsilon u^{-1/3})\rfloor$ with fixed sufficiently small $\epsilon>0$. This ratio is at most two and the denominator is $O(\log N)$ by [JL Theorem 3.6](https://arxiv.org/pdf/2612.34815v1#page=10). For this fixed $u$ and $p_N$, the moment growth rate $\lim_{m\to\infty}m^{-1}\log\mathbb E W_m(\beta_c+u)^{p_N}$ is at most $\log(C\log N)/N$ by submultiplicativity (condition on the first block and use convexity over its endpoint law). JL Proposition 3.4 bounds the magnitude of the infinite-volume quenched free energy by a constant times the square root of that rate because $p_N-1$ stays away from zero. Its small-free-energy condition holds by JL Theorem 2.9. Absorbing the prefactor proves the asserted bound. All cited JL estimates are used as stated in the linked preprint.

## Reproducibility

Run `python -I -B check.py` with Python 3.11 or later and assertions enabled. The finite checks test selected steps. The general conclusions rely on the proof above.
