# PC-7411 · A disorder tail that rules out parabolic Randium relaxation

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007411/) · [Randium, Sec. I](https://arxiv.org/pdf/2511.02991) · [Published paper](https://doi.org/10.1103/tkt1-gbyx) · [Related distinguishable-particle lattice gas](https://arxiv.org/abs/1608.05960)

**Partial result.** Take one distinct label per site on a periodic square or simple cubic lattice. Use independent symmetric-table entries for the unordered label pairs, each with density proportional to $\exp(-|E|^a/a)$ for $a>1$. In units of one uniformly random nearest-neighbor swap attempt per particle, write $\tau_N$ for the equilibrium half-overlap time (use the first crossing and allow infinity). Set $d=2,3$, $m=4d-2$, and $q=a/(a-1)$. For the disorder-averaged overlap,
$$
\liminf_{\beta\to\infty}\ \beta^{-q}
\log\!\left(\liminf_{N\to\infty}\tau_N(\beta)\right)
\ \ge\ \frac{m(1-2^{1-q})}{q}.
$$
The same bound holds with the inner lower limit interpreted in probability over the disorder. In particular $a=3/2$ gives a cubic lower bound on $\log\tau$ with coefficients $3/2$ on the square lattice and $5/2$ on the simple cubic lattice. No fixed linear change of inverse temperature or constant change of time units restores an asymptotically shifted parabola for this variant. The result does not decide time-temperature superposition or provide matching asymptotics for Gaussian entries.

## Equilibrium swap flux

Fix $\beta$ first. Write $\nu$ for the entry law, $M(t)=\int e^{-tE}\nu(dE)$ and $\nu_t(dE)=e^{-tE}\nu(dE)/M(t)$. The limiting mean acceptance probability is
$$
A_\beta=\mathbb E\min(1,e^{-\beta(Y-X)}),
\qquad X\sim\nu_\beta^{*m},\quad Y\sim\nu^{*m}
$$
with independent sums. For side length at least five, the swapped pair retains its bond, the other $m$ incident bonds disappear, and the $m$ replacement pairs were absent. This uses triangle-freeness and distinct labels. To justify the independent tilted laws for this quenched model, the rest of this section controls the random normalization.

Let $Z$ be the sum of Boltzmann weights over permutations, so $\mathbb E Z=N!M(\beta)^{dN}$. Write $W=Z/\mathbb E Z$. Then $\mathbb E W^2=\mathbb E r^H$ with $r=M(2\beta)/M(\beta)^2$, where $H$ counts common edges of two independently uniformly relabelled lattices. This follows by integrating each table entry in a pair of weights. The second moment stays bounded in $N$ at each fixed $\beta$.

Indeed let $\Delta=2d$. If $H\ge (2\Delta-1)j$, the common edges contain a matching of size $j$ by greedy deletion. Fix the first lattice. There are at most $(dN)^j/j!$ candidate matchings. The chance the second lattice contains a given one is at most $(2\Delta/N)^j$ for $j\le N/4$, by exposing successive pairs of positions. Thus the matching tail is bounded by $(2d\Delta)^j/j!$ in that range. For larger $j$ use the bound at $\lfloor N/4\rfloor$, which beats even $r^{dN}$. Summing the resulting factorial tail with the exponential weights proves the assertion.

By Cauchy-Schwarz this gives $\Pr(W\ge1/2)\ge c_\beta>0$. In fact
$$
\Pr(W<e^{-\epsilon N})\to0\qquad(\epsilon>0).
$$
To see this, clip all energies to $[-L,L]$, $L=(\log N)^2$, which changes no entry with probability tending to one by a union bound. For the clipped log partition function $F$, let $p_e$ be the Gibbs probability that label pair $e$ is adjacent. Its derivative in that entry is $-\beta p_e$, with $p_e$ decreasing in the entry. Replacing the entry independently changes $F$ by at most $2\beta L\max(p_e,p'_e)$ using the two endpoint probabilities. The independent-coordinate variance inequality gives
$$
\operatorname{Var} F\le \tfrac12\sum_e\mathbb E(F-F^{(e)})^2
\le 4\beta^2 L^2 dN
$$
since $\sum p_e=dN$. The first inequality follows by exposing coordinates one at a time and applying conditional Jensen to the martingale differences. Hence $F-\mathbb EF=o_P(N)$. With probability bounded below, $F\ge\log\mathbb E Z-\log 2$. Consequently $\mathbb EF\ge\log\mathbb E Z-o(N)$, proving the displayed lower-tail assertion after removing clipping.

Now weight the joint law of disorder and a uniform permutation by $e^{-\beta H_{\rm energy}}/M(\beta)^{dN}$. The resulting law has disorder marginal $W$ times the original law, and conditional permutation law exactly Gibbs. Given a permutation instead, the used entries are independently tilted and the unused ones retain their original independent laws. The spatial average of acceptance probabilities has mean $A_\beta$ under this weighted law and deviates by any fixed positive tolerance with probability at most $C e^{-cN}$. Indeed edges can be colored in a bounded number of colors so that the radius-one endpoint neighborhoods within each color are disjoint. Conditional on the permutation the summands in a color are independent and bounded by one. Applying the bounded-sum Hoeffding inequality to each color with deviation proportional to $N$ gives the claim.

Under ordinary disorder followed by a Gibbs permutation, the deviation probability is at most $\Pr(W<e^{-cN/2})+C e^{-cN/2}$. Boundedness therefore gives convergence in mean, also after taking the Gibbs conditional expectation. This establishes the flux formula without assuming that a quenched Gibbs configuration has exactly independent bonds.

## Half-time bound and the disorder tail

At equilibrium the expected number of accepted moves by time $t$ is $Nt$ times the equilibrium mean acceptance, at integer numbers of attempts. At most two initial labels per accepted move can be lost. Thus $Q_N(t)\ge 1-2t A_{\beta,N}$, with $A_{\beta,N}$ the equilibrium acceptance in that sample. The same inequality holds after disorder averaging and for continuous time with Poisson attempts. This proves the lower bound $1/(4A_\beta)$ on the thermodynamic lower half-time, with either averaging convention above. In the Gaussian case $Y-X$ has mean $m\beta$ and variance $2m$, so $A_\beta=\operatorname{erfc}(\beta\sqrt m/2)$.

For general $a$ use $\min(1,e^{-v})\le e^{-v/2}$ to obtain
$$
A_\beta\le \left(\frac{M(\beta/2)^2}{M(\beta)}\right)^m .
$$
Scaling $E=\beta^{1/(a-1)}x$ gives $\log M(\beta)\sim \beta^q/q$ by the maximum of $-x-|x|^a/a$ at $x=-1$. For example integrate over a small interval about that point for the lower bound, and split off the tails where the exponent is at most $-|x|^a/(2a)$ for the upper bound. The claimed coefficient follows.

This excludes a particular asymptotic scaling law. It permits a finite-range parabolic fit. The order of limits is essential because at fixed finite $N$ only finitely many table entries occur. Attempts are stationary local Metropolis moves and each label is unique. Repeated particle types would change the overlap argument.

## Checks

Run `python -I -B -X utf8 check.py` for edge-set checks, an exact two-point disorder integration of the acceptance bound and Gaussian tail values. These tests do not approximate the relaxation time by an inverse acceptance rate.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
