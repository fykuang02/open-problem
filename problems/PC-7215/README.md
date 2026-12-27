# PC-7215 · Size-uniform photon bounds with exact Kerr dynamics

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007215/). **Partial result.** For the coherently driven microscopic chain I obtain Poisson bounds on every local factorial moment, for arbitrary Kerr strength. With bounded controls and extensive squared pump norm the total stationary population is of order volume. I also derive a second-moment bound for a different model with *bare* parametric pairing and nonzero Kerr interaction, subject to a regularity assumption.

## Which population?

Use Eqs. (1)–(2) of [the driven Bose-Hubbard study](https://arxiv.org/abs/2411.08965). Its hopping has a phase, but the bare hopping matrix is Hermitian. Amplification in a fluctuation model around a pumped background must be distinguished from the absolute photon count of that background plus fluctuations. On a finite graph write

$$
H=a^\dagger h a+\sum_i U_i n_i^2+ a^\dagger f+ f^\dagger a,\qquad
{\cal L}^*O=i[H,O]+\kappa\sum_i(a_i^\dagger O a_i-\{n_i,O\}/2)
$$

with real Kerr coefficients, site detunings in $h$, edges including all nonzero off-diagonal couplings, and $\kappa>0$. No Gaussian closure is made. For any site $o$ set

$$
w_j=e^{-b\,{\rm dist}(j,o)},\quad W={\rm diag}(w_j),\quad
J_*=\max_i\sum_{j\ne i}|h_{ij}|,\quad c=2J_*\sinh(b/2)<\kappa,\quad
C_o=\frac{4\sum_j w_j |f_j|^2}{(\kappa-c)^2}.
$$

Work on the connected component of interest. For every stationary state, integer $k\ge1$ and $u\ge0$,

$$
\left\langle n_o^{\underline{k}}\right\rangle\le C_o^k,\qquad
\left\langle (1+u)^{n_o}\right\rangle\le \exp(u C_o).
$$

Here the underline means a falling factorial. In particular, for uniformly bounded pumps, bounded hopping row sums and polynomial ball growth uniform in the array, the right hand side is size independent for fixed small $b>0$. The result covers rings, open chains and regular planar patches, including a pump shaped at the ends. A pump of bounded total power far from $o$ gives an exponentially small upper bound in the distance to its support.

## Stationarity and proof

At fixed finite volume first test stationarity on the projection onto total number at most $m$. Loss injects probability at rate $\kappa(m+1)p_{m+1}$, where $p_l$ is the total-number probability. Only the drive connects the boundary sectors coherently. Its current is bounded by $2\|f\|_2\sqrt{(m+1)p_m p_{m+1}}$ by positivity of the two-sector block and the norm of a normalized creation operator from sector $m$. Thus

$$
(m+1)p_{m+1}\le 4\kappa^{-2}\|f\|_2^2 p_m.
$$

This justifies all polynomial tests below by truncation. It also gives existence in the stationary matrix-element sense. Compress to total number at most $M$ with the lowering jumps and compressed Hamiltonian. Finite-dimensional time averages have stationary limit points. The same bounds for $m<M$ give tightness uniformly in $M$, so a diagonal subsequence gives a positive trace-one solution of each finite matrix-element equation. The rapidly decreasing tail makes the generator terms trace class.

Use the unnormalized positive $k$-body normal density with entries formed by $k$ creations and $k$ annihilations. Its contraction with $W^{\otimes k}$ is

$$
F_k=\sum_{i_1,\ldots,i_k}\left(\prod_r w_{i_r}\right)
\left\langle A_I^\dagger A_I\right\rangle,\qquad
A_I=a_{i_k}\cdots a_{i_1},\qquad F_0=1.
$$

Each summand is diagonal in occupation and hence has zero Kerr commutator. The loss term is $-k\kappa F_k$ by normal ordering. Hopping differentiates each tensor slot once, replacing $W$ there with $i[h,W]$. The absolute row sums of $W^{-1/2}i[h,W]W^{-1/2}$ are bounded by $c$, since weights on an edge differ by a factor at most $e^b$. Contracting the resulting form inequalities against the positive density bounds this current by $kc F_k$ in magnitude.

For the drive, one annihilation is replaced by a scalar of modulus $|f_j|$, and there is a conjugate term. Apply Cauchy-Schwarz to the arrays $A_I$ and $f_j A_{I\setminus j}$ in the weighted state inner product, deleting one specified slot. Their squared norms are $F_k$ and $(f^\dagger W f)F_{k-1}$. Hence
$$
k(\kappa-c) F_k\le 2k\sqrt{F_k (f^\dagger W f) F_{k-1}}.
$$
Iteration, keeping just the all-$o$ term, and the nonnegative binomial expansion prove the claims.

For $b=0$ the first-moment argument bounds total population by $4\|f\|_2^2/\kappa^2$. Conversely assume bounded $|U_i|$, detunings and the uniform local bounds above. Stationarity of $a_i$ gives
$$
f_i=-(h\langle a\rangle)_i+i\kappa\langle a_i\rangle/2
-U_i\langle (2n_i+1)a_i\rangle .
$$
The last expectation squared in modulus is at most $\langle(2n_i+1)^2\rangle\langle n_i\rangle$. Taking the vector norm gives $\|f\|_2^2\le C\sum_i\langle n_i\rangle$ with a size-independent constant. This proves two-sided scaling at fixed bounded controls, including when $|U|$ is comparable to $\kappa$.

## Bare pairing

For the pairing setting motivated by [the bosonic Kitaev chain](https://arxiv.org/abs/2609.29082), allow **any** Hermitian quadratic bonds, including anomalous ones, plus linear and quadratic onsite terms. Keep uniform single-photon loss, bounded coefficients, bounded graph degree and uniform polynomial growth. Assume $U_i=U\ne0$. For this extension assume a stationary state admitting polynomial generator tests through degree four (e.g. finite moments of all orders in finite volume). Then $\sup_o\langle n_o^2\rangle$ is bounded independently of size, even for arbitrarily strong fixed pairing.

To see this, decompose $H=\sum_X H_X$ into site and bond terms, assigning Kerr only to sites. Test with $H_w=\sum_X w_X H_X$ where $w_X$ is the average of the endpoint weights, and put $S_r=\sum_i w_i\langle(n_i+1)^r\rangle$. The loss acting on $n_i^2$ yields $\kappa(-2n_i^2+n_i)$, and on all other terms yields contributions bounded in expectation by $C S_1$. In the Hamiltonian derivative each unordered overlapping pair contributes $i(w_Y-w_X)[H_X,H_Y]$. For $0<b\le1$ the weight difference is at most a constant times $b w_j$ for any site $j$ in the union. A commutator of two degree-at-most-two terms has degree at most two. A Kerr commutator with a bond has degree at most four and coefficient bounded by a constant times $|U|$. For clarity, each monomial of degree at most $2r$ has absolute expectation at most a constant times the sum of $\langle(n_j+1)^r\rangle$ on its support. Split the word into two halves and use Cauchy-Schwarz and the occupation-basis matrix elements of each half. Bounded incidence therefore gives
$$
2\kappa |U| S_2\le C_1 S_1+C_2 b |U| S_2.
$$
The constants can be taken independent of $b$ and volume, absorbing the lower-degree terms from changing $n^2$ to $(n+1)^2$. Choose $b$ small, and use $S_1^2\le S_0 S_2$ with $S_0$ uniformly bounded. This proves the extension. The bound need not stay finite as $U\to0$.

Neither bound controls a differential gain, a Liouvillian gap, the existence of distinct phases or critical exponents. Additional nonlocal gain and dissipative hopping channels require separate analysis.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
