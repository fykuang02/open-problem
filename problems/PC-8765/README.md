# PC-8765 · The second-order axial time constant near a deterministic law

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008765/) · [Auffinger, Damron and Hanson, Question 1](https://arxiv.org/pdf/1511.03262) · [Martin on directed boundary asymptotics](https://doi.org/10.1214/009117904000000838) · [Brownian directed shape, pp. 1–2](https://arxiv.org/pdf/1811.01894)

**Partial result.** In the ordinary undirected square lattice put independent edge times $1-\epsilon X$, where $\mathbb E X=0$, $\mathbb E X^2=1$ and $|X|\le B$ with fixed finite $B$. For instance take fair signs. As $\epsilon\downarrow0$ the axial time constant satisfies
$$
 \mu_\epsilon(e_1)=1-\kappa\epsilon^2+o(\epsilon^2).
 \tag{1}
$$
Here $1\le\kappa<\infty$ is universal. I give converging two-sided bounds using a Brownian variational problem in which **both** upward and downward row switches are allowed, and a separate finite-sum enclosure for fair signs at each fixed rational $0<\epsilon<1$. These are perturbative and approximation results. I do not have a closed-form value at any fixed nonzero disorder as sought in the question.

## 1. Deterministic reduction using first crossings

For $c>0$ define $H_{m,c}(i,j)$ by optimizing over rows $y_1,\ldots,y_m\in\mathbb Z$,
$$
 H_{m,c}(i,j)=
 \max\left\{\epsilon\sum_{k=1}^m X_{k,y_k}
       -c\sum_{k=0}^m|y_{k+1}-y_k|\right\},\qquad
 y_0=i,\quad y_{m+1}=j .
$$
Here $X_{k,y}$ belongs to the horizontal edge crossing from column $k-1$ to $k$ at height $y$. Bounded rewards ensure a finite search for fixed endpoints. Write $H_{m,c}=H_{m,c}(0,0)$. Then for the undirected time $T_m$ to $(m,0)$,
$$
 H_{m,1+\epsilon B}\le m-T_m\le H_{m,1-\epsilon B}.
 \tag{2}
$$
For the first inequality follow the indicated rows, using monotone vertical segments at the columns. Conversely, from an arbitrary path record only its first rightward crossing of each of the $m$ barriers in order. Its vertical length dominates the displayed total variation, all vertical times are at least $1-\epsilon B$ and discarded horizontal costs are positive. This step handles arbitrary backtracking.

Put $K_\epsilon(c)=\lim_{m\to\infty}\mathbb E H_{m,c}/(m\epsilon^2)$. This limit is the supremum by concatenation and superadditivity. It is finite for fixed $\epsilon$.

## 2. Finite-time Brownian approximation with unrestricted switches

Take independent standard Brownian motions $W_y$, $y\in\mathbb Z$. Let $H_c(t)$ be the supremum over finite sequences of unit row changes, starting and ending on row zero, at arbitrary nondecreasing times in $[0,t]$. The reward is the sum of Brownian increments on the successive constant-row segments less $c$ per change. Equal times and zero length segments are allowed. For $m\epsilon^2\to t\in(0,\infty)$ I claim
$$
 \mathbb E H_{m,c}\longrightarrow \mathbb E H_c(t).
 \tag{3}
$$

Here are details of the required uniform truncation. In either model let $Y_k$ be the maximum **unpenalized** reward using at most $k$ unit switches starting on row zero with terminal row free. Put $s=m\epsilon^2$ or $s=t$ respectively. For a numerical constant $C$,
$$
 \mathbb E Y_k\le C B\sqrt{s(k+1)},\qquad
 \Pr(Y_k-\mathbb E Y_k>u)\le \exp(-u^2/(2B^2s)).
 \tag{4}
$$
In the discrete model changing one column changes a maximum by at most $2B\epsilon$, giving the second inequality by the bounded-differences inequality. In the Brownian model on finite grids each reward is linear in standard normal increments with coefficient norm $\sqrt t$. Gaussian Lipschitz concentration gives the same bound. Refine the grid using path continuity, and use integrability of the finitely many row maxima at fixed $k$.

For the first inequality take $k\ge1$ and include all words of at most $k$ signs for the switches. At level $h\ge0$ round each switch time down to mesh $t/(k4^h)$ in continuous time. In the discrete case use integer mesh $\max(1,\lfloor m/(k4^h)\rfloor)$ in column indices. This preserves ordering. There are at most $2k4^h+2$ possible time values at level $h$ in either version. Counting ordered lists by combinations with repetition and multiplying by the number of sign words gives at most $\exp(C_1 k(h+1))$ paths at level $h$. For example one can pad to $k$ times with an extra sentinel, and use $\binom{a}{k}\le(ea/k)^k$.

The reward difference between successive roundings of the same path uses different rows for at most $2\cdot4^{1-h}$ times the horizon, by summing the changes in the switch times. Thus each such difference is centered sub-Gaussian with parameter at most $C_2 B\sqrt{s}\,2^{-h}$, in the convention $\mathbb E e^{uZ}\le e^{u^2\sigma^2/2}$. This follows directly from independent columns and Hoeffding, or Gaussian variances. The level-zero paths have parameter at most $B\sqrt s$. Taking the exponential bound on maxima over all admissible pairs of successive roundings and telescoping gives
$$
 \mathbb E Y_k\le C_3 B\sqrt{sk}\sum_{h\ge0}2^{-h}\sqrt{h+1}.
$$
The discrete rounding eventually becomes exact and Brownian rounding converges by uniform continuity on finitely many rows. For $k=0$ the mean reward is zero. For explicit large constants one may take $C_1=6$, $C_2=6$, $C_3=40$ by the counts above, and $C=200$ in (4).

Relative to staying on row zero, the expected possible benefit of allowing more than $k_0$ switches is at most
$$
 \sum_{k>k_0}\mathbb E(Y_k-Y_0-ck)_+.
$$
This tends uniformly to zero on compact positive time ranges, using (4) and the lower tail of $Y_0$. Specifically for $C B\sqrt{s(k+1)}\le ck/2$, bound the integrand in the positive-part integral at $u\ge0$ by $2\exp[-(ck/4+u/2)^2/(2B^2s)]$. With a fixed switch cap, (3) follows from the joint invariance principle for finitely many row sums. The optimized reward is a continuous functional of these paths in uniform norm, and restricting the switch times to the column grid costs $o(1)$ in probability by tightness. The same bounds give uniform integrability. Removing the cap proves (3).

## 3. Passage to the time constant

Set
$$
 K(c)=\sup_{t>0}\frac{\mathbb E H_c(t)}t.
$$
This is the large-time limit by superadditivity, since the stationary-row trial has expectation zero over any leftover time. Finiteness for large times follows from (4). In detail, subtract $ck/2$ from the mean bound and maximize in $k$ to get $O_{B,c}(t+1)$. The expected positive supremum of $Y_k-\mathbb E Y_k-ck/2$ is at most the sum over $k\ge0$ of the positive-part expectations, bounded by $O_{B,c}(t+\sqrt t)$ by the Gaussian tail in (4). Brownian scaling gives $K(c)=K(1)/c$ by changing the horizon to $t/c^2$. Write $\kappa=K(1)$.

For a useful lower bound take $t=2j$. Require $j$ upward switches in the first half and $j$ downward switches in the second, optimizing each half separately. Each unpenalized half is Brownian directed last passage across $j+1$ rows in time $j$, of mean $2j+o(j)$ by the [Brownian shape law](https://arxiv.org/pdf/1811.01894) and scaling. The concentration bound for the maximum over these fixed words gives uniform integrability after division by $j$, also directly from (4) and a single path. Subtracting $2j$ in costs proves $\kappa\ge1$.

By (3), $\liminf_{\epsilon\to0}K_\epsilon(c)\ge K(c)$. For the reverse bound fix $0<\eta<c$. Split a long horizon into $q$ blocks of length $m$ each. At cut points choose the row just after the preceding horizontal step, paying any boundary jump in the next block. For prescribed intermediate rows $i_0=i_q=0,i_1,\ldots,i_{q-1}$ the score is bounded above by
$$
 \sum_{j=1}^q \left[H^{(j)}_{m,c-\eta}(i_{j-1},i_j)-\eta|i_j-i_{j-1}|\right]
$$
with independent block environments. The mean of each $H$ is at most $\mathbb E H_{2m,c-\eta}/2$, by concatenating with an independent return block of the same mean. Its centered exponential moment at parameter $\theta>0$ is at most $\exp(B^2 m\epsilon^2\theta^2/2)$ by bounded differences. Summing the exponential bound over all cut rows costs at most $S(\eta\theta)^q$ with $S(u)=\sum_{i\in\mathbb Z}e^{-u|i|}=(1+e^{-u})/(1-e^{-u})$. Taking logs, Jensen, and the long-horizon limit gives, with $s=m\epsilon^2$,
$$
 K_\epsilon(c)\le \frac{\mathbb E H_{2m,c-\eta}}{2s}
                   +\frac{B^2\theta}{2}
                   +\frac{\log S(\eta\theta)}{s\theta}.
 \tag{5}
$$
Take $\epsilon\to0$ at $s\to t$ using (3), then $t\to\infty$ with $\theta=t^{-1/2}$, then $\eta\downarrow0$. This proves convergence to $K(c)$. By monotonicity in $c$ the same holds when $c$ tends to a fixed positive constant. Equation (2) proves (1).

Taking $B=1$ from fair signs, (5) also gives converging bounds for the universal coefficient:
$$
 \frac{\mathbb E H_1(2t)}{2t}
 \le\kappa\le\frac{\mathbb E H_{1-\eta}(2t)}{2t}
       +\frac{\theta}2+\frac{\log S(\eta\theta)}{t\theta}.
$$
For instance take $\theta=t^{-1/2}$ and $\eta=t^{-1/4}$ with $t>1$. The upper expectation ratio is at most $\kappa/(1-\eta)$. For each fixed $t$ the cap tail after (4) and the tail of the grid series give convergent truncations to finite Gaussian maxima. The latter have ordinary finite-dimensional Gaussian integrals with linear growth and a known Lipschitz constant.

## 4. A fixed-law enclosure for fair signs

For completeness the undirected model also gives a direct rational finite-sum approximation at rational $0<\epsilon<1$. Let $a_m=\mathbb E T_m$, $D=(1+\epsilon)/(1-\epsilon)$. For every integer $m\ge1$,
$$
 0\le a_{2m}/(2m)-\mu_\epsilon(e_1)
 \le 2\epsilon\sqrt{2D\log(2e(Dm+1))/m}.
 \tag{6}
$$
Indeed a geodesic over $qm$ horizontal sites has at most $Dqm$ steps by the straight route. Record its heights on first reaching columns $m,2m,\ldots,(q-1)m$, with zero heights at the two endpoints. Their increments have absolute sum at most $Dqm$. Counting signs and weak compositions gives at most $[2e(Dm+1)]^q$ lists.

For each feasible list let $Z$ be the least cost among simple paths of at most $Dqm$ steps visiting the designated sites in order. Its mean is at least $q a_{2m}/2$ by the sum of unrestricted segment times, each with mean at least $a_{2m}/2$ by reflection and concatenation. For $Z_i^+$ with edge $i$ forced to its larger value we have
$$
 0\le Z_i^+-Z\le2\epsilon,\qquad
 \sum_i(Z_i^+-Z)^2\le 4\epsilon^2Dqm=:V,
$$
since only edges of one optimizing path matter. These are finite products by the step cap. Entropy tensorization gives $\log\mathbb E e^{-\theta(Z-\mathbb EZ)}\le V\theta^2/2$ for $\theta>0$. Indeed in each conditional entropy use the trial constant $e^{-\theta Z_i^+}$ in
$\operatorname{Ent}(Y)=\inf_{a>0}\mathbb E[Y\log(Y/a)-Y+a]$. This bounds the total by $\mathbb E[e^{-\theta Z}]\theta^2 V/2$ using $u-1+e^{-u}\le u^2/2$ for $u\ge0$. Integrate the resulting differential bound on $(\log\mathbb E e^{-\theta Z})/\theta$ from zero.

The minimum over lists equals $T_{qm}$. Summing the exponential bound and optimizing in $\theta$ gives $\mathbb E T_{qm}\ge q a_{2m}/2-\sqrt{2Vq\log(2e(Dm+1))}$. Divide by $qm$ and pass to the limit. The other side follows from subadditivity. The straight-route cap makes $a_{2m}$ a finite average, although direct enumeration becomes expensive rapidly. Equation (6) is an error bound, not a closed form.

Run `python -I -B -X utf8 check.py` for exact finite-path checks on the undirected reduction, the height-list comparison and the site cap. These checks do not evaluate $\kappa$ or extrapolate to a fixed nonzero disorder.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
