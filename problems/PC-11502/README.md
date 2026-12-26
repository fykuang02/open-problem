# PC-11502 · An independent random translation of the terminal sleeper hull

**Partial answer to [the span and displacement question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011502/).** For every fixed $\lambda>0$, the displacement contains a fluctuation on scale $\sqrt{k}$ which survives even after conditioning on the entire final configuration up to translation. Write $W=R_k-L_k$. I obtain
$$
 \operatorname{Var}|L_k|\ \ge\ \frac{k+1}{12}
          +\frac14\operatorname{Var}W-O_\lambda(e^{-c_\lambda k}).
 \tag{1}
$$
Every tight subsequential law of the centered displacement divided by $\sqrt k$ contains an independent Gaussian summand of variance $1/12$. I also compute leading span and midpoint variances in the separate joint regime $\lambda/k\to\infty$. The residual fluctuations at **fixed** $\lambda$ remain undetermined.

## 1. Separate an internal DLA translation

The release is $k\ge2$ particles at zero with symmetric nearest-neighbour jumps. For terminal configurations one may use independent instruction stacks, with sleep probability $\lambda/(1+\lambda)$ and the other instructions split equally between the neighbours. Legal firings can be reordered without changing stabilization. In particular the first stage below is the internal diffusion-limited aggregation (IDLA) stage in [Levine and Silvestri, p. 7](https://arxiv.org/pdf/2011.02535#page=7). The argument concerns the final law, with no change-of-clock assertion.

Fire only sites with at least two active particles, ignoring unsuccessful sleeps and sending the extra walker until it adds one new site. Keep one active particle at every previously occupied site. The result is an interval of length $k$, all active. Its midpoint will be denoted by $C$. Given this stage, the unread stacks are independent with the original distributions, by revealing only the next needed instruction each time. Translate by the random left endpoint. The remaining stabilization therefore has the law from the fixed occupied interval $[1,k]$ and is independent of $C$. In midpoint coordinates write $U$ for its final midpoint shift. This gives the joint representation
$$
 L_k=C+U-W/2,\qquad R_k=C+U+W/2,\qquad
 C\ \text{independent of }(U,W).
 \tag{2}
$$
In fact $C$ is independent of the entire final point set relative to the midpoint of the first interval. Reflection gives $(U,W)\stackrel d=(-U,W)$.

The exact distribution of $C$ follows from a gambler's ruin calculation. At size $k-1$ let $j$ be the number of sites strictly to the left of the origin. The next extra walker exits right with probability $(j+1)/k$, and otherwise increases the left count by one. Thus at size $k$ the left count has probabilities
$$
 p_{k,j}=\frac{j+1}{k}p_{k-1,j}
        +\frac{k-j}{k}p_{k-1,j-1},\qquad p_{1,0}=1
$$
with out-of-range entries zero. This is the Eulerian distribution. Inserting the new maximum into a uniform permutation preserves its descent count in exactly $j+1$ gaps when it had $j$ descents. Therefore $C$ is $(k-1)/2$ minus the descent count. Each adjacent descent has probability $1/2$, consecutive indicators have covariance $1/6-1/4$, and nonadjacent indicators are independent. It follows that $\operatorname{Var}C=(k+1)/12$.

This calculation and (2) imply
$$
 \operatorname{Var}L_k=\frac{k+1}{12}+\operatorname{Var}U
              +\frac14\operatorname{Var}W,\qquad
 \operatorname{Var}(L_k\mid W)=\frac{k+1}{12}+\operatorname{Var}(U\mid W). \tag{3}
$$
In particular conditioning on an atypically small or large span cannot suppress the first source of noise.

## 2. Local limit and folding

A useful second representation of the Eulerian count is $\lfloor V_1+\cdots+V_k\rfloor$ for independent uniforms on $[0,1]$. Indeed the fractional parts of the successive sums are independent uniforms, by conditioning successively. A carry occurs precisely on a descent of this sequence, and its ranks form a uniform permutation. Thus $C/\sqrt k$ converges to a centered Gaussian of variance $1/12$.

More precisely the joint representation gives a uniform conditional local estimate. With $B=U-W/2$,
$$
 \sup_{\ell\in\mathbb Z}\left|
 \sqrt k\,\mathbb P(L_k=\ell\mid U,W)
 -\sqrt{6/\pi}\exp[-6(\ell-B)^2/k]\right|\longrightarrow0.
$$
The error bound is deterministic and independent of the conditioning. Indeed the centered uniform sum divided by $\sqrt k$ has characteristic function $\operatorname{sinc}(t/(2\sqrt k))^k$, where $\operatorname{sinc}u=\sin u/u$. This converges in $L^1$ to $e^{-t^2/24}$. For $|t|\le2\sqrt k$ use a Gaussian majorant from the expansion at zero and compactness. Beyond that range change variables to $u=t/(2\sqrt k)$, bound two powers by the integrable squared sinc and the remaining powers by a fixed number below one to power $k-2$. Fourier inversion gives uniform density convergence. Integrate over the unit-width preimage of the floor function on the original scale. Hence even the folded displacement has maximum conditional atom $O(k^{-1/2})$ given the translated final shape, by adding at most two atoms.

To transfer (3) to $|L_k|$ we give the moment control explicitly. For fixed $\lambda$ the expected total number of jumps is $O_\lambda(k^3)$. Here is a short direct bound. Let $b=\min(1,\lambda)$, $m=1+\lceil6k/b\rceil$. Use a bounded even function $f$ with $f(0)=0$ and discrete generator $Df(j)=[f(j+1)+f(j-1)]/2-f(j)$ equal to 1 on $|j|\le1$, to $-3/[2(m-1)]$ for $2\le|j|\le m$ and zero elsewhere. The positive-side increments start at one, rise to three and decrease to zero, giving $0\le f\le3m$. For particle positions $x_i$ and active count $A$, the generator drift of $\sum_{i<j} f(x_i-x_j)-A$ is at least $(3b/4)A$. Indeed a crowded active particle has a coincident neighbour contributing one, a singleton can sleep at rate $\lambda$, and each neighbouring sleeper contributes one to the pair drift against a wake cost of $1/2$. All negative curvature costs at most $b/4$ per active particle. Integrating the drift up to a deterministic time and using boundedness gives $\mathbb E\int_0^\infty A(t)\,dt=O_\lambda(k^3)$. The drift of $\sum_i x_i^2$ is $A$, so by finite-time expectation and Fatou $\mathbb E L_k^2=O_\lambda(k^3)$.

[Hoffman, Johnson and Junge, Proposition 8.8](https://arxiv.org/pdf/2406.01731#page=65) imply $\mathbb P(L_k>0)\le C_\lambda e^{-c_\lambda k}$. Hence $\mathbb E(|L_k|+L_k)=2\mathbb E(L_k)_+$ is exponentially small by Cauchy–Schwarz. The second moments agree and the squared means differ by exponentially little, reducing the exponent if necessary. This proves (1). For distributional limits the same estimate replaces centered $|L_k|$ by centered $-L_k$. If this quantity divided by $\sqrt k$ is tight on a subsequence, its residual after removing $-C/\sqrt k$ is tight by the triangle inequality. Pass to a further subsequence for the residual and use independence in (2). This proves the Gaussian convolution statement for every such limit.

## 3. Leading correction when sleeping is fast

Write $q=1/(1+\lambda)$, the chance of a jump at a singleton decision, and $H_j=\sum_{a=1}^j1/a$. Uniformly for $kq\le1/2$,
$$
 \begin{aligned}
 \operatorname{Var}W &= qH_{k-1}+O(k q^2 H_k),\\
 \operatorname{Var}U &= q(H_{k-1}/4+1/k)+O(k q^2 H_k).
 \end{aligned} \tag{4}
$$
Thus in the regime $k\to\infty$ and $\lambda/k\to\infty$ the span standard deviation is asymptotic to $\sqrt{q H_{k-1}}$ while the displacement standard deviation is asymptotic to $\sqrt{k/12}$, with a Gaussian limit after centering and standardization. The span equals $k-1$ with probability tending to one, so its variance in (4) comes from rare events.

For the proof start the residual process at $[1,k]$. At each stage, when all sites have at most one particle, try the active singletons in increasing order until the first jump or extinction. Following a jump, if there is a double occupation, run the extra particle by crowded firings until it reaches a vacancy. This may wake sleepers. The resulting configuration has at most one particle per site again. Every step uses legal firings. Call the whole displacement initiated by a singleton jump one move, and let $N$ be the number of moves. Given any stage the chance of another move is at most $kq$, so $\mathbb P(N\ge j)\le(kq)^j$.

The first move, when initiated at site $i$, removes it and creates a vacancy. The extra walker exits left to 0 with probability $1/(2i)$, exits right to $k+1$ with probability $1/[2(k+1-i)]$, and otherwise returns to $i$, by gambler's ruin. Count 0 and $k+1$ here as possible destinations, including a direct jump from an endpoint. An exit adds one to the span unless the vacancy was the opposite endpoint. In that exceptional case the whole interval shifts by one with unchanged span. In the ordinary expansion the midpoint shifts by half a site.

The probability of initiating at $i$ is $q(1-q)^{i-1}=q+O(kq^2)$. Summing the expansion probabilities with weight $q$ gives $q H_{k-1}$, and the probability of a rigid shift with this weight is $q/k$. Thus after allowing just one move, the second moments of $W-(k-1)$ and $U$ give the main terms in (4) with errors $O(kq^2 H_k)$.

Here is why further moves do not spoil this smaller error estimate. Call a move successful if the occupied set changes. Before the first success the set remains $[1,k]$ and the conditional probability of a success on the next stage is at most $qH_k$, by summing the two exit chances with initiation probabilities at most $q$. For $j\ge1$,
$$
 \mathbb P(N\ge j,\ \text{a success among the first }j)
 \le j(kq)^{j-1}q H_k
$$
by locating the first success and bounding the other required moves conditionally. After $j$ moves the occupied set remains within $[1-j,k+j]$ since the extra walk stops at the first vacancy. It contains $k$ distinct sites, so both endpoints differ from their original values by at most $j$. On $\{N=j\}$ the two squared deviations are therefore bounded by $4j^2$ and vanish without success. Summing the error for $j\ge2$, including the one-move approximation on the same events, costs $O(kq^2H_k)$. The mean span excess is $O(qH_k)$ by the same argument and $\mathbb E U=0$ by reflection. This proves (4).

Finally $C-(k-1)/2\le0$. The change in the folded displacement from its IDLA value is bounded in absolute value by $|U|+[W-(k-1)]/2$, whose second moment is $O(qH_k)$. This gives the stated fast-sleep displacement result without any uniform-in-$\lambda$ appeal to the shape theorem.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` using the standard library. It checks the IDLA recurrence against exact cube-slice volumes, and computes the one-move second moments from tridiagonal absorbing-walk equations up to $k=64$.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
