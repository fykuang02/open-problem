# PC-10370 · Concentration on the torus and a conditional upper criterion

**Partial answer to [the Poisson sandpile question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010370/).** Let $D_L=M_L/L^2$ be the first nonstabilizable density on the square torus and $u_m(r)$ the probability that the origin does not fire in the wired box $[-m,m]^2$ for independent Poisson heights of mean $r$. I obtain
$$
 D_L-\mathbb E D_L\longrightarrow0\quad\text{in probability},\qquad
 \limsup_L\mathbb E D_L
 \le\inf\{r:\ m^2 u_m(r)\longrightarrow0\}. \tag{1}
$$
Thus if this decay holds for densities arbitrarily close to the lattice threshold from above, the torus upper limit is at most the lattice threshold. I have no proof of that decay.

As the [reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/9341#issuecomment-8107990400) pointed out, the classical chip-firing argument gives $D_L\ge2$ for every trajectory. In an infinite exhaustive legal run all sites must fire. Stop the first time all have fired and order vertices by their most recent firing times. For each edge a grain from the later firing is still accounted for at the earlier endpoint, since that endpoint has not fired since. Summing these incoming grains over vertices requires at least $2L^2$ chips. This proves the comparison without estimating any percolation probability. I have no proof that the fired-site percolation density improves it. I withdraw that comparison and the consequence previously drawn from it as progress on the threshold limit.

See [Fey, Levine and Wilson](https://arxiv.org/pdf/1001.3401), [Hoffman et al., Sec. 1.1](https://arxiv.org/pdf/2501.17938#page=4) for the convergence question and [the recent toppled-site percolation paper](https://arxiv.org/pdf/2603.29420) on uniqueness of an infinite cluster. I use the usual abelian least action principle. If nonnegative integer firing counts would leave heights at most three, every legal sequence is bounded by those counts. Indeed at a first excess firing all neighbors have sent no more than the proposed amounts. This also proves monotonicity of firing in the initial heights and the wired domain.

## 1. Finite graphs

A nonstabilizable torus configuration admits an infinite legal sequence. Some site therefore fires infinitely often and so must each neighbor in an exhaustive schedule. Conversely a stabilizing sequence cannot have fired every site. Subtracting one firing everywhere would give nonnegative counts with the same final state, violating least action. Thus one can stop once every site has fired or the configuration has stabilized.

Let $p_L(r)$ denote the nonstabilization probability on the torus with independent Poisson heights of mean $r$. By abelianness and the independent uniform labels of Poisson arrivals,
$$
 p_L(r)=\mathbb P(M_L\le N),\qquad N\sim\operatorname{Pois}(rL^2)
$$
with $N$ independent of the sequence of addition sites. If the torus stabilizes, some site never fires, hence neither does that site in its embedded wired box of radius $m=\lfloor L/4\rfloor$. Thus $1-p_L(r)\le L^2u_m(r)$, proving the upper comparison by Poisson concentration and $M_L\le3L^2+1$.

## 2. Concentration by a sharp-threshold estimate

Here are details allowing unbounded Poisson inputs. Consider increasing events depending on at most $C n^2$ Poisson sites, with the parameter $r$ in a fixed compact subinterval of $(0,\infty)$. Write $P$ for their probability. Encode each site by the increasing Poisson quantile of a uniform number formed from independent fair bits. Use the [Boolean Talagrand influence inequality](https://arxiv.org/abs/1909.12067)
$$
 P(1-P)\le C\sum_b\frac{I_b}{1+\log(1/I_b)}
 \le \frac{C\sum_b I_b}{1+\log(1/\sup_b I_b)}, \tag{2}
$$
where $I_b$ is the probability that flipping bit $b$ changes the event. For the countable version, take deterministic lower dyadic approximations to all uniforms and pass to the limit. For each fixed finite set of sites the resulting indicators converge almost surely. For bit $j$ of a given site the conditional test is a threshold in its uniform, so influence is bounded by $2^{1-j}$, a summable majorant. This justifies (2) by the latter approximation directly.

Uniformly over these events one has
$$
 \sum_b I_b \le C \log\log n\,P'(r)+o(1). \tag{3}
$$
To see this, fix all other counts. The conditional test requires at least $j$ particles or is constant. For $j\ge1$ put $p_j=\mathbb P(\operatorname{Pois}(r)\ge j)$ and $a_j=\min(p_j,1-p_j)$. The influence at binary position $l$ is bounded by $2\min(a_j,2^{-l})$, since a flip moves the uniform by $2^{-l}$. Thus the site costs at most $C a_j(1+\log(1/a_j))$. Its contribution to the derivative is $p'_j=\mathbb P(\operatorname{Pois}(r)=j-1)$, by differentiation in that site's mean. For large $j$, $p_j\le C p'_j/j$ by the Poisson ratios and $\log(1/p_j)\le C j\log(j+2)$ using the first tail mass. Hence the cost is at most $C\log(j+2)p'_j$, adjusting the constant for bounded $j$. For $j\le(\log n)^2$ this gives (3) after averaging and summing. Larger thresholds contribute $o(1)$ even after summing over all sites by the factorial tail. The derivative formula follows from differentiating the finite product of the site laws in total variation.

For $p_L$, translation invariance gives $\sup I_b\le L^{-2}\sum I_b$ since any particular binary position has equal influence at every site. On the range $\epsilon\le p_L\le1-\epsilon$, either the total influence exceeds $L$ or (2) requires it to be at least $c_\epsilon\log L$. Thus the transition interval between those probabilities has length $O_\epsilon(\log\log L/\log L)$ on any fixed compact parameter interval.

This proves concentration of $D_L$. In detail, along any subsequence with a weak limit of $D_L$, two distinct support points would give two positive continuity points of the limiting distribution strictly between them, with distribution function bounded away from zero and one. Poisson concentration would give the same bounds on $p_L$ at both parameters, a contradiction. Boundedness then gives concentration about the mean along every subsequence.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py`. The checks concern the stopping rule and the Poisson influence estimate. They do not extrapolate threshold values.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
