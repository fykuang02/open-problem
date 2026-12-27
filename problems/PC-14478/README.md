# PC-14478 · Classical entropy vectors from the overlap graphs of product ensembles

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014478/) · Partial result for the four-party separable entropy cone. All logarithms are natural.

## A restriction on possible separating examples

Let $N$ be the four parties. Suppose a separable state has a finite decomposition

$$
 \rho=\sum_{a=1}^r p_a\bigotimes_{i\in N}|u_{ia}\rangle\langle u_{ia}|,
 \qquad p_a>0,\quad \sum_a p_a=1,\quad\|u_{ia}\|=1.
$$

For each $i$, join distinct labels $a,b$ if their local vectors have nonzero overlap. Assume

1. For each party separately, phases of the vectors can be chosen to make all off-diagonal overlaps real and nonpositive.
2. The intersection of any two parties' overlap graphs is bipartite.

**Claim.** The entropy vector of $\rho$ belongs to the classical closed cone $C_4$. The ensemble size and local dimensions are unrestricted. In particular, it suffices that each local graph is a forest, since one can then choose phases recursively. A union of those forests may contain odd cycles. The two conditions also allow, for example, a real trine with all overlaps $-1/2$ at one party when other parties' graphs are forests.

A separate corollary is that every fully separable state of global rank at most two has an **exact** finite classical entropy realization. This corollary holds for any number of parties.

[Fanizza, Remark 2.2](https://arxiv.org/abs/2612.06097) discusses the four-party gap following a five-party separation. The argument below excludes certain ensembles as witnesses for that gap. It places no restriction on the possibility of a separating state outside these hypotheses.

## 1. A walk expansion with nonnegative proper atoms

Write $h(X)=S(\rho_X)$ and $h(\varnothing)=0$. Define information diagram coefficients by

$$
 h(X)=\sum_{T\cap X\ne\varnothing} a_T,\qquad
 a_T=-\sum_{R\subseteq T}(-1)^{|T|-|R|}h(N\setminus R),\quad T\ne\varnothing.
$$

The inverse is inclusion-exclusion on $h(N)-h(N\setminus R)$. We will prove $a_T\ge0$ for every **proper**, nonempty $T$. This step works for any number of parties.

The weighted Gram matrix $G_X$ with entries $\sqrt{p_ap_b}\prod_{i\in X}\langle u_{ia},u_{ib}\rangle$ has the same nonzero spectrum as $\rho_X$, by swapping the order of the column matrix and its adjoint. Set $D=\operatorname{diag}(p_a)$. The convergent expansion of $-(1-x)\log(1-x)=x-\sum_{k\ge2}x^k/[k(k-1)]$ including both endpoints gives

$$
 H(p)-h(X)
 =\sum_{k\ge2}\frac{\operatorname{Tr}(I-G_X)^k-\operatorname{Tr}(I-D)^k}{k(k-1)}.
$$

Expand the first trace in closed walks on ensemble labels, with a specified start. The second trace removes all walks consisting only of pauses. For each remaining walk $w$ take $q$ to be its number of non-pause steps. Let $c_w\ge0$ be $1/[k(k-1)]$ times the product of $1-p_a$ on pauses and $\sqrt{p_ap_b}$ on non-pause steps. Let $z_{iw}\in[0,1]$ be the product of absolute local overlaps on non-pause steps. With the chosen phases the summand for $w$ is

$$
 c_w(-1)^{q(1+|X|)}\prod_{i\in X} z_{iw}.
$$

For $X\ne\varnothing$ the sign can be dropped. Indeed, an odd $q$ with a nonzero product and at least two parties in $X$ would give an odd closed walk in the intersection of two graphs. For singleton $X$ the sign is positive automatically.

Now $N\setminus R$ is nonempty throughout the inverse formula for any proper $T$. The constant $H(p)$ cancels, giving

$$
 a_T=\sum_w c_w\prod_{i\notin T}z_{iw}\prod_{i\in T}(1-z_{iw})\ge0.
$$

All the sums used in this inversion converge, since each nonempty $X$ gives a nonnegative expansion with finite value. Extending the sign argument to $X=\varnothing$ in general would be erroneous. In particular $a_N$ may be negative.

## 2. A direct four-party classical construction in the closed cone

Here is an elementary way to use proper atom positivity. It avoids needing the full characterization of the four-variable Ingleton cone. A single positive coefficient is classical by sharing a finite random variable of that entropy among exactly its indicated parties. Such a variable exists by continuity on a sufficiently large probability simplex. Independent products add entropy vectors.

Only $a_N<0$ needs work. Scale the vector by $1/(-a_N)$ so the new $a_N=-1$. Set $t_j=a_{N\setminus\{j\}}$. Put aside the singleton atoms as positive shares. Nonnegative mutual information for pair $i,j$ with complement $k,l$ says

$$
 a_{\{i,j\}}\ge \max(0,1-t_k-t_l).
$$

We can truncate each $t_k$ at one without changing the lower bounds, saving any excess as shares. Save excess pair atoms too. We need only realize in the cone the residual vector with $t\in[0,1]^4$ and all pair atoms at these lower bounds.

This vector is affine on each closed cell of the cube cut by $t_k+t_l=1$. Each vertex has entries in $\{0,1/2,1\}$, with half entries either absent or numbering at least three. Indeed the tight pair equations propagate alternating values along each component. A component touching a fixed cube face propagates zeros and ones. A component with no fixed coordinate must contain an odd cycle to determine its values uniquely, forcing halves.

The table gives classical linear rank realizations up to a scalar at all these vertices, modulo permutation. The column $s$ multiplies the residual entropy vector to make an integer rank vector. Take a uniform $d$-component vector over a sufficiently large finite field. Give party $j$ the evaluations of $m_j$ linear forms on that vector.

| $t$ | $s$ | $d$ | $(m_1,m_2,m_3,m_4)$ |
|---|---:|---:|---|
| $(0,0,0,0)$ | 1 | 5 | $(2,2,2,2)$ |
| $(1,0,0,0)$ | 1 | 3 | $(2,1,1,1)$ |
| $(1,1,0,0)$ | 1 | 2 | $(1,1,1,1)$ with the last two forms equal |
| $(1,1,1,0)$ | 1 | 2 | $(1,1,1,2)$ |
| $(1,1,1,1)$ | 1 | 3 | $(2,2,2,2)$ |
| $(1/2,1/2,1/2,0)$ | 2 | 4 | $(2,2,2,1)$ |
| $(1/2,1/2,1/2,1)$ | 2 | 3 | $(2,2,2,1)$ |
| $(1/2,1/2,1/2,1/2)$ | 2 | 2 | $(1,1,1,1)$ |

Use distinct Vandermonde columns for each distinct form. Thus the rank of any collection is the number of distinct forms capped at $d$. To verify the table, sum all residual atoms to get $h(N)=d/s$. Every triple has this same value because singleton atoms vanish. A pair's value is $d/s$ minus the complementary pair atom. Summing the atoms containing $j$ gives $m_j/s$. These reproduce all the stated ranks after multiplication by $s$. Linear observations of a uniform input have entropy equal to their rank times the logarithm of field size. Since $C_4$ is a closed convex cone, scaling, convex interpolation in each cell and adding back the saved shares prove the claim.

## 3. Rank two and a check on the full atom

For an ensemble of two pure products, **every** closed walk has even $q$. The expansion therefore works even for $X=\varnothing$, whose Gram matrix has rank one and entropy zero. All coefficients, including $a_N$, are nonnegative. Independent shared variables give a single finite classical distribution realizing all entropies.

If a fully separable rank-two state uses more than two distinct pure product rays, choose two independent ones. They span the support since each term of a positive decomposition lies in it. A third product ray is a combination with both coefficients nonzero. The first two must differ at only one site up to phases. Otherwise cutting off one differing site leaves independent factors on both sides, giving Schmidt rank two for that combination. The entire support thus has fixed pure factors away from one site, and spectral decomposition gives two pure product rays. Rank one is immediate.

For a contrasting higher-rank example take three equiprobable labels. Parties 1, 2, 3 each merge a different pair of labels into one vector with the third orthogonal. Party 4 has all labels orthogonal. All proper atoms are nonnegative by the forest condition, yet $a_N=3H_{\rm bin}(1/3)-2\log 3<0$. The sign persists if the merged vectors are replaced by sufficiently close distinct vectors, making the ensembles locally noncommuting. This is why independent positive shares alone would not suffice for the general argument.

Run `python -I -B -X utf8 check.py` with NumPy to verify the table, a noncommuting negative full atom, and the walk expansion on a trine example. See [results](check_output.txt). These tests do not address unrestricted separable ensembles.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
