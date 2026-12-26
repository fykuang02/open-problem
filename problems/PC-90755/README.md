# PC-90755 · A cluster-count criterion for Type I percolation

**Reduction of [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090755/).** At criticality, Type I is equivalent to the conjunction of the following two conditions.

1. The number $M_R$ of **full-lattice** open clusters meeting both $\Lambda_R$ and $\partial\Lambda_{2R}$ is tight uniformly in $R$.
2. For some fixed integer $b\ge2$ and some $\delta>0$, all sufficiently large cubes of side divisible by $b$ have probability at least $\delta$ that **no single full-lattice cluster** meets all $b^3$ equal cubical children.

A side length is a count of vertices per coordinate, so children are disjoint. Condition 1 is implied by the annular tightness milestone, since merging annulus crossings can only reduce the count. Condition 2 allows *every* child to have an arm to macroscopic distance. It asks for occasional failure of those arms to belong to one cluster. A sufficient special case is a uniform probability gap for a connection anywhere between two specific opposite children. A version below uses finite-box probabilities averaged over scales.

This is a partial answer. Neither condition is established here on $\mathbb Z^3$. The point is a converse to the implication in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5789) under a geometric hypothesis, with quantitative conclusions if Type I fails.

## Necessity

Use the notation of [Aizenman, Sec. 5.c](https://arxiv.org/pdf/cond-mat/9609240#page=31). Suppose the arm probability from $\Lambda_{\lfloor sL\rfloor}$ to $\partial\Lambda_L$ is at most $1-\epsilon$ for all large $L$. As in the proposal, cover $\partial\Lambda_R$ by a bounded number depending only on $s$ of translates of $\Lambda_{\lfloor sR\rfloor}$ with centres in $\Lambda_R$. For each patch, $k$ different annular crossing clusters meeting it witness disjoint occurrences of the arm event about that centre, since any path to $\partial\Lambda_{2R}$ must reach distance $R$ from the centre. The van den Berg–Kesten inequality bounds this probability by $(1-\epsilon)^k$. Summation gives uniformly bounded expected annular count $N_R$, including the finitely many smaller scales. Every full-lattice crossing contains an annular crossing by taking the last visit to $\partial\Lambda_R$ before reaching $\partial\Lambda_{2R}$. Hence $M_R\le N_R$.

For condition 2 take a parent of side $n$ and use a centre in one corner child. For $b>10/s$ and large $n$, this child lies within radius $\lfloor s\lfloor n/2\rfloor\rfloor$ about the centre and the opposite child beyond radius $\lfloor n/2\rfloor$. A common cluster would give the corresponding arm. This proves necessity with $\delta=\epsilon$.

## A finite inequality

Fix the depth $m$, take $R=\lfloor L/4\rfloor$ and $h=\lfloor R/b^m\rfloor$. Inside $\Lambda_R$ place a cube of side $b^m h$ and repeatedly divide by $b$, down to leaves of side $h$. Take $L$ sufficiently large for fixed $b,m$. Put $B=b^3$. Choose a leaf uniformly, independently of all edges. For an internal node record a **failure** when no common cluster hits all its children. Let $D$ be the number of failures on the branch to the chosen leaf, and let
$$
 \bar q=\frac{\mathbb E D}{m}.
$$
By translation invariance $\bar q$ is the average of the failure probabilities at sides $b h,\ldots,b^m h$ (geometric progression).

For each node $v$, let $S_v$ be the set of the $M_R$ cluster identifiers that meet it. Children have subsets of the parent's identifiers. On a failure **each** identifier is absent from at least one child. There is no need for a child that misses all identifiers. Thus, conditional on the configuration and the current node,
$$
 \mathbb E_{\rm branch}|S_{\rm next}|
 \le |S_v|(1-1/B)^{\mathbf1_{\rm failure}}.
$$
Iterating over the branch yields
$$
 \mathbb E_{\rm branch}\left[|S_{\rm leaf}|(1-1/B)^{-D}\right]\le M_R. \tag{1}
$$
This is deterministic in the percolation configuration. It uses no scale independence or bound on the number of contacts of an individual cluster.

Take any $0<t<1$ and integer $K\ge1$. Since $0\le D/m\le1$, the probability that $D\ge tm$ is at least $\bar q-t$. On this event and $M_R\le K$, the chance of a nonempty set at the leaf is bounded in joint probability by $K(1-1/B)^{tm}$ by (1). Hence
$$
 \mathbb P(S_{\rm leaf}=\varnothing)\ge
 \bar q-t-\mathbb P(M_R>K)-K(1-1/B)^{tm}. \tag{2}
$$

Let $s_m=1/(20 b^m)$. About a lattice centre of each leaf the cube of radius $\lfloor s_m L\rfloor$ fits inside the leaf for all sufficiently large $L$. The translated boundary of radius $L$ lies outside $\Lambda_{2R}$ since $L-R>2R$. Thus its arm event forces a nonempty identifier set. Taking the independent average over leaf centres leaves the arm probability unchanged. We obtain
$$
 1-\mathbb P(\Lambda_{\lfloor s_m L\rfloor}\leftrightarrow\partial\Lambda_L)
 \ge \bar q-t-\mathbb P(M_R>K)-K(1-1/B)^{tm}. \tag{3}
$$

Under the two conditions take $t=\delta/2$, then $K$ so the tail is below $\delta/8$. Choose a **fixed** $m$ so the last term is below $\delta/8$. Finally increase $L$. Since $\bar q\ge\delta$, the left side is at least $\delta/4$, proving Type I. No exchange of a shrinking aspect ratio with the infinite-size limit is used.

## Finite boxes and the negation of Type I

One can instead count clusters of the induced graph on $\Lambda_{2R}$ meeting $\Lambda_R$ and $\partial\Lambda_{2R}$, still at most $N_R$. Label the tree by these clusters. For a node at depth $j$ from the root, of side $n=b^{m-j}h$, test failure using clusters only in a cube of radius $10 b^j n$ about the node centre. This cube contains $\Lambda_{2R}$ since $b^m h\ge R/2$ for large $L$. Failure still forces every identifier to miss some child. A path from the leaf to the translated outer boundary gives an identifier by stopping at the first visit to $\partial\Lambda_{2R}$. Thus (3) remains valid with these finite tests and the tail of $N_R$. It suffices that $N_R$ be tight and the liminf in $L$ of the mean failure probability be bounded below by a fixed $\delta>0$ for arbitrarily large fixed depths. This only involves a common cluster in a finite enlarged box and permits scale-dependent failure rates.

Two quantitative implications illustrate the obstruction.

- Under the negation of Type I and condition 2, take $t=\delta/2$ and $K_m=\lfloor(1-1/B)^{-\delta m/4}\rfloor$. For every sufficiently large fixed $m$ there are arbitrarily large $R$ with $\mathbb P(M_R>K_m)\ge\delta/4$. Indeed choose a sequence where the left side of (3) tends to zero. The last term vanishes as $m$ increases. Here $K_m$ grows as a positive power of $1/s_m$.
- Under the negation of Type I and tight $N_R$, for **each** $b$ the liminf in $L$ of the averaged finite-box failure probability tends to zero as $m\to\infty$. In (3) take a sequence with arm probability tending to one for each fixed $m$, then send $m$ to infinity with $K,t$ fixed, then $K$ to infinity and $t$ to zero. Thus few annular crossings in a non-Type-I model would require common clusters hitting every child on most tested scales along suitable sequences. The sequences need not work at every aspect ratio simultaneously.

[Gu, Hutchcroft and Li, Sec. 1.2](https://arxiv.org/pdf/2611.30115#page=5) discuss the bounded-crossing conjecture. [Feng's polynomial one-arm theorem](https://arxiv.org/pdf/2612.24674) concerns an arm from one site. The common-cluster test involves many possible endpoints and cannot be replaced in this proof by summing that one-site estimate.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` with the standard library. It exhausts overlapping label sets on eight leaves, tests the weighted inequality under mergers and iterated subdivisions, and constructs an equality example through depth 64. These are tests of the counting argument, with no inference about critical probabilities from small samples.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
