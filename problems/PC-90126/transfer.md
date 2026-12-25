# Conditioning the row transfer at an integer winding

The labels and transition probabilities here are on individual colored rows, including multiplicities. Throughout, use the hypotheses of [the interior estimate](polygon.md) for a target just reached by balancing, with $q>0$. In this file $p,\xi,\eta$ are respectively the north, east and stay proportions denoted by $P,E,S$ there. Write $\delta=\min_i(p_i,\xi_i,\eta_i)$, and put
$$
      B=\frac{W^2}{q}\log(2W/q),\qquad \delta\ge q/(3W),
      \qquad 1\le q\le W.
 \tag{T1}
$$
All constants $C$ in estimates are absolute and may be increased. We will obtain a cost of at most $\exp(CW)\log(d+1)$ in **negative log probability** for conditioning at the prescribed winding and twisted endpoints whenever $d\ge\exp(CW)$. The cost itself will be much smaller than the gain in [the strip estimate](speed.md) in the regime of our theorem.

## 1. Rows and the integer lattice

A fixed north content $b=(b_1,b_2,b_3)$ satisfies $\sum b_i=W$. For now assume all three entries are positive. The directed multigraph $G_b$ has words $s$ of this content as vertices. Its edges are colored rows, with distinct choices distinguished. For this calculation index the horizontal edges by their arrival site instead of departure as in [the strip proof](rows.md). At column $i$ the horizontal input $h_i$ and vertical input $s_i$ differ. The stay color is the third color. The outputs $h_{i+1},t_i$ are $h_i,s_i$ in either order, and $h_W=h_0$. The directed edge runs from $s$ to $t$ and its label $Y$ is the standard basis vector of the seam color $h_0$. There are at most $3^W$ states, $3\cdot 2^W$ outgoing edges per state and $\exp(CW)$ edges in total.

Write $L$ for left rotation of a word. Starting at $s$ the required terminal vertex after $d$ rows is $t=L^{-c}s$. Let $m_i(t)$ count color $i$ among the first $c$ letters of $t$. The target heights $(a_i,b_i)$ are equivalent to the seam count
$$
          n_i=a_i+m_i(t),\qquad \sum_i n_i=d .
 \tag{T2}
$$
The total east count of color $i$ is $W a_i+c b_i$. In terms of
$$
      p_i=b_i/W,\qquad \xi_i=\frac{W a_i+c b_i}{Wd},\qquad
      \eta_i=1-p_i-\xi_i
$$
we have $n_i=d\xi_i+m_i(t)-c p_i$, hence $|n_i-d\xi_i|\le W$. The three vectors $p,\xi,\eta$ give north, east and stay proportions, each of sum one. Indeed set $M_i(s)=\sum_{j:s_j=i}j$ with column indices starting at zero. In a row the change in $M_i$ is the number of east edges of color $i$ minus $W$ times the seam indicator, by summing conservation times the column index. For the full path the change is $c b_i-Wm_i(t)$. This proves (T2).

**Quantitative lattice correction.** For each color $i$ there is an integral signed edge vector $H_i$ of zero divergence with
$$
          Y(H_i)=\mathbf e_i,\qquad \|H_i\|_1\le 1+W^2 .
 \tag{T3}
$$
Here $Y$ sums seam labels with the indicated multiplicities, and divergence is outgoing minus incoming. Start with one edge $s\to t$ of label $\mathbf e_i$, available by placing the other two colors at the first two positions and applying the prescribed-cap construction of [the row lemma](rows.md) to them. The cap starts immediately after the incoming horizontal edge of color $i$. Return from $t$ to $s$ by at most $W(W-1)/2$ adjacent swaps **without** using the seam. For such a swap $u\mapsto u'$ use the signed vector $[u\to v]-[u'\to v]$ of its common successor $v$. Indeed the prescribed cap in the first row there can be recolored by interchanging its two colors along the bottom arc, with the same top word. The only horizontal edge on the arc is between the two exchanged letters. This has divergence $\delta_u-\delta_{u'}$ and zero label. Summation proves (T3). In particular there is no residual lattice obstruction beyond the integrality of (T2), including at a nonzero twist.

## 2. Tilt and entropy

[The row lemma](rows.md) gives primitivity and directed paths of any prescribed length at least $W(W-1)$. By [the polygon calculation](polygon.md), the set of mean seam labels of unit nonnegative circulations contains the closed ball of radius $q\delta/(8W)$ around $\xi$ in the plane of sum one. Indeed every such circulation is a convex combination of normalized directed cycles by successively subtracting cycles with their smallest positive edge weight.

Define the outgoing tilted matrix
$$
          A_\theta(u,v)=\sum_{e:u\to v}\exp(\theta\cdot Y_e),
                 \qquad \sum_i\theta_i=0.
$$
Write $\rho(\theta)$ for the Perron root. The function
$$
             \log\rho(\theta)-\theta\cdot\xi
$$
is at least $q\delta/(8W)\|\theta\|$. Indeed along every directed cycle the Perron eigenvector inequalities multiply to give $\log\rho$ at least the mean of $\theta\cdot Y$, so one can maximize over the polygon. A global minimizer therefore exists. From now on evaluate at this minimizer.

Use a positive right eigenvector $g$ to form the transition probabilities on individual edges
$$
         P_e=\frac{e^{\theta\cdot Y_e}g(v)}{\rho\,g(u)}
           \qquad(e:u\to v).
$$
The stationary law $\pi$ is the normalized pointwise product of right and left eigenvectors. Differentiating the simple Perron root gives $\sum_e\pi_{\mathrm{tail}(e)}P_e Y_e=\xi$, by stationarity of the objective in the zero-sum plane and the fact that both sides sum to one. Denote this positive unit flow by $x_e=\pi_{\mathrm{tail}(e)}P_e$.

We need the following quantitative estimate, where $\mathcal H$ is the conditional entropy of the edge given the current word, in stationarity.
$$
 \mathcal H=-\sum_e x_e\log P_e=\log\rho-\theta\cdot\xi
 \le C W\delta\log(2/\delta),\qquad
 \|\theta\|+|\log\rho|\le C B .
 \tag{T4}
$$
The equality holds since the two eigenvector terms cancel under stationarity. For the upper bound, choose a color $i$ and a type of edge attaining the least proportion $\delta$. Given the input word, record just the set of columns of color $i$ for this edge type in the row, using **outgoing** vertical edges if the type is north. Write $m$ for the recorded set size. This determines the full matching of color $i$ in the row. Indeed recording the east edges determines the stays by the white vertices and conversely. Recording north instead determines the increments around the circle of the indicator of a horizontal $i$ by conservation. Two choices of its additive constant are impossible since a full horizontal circle of $i$ conflicts with the positive incoming content of $i$.

Deleting this matching leaves paths for the other two colors, with no interior cycle since a cycle would require the entire ring of stay and east edges, whereas $b_i<W$. The only free binary choices are for the cups, equal in number to the caps. Each cap uses a black vertex where an outgoing vertical $i$ was removed. Its two white ends on the row have different missing interior edge types, one east and one stay of color $i$. Indeed the path along the ring starts and ends at white sites and uses the ring in a single direction. These three witnesses of the three types are disjoint between distinct caps. Hence there are at most $m$ free choices, whichever type was recorded.

In stationarity $\mathbb E m=W\delta$. This follows for east from the seam identity for $M_i$ above, and hence also for stay. The entropy of the set of recorded columns is at most $W h(\delta)$ by subadditivity and concavity, with $h$ the binary entropy using natural logarithms. Therefore $\mathcal H\le W(h(\delta)+\delta\log 2)$. Combining with the lower bound $\mathcal H\ge q\delta\|\theta\|/(8W)$ and (T1) proves (T4).

For any prescribed path $\mathcal P$ of length $l$ from $u$ to $v$,
$$
       \mathbb P_u(\mathcal P)
           =e^{\theta\cdot Y(\mathcal P)-l\log\rho}g(v)/g(u).
 \tag{T5}
$$
In particular a path of length $l$ implies $g(v)/g(u)\le\exp(C l B)$. Using paths of length $W(W-1)$ in both directions and starting at a state of stationary mass at least $3^{-W}$, we find
$$
                \min_e x_e\ge\exp(-CW^2 B).
$$
Indeed go to the tail of a given edge and then traverse it. This very weak bound will only be used through its logarithm.

## 3. Exact endpoint and label counts

For every initial word $s$ let $\mathcal E_s$ denote the event of terminal word $t=L^{-c}s$ after $d$ rows and total label $n$ in (T2), assumed integral. We claim that, whenever $d\ge\exp(C W)$,
$$
            \mathbb P_s(\mathcal E_s)
                 \ge \exp[-e^{CW}\log(d+1)] .
 \tag{T6}
$$
Conditional on this event **all paths are equiprobable** by (T5).

First consider rounding any nonnegative circulation into integer counts. Decompose it into at most $|\mathcal A|$ multiples of directed simple cycles of length at most $|V|$, where $\mathcal A,V$ are the edges and vertices of the row graph. Round each multiple down, losing at most $|\mathcal A|\,|V|$ in absolute edge sum. If a circulation of total label $d\xi$ is rounded to $z_0$, add a path of length at most $W^2$ from $s$ to $t$, obtaining $z$. Set
$$
              N=z+\sum_{i=1}^3(n_i-Y_i(z))H_i .
$$
This vector is integral, has divergence $\mathbf 1_s-\mathbf 1_t$ and satisfies $Y(N)=n$, $\sum_e N_e=d$. By (T2) and (T3) the entire change from the original circulation is bounded in $\ell^1$ by
$$
          K-1=(2+W^2)(|\mathcal A|\,|V|+W^2+3W).
$$

We build in enough slack to guarantee positive counts even on very rare edges. Sum, for each edge, $K$ copies of that edge followed by a short directed return path to make a positive integer circulation $F$. Its mass $f$ is at most $\exp(CW)$. Choose $L_0=(1+100 W^2) f$. Then
$$
           \xi'=(L_0\xi-Y(F))/(L_0-f)
$$
is still in the polygon since $\|\xi'-\xi\|\le 2f/(L_0-f)< q\delta/(8W)$. Take a unit nonnegative circulation $y$ with this mean. For $d\ge L_0$ apply the preceding rounding and correction to
$$
             (d-L_0)x+(L_0-f)y+F .
$$
This has total label $d\xi$ with every entry at least $K$. Thus all resulting counts $N_e$ are positive and $\|N-dx\|_1\le 2L_0+K\le e^{CW}$.

Write $N_u=\sum_{e:u\to v} N_e$ with the sum over all outgoing edges. Choose a directed spanning tree pointing toward $t$. At each vertex order its outgoing multiset arbitrarily, requiring the last exit from each $u\ne t$ to be the designated tree edge. The walk from $s$ using the next unused exit stops at $t$ by divergence. Unused counts would then be balanced and any vertex with unused exits would force its successor in the tree also to have unused exits, impossible at $t$. This works also for $s=t$. Distinct lists give distinct paths. The fraction of all orders meeting the last-exit conditions is at least $d^{-|V|}$. Hence the probability in (T6) is at least
$$
          d^{-|V|}\frac{\prod_u N_u!}{\prod_e N_e!}\prod_e P_e^{N_e}.
$$
By the elementary factorial estimate $\log(m!)=m\log m-m+O(\log(m+1))$, the negative log of this expression is at most
$$
  C(|\mathcal A|+|V|)\log(d+1)
    +\sum_e N_e\log\frac{N_e}{d x_e}
    -\sum_u N_u\log\frac{N_u}{d\pi_u}.
$$
The last sum before its minus sign is nonnegative by relative entropy. For the middle sum discard negative terms and use the derivative of $z\log(z/(d x_e))$ on $[d x_e,d]$, bounded above by $1+\log(1/x_e)\le 1+CW^2 B$. The cost is at most $(1+CW^2 B)\|N-dx\|_1\le e^{CW}$. This proves (T6).
