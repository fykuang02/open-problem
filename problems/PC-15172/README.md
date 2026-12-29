# Hard-core occupancy through seven over maximum degree

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-15172](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15172). For any finite simple graph of maximum degree $\Delta$, sample an independent set $I$ with probability proportional to $\lambda^{|I|}$, $\lambda>0$. If $\lambda\Delta\le 7$, then
$$
 \mathbb E|I|\ge \sum_v w_v,\qquad
 w_v=\frac{\lambda}{1+(1+d_v)\lambda},
$$
with equality precisely for unions of cliques. This includes the uniform distribution on every graph of maximum degree seven. I do not settle arbitrary fugacities.

[Titov #2726](https://github.com/OpenRSI-Foundation/physics-commons/issues/2726) and its [proof](https://github.com/DTitovAI/physics-commons-research/blob/0f67fa9329f6a2bd23acf39b484a74f30dad2fd5/pc-15172-occupancy-charges/proof.md) established the range $\lambda\Delta\le 6$ and a separate path test. I reuse the oriented accounting identity and reverse insertion, distinguish the number of competing occupied sites, and retain the positive sectors even on orientations with losses. This increases the universal constant to 7. For example, $K_{2,7}$ at $\lambda=1$ lies outside both earlier tests. The essential new estimate is (5) below. A binary division into private and blocked sites misses the gain when there are several blockers.

## 1. Separating signs in the accounting identity

Set $k_v=|I\cap N(v)|$, $p_v=\Pr(v\in I)$ and $q_{xv}=\Pr(x\in I,k_v=1)$ for $x\sim v$. Swapping $x$ with $v$ proves symmetry of $q_{xv}$. Insertion at $v$ gives $\Pr(k_v=0)=(1+1/\lambda)p_v$. Thus
$$
 1=(1+1/\lambda)p_v+\sum_{x\sim v}q_{xv}+\Pr(k_v\ge2).
$$
Weight by $w_v$ and sum. Subtracting from $\sum_x w_x (1+1/\lambda+d_x)p_x$ gives the exact surplus
$$
 \sum_{x\sim v}^{\rm ordered}
 \mathbb E\left[{\bf1}_{x\in I,k_v\ge2}(w_x-w_v/k_v)\right]. \tag{1}
$$
The integrand is taken to be zero off its event. Denote the expected positive part by $G_{xv}$ and the expectation of the negative part in absolute value by $L_{xv}$. Call $x\to v$ bad if $h=w_v/w_x>2$. Only these directions can have losses.

Fix a vertex $x$ with bad outgoing directions. Write $A=\lambda d_x$. For $A<3$ let $M$ be the bad targets at $x$. For $A\ge3$ let $M=\{y\sim x:\lambda d_y\le3\}$. The latter includes every bad target since $A\le7$. Put $\ell=|M|/d_x$. Reserve three quarters of $G_{vx}$ for each bad $x\to v$. Put $s_{xy}=1/4$ if $y\to x$ is bad and $1$ otherwise. For each bad $x\to v$ we will prove
$$
 L_{xv}<\tfrac34 G_{vx}+\frac1{|M|}
 \sum_{y\in Y}s_{xy}G_{xy},\qquad
 Y=N(x)\setminus N[v]. \tag{2}
$$
The reverse reservation is used once. Each remaining positive part can occur in at most $|M|$ sums at $x$, even if that same direction has losses elsewhere in configuration space. This proves strict positivity if there are bad directions.

## 2. Local estimate

Fix the bad direction, set $B=\lambda d_v$, $b=\lambda|N(v)\setminus N[x]|$, $H=(1+A)/(1+B)>h>2$ and $q=q_{xv}>0$. Delete the $j$ extra occupied neighbors of $v$ from an outcome with $x\in I,k_v=j+1$. Each image is counted by $q$, with total preimage weight at most $b^j/j!$ times its own weight. Therefore
$$
 L_{xv}/(qw_x)\le F(b,h)=\sum_{j=1}^{6}\frac{b^j}{j!}
 (h/(j+1)-1)_+. \tag{3}
$$
No higher terms contribute since $h<8$.

Condition on the event defining $q$. For $y\in Y$ let $p_j$ be the conditional probability that $k_y=1+j$, let $r=p_0$, $D=\lambda d_y$ and $h_y=w_y/w_x$. Deleting the $j$ extra sites preserves the conditioning event. Hence
$$
 p_j\le rD^j/j!,\qquad r\ge e^{-D}.
$$
When $j=0$ we may remove $x$ and insert $v,y$. The image has $k_x=2$ and recovers $y$ as the occupied neighbor other than $v$. Its weight is multiplied by $\lambda$. The other values of $j$ give positive parts in the original image space of (1). In units of $qw_x$, the right side of (2) is consequently at least
$$
 \frac1{d_x}\sum_{y\in Y}
 \left[U(h)r+\frac{s_{xy}}{\ell}\sum_{j\ge1}p_j(1-h_y/(j+1))_+\right],
 \quad U(t)=\tfrac34 A(t-1/2). \tag{4}
$$
Here $p_j,r$ vary with $y$. The right side is affine in the displayed argument $h$ with all other quantities fixed. Since (3) is convex in that argument it suffices to verify the strict comparison at 2 and $H$. At 2 the loss is zero while $|Y|\lambda=A-B+b>0$.

Write $\delta=(B-b)/A$, so $|Y|/d_x=1-\delta$, $0\le\delta<1/2$ and $b\le(1-2\delta)B$. For $1<A<3$ the bracket at $H$ is at least $3/16$. Indeed $U(H)>9/8$. If $D\le3/2$ use $r\ge e^{-3/2}>1/6$. Otherwise $h_y\le\max(1,(1+A)/(1+D))\le8/5$, yielding at least $1/5$ per nonempty sector when $s_{xy}=1$. When $s_{xy}=1/4$ use $h_y<1/2$. On the other hand
$$
 F(B,H)\le 3-2\sqrt2+2/729<3/16 .
$$
The first summand bounds the maximum of $B(1-B)/(1+B)$, the second that of $B^2(1-3B)_+/6$, and $H<4$. Since $F(b,H)\le(1-\delta)F(B,H)$ this proves (2) in this range.

## 3. Keeping multiple blockers

Suppose $3\le A\le7$. Here $s_{xy}=1$ since $D\le7\le2A+1$. Multiply both sides by $7/A$. At fixed $H$, $B/A=1/H-(1-1/H)/A$ is increasing with $A$. Therefore the scaled loss is at most $(1-2\delta)F(8/H-1,H)$. Put $U=(21/4)(H-1/2)$. Since $h_y\le8/(1+D)$, the scaled bracket is at least
$$
 \frac{U+\ell^{-1}\sum_{j\ge1}t_j P_j(D)}
 {1+\sum_{j\ge1}t_j},\qquad
 t_j=p_j/r,\quad 0\le t_j\le D^j/j!,\qquad
 P_j(D)=\left(1-\frac{8}{(j+1)(1+D)}\right)_+ . \tag{5}
$$
In particular a site with $h_y>2$ can contribute a positive amount even though its one-blocker sector has negative sign. The weights in (5) are conditional on $x\in I,k_v=1$, so this credit is legitimate even if several bad directions compete for it.

Let $a$ and $g$ be lower bounds for (5) over $D\in[0,3]$ and $D\in[3,7]$ respectively. Write $a'=\min(a,g)$. At least $(\ell-\delta)_+d_x$ sites in $Y$ are in $M$. A sufficient bound for (2) is
$$
 (\ell-\delta)_+ a+(1-\delta-(\ell-\delta)_+)a'>
 (1-2\delta)F(8/H-1,H).
$$
This is piecewise linear in $\delta$ on $[0,1/2]$. At zero we test both $a$ and $\ell a+(1-\ell)g$ against $F$. At $1/2$ the left side is positive. At an interior break $\delta=\ell$ it suffices also to test $g>F$ for $\ell\le1/2$.

## 4. Finite rational proof of these scalar tests

Run `python -I -B check.py` with Python 3. The [certificate](check.py) uses only integer and rational arithmetic. The [output](check_output.txt) gives a minimum guaranteed margin of at least $331/5000$. Here is a full specification for independent implementation.

* Divide $[2,8]$ into intervals $[h,h+1/50]$, $[0,1]$ into $[l,r]$ of width $1/40$, and the two degree ranges into cells $[d,x]$ of width $1/25$. Use $F(8/h-1,h+1/50)$ as upper bound. In (5) use $U=(21/4)(h-1/2)$ and replace $\ell$ by $r$ for lower bounds.
* Replace $P_j(D)$ by $P_{\min(j,7)}(d)$, bound $t_j$ by $x^j/j!$ through $j=6$ and pool $j\ge7$ with upper capacity
$$
 \sum_{i=7}^{23}x^i/i!+\frac{x^{24}}{24!(1-x/25)}.
$$
The geometric tail dominates by successive ratios. These relaxations only decrease the minimum.
* For a fixed total added weight the cheapest allocation fills these capacities in order, since the prices increase. Between prefix sums the objective is fractional linear with positive denominator. Evaluate at zero and each full prefix. For speed the program represents each such value times $r$ by a line $(rU+\text{cost})/(1+\text{mass})$. Its lower envelope is formed in decreasing slope order, dropping a line whenever its interval ends before it starts. Equal slopes keep the smaller intercept. This supplies $a,g$ for the entire cell.
* Test $a$, both $la+(1-l)g$, $ra+(1-r)g$, and also $g$ if $l\le1/2$, against the loss upper bound. This covers every positive $\ell$, even the first interval adjoining zero.

This finishes (2). When no direction is bad all terms in (1) are nonnegative. In any noncomplete connected component a vertex of maximum degree has two nonadjacent neighbors, since otherwise its closed neighborhood is a whole clique component. Occupying exactly these neighbors gives strictly positive surplus at this vertex, as each of their weights is at least its own. Unions of cliques attain equality directly.

## References

[Davies and Kang](https://arxiv.org/abs/2501.03379), [Davies, Sandhu, Seo and Tan](https://arxiv.org/abs/2605.05149), [Titov, proof of #2726](https://github.com/DTitovAI/physics-commons-research/blob/0f67fa9329f6a2bd23acf39b484a74f30dad2fd5/pc-15172-occupancy-charges/proof.md).
