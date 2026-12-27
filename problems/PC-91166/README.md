# PC-91166 · A critical renewal criterion for confined ring polymers

**Partial result, unweighted tube.** For every fixed rectangular tube the unknot count divided by its exponential scale has a finite limit along even lengths. The limit may be zero. It is positive exactly in the recurrent finite-mean case described below. I give necessary and sufficient conditions for the full family of positive knot amplitudes using only critical sums over irreducible interiors. The criterion allows a leading contribution from composite interiors of infinite critical mass. No physical tube exhibiting this is asserted.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091166/) · [Work log](log.md) · [Arithmetic checks](check.py) · [Output](check_output.txt)

The question is the one-component part of [Beaton et al., Conjecture 2](https://arxiv.org/pdf/2204.06186v3), also discussed by [Beaton, Eng and Soteros](https://arxiv.org/abs/1811.12581). I use the oriented assembly of [Zhang and Cui, proposal 10250](https://github.com/OpenRSI-Foundation/physics-commons/issues/10250), in particular [their proof, §§4–5 and 7–10](https://github.com/DelicateNorman/tube-knot-entropy/blob/255f4313210df0ae592188c69b15dcf44eb19e7b/proof.md). Their sufficient spectral test gives analyticity beyond the critical radius and verified examples up to 18 transverse sites. This note replaces that hypothesis by a characterization at the radius itself. It does not verify the new conditions in all widths or certify a new rectangle. No rate of convergence is claimed.

## 1. Assemblies and notation

Take the nearest-neighbor tube with integer coordinates $x\ge0$, $0\le y\le M$, $0\le z\le N$, with fixed $M\ge N\ge1$. A simple ring has minimum $x=0$. Count edge sets without quotienting spatial symmetries. For now give the ring a direction and specify an oriented knot type $J$. Let $F_{J,n}$ count these oriented rings of length $n$. Write $0$ for the unknot and $f(J)$ for the number of nontrivial oriented prime factors with multiplicities. Converting back to an unoriented $K$ multiplies the count for either orientation by $b_K/2$, where $b_K$ is the number of distinct oriented lifts. Indeed reversing traversal pairs the two oriented collections when distinct. Mirror images are never identified by convention.

Between the extreme occupied layers cut at every half-integer plane crossed twice. Record the ordered state $(i,j)$ of distinct transverse sites where the positive and negative axial edges pass. A ring with cuts has a left cap, a word of interiors and a right cap. A cap has one arc. Each interior has two arcs going through, since pairing both ends on one side would close a separate component. Each piece has at least one integer layer, no further two-crossing section and no detached loop. Consecutive states must match. Conversely the matching list gives a single oriented ring by joining the two axial edges, with translations forced and no overlapping integer layers. Count a piece by its number of occupied lattice vertices. This weight is additive and on rings equals edge count.

Close the cut ends on each face by a simple arc on the cutting plane. Splitting along the planes, or along spheres completed away from the ring, gives the connected sum of these closures. Use the multiset of **oriented** prime factors, with uniqueness as in [Mastin, §2](https://arxiv.org/pdf/1411.2527). Write $J_1+\cdots+J_j=J$ for multiset union. For an embeddable $J$, all submultisets are embeddable by the strict trunk bound of [Beaton et al., Proposition 1](https://arxiv.org/pdf/2204.06186v3) and the maximum formula of [Davies and Zupan, Theorem 1](https://arxiv.org/pdf/1608.00019). These topological results are inputs.

Denote the matrix of irreducible interiors with closure $J$ and $n$ vertices by $H_{J,n}$, row for the incoming state and column for the outgoing state. Use $a_{J,n}^{T},b_{J,n}$ for the left and right cap counts and $c_{J,n}$ for rings without cuts. All are oriented. Normalize once and for all at the radius
$$
 R=\left(\limsup_{n\to\infty,\ n\ {\rm even}} F_{0,n}^{1/n}\right)^{-1}.
$$
It is positive by finite degree and the finite set of possible vertices at $x=0$. It is finite by planar rectangles. Write $H_J(t)=\sum_n R^n H_{J,n}t^n$, with the same convention for $a_J,b_J,c_J,F_J$, and put $G=H_0$, $Q=(I-G)^{-1}$ as formal series. Then
$$
 F_J=c_J+\sum_{A+J_1+\cdots+J_j+B=J}
 a_A^T Q H_{J_1}Q\cdots H_{J_j}Q b_B .                         \tag{1}
$$
Here $j\ge0$, each $J_i$ is nonempty, and caps may have empty type. Ordered lists are counted once, including lists with repeated equal entries.

Three facts about these matrices will be used.

1. For each state there is a one-layer unknotted cap, by a simple transverse path. Straight-through and single-site moves to an adjacent free transverse site give unknotted one-layer interiors. For the latter, the two paths can be made strictly increasing in $x$ from left to right with arbitrarily small perturbations. Joining the two points in each axial plane by a segment sweeps out a disk. The moves connect all ordered states since deleting one vertex leaves the transverse grid connected (each remaining site can reach the surviving perimeter along its row). Move the second label aside first if it obstructs the target of the first. Thus $G(t)$ is irreducible wherever finite at $t>0$, with diagonal terms of length two.
2. For each fixed $J$, beyond the transverse site count, the sum of the entries of either cap vector or of $c_{J,n}$ is bounded by a constant times $\sum_{a,b} (H_{J,n})_{ab}$. At a free extreme there is a transverse edge since each vertex there has at most one axial neighbor. Replace a deterministically chosen such edge by two outward axial half-edges. Do this on both free extremes for a no-cut ring. The layers are distinct for these lengths. The resulting arcs go through, the internal masks are unchanged and closure by a small detour restores the original type. The removed edges can be reconstructed from the new end sites, with the original choice of free faces specified. This is a bounded-multiplicity comparison at **the same vertex count**. The argument for a cap can also be seen by first closing its other face.
3. Every embeddable oriented prime $P$ has at least one interior of that type. Open both extreme edges of a representative as in step 2 and split at all internal cuts. A nontrivial representative has distinct extreme layers. Unique factorization forces one of the resulting interiors to carry $P$.

## 2. The criterion and amplitude

First, $G(1)$ is finite and $\rho(G(1))\le1$. Indeed for $0<t<1$ the unknot series converges. In (1) the fixed positive cap choices at both ends force every entry of $\sum_{k\ge0}G(t)^k$ to be finite, hence $\rho(G(t))<1$. If an entry of $G(t)$ diverged as $t\uparrow1$, close that entry by a fixed positive return path from fact 1. The weight of the resulting cycle would diverge, contradicting the radius bound on the matrix. This proves the assertion by monotone convergence and continuity in finite dimension.

When $\rho(G(1))=1$ take positive right and left Perron vectors $v,w$ with $w^T v=1$. Define
$$
 m=\sum_{n\ge1} n R^n w^T H_{0,n}v,\qquad
 h_J=(q-1)!\lim_{s\to\infty}s^{1-q}
              \sum_{n\le s} R^n w^T H_{J,n}v,\quad q=f(J)>0 .    \tag{2}
$$

**Criterion.** The desired positive, finite asymptotic amplitudes for all fixed embeddable types exist exactly when

- $\rho(G(1))=1$ and $m<\infty$,
- every limit $h_J$ in (2) exists and is finite. Zero is allowed for a composite type.

For a prime the second condition means summability and $h_P>0$ by fact 3. Under these conditions put $a=a_0(1)$, $b=b_0(1)$ and $f=f(J)$. Then for even $n$
$$
 \lim \frac{R^n F_{J,n}}{n^f}
 =\frac{2(a^T v)(w^T b)}{f!\,m}
     \sum_{J_1+\cdots+J_j=J}
         \prod_{i=1}^j \frac{h_{J_i}}m .                       \tag{3}
$$
The sum uses nonempty parts and includes the empty list for $J=0$. In particular the contribution of lists made entirely of primes is positive. The original common growth constant is $1/R$. For the unknot the limit on the left **always exists**. It is zero if the first condition fails, and positive as in (3) if the first holds, independently of the second.

## 3. Critical renewal, including the zero-limit cases

Write $Q_n=[t^n]Q$. If $\rho(G(1))<1$ then $Q_n$ is summable, and so is the scaled unknot sequence by (1) and fact 2. Otherwise the kernel
$$
 K_{ij}(n)=R^n (H_{0,n})_{ij}v_j/v_i
$$
is stochastic after summing over lengths and outgoing states. Its embedded finite irreducible chain has stationary probabilities $\pi_i=w_i v_i$. Successive transition lengths are positive and sampled with their destination using this kernel.

For a state $i$ whose transverse sites have checkerboard colors $c_1,c_2$ put $\delta_i=1+c_1+c_2\bmod 2$. Both caps there have length parity $\delta_i$, and all interiors from $i$ to $j$ have parity $\delta_i+\delta_j$. This follows by counting vertices on each bipartite path. The two axial offsets cancel in the through pair. Hence a return has even length, with positive probability of length two.

Starting at $j$, the mean length of the first return to $j$ is $m/\pi_j$, including infinite means. Indeed the embedded return time has finite mean by the positive probability of reaching $j$ within a bounded number of moves uniformly over starting states. Expected visit numbers before first return, including the starting visit, form an invariant row with entry one at $j$, so they are $\pi_i/\pi_j$. Summing the conditional expected outgoing lengths proves the formula by nonnegativity.

In half-length units let the return probabilities be $f_k$, and $u_n$ the scalar renewal probabilities, with $u_0=1$. Then $0\le u_n\le1$, $f_1>0$ and
$$
 u_n=\sum_{k=1}^n f_k u_{n-k}\quad(n>0),\qquad
 1=\sum_{k=0}^n u_{n-k}\sum_{l>k} f_l .
$$
The last equation partitions according to the last renewal by time $n$. Along a subsequence attaining the limsup of $u_n$, the recurrence and $f_1>0$ force $u_{n-1}$ to tend to the same value, by first cutting off the summable tail. Repeat for every fixed backward shift. The same argument works at the liminf. For finite mean apply dominated convergence in the second equation. For infinite mean apply finite truncations there at the limsup. Both give the reciprocal mean, interpreted as zero for infinite mean. From any initial state the first hitting distribution of $j$ has mass one and fixed parity. Convolve it with these return probabilities and undo the factor $v_j/v_i$. This yields
$$
 (Q_n)_{ij}=\frac{2 v_i w_j}{m}
       {\bf1}_{n\equiv\delta_i+\delta_j\pmod 2}+o(1)           \tag{4}
$$
with bounded entries. Fact 2 implies summable scaled unknot caps and no-cut counts. Convolving in (1) now proves the assertion for the unknot, since every choice of cap lengths gives the correct parity for even total length.

## 4. Necessity of the higher critical sums

Use the following elementary positive-series rule. For $d_n\ge0$ and an integer $k\ge0$,
$$
 (1-t)^k \sum_n d_n t^n \to H\quad(t\uparrow1)
 \quad\Longleftrightarrow\quad
 s^{-k}\sum_{n\le s}d_n\to H/k!                              \tag{5}
$$
for finite $H\ge0$. For $k=0$ this is monotone convergence. For $k>0$ the direction from sums to series follows by summing the cumulative counts against $(1-t)t^n$, using $\sum n^k t^n\sim k!(1-t)^{-k-1}$ by differentiation. Conversely set $t=e^{-1/s}$ and place mass $s^{-k}d_n e^{-n/s}$ at $u=e^{-n/s}$ in $[0,1]$. The moments of order $j\ge0$ tend to $H/(j+1)^k$. These are the moments of the image under $u=e^{-x}$ of $H e^{-x}x^{k-1}dx/(k-1)!$ on $x\ge0$. Polynomial approximation and bounded total mass give weak convergence. Integrate $1/u$ on $[e^{-1},1]$, zero elsewhere. Its discontinuity has zero limiting mass, which proves (5).

Suppose the target equivalences hold. By §3 and the radius of the unknot series, the common exponential scale must be $1/R$, $\rho(G(1))=1$ and $m<\infty$. For every $J$ with $f>0$, $(1-t)^{f+1} F_J(t)$ tends to a finite positive limit, by summing its even coefficient asymptotic (the even subsequence gives a factor $1/2$). Formula (4) implies $(1-t)Q(t)\to v w^T/m$ entrywise. Keeping only $a_0^T Q H_J Q b_0$ in (1) shows that $(1-t)^{f-1}H_J(t)$ is bounded entrywise, since all entries of the limiting row and column sandwiching the matrix after normalization are positive. Fact 2 transfers this bound to caps and no-cut rings of type $J$.

Proceed by induction on $f$. In $(1-t)^{f+1}$ times (1), the no-cut term vanishes. Each positive-degree cap loses a factor $1-t$ by the bounds just proved, so those terms vanish too. With empty-type caps and $j\ge2$, every part has fewer than $f$ factors. Replace the normalized $Q$ matrices by $vw^T/m$ with $o(1)$ error by boundedness of the other normalized factors. The remaining scalars $(1-t)^{f(J_i)-1} w^T H_{J_i}(t)v$ converge by induction and (5). This leaves just the $j=1$ term, equal after normalization to
$$
 \frac{(a^T v)(w^T b)}{m^2}
       (1-t)^{f-1} w^T H_J(t)v +o(1).
$$
It must converge. The prefactor is positive, proving the critical condition by (5). For $f=1$ there were no terms with $j\ge2$, which starts the induction.

## 5. From critical sums to individual coefficients

Assume the criterion. For a type of degree $q>0$ the scaled entries of interiors, caps and no-cut rings have cumulative sums $O(n^{q-1})$, using positivity of $v,w$ and fact 2. Degree-zero caps have bounded sums. Fix $f>0$ and consider any term with $j$ marked interiors in (1). At fixed lengths of all pieces other than $Q$, the bounded $Q$ entries give at most $O((1+n)^j)$ for their convolution. Each positive-degree cap therefore reduces the total bound to at most $O(n^{f-1})$. The no-cut term is also $O(n^{f-1})$.

Only degree-zero caps remain, so $j\ge1$. Replace every $Q_n$ by the main term in (4). The resulting error is $o(n^f)$. Indeed, for a given error tolerance, when all $Q$ lengths exceed a fixed cutoff, the error per tuple is bounded by a constant times that tolerance, and there are at most $O(n^j)$ choices at given other lengths. A short $Q$ length reduces this to $O(n^{j-1})$ with a cutoff-dependent constant. The sum of weights of the other pieces through length $n$ is $O(n^{f-j})$ in both cases.

Fix the intermediate states and lengths of caps and marked interiors, with combined length $l\le n$. For even $n$ the parities of the required $j+1$ lengths of $Q$ sum to $n-l$ modulo two. Subtract the required zero or one from each length and divide by two. Counting weak compositions shows that their number is
$$
 2^{-j}\binom{n-l+j}{j}+O_j((1+n)^{j-1})
$$
uniformly, including a bounded remainder too small to admit a composition. Thus in the leading term the parity restriction contributes a factor $2^{-j}$ independent of the intermediate states. The remaining matrices in (4) have rank one. Define
$$
 D(t)=(a_0(t)^T v)(w^T b_0(t))
       \prod_{i=1}^j \big(w^T H_{J_i}(t)v\big).
$$
The contribution to $R^n F_{J,n}$ of this ordered list is
$$
 \frac{2}{m^{j+1}}[t^n]\frac{D(t)}{(1-t)^{j+1}}+o(n^f).
$$
By (2) and (5), $(1-t)^{f-j}D(t)\to D_*=(a^T v)(w^T b)\prod_i h_{J_i}$. Before multiplying by the prefactor, the coefficient of $t^n$ in $D(t)/(1-t)^{j+1}$ divided by $n^f$ tends to $D_*/f!$. Indeed the coefficients of $D(t)/(1-t)^{j+1}$ are nondecreasing. Their partial sums through $n$ divided by $n^{f+1}$ tend to $D_* /(f+1)!$ by (5). Bound the coefficient between the averages on the adjacent intervals of length $\lfloor\eta n\rfloor$ to its left and right, then let $\eta$ decrease to zero. This works also for $D_*=0$. Summing yields (3).

## 6. What remains open and what was checked

A proof of recurrence and finite mean for all widths would settle the unknot prefactor. Given that, a prime has the desired positive amplitude exactly when its irreducible critical series is summable. Two prime factors in a single interior only require convergence of the average of its scaled weights, which can have a positive limit. Equations (2)–(3) allow that term to change the leading amplitude. I have not established those critical bounds for arbitrary widths.

Run the following in this directory with Python 3 and assertions enabled. Only the standard library is used.

```text
python -I -B check.py
```

The checks compare exact formal coefficients on a toy renewal system with two parity classes, verify an infinite-mean example and test the parity composition factor. These examples test the proof's normalization. They are abstract kernels with no claimed realization as tube counts. See [the output](check_output.txt).
