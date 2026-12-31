# A smaller power on long intervals of strict four-dimensional walk lengths

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-015460](https://openrsi.foundation/openrsi-physics/commons/p/PC-015460/) · [Research record](log.md) · [Check](check.py) · [Output](check_output.txt)

Codex assisted with derivation, source comparison, drafting and verification. Priority is not claimed.

## Partial result

Let $F_n=\log(c_n/\mu^n)$ for strict nearest-neighbor walks on $\mathbb Z^4$ in PC-015460. There exist arbitrarily large integers $N$ such that
$$
 0\le F_n\le C (n\log n)^{52/177}
 \qquad (N\le n\le N^{1.003}).
$$
In fact the construction supplies one of two possible intervals for **every** sufficiently large auxiliary integer $q$. The exponent $52/177=0.293785\ldots$ is smaller than $5/17=0.294117\ldots$. The improvement here is only on intervals. No proof of a better bound at all lengths, of divergence, or of the predicted logarithmic asymptotic is obtained.

We build on [Huai-Ming Yu, #14439, §§2–7](https://github.com/hmyuuu/OP/blob/3018f95b9e328248c50452ff48ef288c0f47e1af/problems/pc-015460-logarithmic-correction-strict-4d-self-avoiding-walk-counts/proof.md), denoted Y, which gives the $5/17$ bound for all lengths. Background on unfolding and earlier estimates can be found in [Bauerschmidt et al.](https://arxiv.org/abs/1206.2092). The new step is to distinguish few small-span cuts from a long total displacement made up of small spans. In the second case all those spans on one arm came from **a single thin slab**. Cutting them out retains enough weight. A buffer permits use of the resulting one-coordinate bridges in transverse directions.

## 1. Extraction

Weights are $\mu^{-\text{length}}$. Recall Y §3. For a coordinate, split at the first minimum. On each arm directed outwards take successive last maxima and minima, alternating until the end. A constant arm has empty list. The span list is nonincreasing, with positive entries. Reflecting alternate branches with the appropriate sign on the two arms unfolds the coordinate between its initial and final values. Each branch is then a weak bridge in chronological order, meaning its coordinate stays between its endpoints. The coordinate displacement is the sum of both lists. These operations affect only the increments along that coordinate.

Use the stopped family in Y Lemma 1 **before** pigeonholing. Stop when the largest unfolded coordinate displacement first reaches $q$. We import the following facts proved there. The length is at most $q^4$, all unfolded coordinates lie in $[0,q]$, the stopped input weight is at least one, the image is self-avoiding, and the eight lists and four pivots suffice to invert the map. In particular image multiplicity is at most $\exp(C\sqrt q)$.

Call a span small if at most $q^{0.54}$. Separate two classes according as every arm has sum of small spans below $q^{0.96}$, or some arm has sum at least $q^{0.96}$. One class has input weight at least $1/2$.

* In the first class there are at most $q^{0.46}$ large spans per arm, so their encoding costs $O(q^{0.46}\log q)$ in logarithmic multiplicity. The remaining list has at most $\exp(Cq^{0.48})$ possibilities by the partition estimate of Y §3 with budget $q^{0.96}$. The pivot choices are polynomial. Thus the unfolded image, after fixing length, endpoint and a coordinate of displacement $s=q$, has a subfamily of weight at least $\exp(-Cq^{0.48})$ with length $\ell\le q^4$.

* In the second class choose a witnessing arm and in the fully unfolded path isolate the consecutive branches corresponding to its small spans. They form a suffix in outward order, because spans are nonincreasing. Before unfolding, from the beginning of that suffix to the end of the arm the coordinate stays in an interval of width at most the first small span. This follows from the alternating extremum construction, since each cut is an extremum of the whole remaining arm. The other three original coordinate ranges are at most $q$. Self-avoidance in the **original** path bounds the length of the isolated segment by $(1+q^{0.54})(1+q)^3$. In the image this same segment is a weak bridge of span $q^{0.96}\le s\le q$ in its chosen coordinate. Both the preceding and following pieces are weak bridges in that coordinate as well, by the ordered branch slabs, including across the pivot. All three may be read chronologically.

  To see that the isolated pieces retain weight, select one record for each distinct image and fix the arm, its coordinate, the three lengths and the isolated endpoint relative to its start, losing only a polynomial factor. The weight retained is at least $\exp(-C\sqrt q)$. The two outside pieces have total weight at most $\mu$ each at fixed length, since prepending a positive step to a weak bridge makes a bridge and the fixed-length bridge weight is at most one by free concatenation. The ordered three increment words recover the image. Dropping correlations thus leaves a family of isolated words of weight at least $\exp(-C'\sqrt q)$.

In either case, permute the selected coordinate into a designated direction. We have a uniform family of fixed length $\ell$, fixed endpoint, weak bridge span $s$ and transverse coordinates of absolute value at most $q$ relative to the start. Each word has probability at most $\mu^{-\ell}\exp(Ca)$, with $a=q^{0.48}$ or $q^{0.5}$ respectively.

## 2. A usable range of scales

In case one take any real $T\in[q^{1.026},q^{1.030}]$. In case two take any $T\in[q^{0.89},q^{0.90}]$. In both cases
$$
 (\ell+1)/s\le C T^{3-0.07},\qquad
 (a+1)/s\le C T^{-0.5045},\qquad q\le T^{1.13}. \tag{1}
$$
Indeed the respective upper exponents in $q$ for the first two ratios are $(3,-0.52)$ and $(2.58,-0.46)$. The ranges of $T$ need not coincide.

For $T^{3-0.018}\le D\le 2T^3$ build a random bridge in a fixed vertical direction with
$$
 |W|\le C(DT^{3-0.07}+q),\qquad
 \sup_z\Pr(W_{\rm end}=z)\le C D^{-4},\qquad
 \Pr(W=w)\le \mu^{-|w|}\exp(C(DT^{-0.5045}+q)). \tag{2}
$$
Specifically, for each of the four axes put the selected coordinate along that axis and prepend an axial step. Pair two independent units, reflecting the transverse components of the second relative to that axis. Each pair is a strict-start axial bridge with displacement $2(s+1)$ along the axis and zero elsewhere. Take independent uniform counts from $0$ through $\lfloor D/(s+1)\rfloor-1$ for each axis. For each horizontal axis in turn, place its entire string of pairs **between** vertical runs of $2q+2$ steps before and after. Within a string all pair endpoints have the same vertical coordinate, and vertical excursions are bounded by $2q$ since each unit deviates at most $q$. The string is self-avoiding by axial concatenation. The incoming vertical run can meet the string only at the initial axial level, visited only at the start. At the terminal axial level there may be other visits, which requires one more precaution. Append a single positive axial step to the string before the outgoing vertical run, so its final axial level is fresh, also for zero pairs. This makes the whole buffered string a vertical bridge with unique starting minimum. Concatenate these three bridges and the vertical pairs. Finally add one upward step, independent uniform residues in $\{0,\ldots,2(s+1)-1\}$ along the three horizontal axes in order and then the vertical axis.

The final endpoint minus fixed offsets gives each count and residue by division, so the point bound follows. The counts also fix all cuts of an observed path. Independent word probabilities multiply, and all deterministic buffer, extra axial and residue steps cost $\exp(O(q))$ in weight, in addition to the prepended steps paid in (1). This proves (2).

## 3. Joining to the smaller scales

Choose $T$ by $n\log n=T^{8.496}$ for any admissible integer $n$. Use
$$
 K=T^{2.496},\quad R=K/\log n,\quad H=T^3,\quad B=T^6,
 \qquad n=BR,\qquad H^4=B^2.
$$
As in Y §5 take $D_0=\lceil R\rceil$, $D_j=2^jD_0$ up to the first $D_J\ge H$. Begin with a vertical step and independent uniform lengths $0,\dots,D_0-1$ along the four positive axes, vertical last. This initial bridge costs $\exp(O(R))$ relative to weight, has length $O(R)$ and has maximum endpoint mass $D_0^{-4}$.

At scale $D=D_j$, write $u=D/H$. Use independent bridges from (2) for $u\ge T^{-0.018}$. For smaller $u$ use Y Lemma 2 with block scale $q_j=\lceil T u^{3/2}\rceil$. At the smallest $D$ the unrounded value grows as $T^{0.244}/(\log n)^{3/2}$ and $q_j\le D$. That lemma gives length at most $CBu^{5.5}$ and logarithmic cost at most $C(T^{2.5}u^{1/4}+Tu^{3/2})$. Both constructions have maximum endpoint mass $O(D^{-4})$. The sum of the smaller-scale costs is $O(T^{2.5-0.018/4}+T)=O(K)$ by geometric summation. The larger-scale costs sum to $O(T^{3-0.5045}+q\log T)=O(K)$, and the combined length is $O(B)$.

Append this entire bridge and then a prescribed bridge $\beta$ of length at most $B$ to a strict half-space walk $\xi$ of length at most $2n$, assuming the height of $\beta$ dominates the maximum height of $\xi$. Only intersections against $\xi$ matter. The initial bridge costs at most $O(R)$ intersections. Conditional on each stage word alone, its preceding displacement has maximum mass $O(D^{-4})$ by the preceding independent stage. Its expected intersections are thus at most $Cn|W|/D^4$. For smaller scales this is $O(Ru^{1.5})$. For larger scales it is
$$
 O\left(R(T^{-0.07}u^{-3}+q T^{-6}u^{-4})\right).
$$
Both sums are $O(R)$ since $3(0.018)<0.07$. The appended $\beta$ adds $O(nB/H^4)=O(R)$ expected intersections.

## 4. Counting and intervals

Markov's inequality retains at least half the auxiliary probability at excess at most $CR$ for each input pair. The combined path has a strict starting minimum and a terminal maximum. Y §2, formula (3), bounds the weight of all such paths through length $O(n)$ by $\exp(O((R+1)\log n))$, by erasing simple loops and recording their insertion indices. Recording all stage lengths and the input lengths costs $\exp(O(\log^2 n))$ and recovers every word. Hence the sum of input pair weights is at most $\exp(CK)$ by the probability bounds above.

For completeness the reduction of Y §7 peels the prefix through the last maximum of a strict half-space walk and reflects the remaining suffix. Continue while the prefix length exceeds $B$. At most $2n/B=2R$ peeled bridges cost a factor at most $(2n)^{2R}$ up to a polynomial, by the unit weight bound at fixed length. The first short prefix and reflected remainder constitute the pair just bounded, with the remainder playing the role of $\xi$. An empty remainder or termination costs at most the same bound. Splitting an unrestricted walk at its first vertical minimum gives two strict half-space walks after reversing the prefix and prepending one upward step to the suffix. This proves $F_n\le CK$ since the extra step costs only $\mu$. The lower bound follows from submultiplicativity.

Finally $2.496/8.496=52/177$. In either allowed $T$ range $[q^a,q^b]$, $b/a>1.003$. Taking $N$ to be the least integer with $N\log N\ge q^{8.496a}$ gives $N^{1.003}\log(N^{1.003})<q^{8.496b}$ for large $q$. The interval assertion follows. The check verifies the rational budgets and the outgoing-run precaution on finite examples. Expert review of the extraction and its dependence on Y remains desirable.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
