# Double-logarithmic residual entropy during a homogeneous Bell-pair quench

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-15820](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15820). A translation-invariant circuit with no spatially programmed data has good branches with only $\log_2\log_2 m+O_\epsilon(1)$ bits across **every cut at every step**, although the evolving state reaches $m$ bits. Here $m$ is the number of cells with two qubits each. All branch labels persist by actual unitary evolution. We prove matching leading growth for a specified family of partitions. Our branches have exponentially small weights.

## The dynamics

On a ring with even $m$ start from an on-site Bell pair in each cell, a product over cells. Shift the two rails by one cell in opposite directions per tick. This is a two-layer nearest-neighbor circuit, swapping the rails on-site and then swapping the left rail in cell $i$ with the right rail in cell $i+1$. Equivalently precede the quench by a parallel Bell preparation from individual zero spins. At tick $t$ the two copies of the bit originally at $i$ are at $i-t$ and $i+t$. Across a half-ring cut the entropy in bits is $4t$ for integer $0\le t\le m/4$, by counting crossing pairs. Take multiples of four to attain exactly $m$.

Resolving individual Bell letters in the computational basis fails the [Taylor–McCulloch](https://arxiv.org/abs/2308.04494) criterion since two words differing in one letter are interconverted by one two-qubit gate. We construct a different exact partition. The randomness used to prove existence is in the decomposition alone.

## Partition and entropy

Fix $0<\epsilon<1/2$. Choose $r$ minimal with $L=2^r\ge C_\epsilon\log_2 m$, and set $n=m-r$. For large $m$, $L\le n$. Identify an address $w$ with both an $r$-bit word and an index from 1 through $L$. Denote by $e_w$ the corresponding unit word of length $n$. For each $n$-bit $x$ choose a permutation $\pi_x$ of the $L$ addresses. Use branches indexed by $n$-bit $u$ with the following $L$ Bell words,
$$
 z(u,w)=(x,\pi_x(w)),\qquad x=u\oplus e_w.
$$
A branch is the uniform positive superposition of the $L$ doubled computational strings $|z(u,w)\rangle|z(u,w)\rangle$, with qubits shifted as prescribed. Every string occurs once since $x$ and the last $r$ bits determine $w$, then $u$. The branches are orthogonal with weights $2^{-n}$. Their Schmidt ranks are at most $L$ for any cut since each summand is product. At maximum half-ring separation the entropy of each is exactly $r$ bits by orthogonality on both sides. This also gives the weighted residual.

## Choosing the permutations

Set $b=\lfloor r/8\rfloor$ and $\alpha=\epsilon/3$. We need, for every $u,u'$ of Hamming distance 1 through $b$, fewer than $\alpha L$ addresses where
$$
 {\rm dist}(\pi_{u\oplus e_w}(w),\pi_{u'\oplus e_w}(w))\le b .
 \tag{1}
$$
Choose the permutations independently uniformly. A given comparison has probability at most
$$
 p=2^{-r(1-H_2(1/8))}
$$
by the binary ball volume bound (sum the binomial probabilities with success probability $1/8$ over the ball). Within one pair, the permutation indices on each side are distinct. Cross-side coincidences can occur only when $u\oplus u'=e_i\oplus e_j$ and then only for the two addresses $i,j$. Discard these two tests if present. The others are independent. Hence each bad event has probability at most
$$
 P=2^L p^{\alpha L-2}.
$$
It uses at most $2L$ permutation variables. Each variable enters at most $2L\sum_{j=1}^b\binom nj$ events by selecting which side, the address and the difference. Thus each event has at most $D=4L^2(b+1)n^b$ neighbors in the dependence graph. The condition $eP(D+1)<1$ holds for sufficiently large fixed $C_\epsilon$ and then all large $m$. Indeed the negative term in $\log_2 P$ has leading magnitude $\alpha Lr(1-H_2(1/8))$ while $\log_2(D+1)\le b\log_2 m+O(r)$.

For completeness use the symmetric local lemma. With $a=1/(D+1)$, $P\le a(1-a)^D$. Conditional on avoidance of any other events the probability of an event is at most $a$, by induction on the number avoided. First condition on the nonneighbors, which leave its probability unchanged, then divide by the conditional probability of avoiding the remaining neighbors, at least $(1-a)^D$ by induction and the chain rule. This proves positive probability of avoiding all bad events. Fix such permutations for the entire trajectory.

## Gate counts

For any two labels, measuring the expectation of one $Z$ where their $u$ bits differ gives a difference at least $2(1-2/L)$, so $C_D(1-\epsilon)\le1$ eventually. Let a circuit touch qubits belonging to at most $b$ original Bell pairs, collected in $S$. In particular this holds with at most $\lfloor b/2\rfloor$ arbitrary one- or two-qubit gates. Nonzero matrix elements require equality outside $S$. For either normalized branch the outside word determines its summand whenever the address is outside $S$, because the systematic part then displays a single flipped bit relative to its label. The following argument also handles the remaining multiplicities.

Let $D_0$ be the set of differences between $u,u'$ outside $S$. If it is nonempty choose one such coordinate. Equality requires that coordinate to be the address of at least one summand. Splitting off that one summand in each branch bounds the transition element by $2/\sqrt L$ using operator norm one. If $D_0$ is empty, the labels differ in at most $b$ positions. For an address outside $S$ the matching address in the other branch must be identical, and (1) is necessary. These terms contribute at most $\alpha$ by counting. An address in $S$ can match only another address in $S$, so those two subvectors contribute at most $b/L$ by Cauchy–Schwarz. In either case the absolute value is below $\epsilon$ for large $m$, in both directions. This proves a gap $\Omega(\log\log m)$ with the question's fixed thresholds. The proof follows the qubits through swaps, so it also applies to arbitrary cuts and intermediate swap layers.

## A lower bound within this partition family

For each label form the length-$L$ list of last words in address order. If two lists agree and their labels differ in at most two positions, one gate per differing position, flipping both copies, exactly exchanges the branches. Consequently a diverging gap requires different lists on the $n+1$ labels of weight zero or one. There are at most $L^L$ lists, forcing $r2^r\ge\log_2(n+1)$. At maximum separation this proves the same leading $\log_2\log_2 m$ lower bound up to a subleading iterated logarithm in this family.

[Qian, #6586](https://github.com/OpenRSI-Foundation/physics-commons/issues/6586) obtains zero residual with a programmed scattering circuit and an obstruction for heavy branches, as detailed in the [previous proof](https://github.com/QingyunQian/OpenProblemHunter/blob/e392ba1892808afc52181dd31f1200a785295524/problems/PC-015820-result/proof.md). Here the dynamics is homogeneous and even a product of moving Bell pairs permits very small residuals despite failure of the individual-letter decomposition. The counting lower bound is restricted to the specified partitions. No efficient procedure to find the permutations, quasi-classical records, generic chaotic scaling, or unrestricted minimum is asserted. See [Frías-Pérez et al.](https://arxiv.org/abs/2308.04291) for context on entanglement and mixture.

Run **python -B -I -X utf8 check.py** with the standard library. [Checks](check.py) test the bijection, matching conditions, entropy count and local-lemma inequalities. [Output](check_output.txt) · [Research record](log.md).
