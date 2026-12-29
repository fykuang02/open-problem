# An eight-site test for the boost commutator at every level

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-4416](https://openrsi.foundation/openrsi-physics/commons/p/PC-004416/) · Finite-size strengthening

[Blakeney, Corcoran and de Leeuw, §6.6](https://arxiv.org/abs/2605.28946) motivate the count. [Abylkairov, §§3–6](https://github.com/sultan11th/physics-commons-research/blob/ecd5088d914b010e00f47b6887f185f9994feee8/pc-4416/proof.md) classifies the coupling directions and gives a one-length test for even $L\ge 2k+9$. Here the testing length is **eight**, independent of $k$. There is also a stability estimate for an inexact matrix test.

Write $B_L=[Q_2,Q_3]$ for the zero-extra-term charge in the problem. In the orthonormal fusion-path basis let $\epsilon$ be the maximum absolute entry of $B_8$. Then for every $k\ge7$ and even $L\ge4$,

$$
\|B_L\|_{2\to2}\le 557 L\epsilon .
$$

Thus testing length eight exactly detects commutation at every even length from four onward. To relate this to the question's *eventual* commutation criterion, the same proof below with a longer testing length also works. In particular, combined with #7173, the exact zero locus at eight has three projective points at level seven and two from level eight onward. I do not infer proximity of couplings to these points from a small residual.

## Local reduction

Use doubled height labels $0,\ldots,k$. Adjacency is

$$
|a-b|\le3\le a+b,\qquad a+b\le2k-3,\qquad a+b\ \text{odd}.
$$

The orthonormal basis consists of based closed walks of length $L$. Every vertex has at most four neighbors, consecutive on the opposite parity list. Each $h_i$ acts only on the middle height of a two-edge segment and preserves its ends. Hence $[h_i,h_{i+2}]=0$. Jacobi cancels the two outer commutators in the expansion, giving

$$
B_L=\sum_i C_i,\qquad C_i=[h_i+h_{i+1},[h_i,h_{i+1}]].
$$

This identity from #7173 also holds for $L=4$. I prove the estimate for **any** fixed translated three-edge matrix $C$ preserving the two ends. No symmetry or fusion identities of $C$ are needed.

For entries changing two neighboring heights only one summand contributes. A path $a,b,c,d$ supporting this transition can be closed at length eight with the same exterior on the two sides of the matrix element by retracing and inserting a backtrack. For entries changing just one height the two contributing summands depend on a four-edge path. Retrace it to close at length eight. Thus every off-diagonal entry at any $L$ has modulus at most $\epsilon$. In each row or column there are at most $3L+9L$ such entries. Longer testing lengths follow by adding backtracks outside each displayed segment.

## The diagonal as a sum over walks

Write $f(a,b,c,d)$ for the diagonal of $C$. Use $S_m f$ for the sum over all consecutive cyclic windows in a particular based walk of length $m$. Thus $|S_8f|\le\epsilon$ on all eight-walks.

Fix an edge $b,c$ and close the variable endpoints by the word

$$
a,b,c,d,c,b,c,b.
$$

The choices $a\sim b,d\sim c$ are independent. The only window containing both variable positions is $(a,b,c,d)$. Subtract the sums at four corners of a rectangle of choices in $a,d$. The mixed difference of $f$ has modulus at most $4\epsilon$. Freezing one reference choice of each endpoint for each $b,c$ now gives

$$
f(a,b,c,d)=u(a,b,c)+v(b,c,d)+r(a,b,c,d),\qquad |r|\le4\epsilon.
$$

Indeed use the two slices at the reference choices and subtract their common value once. The cyclic sum of $u+v$ equals that of the single two-edge function $w(a,b,c)=u(a,b,c)+v(a,b,c)$. Consequently $|S_8w|\le33\epsilon$.

Repeat with $a,b,c,b,e,b,e,b$ for fixed $e\sim b$. Only one three-vertex window sees both $a,c$. Thus $w=g(a,b)+h(b,c)+r'$ with $|r'|\le132\epsilon$. For $K=g+h$ on edges this leaves $|S_8K|\le1089\epsilon$.

Let $K_s,K_a$ denote its symmetric and antisymmetric parts. Alternating on one edge gives $|K_s|\le1089\epsilon/8$. Going around a square twice and comparing with its reverse gives $|S_4K_a|\le1089\epsilon/2$.

Every simple cycle of length at least six has a chord. Indeed otherwise order its even vertices by height. Each odd vertex on the cycle must be adjacent to precisely two of these, consecutive in the order by the interval property. A cycle through at least three distinct positions on a line cannot use only consecutive pairs. Splitting at chords reduces a simple cycle of length $m$ to $(m-2)/2$ squares. Internal edges cancel for $K_a$. General closed walks split at repeated vertices into simple cycles and backtracks, so $|S_LK_a|\le L\cdot1089\epsilon/4$.

Combining the two remainders and the two edge bounds gives

$$
|S_Lf|\le L\epsilon(4+132+1089/8+1089/4).
$$

Adding the off-diagonal costs bounds both the maximum absolute row sum and column sum by $557 L\epsilon$, proving the result. For an exact zero at any even test length $m\ge8$, insert extra backtracks on fixed edges in the two mixed-difference words, and pad the four-cycle by backtracks after the symmetric part is zero. The same argument yields the exact conclusion for all $L$.

## Scope of the length bound

No single shorter even test from length four works uniformly for **arbitrary** end-preserving $C$. For a diagonal term take the indicator of a given ordered pair of heights at distance $r$, minus the reversed indicator. It sums to zero on every ring of length $2r$. For $r=2$ and pair $(0,2)$ it sums to 1 on $(0,3,2,3,4,3)$. For $r=3$ and pair $(2,1)$ it sums to 1 on $(2,3,4,1,4,3,4,3)$. All these walks exist at every level in question. This leaves the minimum possible testing length for the specialized commutator family open.

## Prior Commons work and reproducibility

- [Y. Sultan Abylkairov, #7173](https://github.com/OpenRSI-Foundation/physics-commons/issues/7173) · [materials](https://github.com/sultan11th/physics-commons-research/tree/ecd5088d914b010e00f47b6887f185f9994feee8/pc-4416)

Run `python check.py` in this directory. See [output](check_output.txt) and [research log](log.md). Developed with OpenAI Codex assistance for derivation, checks and drafting. This research note has not been independently refereed.
