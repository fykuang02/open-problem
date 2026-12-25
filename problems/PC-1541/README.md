# PC-1541 · Positive association for chains and trees of three-coloring blocks

**Partial result.** Let $G=(A,B,E)$ be a finite simple bipartite graph with the uniform proper three-coloring law. Record $I_a=1_{\{f(a)=1\}}$ for $a\in A$. For every pair of increasing functions of these bits, the covariance is nonnegative in the following class.

* Start with disjoint blocks. In each block either $|A|\le 4$ with **arbitrary** $B$ and edges, or $|A|\ge 3$ and every partition of $A$ into three nonempty parts is met in all three parts by some one neighborhood $N(b)$.
* Grow a tree of blocks by repeatedly identifying a single observed vertex of a fresh block with an observed vertex already present. Disjoint unions are allowed.

Thus the four-site inequality in [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001541/) holds on such graphs, even when the four sites are spread over many blocks. This does not prove it on arbitrary graphs with four *marked* sites. The theorem is for three colors. Its small-block proof uses the included finite integer certificate. The opposite side size, degrees, number of distinct blocks and length of a chain of blocks are unbounded.

Peled and Spinka discuss this question in the paragraph “Positive association”, equation (66) and Figure 13 of [Three lectures on random proper colorings of $\mathbb Z^d$](https://arxiv.org/pdf/2001.11566). They explain a singleton versus conjunction inequality and give an obstruction to using the full FKG lattice condition. The present result concerns arbitrary increasing events within the specified class, including graphs where the lattice condition fails.

## 1. A gluing criterion

We prove that in every starting block the observed bits are associated, and remain associated after conditioning on either value of any one bit. The second assertion is only required of the starting blocks.

In a single gluing, each coloring of the old graph has the same number of completions, by color permutations in the new block. Given the old coloring, the law of the new bits depends only on the shared bit $i$, since the two colors other than 1 are interchangeable. It is the new block law conditioned on that bit. Its two versions are stochastically ordered in $i$: association in the free new block applied to the shared bit and any increasing function of the fresh bits gives this by dividing by the variance of the bit. For increasing functions $X,Y$ of the entire observed set, their conditional covariance given all old bits is nonnegative by the one-bit assertion. Their conditional means are increasing functions of the old bits by the stochastic order and monotonicity of $X,Y$. The covariance decomposition proves the claim by induction. For a disjoint union the same argument uses independence.

## 2. Blocks with no three-color image on the observed side

Discard isolated $B$ vertices, which contribute constants. Suppose the neighborhood condition for three parts holds. Any observed coloring using all three colors would leave a vertex of $B$ with no available color. For the binary partition $T,A\setminus T$ define
$$
v(T)=2^{\#\{b:N(b)\subseteq T\ \text{or}\ N(b)\subseteq A\setminus T\}}.
$$
This is the completion count for any fixed two-color assignment with this partition. Its logarithm is supermodular: the indicator of containing a fixed subset and that of being disjoint from a fixed subset are each supermodular. The weights for the **exact** set receiving color 1 are
$$
w(T)=2v(T)\quad(\varnothing\ne T\ne A),\qquad
w(A)=v(A),\qquad w(\varnothing)=\sum_{R\subseteq A}v(R)\ge 2v(\varnothing).
$$

To check $w(S\cup T)w(S\cap T)\ge w(S)w(T)$, take incomparable $S,T$. If their union is proper, supermodularity already suffices. If their union is $A$ and their intersection is nonempty, some neighborhood meets $S\setminus T,T\setminus S,S\cap T$. That factor alone contributes a ratio 2 in the lattice comparison for $v$, offsetting the factor lost at $A$. For complementary nonempty $S,T$, some neighborhood crosses the cut (split the larger part in two). It contributes a ratio 4. This proves the lattice condition, hence association by the finite FKG inequality. The lattice condition persists on fixing a coordinate, proving both block assertions. One can also obtain the implication without an external theorem by induction: conditional lattice weights on each slice are associated by induction, and the ratio of the upper to lower weights is increasing by the lattice condition. Applying association on the lower slice to this ratio and any increasing function gives stochastic domination. The two-slice covariance decomposition then proves association.

## 3. Reduction to a finite certificate

Pad the observed side to four vertices with isolated vertices, then take marginals. Label the four sites by bit positions 0 through 3. Isolated vertices and leaves on the opposite side contribute constants. A vertex with a four-site neighborhood gives the case of Section 2. So do at least three distinct three-site neighborhoods, since every surjection onto three colors has two rainbow triples. The remaining triple neighborhoods, up to permutation, are represented by one of the lists of binary masks
$$
[],\quad [7],\quad [7,11].
$$
Include all six pair masks $3,5,6,9,10,12$. For each type $e$ of neighborhood let $m_e$ be its multiplicity and $x_e=2^{-m_e}$. Pair variables belong to $[0,1]$ (absent pairs give 1), present triple variables to $[0,1/2]$.

For an assignment $a\in\{0,1,2\}^4$ use 0 to denote the distinguished color. Its observed mask is $u(a)$. Discard assignments rainbow on any present triple. A remaining assignment has normalized weight
$$
W(a)=\prod_e x_e^{d_e(a)},\qquad d_e(a)=|\{a_i:i\in e\}|-1\in\{0,1\},
$$
because a monochromatic neighborhood has two completions, a bichromatic one has one, and all $B$ vertices are independent given $a$. The removed normalization is $\prod_e 2^{m_e}$.

It suffices to check indicators $F,G$ of upward-closed families of masks: a general increasing function is a constant plus a nonnegative sum of threshold indicators. For pins, keep only assignments with the prescribed bit. Write $w_u=\sum_{a:u(a)=u}W(a)$ on this domain and $Z=\sum w_u>0$. The exact target is
$$
Z^2\operatorname{Cov}(F,G)=\sum_{u<v}w_u w_v\,[F(u)-F(v)][G(u)-G(v)]
$$
where the order in the sum is simply numeric. Comparable events are automatic by containment.

Each term has individual degree at most two. For each variable use the basis $((1-t)^2,2t(1-t),t^2)$ where $t=x_e$ for pairs and $t=2x_e$ for triples. The three rows in each matrix below give the coefficients of $1,x_e,x_e^2$ respectively, multiplied by 2 for pairs or 4 for triples.
$$
\begin{pmatrix}2&2&2\\0&1&2\\0&0&2\end{pmatrix},
\qquad
\begin{pmatrix}4&4&4\\0&1&2\\0&0&1\end{pmatrix}.
$$
Products of basis functions are nonnegative. Thus nonnegative coefficients suffice **over the entire box**, including every multiplicity. No grid sampling of probabilities is involved.

## 4. Reproduction and audit

Run `python -B check.py` with Python 3 and NumPy in this directory. The [certificate](check.py) generates the two sections of each up-set recursively by inclusion. It constructs a matrix with one row per tensor-basis index and one column per unordered mask pair, then dots each distinct row with the two-event signs. For pins it selects columns with both masks on the requested slice, in the natural order after deleting the fixed bit. It uses signed 64-bit integers. Every intermediate coefficient and absolute signed sum is bounded by $81^2\cdot 2^6\cdot 4^2$ because the products count at most all ordered pairs of assignments, each scaled by at most the common denominator.

The [output](check_output.txt) reports all 6,615 incomparable event pairs on four bits and 42 pairs on each of eight three-bit slices, over 729, 2,187 and 6,561 basis indices respectively. Every minimum is nonnegative, proving the two assertions used for gluing.

Finally, take just three vertices on the other side with masks $3,5,14$. Direct enumeration gives exact-mask weights $w_1=w_8=10$, $w_9=2$, $w_0=46$ in the unnormalized coloring count. Hence $w_1w_8=100>92=w_9w_0$. This seven-vertex block violates the FKG lattice condition while satisfying the positive association theorem. The calculation is checked independently at the end of the script.
