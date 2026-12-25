# A generator factorization that permits equilibrium reconstruction beyond the prediction rank

**PC-90064, partial result.** I prove the implication in the question for a class with unrestricted conditional ranks and unrestricted joint incoming ranks. For example the class includes laws whose canonical generator has rank at most one **per off-diagonal label block**, with each diagonal block scalar or a scalar plus a positive rank-one term. The minimum number of equilibrium states in this class is given by a sum of completely positive ranks. It can be quadratic in the reflected rank.

The construction allows more equilibrium states than prediction dimensions. It uses the canonical representation in [Chen #1111](https://github.com/OpenRSI-Foundation/physics-commons/issues/1111), in particular [Section 2](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md). The single incoming direction there is a restriction on the **combined** range of all incoming blocks at a high-rank label. Here they may together span the label space. A separate condition on within-label generators is important in my argument. Merely checking completely positive mirrored Grams would be insufficient, as emphasized by [Complete positivity and equilibrium realizations of reversible observations](https://hexagonmath.org/pdf/2611.00658v1). Compare [Aznagulov](https://arxiv.org/abs/2609.14623) and [the sensor problem](https://arxiv.org/abs/2611.24898) for related realizability and cost questions. For matrix CP-rank background see [Fawzi and Parrilo](https://arxiv.org/abs/1404.3240).

## Input: the intrinsic symmetric representation

Suppose $E_{\rm fin}=0$ and exact finite realizability as in the card. I use that the law is a cylinder limit of sampled finite equilibria. Indeed one may replace a competitor by its reversible companion with stationary flows averaged in the two directions. The relative entropy from competitor to companion over time $m\Delta$, with the same stationary initial law, is at most $m\Delta\sigma/2$ by convexity in the comparison flows, comparing the original and reversed flows. Pinsker and projection give the assertion at each finite $m$.

Here is the construction from #1111, recalled for precision. Use the real Gram representation of reflected words, with two words read outwards starting at a common frame. Their entry is the probability of that combined event. The empty word $v$ imposes no conditions, and $\|v\|=1$. In a finite equilibrium these vectors are the forward predictive probabilities conditional on the central microstate, multiplied coordinatewise by the square root of the stationary mass. Reversal and conditional independence give their Gram entries. In the limit the Gram is positive semidefinite of finite rank $r$, since any exact finite model factors it by past and future probabilities. Use its spanning representation. Let $E_a$ be the orthogonal projection keeping words starting in $a$, with $E_a v=v_a$ the one-letter vector. Let $T$ act by summing the vectors obtained by prepending each possible letter. These rules descend because they are contractions in every approximating Gram metric. The $E_a$ resolve the identity, $Tv=v$ and $T$ is a positive semidefinite self-adjoint contraction by the same limiting argument. Use only active labels and write $\mathcal H_a=E_a\mathcal H$, $r_a=\dim\mathcal H_a$.

The entries $\langle v_u,T^k v_w\rangle$ for $k\ge0$ are the corresponding reflected probabilities separated by $k$ frame intervals. They factor through the $k$th power of the exact finite model's sampled matrix. Its characteristic polynomial therefore annihilates $T$, so $T$ is invertible. Its powers tend to $vv^\top$ by ergodicity of the exact model. Thus
$$
 A=\Delta^{-1}\log T,\qquad A\le0,\qquad \ker A=\mathbb R v .
$$
The data above are intrinsic up to isometry. In particular the tests below refer to this representation whenever it exists. Failure of these preliminary necessary properties already excludes $E_{\rm fin}=0$.

Let $C_a$ be the closed conic hull in $\mathcal H_a$ of prediction vectors
$$
 E_a T^{s_1} E_{a_1} \cdots T^{s_l} E_{a_l}v,\qquad s_i\ge0,
$$
including $v_a$. These cones are acute (all pairwise inner products nonnegative), span by integer words and are carried into one another by $E_aT^s E_b$. In fact we need a stronger property.

**Finite dictionary lemma.** The Gram of any finite list in $C_a$ is completely positive, i.e. a Gram of entrywise nonnegative vectors. The number of coordinates can be taken at most $r_a(r_a+1)/2$.

For actual fractional-time predictions, polynomial approximation of $x^s$ on $[0,1]$ ($s=0$ is constant one) and telescoping show convergence of their Gram entries from the approximating equilibrium laws. Integral powers give cylinder events. In the approximants the fractional powers really are reversible transitions at the corresponding times, hence the predictions are nonnegative in microscopic coordinates. This gives complete positivity in the limit and for finite sums with nonnegative coefficients and further limits. For the closure step on lists of size $l$, a CP Gram is a sum of outer products of nonnegative columns. By conic Carathéodory in the symmetric matrix space it needs at most $l(l+1)/2$ columns, and bounded trace bounds the columns, giving closure. For the sharper count all columns of a given decomposition lie in the range of the Gram (test on its kernel), so Carathéodory in the symmetric matrices on that range suffices.

Also $v_a$ is interior in $C_a$. At some finite length the integer words starting in $a$ span $\mathcal H_a$, since shorter words refine into sums of longer ones. Their sum is $v_a$, and small perturbations can be absorbed by changing coefficients of a basis within this sum.

## Factorization and exact minimum

Use $A_{ab}=E_a A E_b$ between the indicated spaces. Assume there exist $c_a>0$ such that **every** block
$$
 B_{ab}=A_{ab}+\mathbf 1_{a=b} c_a I_{\mathcal H_a}
$$
(with the added term only on the diagonal) is a finite sum of $x y^\top$, $x\in C_a$, $y\in C_b$. Choose such decompositions and form a dictionary $D_a$ containing $v_a$ and all factors used on side $a$, both left and right. Let $k_a$ be the CP-rank of its Gram, i.e. the least dimension in a nonnegative Gram factorization.

**Theorem.** There exists an exact equilibrium at the original sampling interval. Its minimum number of states among equilibria is
$$
 \sum_a k_a\ \le\ \sum_a r_a(r_a+1)/2 .
$$
In particular the desired positivity implication holds on this class.

The dictionary spans in each label. Indeed its combined span contains $v$, is invariant under every label projection and $A$ by factorization, hence under $T$. This generates every integer prediction. By the lemma there are isometries $J_a:\mathcal H_a\to\mathbb R^{k_a}$ carrying the dictionary into the nonnegative orthant: map the spanning list to a minimal nonnegative Gram factor, with linear relations preserved by the Gram. Write $J$ for their direct sum. Form the symmetric matrix
$$
 G_{ab}=J_a B_{ab} J_b^\top-\mathbf1_{a=b} c_a I_{k_a}.
$$
All its off-diagonal entries are nonnegative by the hypothesis. We have $GJ=JA$ and $G$ acts by $-c_a$ on the orthogonal complement of the image in each label. Thus $G\le0$ with a simple zero eigenvalue. Its unit null vector $w=Jv$ is nonnegative.

To exclude unused states, if $w_i=0$ then $Gw=0$ disconnects $i$ from the support of $w$. The support subspace is invariant under $G$ and all labels and contains $w$, so all the embedded integer predictions vanish at $i$. Since these span the image, the entire dictionary vanishes there, contradicting minimality of the factor dimension. Therefore $w>0$. The matrix $\operatorname{diag}(w)^{-1}G\operatorname{diag}(w)$ is an irreducible row generator (simplicity rules out disconnection), reversible for $w_i^2$. The intertwining and compatibility with label projections give every word probability exactly.

Conversely any exact finite equilibrium embeds the canonical predictions isometrically in its square-root stationary coordinates. The image is invariant under its sampled transition by the prefix rule. It is reducing by symmetry, so spectral calculus intertwines all fractional powers. Every vector of $C_a$ therefore embeds nonnegatively within the coordinates of label $a$. The dictionary requires at least $k_a$ such coordinates. This proves minimality, even if the chosen dictionary factors are limits of conic combinations of fractional-time predictions.

## A direct block test

Here is a sufficient hypothesis involving just matrix ranks and eigenvalues. Assume every $A_{ab}$ for $a\ne b$ has rank at most one. Assume each $A_{aa}$ is scalar, or has exactly two eigenvalues with the higher one simple. Consider at least two active labels (one is immediate). Each $A_{aa}$ is strictly negative definite since $v$ has support outside $a$. For $a\ne b$, $A_{ab}$ carries $C_b$ into $C_a$ by taking the right derivative of the cross transition at zero. Its transpose works in reverse. For a nonzero rank-one block this gives
$$
 A_{ab}=\frac{(A_{ab}v_b)(A_{ba}v_a)^\top}{\langle v_a,A_{ab}v_b\rangle}.
$$
The denominator is positive by interiority and acuteness: a nonzero cone-preserving map cannot kill an interior point, and a nonzero cone vector has positive pairing with an interior point. For a diagonal block, $e^{tA_{aa}}$ preserves $C_a$ by the limit of repeated compressions $(E_a e^{tA/n}E_a)^n$ in the label. Shifting by the highest eigenvalue and taking $t\to\infty$ shows the top spectral projector preserves the cone as well. In the two-eigenvalue case this projector has rank one and the same argument factors it. Taking $c_a$ to cancel the lowest eigenvalue leaves a positive multiple of that projector or zero. Thus the theorem applies without a joint incoming-rank restriction.

## A quadratic example

Let $m\ge2$. Create $2m$ singleton labels for the vertices of $K_{m,m}$ and a single common label for its $m^2$ edges. Use rate one in each direction between an edge state and each incident vertex. This finite equilibrium is uniform. If $C$ is the edge-by-vertex incidence matrix, the generator in edge-first order is
$$
 \begin{pmatrix}-2I&C\\C^\top&-m I\end{pmatrix}.
$$
The prediction span contains all vertices by their singleton labels, and is invariant under the generator by the logarithm of the sampled symmetric operator. Thus it contains the columns of $C$ in the edge label. Conversely their span together with the vertices is invariant under labels and generator and contains the constant vector. Hence the edge rank is $2m-1$ (the sole column relation up to scale is the bipartition sign), and $r=4m-1$. The joint incoming rank is $2m-1$ too.

In any equivalent equilibrium the edge-label dictionary must realize the Gram of the incidence columns up to one common positive scale, by the derivative formula applied to singleton labels. Columns in each part are mutually orthogonal and each cross pair has positive inner product. Each nonnegative coordinate can witness at most one cross pair, so $m^2$ coordinates are necessary in that label alone. The minimal equilibrium size is exactly $m^2+2m$ at every $\Delta>0$. This also shows why an orthogonal change within the original label spaces would be too restrictive.

Run `python -I -B check.py` with NumPy and SciPy to check the compression and prediction spans for four sizes. The quadratic example illustrates the reconstruction cost, not positive dissipation. I have no proof that a suitable shifted factorization always exists or that every law with zero finite cost has an exact equilibrium.
