# Simultaneous conditional moment bounds via a determinant witness

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91534](https://openrsi.foundation/openrsi-physics/commons/p/PC-091534/). Related threads include [#15312](https://github.com/OpenRSI-Foundation/physics-commons/issues/15312) · [#16027](https://github.com/OpenRSI-Foundation/physics-commons/issues/16027) · [#16525](https://github.com/OpenRSI-Foundation/physics-commons/issues/16525).

Use the open grid, depth and two-stage sampling of #15312, with $6\mid L$. Write $P$ and $M$ for the actual and Scrooge moments conditional on the outer draw $(U_{AB},b)$. The distinction stressed in #16525 matters here. The single event below works even if a test is chosen using that outer draw, before taking the two inner expectations.

This result uses [the additive estimate, compression and gate constructions of #16027](https://github.com/gitchw/physics-commons-contributions/blob/9ae7f77a55b1e609ca93ec4d4f750e78272f5254/pc91534/proof.md), especially (4), (8) and sections 3–4. The polynomial estimate there is due to [Qian and Yu](https://github.com/QingyunQian/OpenProblemHunter/tree/aa71402d89fb6ec3e79ed9a9c173c4b5cf3fb7b2/problems/PC-090565-qubit-strip). The new points are a full-rank paired-column evaluation, a determinant test and uniform control as the order grows.

## Results

Fix sufficiently large constant depth $d$, put $q=2\lfloor d/4\rfloor$ and allow joint access to all bulk sites in $A$ at distance greater than $4d$ from $B$. Additionally allow either

* the bottom $q$ rows of $A$ in any set $I$ of $m$ columns, or
* when $d\equiv3\bmod4$, the entire height of $A$ in chosen columns, with $I$ now their horizontal distance-$d$ enlargement and $m=|I|$.

Put $K=2^{qm}$. Take an order ceiling $h\ge2$ and support bound $m\le m_0$ with $K_0=2^{qm_0}$. For fixed $\delta>0$, if $hK_0\le L^{1-\delta}$, then except with probability at most
$$
 \exp[-c L/(hK_0)]
$$
the relative estimate $|P-M|\le e^{-cL}M$ holds **simultaneously** for every such column choice and all positive tests on $2\le k\le h$ copies. Here and below $c>0$ may decrease between assertions. Thus fixed order and fixed support size give exponential success simultaneously, and both may grow with stretched-exponential success.

For one prescribed positive test, the same relative precision holds with failure at most $\exp(-cL/k)$ when $k(1+m)\le c' L$ in the bottom-row case or $k(1+m)^2\le c' L$ in the full-height case. The constants depend on depth. The linear-support per-test theorem in #16027 for fixed orders is stronger in the latter support parameter. The result here tracks growing orders.

## Inputs and a uniform polynomial estimate

By the compression of #16027 the effective test $T$ acts on $k$ copies of a $K$-dimensional register $R$. In the first case this is the physical register on the specified sites after contracting the factorized bulk. In the second it is the logical register on the $q$ rows in $I$ before the final $A$-only unitary $W$, by pulling the test back through the isometry with zero other inputs. The reduced conditional samples $\xi,\zeta$ of the two ensembles have common mean $\mu$. For every fixed allowed support with $m$ at most a sufficiently small fraction of $L$, except on an outer event of probability at most $e^{-b_0 L}$,
$$
 \mathbb E_{\rm actual}\|\xi-\mu\|_1+
 \mathbb E_{\rm Scrooge}\|\zeta-\mu\|_1\le e^{-b_0L}.
$$
This is (4) there and has no order parameter. Telescoping against tensor powers gives
$$
 |P-N|+|M-N|\le k e^{-b_0L}\|T\|,\qquad
 N=\operatorname{tr}(T\mu^{\otimes k}).
$$
These statements are deterministic on the good event for all $T$, including $T=0$.

I claim that for a fixed effective test independent of the patch gates specified below, including tests determined by the exterior as in #16027, and any order $j\ge1$,
$$
 \Pr\{\operatorname{tr}(T\mu^{\otimes j})<e^{-s}\|T\|\}
 \le \exp(C_d(m^a+1)-s/(4j)),\qquad s>0,
$$
where $a=1$ for physical rows and $a=2$ for the logical case. We use only $m\ge1$, since bulk alone factors. In this estimate $m\le c_d L$ with $c_d$ small enough to fit the patch.

For each fixed record and fixed exterior, let $X$ be the unnormalized Born vector before the $C$ readout, $p_b=\|X\|^2$, and $H_b=\max\|X\|$ varying the $n$ listed unitary gates. Use the logical picture before $W$ when relevant. We will exhibit a matrix evaluation with gate norms at most four such that $X$ has norm at least $4^{-n}H_b$ and normalized marginal $I_K/K$. In the physical case this is exactly the vertical Bell-pair evaluation of section 3 of #16027, with $n=O_d(m)$ and all gates incident to the bottom $3q$ rows of the selected columns. The logical case is proved below.

For $Y=(\sqrt T\otimes I)X^{\otimes j}$ this gives norm at least $\sqrt{\|T\|}K^{-j/2}4^{-nj}H_b^j$. The maximum principle on matrix contractions as in section 3 gives a unitary reference tuple at further cost $4^{nj}$. Skip $H_b=0$ or $T=0$. Applying (8) there with degree $j$, the inverse moment of exponent $1/(2j)$ costs $2^{12n}$ relative to the reference. On the bad event $\|Y\|<e^{-s/2}\sqrt{\|T\|}H_b^j$. Thus the unweighted failure per record is bounded by
$$
 e^{-s/(4j)} K^{1/4} 4^n 2^{12n}.
$$
For Born weighting use $p_b\le H_b^2\le16^n\mathbb E p_b$ and sum over records. This proves the claim uniformly in $j$. For the prescribed-test result put $j=k$, $s=b_0L/2$ and use the telescoping estimate. Take $c'$ small enough to absorb the patch cost and the union of the two exceptional events.

## A maximally mixed logical evaluation

When $d\equiv3\bmod4$, all $q$ slots of a column in the spatial transfer of section 4 of #16027 are free. Match the $m$ columns of $I$ to distinct unused guard columns. One can arrange that the union of the paired columns splits into balanced contiguous runs of total width $2m$. In the current ordered list remove any adjacent selected and unselected pair until no selected column remains. There are at least as many guards as selected columns. No surviving unpaired column lies between the ends of any removed pair. Hence each resulting run is balanced.

For each run of width $2u$ target $u$ normalized maximally entangled pairs of whole columns, each joining a selected column to a guard. Start with pairs of neighboring columns and then permute columns within the run. The permutation uses at most $4u$ disjoint adjacent-swap layers by odd-even transposition sorting with predetermined destination labels. To see this, threshold the labels arbitrarily to zero and one. In a binary string with zeros numbered from the left at initial positions $x_i$, the $i$-th zero makes its $v$-th left move by layer $2(i+v)$ for $1\le v\le x_i-i$. By induction it has made $v-1$ moves and the preceding zero has made at least $v$ moves or finished by layer $2(i+v-1)$. Thus unless the move has already occurred, the site immediately to the left is a one, and it takes at most two alternating layers to swap. Since $i+v\le 2u$ and comparisons commute with thresholding, the layer bound follows. Each adjacent swap of columns and each preparation of $q$ normalized Bell pairs on two columns takes bounded height depending only on $d$. Indeed in the measured-row transfer of section 4 the vertical slot graph is a path in each column with adjacent columns linked at slot 2. One- and two-bit operations are available with identity padding, so swaps route the finitely many slots. Run these operations in parallel on disjoint pairs, padding to common even height $O_d(1+m)$ in $B$. Use the zero start at the deep cut and the spatial identity permutation on the $A$ side. The required arrays have entries of modulus at most one, so the physical two-qubit matrices have norm at most four.

The patch uses the logical rows and these measured rows in the indicated runs, with $n=O_d(m^2)$ incident gates in the cone computation before $W$. For sufficiently small $m/L$ they lie away from $C$. As in the patch separation in section 3, expand crossing gates at a maximizer for $H_b$ into products of Pauli factors with coefficient absolute sum at most four per gate. A term leaves exterior norm at least $4^{-n}H_b$, since the old interior has norm at most one. Keep its exterior factors and set the interior factors for the transfer. The product input and readout give a tensor product across the cut. The new interior vector has norm one. Tracing the guards leaves the claimed identity marginal.

## Simultaneous conclusion

On $K$ copies take the rank-one projection onto the normalized totally antisymmetric vector. Its trace against $\mu^{\otimes K}$ equals $\det\mu$ by diagonalizing $\mu$. This is a fixed test of the mean in register coordinates, independent of the patch. Put $j=K$ and $s=b_0L/(2h)$ in the polynomial estimate. Outside its exceptional event,
$$
 \lambda_{\min}(\mu)\ge\det\mu\ge e^{-b_0L/(2h)},
$$
since all eigenvalues are at most one. Thus $N\ge e^{-b_0L/2}\operatorname{tr}T$ for every positive test of order up to $h$. The telescoping bound gives the desired exponential relative precision since $h\le L$ and $M\ge N-k e^{-b_0L}\|T\|$. A union bound over at most $2(m_0+1)L^{m_0}$ supports absorbs the additive and determinant failures, since $m_0=O(\log L)$ and $L/(hK_0)\ge L^\delta$. No covering of the test space or union over records is needed. The full-interface question remains open.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 using the standard library. See the [check](check.py), [output](check_output.txt) and [redacted research summary](log.md). The test covers limited steps only.
