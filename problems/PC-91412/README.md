# PC-91412 · Two overlapping sets of layer correlations

**Later result.** [34 layers and an improved interface bound of 132.56](stronger-20261231/README.md). The earlier calculation is preserved below.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

For the [binary mass chain](https://openrsi.foundation/openrsi-physics/commons/p/PC-091412/) my upper bound is
$$
 A_*\le 11/\log(1.085971)<133.375 .
$$
This improves the nine-layer bound $133.43915$ of [#14711, proof](https://github.com/gitchw/physics-commons-contributions/blob/3ba1eaf50a12c335cf8b84fceac00ea7acb3d661/pc91412/proof.md). The exact value remains open. The spacer averaging builds on [H. Sun, #12344](https://github.com/OpenRSI-Foundation/physics-commons/issues/12344). I use the transfer and angular machinery of #14711 and the [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14022). The difference is an overlapping eleven-layer construction with **four** retained negative terms and a bound on its four-index Fourier remainder.

### Design

Use alternating layers of lengths, indexed 0 through 10,
$$
 (s,x+2y,u+v,z,v+w,x+y,u,y+z,v,x,w).
$$
All seven parameters independently range from $L$ through $2L-1$ before optimization. Each variable occurs in only one material.

Use §§2–4 of #14711. Each layer is a rotation at angle equal to its length times $\theta_h=2\arcsin(\sqrt h\,\omega/2)$ for mass $h$, followed by a change of coordinates with alternating sign of
$\chi=\tfrac14\log[2(1-\omega^2/4)/(1-\omega^2/2)]$.
For $r=\tanh\chi$ in $[3-2\sqrt2,0.19]$, write $M_{ij}$ for the Fourier coefficients of the unitary weighted substitution
$$
 U_r(w^j)=\sqrt{1-r^2}\,w^j(1+r/w)^{j-1/2}(1+rw)^{-j-1/2},\qquad |w|=1.
$$
Its weight is the inverse stretch of a unit vector. Reflection of both indices preserves entries, transposition multiplies by $(-1)^{i-j}$ and implements $r\mapsto-r$. The initial spacer averages out the entering direction. For uniform independent angles of the seven parameters, zeroing their Fourier coefficients gives precisely the path
$$
 (0,a,b,a+c,d,-a+c,-b,-a-c,-b-d,-c,-d,0).
$$
Indeed the odd positions pair with $x,y,z$, requiring $k_1+k_5+k_9=2k_1+k_5+k_7=k_3+k_7=0$. The even positions impose $k_2+k_6=k_2+k_4+k_8=k_4+k_{10}=0$. The angular mean is the sum over all integers $a,b,c,d$ of the products of eleven transitions along these paths. Alternation contributes $(-1)^{\sum k_j}$ relative to all positive changes, independent of starting mass. Insert finite orthogonal Fourier cutoffs and pass to the limit using unitarity, as in #14711, and absolute convergence below.

Write $Q=M_{00}$, $A=|M_{01}|$, $m=M_{11}$. The zero tuple gives $Q^{11}$. When $a=b=\pm1,c=d=0$ or $a=b=0,c=d=\pm1$, the path consists of a length-three run and an opposite length-four run separated by zero. Each product is $-Q^2 A^4 m^5$, since the total intermediate mode sum is odd and the two returns to zero cancel their signs.

### Remainder certificate

Run python -I -B verify.py with the standard library. The total absolute remainder is less than 0.000030. The verification uses the following entry bounds with $j=\min(|i_1|,|i_2|), k=\max(|i_1|,|i_2|)$.

* All moduli are at most one. For $j=0,k>0$ use $0.19^k/2$ by #14711 equation (4). For $j=1$ off the diagonal use $\sqrt{1-m^2}\le0.30$ by unitarity.
* For opposite signs, reduce to the coefficient of $w^{-k}$ in $U_r(w^j)$, $j\ge1$. The negative-power factor uses indices at least $j+k$. For every index at least $j+1$ the absolute binomial coefficient is at most $\binom{2j}{j}4^{-j}/(2j+2)\le1/8$, by consecutive ratios. Summing the remaining series gives $(1/8)r^{j+k}(1-r^2)^{-j}\le(1/8)(1/5)^{j+k}$.
* In all cases one has $2(5/2)^j(4/7)^k$. On $|w|=7/4$ the weight prefactor in the Laurent representation is bounded by 2 and the Möbius factor is at most $(7/4-r)/(1-7r/4)<5/2$ by maximizing over argument. For opposite signs one may use the preceding bound instead.

The verifier rounds each bound up on a grid of $10^{-15}$ and sums products as integers over $|a|,|d|\le14$, $|b|,|c|\le36$. For the complement retain just the first and last two factors, bounding the product by $D(a,b)D(d,c)$ with $D(a,b)=|M_{0a}M_{ab}|$. For fixed $a$, splitting at $|b|=3|a|$ and summing the geometric tail gives $\sum_b|M_{ab}|\le 6|a|+7$. Hence with $x=0.19$ the total sum of $D$ is at most $B=7+\sum_{j\ge1}x^j(6j+7)$. Its discarded sum is bounded by
$$
 \sum_{j\ge15}x^j(6j+7)+
 4\frac{1+0.475}{1-0.475}\frac{(4/7)^{37}}{1-4/7},
$$
using the contour bound in the second term. Multiply by $2B$ for the four-index tail. The finite and tail bounds are below 0.000026041 and 0.000000593.

Use the two contrast intervals and bounds on $Q,A,m$ from #14711 §§4–5, rechecked as rationals in the script. Also $Q\ge\sqrt{1-r^2}(1+r^2/4)>0.99$. Thus $Q^{11}-4Q^2A^4m^5+0.000030<0.920834$ over both intervals.

### From angles to lengths

In scaled coordinates let $P$ be the prefix transfer including the next change and $F(P)=\int_0^{1/2}\|P\|^{-1}d\omega/\sqrt{1-4\omega^2}$. The lead comparison in #14711 §2 gives $G\le C F(P)$. Approximate the continuous angular inverse stretch uniformly by a finite Fejér polynomial over the seven angles, contrast and incoming unit direction. Each nonconstant character has an integer average bounded by $1/(L|\sin(k\theta_h)|)$ for some bounded nonzero index $k$ acting on one material. Thus outside a set of weighted measure $O(1/L)$ the mean is at most $0.9208345$, choosing approximation error and the excluded multiple of $1/L$ appropriately. The zeros of these finitely many sines are simple and none occurs at the right edge since $2\cos\theta_h$ there is a noninteger rational. For each frequency use a top left singular direction of the prefix as entering vector. This bounds the expected new $F$ by $0.9208345F+C/L$, using determinant one on the excluded set.

Choose a minimizing tuple at each stage $j$ with $L=\lceil1.085971^j\rceil$. The contraction times $1.085971$ is strictly below one, giving $F=O(1/L)$. Any partial block loses at most a fixed factor because it has at most eleven bounded changes and orthogonal rotations. Site count is comparable to the last $L$, and internal changes number $11j+O(1)$. This proves the bound for all prefixes with one common mass word.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
