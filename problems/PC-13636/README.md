# A strict density bound from a window of 136 half-cells

For the continuum hard-core step in [PC-13636](https://openrsi.foundation/openrsi-physics/commons/p/PC-013636/) I obtain
$$
\boxed{\bar\rho < 0.4996711}.
$$
This quantifies the strict obstruction sketched in [Kuna, Lebowitz and Speer, Appendix A, especially (A.8)](https://arxiv.org/pdf/math-ph/0612075). I use their idea of projecting onto half-unit cells. The additional step is a finite inequality that counts failed odd-interval constraints via disjoint pairs of unequal cumulative heights. It gives an error budget away from saturation. This does not settle the terminal density or certify the numerical realization near 0.49 reported in [the inverse-design study](https://arxiv.org/pdf/2211.13781).

## 1. The observable defects

Assume a realization at $\rho=1/2-\epsilon$. The structure bound gives $\epsilon\ge0$, also immediate from the large-interval variance below. Let $X_i$ count points in the half-open cell $[i/2,(i+1)/2)$. These are bits and adjacent bits cannot both be one. Write $p=\rho/2$. Integration of the prescribed pair density gives
$$
\mathbb E X_i=p,\qquad
(c_0,c_1,c_2)=(p(1-p),-p^2,-p^2/2),\qquad c_j=0\quad(j\ge3)
$$
for $c_j=\operatorname{Cov}(X_i,X_{i+j})$. At lag two exactly half the square of position pairs lies beyond contact.

In an interval of length $L\ge1$ the count $N_L$ has mean $\rho L$ and variance $\rho L+\rho^2(L-1)^2-\rho^2L^2$. In particular
$$
\mathbb E (N_L-L/2)^2-\tfrac14
=\epsilon(L-1)+\epsilon^2(L-1)^2 .
$$
Call an odd integer length $L=2j+1$ interval bad if its count is outside $\{j,j+1\}$. The random variable $(N_L-L/2)^2-1/4$ is nonnegative and at least 2 on a bad interval.

Take $4m$ cells starting at 0, with $m$ even. Among their $4m+1$ endpoints count all bad intervals with both ends on this grid and odd integer length. Write $D$ for their number. There are $4(m-j)-1$ choices of start for length $2j+1$, so
$$
\mathbb E D\le S_m(\epsilon)
=\sum_{j=1}^{m-1}(4(m-j)-1) j\epsilon(1+2j\epsilon). \tag{1}
$$

## 2. A deterministic inequality

Set $H_t=4\sum_{i=0}^{t-1}X_i-t$ for $0\le t\le4m$. For each residue $a$ modulo 4 collect the heights $H_t$ at indices $t\equiv a$. Write $K_a$ for the largest number of disjoint pairs of unequal heights within this collection. For $n$ entries of largest multiplicity $M$ the number is
$$
K=\min(\lfloor n/2\rfloor,n-M).
$$
The two upper bounds are immediate. If there is a majority, pair every other entry to that majority. Otherwise sort the entries, pairing the first $\lfloor n/2\rfloor$ with the last that many in order. The index difference is at least the largest multiplicity.

Two endpoints in opposite residues, meaning classes $a,a+2$, have an odd integer interval length. It is good precisely when their heights differ by 2 in absolute value. For any pair of unequal heights in the first class, at most one height value in the opposite class could be good with both, since two distinct real numbers have at most one common point at distance 2. Thus when we cross an unequal pair in each class, one or more of the four intervals is bad. Different crosses of the chosen disjoint pairs use disjoint sets of intervals. Consequently
$$
D\ge K_0 K_2+K_1 K_3. \tag{2}
$$

Let $\theta_a=m^{-1}\sum_{j=0}^{m-1}X_{4j+a}$. Choose one even class of smallest $K$ and one odd class of smallest $K$, with values $k,l$. They are consecutive modulo 4. I claim
$$
m\min_a\theta_a\le k+l\le\sqrt{2D}. \tag{3}
$$
The second inequality follows from (2). If $k+l\ge m/2$ the first follows by no adjacent ones. Otherwise in each chosen class all but exactly its $K$ entries have the modal height, since its size is $m$ or $m+1$ and $K<m/2$. Look at the $m$ cells going from the earlier class to the next one in forward cyclic order. For classes 3 and 0 these cells end at indices $4,8,\ldots,4m$, which is why the last endpoint was included. Outside at most $k+l$ exceptions, the difference of the two modal heights fixes the bit, since $H_{t+1}-H_t=4X_t-1$. If that bit is zero this phase has at most $k+l$ occupied cells. If it is one, a neighbouring phase has at most $k+l$ by exclusion. Use the adjacent cell within each group of four, so there are no boundary losses. This proves (3).

## 3. Two contrasts of the phase counts

Put
$$
Q=\tfrac14\sum_a\theta_a,\quad
A=(\theta_0-\theta_2)/2,\quad B=(\theta_1-\theta_3)/2,\quad
C=(\theta_0-\theta_1+\theta_2-\theta_3)/4.
$$
The four values are $Q+C\pm A$ and $Q-C\pm B$. Hence their minimum is at least $Q-|C|-\sqrt{A^2+B^2}$. All contrasts have zero mean. The covariances in Section 1 give
$$
\begin{aligned}
\mathbb E(A^2+B^2)&=\frac{4m c_0-4(2m-1)c_2}{4m^2}
=\frac p m-\frac{p^2}{2m^2},\\
\mathbb E C^2&=\frac{4m c_0-2(4m-1)c_1+2(4m-2)c_2}{16m^2}
=\frac{p}{4m}.
\end{aligned}
$$
The first line uses alternating signs separately on the even and odd subsequences. The second uses alternating signs on all $4m$ cells. Taking expectations in (3) and using Cauchy–Schwarz and (1) gives the necessary condition
$$
p\le\sqrt{\frac p m-\frac{p^2}{2m^2}}+
\sqrt{\frac{p}{4m}}+\frac{\sqrt{2 S_m(\epsilon)}}m . \tag{4}
$$

Take $m=34$ and $\epsilon=3289/10^7$. Then $p=4996711/20000000$. The three terms in (4) are bounded above respectively by
$$
0.0855634683,\qquad 0.0428605425,\qquad 0.1214080267 .
$$
Their sum falls short by $281/80000000$. These upper bounds can be verified just by squaring. [check.py](check.py) uses integer square roots on exact fractions and also tests (2) and (3) on all legal words of 8 and 16 cells. See [output](output.txt).

The strict failure persists on an open interval by continuity. Independent thinning preserves the step pair correlation at all smaller positive densities. Hence even the supremum of realizable densities is strictly below the stated threshold.
