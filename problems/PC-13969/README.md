# How many random Potts zeros survive removal of the rational factors?

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-13969](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13969). For $G\sim G(n,1/2)$ let $P$ be its chromatic polynomial, equivalently the zero-temperature antiferromagnetic Potts partition function. Let $H$ remain after stripping all rational linear factors with their **full multiplicities**, and put $d=\deg H$. With probability tending to one,
$$
 n-d\le(\log 2+o(1))\frac{n}{\log\log n},
 \qquad \#\{\zeta:H(\zeta)=0,\ |\Im\zeta|\ge n/10\}\ge n/1600 .\tag{1}
$$
Roots in both statements are counted with multiplicity. Logs are natural unless marked. Thus the degree condition holds on a linear scale, and a positive fraction of the surviving zeros remain macroscopically off the real axis. The argument gives no transitivity or irreducibility. It does not certify simplicity either.

## A bound controlling all multiplicities

Let $A(G)$ count acyclic orientations of any simple graph $G$. For a fixed order let $b_i$ count neighbors of vertex $i$ among the preceding vertices. We use
$$
 \prod_{i=1}^n(1+b_i)\le A(G)=(-1)^n P(-1),\qquad
 |P(z)|\le\prod_{i=0}^{n-1}(|z|+i). \tag{2}
$$
For the lower bound take any acyclic orientation of the preceding graph and choose a topological ordering. Inserting the new vertex before all its neighbors, between consecutive neighbors, or after all neighbors produces $1+b_i$ distinct extensions. For the identity, deletion of an edge permits at least one orientation of it. Both choices are possible exactly when its endpoints are incomparable, equivalently when identifying them preserves acyclicity. Incomparable endpoints have consistent edge directions to common neighbors, so these orientations correspond bijectively to orientations of the contraction with parallel edges merged. This gives the same deletion-contraction sum as $(-1)^nP(-1)$, starting from one on edgeless graphs. Finally $(-1)^nP(-x)$ has nonnegative coefficients, again by deletion-contraction, and its coefficients can only increase upon adding edges. Complete the graph and apply the triangle inequality for the last assertion of (2).

By monicity and integer coefficients any rational root is integral. Nonnegative coefficients just proved preclude negative roots. Proper colorings exist at all integers at least $\chi=\chi(G)$, so every rational root lies in $[0,\chi-1]$. This alone says little about their total multiplicity. For any real $R>\chi$ the stronger bound
$$
 (n-d)\log(R/\chi)\le
 \log\frac{\prod_{i=1}^n(R+i)}{A(G)} \tag{3}
$$
follows from the mean of $\log |P|$ on the circle centered at $-1$ of radius $R$. Indeed for each root $\zeta$ the mean contributed by its factor is $\log\max(R,|1+\zeta|)$ by the mean-value formula for the logarithm (expand $\log(1-z)$ on the smaller side of the ratio). Subtract the value at $-1$. All contributions are nonnegative, and each rational root contributes at least $\log(R/\chi)$. Apply the upper bound (2). Exceptional radii follow by continuity of the resulting inequalities.

## Random input to (3)

In label order, $b_i$ has distribution $\operatorname{Bin}(i-1,1/2)$. With probability tending to one,
$$
 A(G)\ge n!\exp(-n\log 2-o(n)).
$$
Indeed for all $i\ge\sqrt n$ at once we have $b_i\ge(i-1)(1-n^{-1/8})/2$ by a binomial lower-tail bound and union bound. The loss in the logarithm from ignoring the earlier factors is $O(\sqrt n\log n)$.

For completeness $\chi=O(n/\log n)$ with high probability follows by the following deferred-exposure argument. Repeatedly make a color class by scanning the remaining vertices, accepting each vertex with no neighbor among the current acceptances, stopping that class once it has $s=\lfloor(\log_2 n)/2\rfloor$ vertices. Test only edges to accepted vertices. The remaining induced graph is still fresh after deleting the class. Throughout a scan until its target is reached the conditional success probability is at least $2^{-s}\ge n^{-1/2}$. While more than $n/(\log n)^2$ vertices remain, the failure probability of a scan is at most the probability that a binomial variable with $\lfloor n/(\log n)^2\rfloor$ trials and success probability $n^{-1/2}$ is below $s$. This is exponentially small in $\sqrt n/(\log n)^2$. Union bound over at most $n$ scans and give the final remainder singleton colors.

Take $R=n/\log\log n$. Since $\log(1+R/x)$ decreases on $x>0$,
$$
 \sum_{i=1}^n\log(1+R/i)
 \le \int_0^n\log(1+R/x)\,dx
 =n\log(1+R/n)+R\log(1+n/R)=o(n).
$$
The numerator logarithm in (3), after dividing by $A(G)$, is thus at most $n\log 2+o(n)$, and $\log(R/\chi)\ge(1-o(1))\log\log n$. This proves the first part. The same argument actually counts *all* zeros in $|1+\zeta|\le C n/\log n$ for any fixed $C>0$.

## A separate nonreal-root estimate

Write $m$ for the edge count and $T$ for the number of triangles. The two coefficients below the monic term are $-m$ and $\binom m2-T$ by edge inclusion-exclusion. Rank two edge sets consist precisely of pairs and triangles. Newton's identities give $\sum\zeta=m$ and $\sum\zeta^2=m+2T$ for the roots of $P$. Thus
$$
 \sum(\Im\zeta)^2=\sum(\Re\zeta)^2-m-2T\ \ge\ m^2/n-m-2T.
$$
With high probability $m=(1/4+o(1))n^2$, $T=(1/48+o(1))n^3$, $\Delta=(1/2+o(1))n$. For triangles the variance is $O(n^4)$ by counting pairs sharing an edge. The other estimates follow from binomial concentration. The right side is $(1/48+o(1))n^3$. By [Sokal](https://arxiv.org/abs/cond-mat/9904146) every zero has modulus at most $8\Delta$ here. If $M$ zeros have imaginary part of absolute value at least $n/10$, the left side is at most $n^3/100+M(16+o(1))n^2$. Since $(1/48-1/100)/16>1/1600$, the assertion follows. None of these nonreal factors was stripped.

## Context and checks

For context see the [algebraic survey](https://arxiv.org/abs/1610.00424) and [finite graph Galois computations](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6CD10E24247848FBD1B6CC03367C02A9/S1461157012001052a.pdf/galois_groups_of_chromatic_polynomials.pdf). The random degree conclusion addresses one prerequisite for the conjecture. Many small nonlinear factors would also be consistent with (1).

Run `python -I -B check.py`. The [program](check.py) computes chromatic coefficients by edge subsets and counts orientations by permutations, checking (2)'s orientation statements, the second root moment and (3) at $R=2n$ on every labeled simple graph of orders one through five. See [output](check_output.txt).
