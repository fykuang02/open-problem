# A uniform comparison of Frenkel–Kontorova widths for K at least 24

[PC-91238](https://openrsi.foundation/openrsi-physics/commons/p/PC-091238/) · Partial result · [Checks](check.py) · [Output](check_output.txt) · [Research record](log.md)

For every real $K\ge24$ and every $0<p<r<q/2$ reduced at denominator $q$, I get
$$
 \log\frac{W_{r/q}(K)}{W_{p/q}(K)} > \frac{3(r-p)}{(K+2)^2}.
$$
In particular the proposed ordering holds there without a defect assumption. This lowers the sufficient pinning strength from 54 in [Zhang and Cui, proposal #11038](https://github.com/OpenRSI-Foundation/physics-commons/issues/11038). The range below 24, especially the transition near 4.077, is not decided here.

## 1. Response formula used as input

I use [the proposers' fixed proof, §§3–9 and 13–18](https://github.com/DelicateNorman/frenkel-kontorova-width-order/blob/0eeeec02012fbd645c1d405fd328c6352671284c/proof.md) for the minimizing words, the positive width series, its analytic disk and the scalar majorant. My changes are a signed quartic estimate, a coupling for each monomial separately, and a special estimate for degree five.

Put $z=(K+2)^{-1}$, $\tau=2\pi$, $a=\tau^2$. For $\ell\ge1$, set $d=\ell q$, $0\le u,v\le1$. Use the lower labels $n_i=\lceil ip/q\rceil-1$ on $0<i<d$, the floor of $ip/q$ outside $[0,d]$, and $n_0=u-1$, $n_d=\ell p+v-1$. Put $b_i=n_{i+1}-2n_i+n_{i-1}$, so $|b_i|\le1$.

For the displacement and normalized denominators use the bounded branches from the cited note:
$$
\begin{aligned}
 y_i&=z(b_i+y_{i-1}+y_{i+1})+(1-2z)(y_i-\sin(\tau y_i)/\tau),\\
 A_i&=1+(1-2z)(\cos(\tau y_i)-1),\\
 P_i&=1/(A_i-z^2P_{i-1}),\qquad Q_i=1/(A_i-z^2Q_{i+1}),\\
 T_d&=1/(A_d-z^2(P_{d-1}+Q_{d+1})).
\end{aligned}
$$
Their width is $\sum_{\ell\ge1}d K^2 z^{d+1}\int_{[0,1]^2}\exp(\Xi)\,du\,dv$, where
$$
 \Xi=\sum_{i=0}^{d-1}\log P_i+\log T_d+
 \log\cos(\tau y_0)+\log\cos(\tau y_d).
$$
Write $\Delta$ for changing $p$ to $r$ and subtracting the initial value, holding $\ell,q,u,v$ fixed. Set $\delta=\ell(r-p)$. It suffices to prove $\Delta\Xi>3\delta z^2$ pointwise.

## 2. Signed low orders

Here $q\ge5$. Let $B_i$ be the second difference of the lower labels extended periodically in their differences. Put $H_j=(jp-q)_+$ and $J_j=\mathbf1_{\{jp>q\}}$ for $j=3,4$. The periodic entries at $0,1,d-1,d$ are $1,-1,0,1$, replaced by $1-2u,u-1,v,1-2v$ respectively. In addition $b_{-1}=u$, $b_{d+1}=v-1$. We have $B_2=J_3$, $B_3=J_4-2J_3$, $B_{d-j}=-B_j$ for $j=2,3$ since none of the relevant phases at distances 1 through 4 are ties.

Let $c_i=b_{i-1}+b_{i+1}$, $S=\sum_{i=1}^{d-1}b_i c_i$, $D=\sum_{i=0}^{d-2}b_i b_{i+2}$. The following formulas use $\equiv$ to ignore quantities independent of $p$:
$$
\begin{aligned}
 \sum_{i=1}^{d-1} b_i^{2j}&\equiv 2\ell p\qquad(j\ge1),\\
 S&\equiv -2\ell(p+H_3)+2(u-v)J_3,\\
 3D-b_0 b_2-b_{d-2}b_d
 &\equiv 3\ell(4H_3-H_4)+(u-v)(3J_4-10J_3).
\end{aligned}
$$
Indeed write $B_i=e_i-e_{i-1}$ with the binary advance $e_i$. The cyclic autocorrelations of $e$ at distances 0 through 3 per period are $p,0,H_3,H_4-2H_3$. Count overlaps of a length-$p$ interval of residues modulo $q$ with its translates by multiples of $p$. Thus the distance-two sum for $B$ over $d$ indices is $\ell(4H_3-H_4)$. To get $D$, drop the zero product $B_{d-1}B_{d+1}$ and add
$$
 -2uB_2+u B_3+v B_{d-3}-2v B_{d-2}.
$$
These four products are distinct even for $d=5$. The distance-one formula follows by counting endpoint bonds once, interior bonds twice. The two contributions that depend on the winding beyond twice the periodic sum are $2uB_2+2vB_{d-2}$.

It follows that $-10\delta\le\Delta(S-2\ell p)\le-2\delta$. In fact $\Delta S\le0$. To check the lower bound when $J_3$ increases, $\Delta H_3\le3(r-p)-1$ absorbs the possible loss of 2. The last displayed lag comparison has difference at least $-12\delta-10$.

The second and third coefficients from §§15–16 of the proposal therefore satisfy
$$
 [z^2]\Delta\Xi=a\delta,\qquad [z^3]\Delta\Xi\ge-10a\delta.
$$
For the fourth coefficient, substitute
$$
 y_i=z b_i+z^2c_i+z^3(b_{i-2}+2b_i+b_{i+2}+a b_i^3/6)+O(z^4).
$$
For a left reciprocal, dropping constants, $[z^4]\log P_i$ is
$$
 a\left(c_i^2/2+b_i(b_{i-2}+2b_i+b_{i+2})-2b_i c_i+
 (b_i^2+b_{i-1}^2)/2\right)+a^2 b_i^4/4.
$$
The right neighbor term at $T_d$ changes this formula only by winding-independent terms at $i=d$. The endpoint log cosines cancel the contributions depending on $b_{-2},b_2,b_{d-2},b_{d+2}$ at the two endpoint sites. Summing on the interior gives
$$
 [z^4]\Xi/a\equiv
 (4+a/4)2\ell p-2S+3D-b_0 b_2-b_{d-2} b_d .
$$
Here the $c_i^2/2$ terms supply one copy of $D$ and the two distance-two shifts supply two more, less the indicated end products. As $a>39$, the difference is at least $(8+39/2-12-10)\delta>5\delta$.

## 3. Local monomials

Expand the logs at zero, treating occurrences of $b$ as formal variables. For a degree-$k$ monomial at order $n$ in a log at site $i$, the span of its sites **including $i$** is at most $n-k$ lattice spacings. Indeed each occurrence first contributes $z b_j$. Each step in a displacement recursion costs another $z$, and in a reciprocal recursion a step costs $z^2$. On multiplication, the intervals through the same base site have union length at most the sum of their lengths. The compositions have no negative powers.

Nonconstant degrees are even by simultaneous sign reversal. For the sum of the left logs, first replace the actual words by the periodic lower words. For a fixed monomial the label interval, including the extra step at each end needed for second differences, has length in spacings $w\le n-k+2\le n$. The cyclic average of this monomial is its average over a uniform intercept of floor labels. This follows by coprimality since the integral splits into $q$ equal subintervals, and ties have measure zero. By translation invariance of the average choose a central label as the phase origin. At offset $j$ the chance of different floors under the same phase is at most $|j|(r-p)/q$. Since $\sum |j|\le\lfloor(w+1)^2/4\rfloor$, the difference of the periodic sums of the bare product is bounded by $2\delta\lfloor(n+1)^2/4\rfloor$.

To count boundary corrections, take the offsets of all $b$ factors together with zero and enlarge the smallest enclosing interval by one on each side. Denote the resulting label interval by $[l,h]$ with $l\le -1$, $h\ge1$, $h-l=w$. For $w\ge d$ the cost per word is at most $2d\le 2w$. For $w<d$ at most $w+1$ translates meet labels outside $1,\ldots,d-1$. The two innermost ones, $i=-l$ and $i=d-h$, are distinct. Each touches just one exceptional label. Only a power of $b_1$ or $b_{d-1}$ can change, from a power of $-1$ to one of $u-1$, or from zero to a power of $v$. Each product changes by at most one. The other $w-1$ translates cost at most two each. This gives $2w$ per word, hence at most $4n$ in all. The other three logs cost at most twice their respective absolute coefficient sums. If each log has coefficient sum in absolute value bounded at order $n$ by $f_n$, we obtain
$$
 |[z^n]\Delta\Xi|\le A(n)f_n\delta,\qquad
 A(n)=2\lfloor(n+1)^2/4\rfloor+4n+6.
$$

For degree four at order five, the cost factor is at most **6** in place of $A(5)$. The three end logs have no variation, since only distances up to one from their centers occur. In the left-log sum the monomial uses a single site or two neighbors. A fourth power changes the sum by $2\delta$. For two sites the periodic sum is either a count of neighboring nonzeros or its negative, as adjacent nonzero second differences have opposite signs. Its variation is at most $4\delta$ by the distance-one count.

For either orientation of the neighbor shift, the only winding-dependent corrections can occur at bonds $(1,2)$ and $(d-2,d-1)$. At those bonds the changed endpoint goes from $-1$ to $u-1$ or from zero to $v$. Each power thus changes by at most one, and the other endpoint ranges from zero to a single fixed sign. Together this costs at most two more.

## 4. Rational certificate

Use the scalar majorant from §17 of the proposal, now through order 36. To see it controls sums of absolute coefficients, give $b$ weight $t$ and ignore all signs. Take the formal solutions
$$
\begin{aligned}
 Y&=z(t+2Y)+(1+2z)\sum_{j\ge1}40^jY^{2j+1}/(2j+1)!,\\
 g&=(1+2z)\sum_{j\ge1}40^jY^{2j}/(2j)!,\\
 H&=g+2z^2M,\qquad M=(1-H)^{-1},\qquad f=-\log(1-H).
\end{aligned}
$$
Indeed $a<40$, and the absolute coefficient sum is submultiplicative. These series respectively dominate the displacement, the diagonal variation, the denominator variation, its reciprocal and the log. The endpoint cosine uses only the even series without the prefactor and is also covered. Take $f_n=[z^n]f(z,1)$. At order five the $t^2$ and $t^4$ coefficients are 1600 and 6800. For the former one may drop all nonlinear terms in $Y$, keep the quadratic part of $g$, then subtract $20\cdot120$ from the fifth log coefficient to remove the quartic term from $g^2/2$.

For orders $n\ge37$ revert to the whole-window Cauchy estimate in §§14–18 of the cited proof, which needs no coefficient-sum bound. In units of $\delta z^2$ its absolute tail for $z\le x=1/26$ is bounded by
$$
 B=\frac{0.3\,C(37)16^{37}x^{35}}{1-16x(38/37)^2},
 \qquad C(n)=2n(n-1)+8n+6 .
$$

The low-order lower bound decreases up to $x$ and all absolute costs increase. The [rational calculation](check.py) gives
$$
 \frac{\Delta\Xi}{\delta z^2}
 \ge 39(1-10x+5x^2)
 -(1600A(5)+6800\cdot6)x^3
 -\sum_{n=6}^{36} A(n)f_n x^{n-2}-B
 >3.07 .
$$
This proves the asserted comparison on integration and summation. It also gives $L(K)\ge3/(K+2)^2$ there. No expansion down to the conjectured defect threshold is asserted.
