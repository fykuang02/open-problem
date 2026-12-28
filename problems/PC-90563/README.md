# Two boundary layers of the open PXP leakage profile

[Physics Commons PC-90563](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90563) · Partial result extending the solved fixed-density problem

Let $L=2M$. Use unit PXP flips, open ends and the initial state $1010\ldots10$ as in [Qian's proposal #4132](https://github.com/OpenRSI-Foundation/physics-commons/issues/4132). With $H^+$ increasing Hamming distance and $H^-=(H^+)^\dagger$, take $v_j$ proportional to $(H^+)^j v_0$ with positive normalization. Write $E_j=\|H^-v_{j+1}-\|H^+v_j\|v_j\|^2$.

**Theorem.** Uniformly at either edge, including bounded distances from it, the *unscaled* squared residual satisfies

$$
 E_j = \frac{j(j+1)}{M^2}\left(\frac{j-1}{9}+\frac14\right)
       +O\left(\frac{j^4}{M^3}\right),\qquad 1\le j=o(M),
\tag{1}
$$

$$
 E_{2M-k}=4C(k-1)+C+D+O(k^2/M),\qquad 1\le k=o(M).
\tag{2}
$$

Here $\lambda=4/\pi^2$, $h=2\sqrt\lambda$, and for $p\ge1$ put

$$
 c_p=2\sum_{m\ge0}(2m+1)^{-2p},\qquad
 h_p=h\sum_{m\ge0}(-1)^m(2m+1)^{-2p-1},\qquad h_0=1.
$$

Then $C=\sum_{p\ge1}(c_p/2-1)^2$ and $D=\sum_{p\ge0}(h_p/h-1)^2$. Both converge exponentially. In particular, the last step has limiting leakage $C+D\simeq0.101867$. At the starting edge $E_0=0$ exactly. For $j\sim sM^{2/3}$, $E_j\to s^3/9$. The first order-one leakage thus occurs on a scale much smaller than $L$.

The fixed-density solution and the laws obtained by **subsequently** taking density to either endpoint are due to Titov, [#4260](https://github.com/OpenRSI-Foundation/physics-commons/issues/4260) and [#4263](https://github.com/OpenRSI-Foundation/physics-commons/issues/4263). The latter [proof, §1](https://github.com/DTitovAI/physics-commons-research/blob/7ba8e5e2f10f3a188b8cf7e97a592d9479ac8ac5/proposal-4132-open-pxp/proof.md) leaves the joint limits open. Equations (1) and (2) recover those slopes along every diverging sublinear sequence, and distinguish the endpoint corrections on fixed shells. We also obtain non-Gaussian laws at distances of order $\sqrt M$.

## Weights and marks

We recall the path representation of [Pandey and Bar Lev](https://arxiv.org/abs/2611.36263) and the variance reduction of [Titov, §§2–4](https://github.com/DTitovAI/physics-commons-research/blob/7ba8e5e2f10f3a188b8cf7e97a592d9479ac8ac5/proposal-4132-open-pxp/proof.md). A completed move set $X$ consists of deletions on initially occupied sites and additions on the other sites. An addition requires its neighboring deletions first. Let $a_X$ be the fraction of permutations of $X$ obeying that order. On shell $j$ put

$$
 Z_j=\sum_{|X|=j}a_X^2,\quad \mu_j(X)=a_X^2/Z_j,\qquad
 R(X)=\sum_{Y\text{ one move above }X} a_Y/a_X .
$$

The forward coefficients are $j!a_X$, so $H^-v_{j+1}$ has entries $\sqrt{Z_j/Z_{j+1}}R(X)v_j(X)$. Orthogonal projection gives

$$
 E_j=(Z_j/Z_{j+1})\operatorname{Var}_{\mu_j}R .
\tag{3}
$$

Read the sites in deletion-addition cells. Cutting at each unmade addition gives ordinary tiles and a possible terminal tile. An ordinary vacancy $0$ has length one, zero moves and weight $a=1$. A path $i\ge1$ of consecutive deletions with intervening additions has length $i$, $2i-1$ moves and $a=b_i=\lambda^i c_i$. The terminal tile $p\ge1$ includes the final addition and has $2p$ moves and $a=d_p=\lambda^p h_p$. Allow $p=0$ for absence, $d_0=1$. Tile weights multiply by independence of random orderings. Indeed assigning independent uniform move times and integrating out additions gives $b_i=\langle1,K^{i-1}1\rangle$, $d_i=\langle1,K^{i-1}x\rangle$ for $K(x,y)=\min(x,y)$ on $[0,1]$. The orthonormal basis $\sqrt2\sin((m+1/2)\pi x)$ has eigenvalues $\lambda/(2m+1)^2$, as integration shows, giving the series above.

Each ordinary tile contributes one score. A vacancy contributes $1$ by deletion. A path followed by a vacancy contributes zero. A path $i$ followed by a path $l$ contributes $b_{i+l}/(b_i b_l)$ for merging them. The last ordinary path $i$ before the terminal tile contributes $d_{i+p}/(b_i d_p)$, including $p=0$. The terminal tile itself contributes zero. These scores sum to $R$.

## Coefficient lemma at a vanishing density

Use $n=j$ at the starting edge and $n=2M-j$ at the final edge. Mark the shifted score $S=R+j-M$ at the start and $S=R-n/2$ at the end. The shifts are constant on each shell. Define

$$
 C_{M,n}(t)=\sum_X a_X^2 e^{tS}
$$

over that shell, dividing also by $\lambda^{2M}$ at the final edge. Write $F_M(v,t)=\sum_n C_{M,n}(t)v^n$. We prove below, in fixed complex neighborhoods of zero,

$$
 F_M=A(v,t)\exp(M H(v,t))+O(e^{-\epsilon M}),\quad
 H=\alpha v+B(t)v^2+O(v^3),\quad
 A=A_0(1+P(t)v+O(v^2)),
\tag{4}
$$

with constants $A_0,\alpha>0$ independent of $t$ and analytic functions. Write $\Delta f=f(t)-f(0)$. The useful consequence is

$$
 \log\mathbb E_{\mu_j}e^{tS}
 =\frac{n}{M\alpha}\Delta P+
   \frac{n(n-1)}{M\alpha^2}\Delta B + O(n^3/M^2)
\tag{5}
$$

uniformly for $1\le n=o(M)$, also after any fixed number of derivatives at zero. Moreover $C_{M,n}(0)/C_{M,n-1}(0)=(M\alpha/n)(1+O(n/M))$.

To see this, shrink the disks so the analytic remainder in (4) can be absorbed as an exponentially small relative error. Then $\log F_M=\sum_{s\ge0}l_s v^s$ with $l_1=M\alpha+P+O(e^{-cM})$, $l_2=MB+O(1)$ and $|l_s|\le KM a^s$ for constants $K,a$. Suppress $M,t$ and define $u_i=i C_i/(M\alpha C_{i-1})$. Logarithmic differentiation gives

$$
 u_i=\frac{l_1}{M\alpha}
 +\sum_{s=2}^i\frac{s l_s}{M\alpha}
 \prod_{d=1}^{s-1}\frac{i-d}{M\alpha u_{i-d}} .
$$

Inductively $|u_i-1|\le1/2$ up to $i\le\delta M$ for sufficiently small fixed $\delta$ and large $M$. The sum is bounded by a geometric series with the factor $s$ and has size $O(i/M)$. Hence $u_i=1+O(i/M)$, and isolating $s=2$ gives
$\log u_i=P/(M\alpha)+2B(i-1)/(M\alpha^2)+O(i^2/M^2)$.
Summing and comparing to $t=0$ proves (5) since $C_0$ is independent of $t$. Cauchy's estimate gives the derivatives.

## Why the analytic form holds

Introduce $z$ for cell length and sum $F_M z^M$ over $M\ge0$. Prepend a formal start symbol $*$ with zero score. Let $T$ append an ordinary tile to the current symbol, with entries equal to the appended weight times the exponential of the marked score of the current symbol given this successor. Let $f$ sum all terminal choices including the score of the current symbol before that terminal choice. The generating function is $[(I-T)^{-1}f]_*$. This follows by the geometric series for small $|z|$. No transition goes into $*$.

At the starting edge an ordinary tile of length $l$ and move count $m$ has weight $a^2 z^l v^m$ and score shifted by $m-l$. The terminal weight $d_p^2 z^p v^{2p}$ gets the additional factor $e^{tp}$. Equivalently put the shift $m-l$ into each **appended** weight so all transition scores are bounded. On bounded sequences these sums are analytic for small $v,t$ and $|z|\le1+\delta$, by geometric decay of the path weights. At $v=0$ only appending vacancy is possible and $T$ has rank one with eigenvalue $z$ (the vacancy score before any successor is zero after its shift). More explicitly one may put just the path shifts into appended weights and leave the vacancy shift on the current row. Then $T$ at zero is a column times evaluation at the vacancy with column entry $z$ there. The remaining operator is $O(v)$ and its identity-minus inverse exists by a geometric series. The rank-one inverse formula therefore leaves a scalar denominator $1-z+O(v)$ and an analytic numerator. At $v=0$ the full generating function is $1/(1-z)$.

At the final edge the ordinary path weight is $v c_i^2 z^i$, vacancy weight $v^2z/\lambda^2$, and terminal weight $h_p^2 z^p$. The shifted vacancy score is zero. For a path before another path or a terminal choice the shifted scores are respectively

$$
 s_{il}=c_{i+l}/(c_i c_l)-1/2,\qquad
 q_{ip}=h_{i+p}/(c_i h_p)-1/2.
$$

A path before a vacancy has score $-1/2$. Put $a_i'=1/c_i-1/2$, $b_p'=h/(2h_p)-1/2$. Then

$$
 s_{il}=a_i'+a_l'+O(9^{-i-l}),\qquad
 q_{ip}=a_i'+b_p'+O(9^{-i-p}).
\tag{6}
$$

This follows by expanding the numerator around its limit and multiplying the inverse factors. It includes $p=0$ with an enlarged constant.

Here the growing path lengths prevent using the preceding bounded-sequence argument directly. Use sequences $x$ indexed by $*,0,1,\dots$ with norm
$\|x\|_\infty+\sup_{i\ge1}3^i|x_i-x_\infty|$, where $Lx=x_\infty$ is the limiting value on paths. Set $e_*=e_0=1$, $e_i=\exp(t a_i')$. For $|z|<1$ split

$$
 T=\frac{4v}{1-z}e L+U,\qquad f=\frac{h^2}{1-z}e+g .
$$

The remainders extend analytically to $|z|\le1+\delta$, with $U=O(v)$ and $g=O(1)$. Indeed the column of exponentials for path $l$ differs from $e$ in the sequence norm by $O(9^{-l})$. In (6) the term $a_l'$ gives a common factor on the path rows and the mixed remainder is $O(9^{-i-l})$. The same argument works for terminal $p$. Also $x_l-Lx=O(3^{-l}\|x\|)$, $c_l^2-4=O(9^{-l})$, $h_p^2-h^2=O(9^{-p})$. Subtracting the geometric series thus gives norm convergence on the larger disk. The missing constant term of the path series and the single vacancy column are analytic there.

With $J=(I-U)^{-1}$ the exact vector is

$$
 (I-T)^{-1}f=Jg+Je\,\frac{h^2+4v LJg}{1-z-4v LJe}.
$$

In particular the apparent pole at $z=1$ has been combined with the moving one. At $v=0$ the start entry is $\sum_{p\ge0}h_p^2 z^p$.

In both cases the denominator has a unique simple zero $\rho(v,t)$ near one and no others in the larger disk for small parameters, by uniform perturbation of $1-z$. Subtract the pole $A/(1-z/\rho)$ and apply Cauchy's bound on a circle of radius larger than one. This proves (4) with $H=-\log\rho$, $A_0=1$ or $h^2$. The next section identifies the first two coefficients.

## The first two shells determine the leading fluctuations

In (4) coefficient one is $A_0(M\alpha+P)$ up to exponentially small terms, allowing initially for $\alpha$ to depend on $t$. Once $\alpha$ is constant, the change in coefficient two divided by $A_0$ is $M(\Delta B+\alpha\Delta P)+O(1)$.

At the starting edge a single deletion has zero shifted score except at the last cell, where its score is $1/2$. Thus $\alpha=1$, $\Delta P=e^{t/2}-1$. Two deletions acquire $1/3$ if adjacent and $1/2$ if one is last. The overlap of these cases and the special terminal tile contribute $O(1)$ in total. Hence $\Delta B=e^{t/3}-1$. Taking two derivatives in (5) and using the ratio at $n=j+1$ in (3) gives (1).

At the final edge one missing move gives one ordinary path $i$ followed by terminal choice $p=M-i$. Its weight is $c_i^2 h_p^2$ and its shifted score is $q_{ip}$. Thus $\alpha=4$ and

$$
 \Delta P=\sum_{i\ge1}c_i^2(e^{ta_i'}-1)
     +\frac{4}{h^2}\sum_{p\ge0}h_p^2(e^{tb_p'}-1).
$$

For two missing moves one vacancy gives only $O(1)$. Two paths $i,l$ followed by terminal $p$ have weight $c_i^2 c_l^2 h_p^2$ and score $s_{il}+q_{lp}$. The change of the exponential equals

$$
 (e^{ta_i'}-1)+(e^{2ta_l'}-1)+(e^{tb_p'}-1)
 + O(9^{-i-l}+9^{-l-p}+9^{-i-p}).
$$

After summing over $i+l+p=M$ the remainder is $O(1)$. In each single-index term one can replace the other two weights by their limits at cost $O(1)$ in the sum, by geometric decay in two indices. The number of free choices for the other two indices is $M+O(1+\text{fixed index})$. Consequently the first and last terms give $4M\Delta P$ after division by $h^2$, and the middle one gives

$$
 \Delta B=4\sum_{l\ge1}c_l^2(e^{2ta_l'}-1).
$$

Thus $P''(0)=C+D$, $B''(0)=16C$. Equation (5) at $n=k$ gives variance $k(C+D)/(4M)+k(k-1)C/M+O(k^3/M^2)$. Multiplication by $(4M/k)(1+O(k/M))$ in (3) proves (2).

**Fluctuations.** If $n/\sqrt M\to s>0$, (5) gives $S\Rightarrow\operatorname{Poisson}(s^2)/3$ at the start. At the end it gives the law of $\sum_{i\ge1}2a_i' N_i$, for independent Poisson variables of means $s^2c_i^2/4$. The series converges absolutely almost surely since the expected absolute sum is finite. Both assertions follow by convergence of moment generating functions near zero. These distributions concern the path-weighted score on the shell.

## Scope and reproduction

[Turner et al., Eq. (18) and Appendix B](https://arxiv.org/pdf/1806.10933) study the backward-step error. The periodic orbit variance and periodic spectral-weight problems in [#5623](https://github.com/OpenRSI-Foundation/physics-commons/issues/5623) and [#8727](https://github.com/OpenRSI-Foundation/physics-commons/issues/8727) concern different observables. The result here concerns one open-chain step. It gives no lifetime for a real-time revival.

Run `python -B -I -X utf8 check.py`. Exact integer paths through $L=18$ check tile factorization and (3), including $E_1=(M-1)/(M(2M(M-1)+1))$. A separate floating calculation for the last two steps uses the first twelve exact path weights of each kind and substitutes their scaled limits thereafter. At the last step the backward vector has all entries one. The penultimate calculation sums over two cuts and the exceptional vacancy. The numerical convergence checks supplement the proof.
