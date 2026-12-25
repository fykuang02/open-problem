# Irrational angles and near resonances

Part of the [proof of PC-14085](solution.md), using (6)–(10) of the [lattice estimates](lattice.md). This section also proves the stronger upper slope
$$
 \limsup_{t\to\infty} F(t)/T=1+\beta/2,\qquad
 \beta=\limsup_j (\log q_{j+1})/q_j\in[0,\infty].
 \tag{11}
$$

## 1. The regularized determinant

Use the full integer grid, so $h=1$, $r=e^{-T/n}$ and $W=T$. Write $k=m+1\ge1$ for the site index. On this grid let $U_{kk}=\omega^k$. On the $n$-dimensional polynomial space $V$ let $A=PU|_V$, $Y=I-A$, and write $s_1\le\cdots\le s_n$ for the singular values of $Y$ in **increasing** order. By change of polynomial basis, (4) and (5) give
$$
 F(t)=T-\lim_{n\to\infty}\log|\det Y|.
 \tag{12}
$$
All estimates below are uniform as $n\to\infty$ at fixed $T$. We use $O_\alpha$ constants without marking their dependence. Only after that limit does $T$ go to infinity.

By (10), $\|A\|_1=O(1+T)$. For every fixed positive integer $l$ we have $|\operatorname{tr} A^l|=O_{\alpha,l}(1)$. To see this, extend $A$ by zero and let $S=B^*$ be the forward shift. Since $BV\subset V$ and $SV\subset V+\operatorname{span}\{e_1\}$ (translate the polynomial, correcting its first entry), $[P,S]$ has rank at most one and bounded norm. Move $S$ left through $(PUP)^l$, using $US=\omega SU$. Thus $S^* A^l S-\omega^l A^l$ has trace norm $O(l)$. On taking traces the left conjugation loses at most one diagonal entry. Now $\omega^l\ne1$. For fixed $0<\rho<1$ it follows that
$$
 \log|\det(I-\rho A)|=o(T).
 \tag{13}
$$
Indeed the first finitely many traces in the log series are bounded and the tail divided by $T$ is bounded by a constant times $\sum_{l>N}\rho^l/l$.

Let $d=1-\rho$ and $Q=Y(I-\rho A)^{-1}$. For clarity write $s_j^\downarrow$ for decreasing singular values. We give the details of removing the regularization because very small singular values matter here.

* For $a_j=s_j^\downarrow(A)$ the minimax principle gives $s_j^\downarrow(Q-I)\le d a_j/(1-\rho a_j)$ by testing vectors $(I-\rho A)v$ with $v$ orthogonal to the first $j-1$ right singular vectors of $A$. Also $\|Q\|\le2/(1+\rho)$. The latter follows by squaring $(1+\rho)\|v-Av\|\le2\|v-\rho Av\|$, using $\|Av\|\le\|v\|$ (the worst cross term is at antiparallel vectors). Splitting at $a_j=1/2$ shows that the sum of all positive log singular values of $Q$ is $O(dT)$ for $T\ge1$. For the **negative** logs, $|s_j^\downarrow(Q)-1|$ individually need not be bounded by $s_j^\downarrow(Q-I)$. Instead use the increasing singular values $s_j^\uparrow(Q)\ge1-s_j^\downarrow(Q-I)$ by the same minimax principle. Thus outside the first $N=\#\{j:a_j>1/2\}=O(T)$ smallest ones the negative log sum in absolute value is $O(dT)$ for $d\le1/2$.
* For each $j$, minimax also gives
  $$
   \frac{s_j}{s_j+d}\le s_j^\uparrow(Q)\le \frac{s_j}{d}.
   \tag{14}
  $$
  Use $d\|v\|\le\|(I-\rho A)v\|\le\|Yv\|+d\|v\|$. In particular the first $N$ indices with $s_j\ge x_0$ contribute at most $O(Td/x_0)$ to the negative log sum for any fixed $0<x_0<1/4$. A family of extremely small $s_j$ gives a lower bound for the total deficit by the right-hand side of (14), allowing the $O(dT)$ positive logs.

Consequently $F(t)\ge T-o(T)$ by first sending $T$ to infinity and then $d$ to zero. For upper bounds we need the lower tail of $s_j$.

## 2. Counting small singular values

Choose $L=2T$ and $M=\lfloor C L\rfloor$ with a sufficiently large angle-dependent constant $C$, which may be increased below. Define $w_k=1-\cos(2\pi k\alpha)$. For all large $n$,
$$
 \#\{j:s_j<x\}\le\#\{k\le M:w_k<2x\}\qquad (0<x<1/4).
 \tag{15}
$$
Indeed, on unit vectors $v\in V$,
$$
 |\sum_{k>M}\omega^k |v_k|^2|\le1/4
$$
by one summation by parts and (8) for $l=1$ (i.e. the preceding bound $\|\chi X\|\le\lambda$). The boundary mass and the sum of differences of squared moduli are each at most $2\lambda$. Now $\operatorname{Re}\langle v,Yv\rangle=\sum w_k|v_k|^2$. If at least half the mass is in the tail this is at least $1/4$. Otherwise imposing zero coordinates at the sites on the right of (15) makes it at least $x$. Apply minimax.

Take consecutive convergent denominators $q\le M<q'$, and let $p/q$ be the first convergent of the pair. We use only the elementary inequalities
$$
 \frac1{q+q'}<\|q\alpha\|_{\mathbb R/\mathbb Z}<\frac1{q'},\quad
 \|k\alpha\|_{\mathbb R/\mathbb Z}\ge\|q\alpha\|_{\mathbb R/\mathbb Z}
 \quad(1\le k<q').
 \tag{16}
$$
For completeness, writing the continued fraction with its next complete quotient gives the first pair of bounds since that quotient is between its integer part and the next integer. Consecutive convergent vectors form a unimodular basis and their signed errors have opposite signs. In the expansion of $(k,l)$ in $(q,p),(q',p')$ for $0<k<q'$ the first coefficient is nonzero, and the second is zero or has opposite sign to the first. Thus the errors add in modulus, proving the second assertion.

In each block of $q$ consecutive sites the points mod one are separated by at least $1/(2q)$ using (16) for the preceding pair. Since $w_k\ge8\|k\alpha\|_{\mathbb R/\mathbb Z}^2$, (15) gives
$$
 N(x):=\#\{j:s_j<x\}\le C_1 T(\sqrt x+1/q),\quad s_1\ge c/(q')^2.
 \tag{17}
$$
Here and below constants also allow the fixed choice of $C$. For $q^{-3}\le s_j<x_0$, the sum of $\log(1+d/s_j)$ is bounded by
$$
 N(x_0)\log(1+d/x_0)+\int_{q^{-3}}^{x_0}N(x)\frac{dx}{x}
 \le O(Td/x_0)+O(T\sqrt{x_0}+T\log(q)/q).
 \tag{18}
$$
This follows by integrating the elementary log bound at each point. For limits of slopes the right side divided by $T$ can be made arbitrarily small by taking $T\to\infty$, then $d\downarrow0$, then $x_0\downarrow0$. Only $s_j<q^{-3}$ can leave an extra linear cost. There are at most $O(T/q)$ of these.

Along the sequence $M=q'-1$ (choose $T$ accordingly) the entire head has mutual spacing at least $1/(2q')$ and the same separation from zero. Thus $N(x)\le O(T\sqrt x)$ for all $0<x<1/4$, counting from zero. The integral in (18) can start at zero. This proves $\liminf F/T=1$.

## 3. A uniform floor and a bound for all irrational angles

We need a second lower bound for $s_1$ that does not depend on $q'$. Choose $a>0$ so small that two consecutive sites cannot both have $w_k<a$ (their phases differ by the fixed nontrivial rotation). Write $G=\{k:w_k\ge a\}$. We show that $\|v|_G\|\ge e^{-C_2(1+T)}\|v\|$ on $V$.

Let $J=\lceil C_3(1+T)\rceil$. For every starting site $k$ choose $J$ distinct offsets $0\le u_i\le2J$ with $k+u_i\in G$. The Lagrange weights $b_i$ for evaluation at zero from these nodes obey $\sum|b_i|\le C_4^J$. Indeed each ordered denominator is at least $(i-1)!(J-i)!$ and each numerator at most $(2J)^{J-1}$. In
$$
 \sum_i b_i r^{-u_i}v_{k+u_i}
 =\sum_i b_i\sum_{l=0}^{u_i}\binom{u_i}l r^{-l}(D^lv)_k
$$
the terms of orders $0,\dots,J-1$ sum to $v_k$ by polynomial interpolation. The error over all $k$ has norm at most
$$
 C_5^J\sum_{l=J}^{2J}\sqrt{(2T)^l/l!}\,\|v\|.
$$
This uses (7), the bound on the weights, $r^{-2J}\le2$ for sufficiently large $n$, and the uniform coefficient bound even when the nodes vary with $k$. By increasing $C_3$ this is at most $\|v\|/2$. The left-hand side has norm at most $C_6^J\|v|_G\|$, since each coordinate is used only within distance $2J$. This proves the assertion. The real part of $Y$ therefore gives $s_1\ge e^{-C_7(1+T)}$ after changing constants. The proof did not use irrationality. Together with (10) this also justifies taking the logarithm in (12) at each fixed time: for $s_j<1/2$ there are at most $2\|A\|_1$ indices by minimax, and the rest of the negative log sum is at most $2\|A\|_1$ by $s_j\ge1-s_j^\downarrow(A)$. In particular the limiting amplitude has no real zero.

Combining (13)–(18) and this floor gives
$$
 F(t)\le O(T)+O(T/q)\min(T,\log q').
 \tag{19}
$$
For (19) one can keep $d,x_0$ fixed. Since $q\to\infty$, $F=o(T^2)$. If $\log q'=o(q)$, the exceptional contribution is $o(T)$, so (18) gives the strict linear law.

The [sharp slope and upper power proof](resonances.md) establishes the converse, including (11), and completes (2)–(3).
