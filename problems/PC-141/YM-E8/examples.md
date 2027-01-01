# Finite chains attaining the slab rate

This proves the lower bounds in [the theorem](proof.md). All chains below have strictly positive entries, are reversible and have nonnegative spectrum. They are abstract examples. Establishing the best rate within the Wilson family would require a separate argument.

## 1. A label refreshed at a rare level

Take levels $0,\ldots,n$ with $n\ge2$. Fix $0<z<1$, a downward probability $a>0$ with $a(1+\sqrt z)^2<1$, and upward probability $b=az$. The remaining probability holds. A move outside the interval also holds. The resulting matrix $K$ is reversible with weights

$$
 p_i=p_0 z^i,\qquad p_0=\frac{1-z}{1-z^{n+1}}.
$$

Independently attach a uniform label in the given abelian group $\Gamma$ of order $D\ge2$. The group acts by translation of this label. Preserve the label during each step except when either endpoint is $n$, in which case choose a fresh uniform label. The rule is reversible because the refresh condition is symmetric in the two levels. Finally, with probability $\eta=M^{-2}$ replace the entire step by a fresh stationary sample. This makes all entries positive.

Before the last mixture the neutral block is $K$. For every nontrivial character the block is the principal compression to levels $0,\ldots,n-1$, padded by zero at $n$. In symmetric coordinates the off-diagonal of $K$ is $a\sqrt z$, with diagonal $1-b,1-a-b,\ldots,1-a-b,1-a$. Its smallest eigenvalue is at least $1-a(1+\sqrt z)^2>0$ by diagonal dominance. The compression is positive definite on the retained levels. The stationary resampling leaves the constant unchanged and multiplies every other eigenvalue by $1-\eta$.

Put $d=1-a(1-\sqrt z)^2$. Deleting level zero from the symmetric form leaves row sums at most $d$, since the last row gains $b$ on the diagonal but loses $a\sqrt z\ge b$. Interlacing bounds the second eigenvalue of $K$ by $d$. The same is true in each nontrivial block by interlacing with $K$. Thus

$$
 H(h)-1\le nd^h,
$$

and apart from the constant and one leading mode per nontrivial character, all eigenvalues are at most $d$.

## 2. Loss and shape of the leading charged mode

Before stationary resampling, let $1-\delta$ be the Perron eigenvalue of the retained compression, with eigenvector $w_0=1$, $w_i>0$ for $i<n$ and $w_n=0$. Here $\delta>0$ because the compression loses mass at its last retained level and is irreducible. In the original row coordinates, multiply the eigenvalue equations by $p_i$ and sum over $i<j$. Detailed balance cancels the internal edges, giving

$$
 a p_j(w_{j-1}-w_j)=\delta\sum_{i<j}p_i w_i,\qquad 1\le j\le n. \tag{10}
$$

Hence $w$ decreases and the partial sum on the right lies in $[p_0,1]$. For $1\le j\le n$, summing increments after multiplying by $p_j$ gives

$$
 p_0\delta/a\le p_j(1-w_j)
 =\frac{\delta}{a}\sum_{l=1}^j z^{j-l}\sum_{i<l}p_i w_i
 \le\frac{\delta}{a(1-z)}. \tag{11}
$$

At $j=n$ this yields

$$
 a z^n(1-z)^2\le a p_n(1-z)\le\delta\le a z^n . \tag{12}
$$

Let $N=\sum_i p_i w_i^2$. The normalized level factor $g=w/\sqrt N$ satisfies

$$
 1\le g_0^2\le 1/p_0,\qquad g_0^2-1\ge 1-N\ge n p_0\delta/a . \tag{13}
$$

When $z\to0$ and $n\to\infty$, (11) and (12) give $1-w_j\le z/[p_0(1-z)]$ for every $j<n$. Thus $1+w_j=2+o(1)$ uniformly there. Summing $p_j(1-w_j)(1+w_j)$, the single last level contributes only $O(\delta/a)$. Since $N\ge p_0\to1$,

$$
 g_0^2-1=(2+o(1))n\delta/a. \tag{14}
$$

After resampling the common leading charged eigenvalue is $r=(1-\eta)(1-\delta)$.

## 3. Parameters for every large period and stride

Use $x=M/h$, $\ell=\log x$, $L=\log\ell$ and $c=1+C_D$ as in the theorem. For sufficiently large $x$ choose

$$
 \beta=\frac{L+\log(1/q)}{h},\qquad
 \epsilon=e^{-\beta-3},\qquad
 a=\frac{1-e^{-\beta}}{(1-\epsilon)^2},\qquad
 n=\left\lfloor\frac{\log(aM/c)}{2(\beta+3)}\right\rfloor,\qquad
 z=\left(\frac{c}{aM}\right)^{1/n}.
$$

Uniformly over $h\ge2$, $a$ is comparable to $\min(1,L/h)$ since $1-e^{-\beta}$ is comparable to $\min(1,\beta)$. Consequently $aM$ is comparable to $x\min(h,L)$ and $\log(aM/c)=\ell+O(\log L)$. In particular $n\to\infty$, $n\le\ell/4$ eventually, and

$$
 \frac{n}{a}\asymp\frac{h\ell}{L}.
$$

Indeed $a(\beta+3)$ is comparable to $\beta$. Rounding $n$ down gives $\sqrt z\le\epsilon$. Since $4\epsilon<e^{-\beta}$ we have $1-e^{-\beta}< (1-\epsilon)^2/(1+\epsilon)^2$, as required for positive definiteness. Also $d\le e^{-\beta}$, so $nd^h\le nq/\ell\le q/4$. The trace assumption holds with room to spare. By (12),

$$
 (1-z)^2c\le M\delta\le c . \tag{15}
$$

In particular $1-r\asymp1/M$ and $r^M$ is bounded below away from zero. For every $t=M-s$ with $s=o(M)$ we have $nd^t=o(1/x)$ since $d^t\le \exp[-(L+\log(1/q))t/h]$ and $t/h\sim x$. This comparison remains valid if $h$ grows very rapidly.

## 4. One event measures both terms

Let $E$ be the event that both endpoints are at level zero with equal labels. For any fixed state $y$ at level zero, $V_s(E)=p_0 P^s(y,y)$ in row-matrix notation. The nonnegative spectrum gives

$$
 1\ge V_s(E)\ge\frac{p_0^2}{D}\left[1+(D-1)r^s g_0^2\right].
$$

This follows by retaining the constant and the $D-1$ modes $g_i\chi(\gamma)$ in the diagonal expansion, also for $s=0$. Thus $V_s(E)$ is bounded below by a positive constant. On $E$ the closing density $K_t(X_s,X_0)$ relative to stationarity has the same diagonal value at every label. By the spectral expansion,

$$
 W_s(E)-V_s(E)=
 V_s(E)\frac{(D-1)r^t(g_0^2-r^s)+O_D(d^t/p_0+nd^M)}
 {1+(D-1)r^M+O_D(nd^M)}. \tag{16}
$$

Indeed the diagonal tail is at most $d^t D/p_0$ by completeness at one state, and the trace tail is at most $D(n+1)d^M$. The remaining difference $g_0^2-r^s$ is the sum of two nonnegative terms. By (13) and (15), $g_0^2-1\gtrsim n/(aM)$. Also $1-r^s\ge s(1-r)r^{s-1}\gtrsim s/M$ for $s\ge1$, and this term vanishes for $s=0$. The error in (16) is $o(1/x)$. This proves a lower bound of order $(s+h\ell/L)/M$.

If $h=o(L)$ then $\beta\to\infty$, $a\to1$, $z\to0$ and $2n\sim h\ell/L$. Thus $M(1-r)\to c$, $r^t,r^M\to e^{-c}$ and $V_s(E)\to1$. Equations (14)–(16) now give

$$
 W_s(E)-V_s(E)
 =\left(\frac{(D-1)c e^{-c}}{1+(D-1)e^{-c}}+o(1)\right)
 \frac{2n+s}{M}
 =(C_D+o(1))\,G .
$$

Here $1-r^s=(c+o(1))s/M$, including the zero value at $s=0$. The last identity uses $(D-1)e^{-c}=C_D$. Together with the universal upper bound this proves (3) along every allowed sequence in this regime. No claim about a matching leading constant for all larger strides is needed.
