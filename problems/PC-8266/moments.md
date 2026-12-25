# Moments and an upper tail bound at arbitrary times

Write $\tau=|Jt|$ and let $Q$ count the up spins on the right of the original wall. There are absolute constants $C,c>0$ such that for every real $r\ge1$,
$$
 \|Q\|_{L^r}\le C\big(\sqrt r+\tau^{2/3} r^{1/6}\big),\qquad
 \Pr(Q\ge x)\le C\exp\!\left[-c\min\{x^2,x^6/\tau^4\}\right]\quad(x>0).
 \tag{M1}
$$
Both estimates hold for finite open chains with the wall between any two sites, and in the infinite-chain limit at each fixed time. They also hold for $|Q-\mathbb E Q|$ after changing the constants. At $\tau=0$ the variable vanishes. In particular the standard deviation is $O(1+\tau^{2/3})$. This upper bound leaves the actual fluctuation scale and limiting law open.

## Configuration graph and the initial vector

Use the basis of spin strings with the initial number of particles (up spins). On one bond the operator $1/4-\mathbf S_i\cdot\mathbf S_{i+1}$ is half the identity minus half the swap. Dropping a scalar and choosing the time sign gives the Hamiltonian
$$
 (Hf)(x)=\tfrac12\sum_{y\sim x}\big(f(x)-f(y)\big), \qquad
 \psi_\tau=e^{-i\tau H}\phi .
$$
Here $\phi$ is the wall configuration, and an edge exchanges two unlike neighbors. Complex conjugation leaves all probabilities unchanged on reversing time.

Let $N(x)$ count inversions, each a hole to the left of a particle. Each edge changes $N$ by one. If $Q$ particles lie on the right there are $Q$ holes on the left, so $Q^2\le N$. With $d$ adjacent hole-particle pairs there are at least $d(d+1)/2$ inversions, and the opposite kind of unequal pair occurs at most $d+1$ times. Thus
$$
 \deg(x)\le 1+2\sqrt{2N(x)}.
$$
On vectors supported in $N\le a$, the image of $H$ is supported in $N\le a+1$. Its norm there as a map from the smaller space is at most $C_0\sqrt{a+1}$, by the absolute row and column sums of the restricted matrix. In particular,
$$
 \|H^j\psi_\tau\|=\|H^j\phi\|\le C_0^j\sqrt{j!}.             \tag{M2}
$$

## A weighted flow estimate

Work first in finite volume. Fix an integer $p\ge1$ and set
$$
 w(x)=(p+1+N(x))^{3/4},\qquad
 M_{k,j}(\tau)=\|w^k H^j\psi_\tau\|,\qquad k,j\ge0,\quad k+j\le p.
$$
These are counting-measure vector norms. For neighboring vertices,
$$
 \left(\frac{\max(w(x),w(y))}{\min(w(x),w(y))}\right)^p\le e^{3/4},
 \qquad
 \sup_x\sum_{y\sim x}|w(x)-w(y)|^2\le C_2 .               \tag{M3}
$$
Indeed the difference is at most $(3/4)(p+1+\min(N(x),N(y)))^{-1/4}$. Its square cancels the possible square-root growth in degree. The shift by $p+1$ also keeps all the weight comparisons uniform in $p$.

For $k\ge1$ write $f=H^j\psi_\tau$ and orient each edge once so $w_x>w_y$. Define
$$
 Y^2=\sum_{\{x,y\}} w_x^{2k-2}|f_x-f_y|^2 .
$$
Differentiating the squared norm, the two orientations in the Hamiltonian combine into an edge current. In absolute value this gives
$$
 \left|\frac{d}{d\tau}M_{k,j}^2\right|
 \le\sum_{\{x,y\}}(w_x^{2k}-w_y^{2k})|\operatorname{Im}(\bar f_x f_y)|
 \le 2k\sqrt{C_2}\,M_{k,j}Y .
$$
The second inequality uses $|\operatorname{Im}(\bar f_x f_y)|\le |f_x|\,|f_y-f_x|$, Cauchy–Schwarz and (M3). If $M_{k,j}=0$, then $H^j\phi=0$ and this norm vanishes identically. Otherwise we can divide by $2M_{k,j}$.

To control $Y$, put $b=w^{k-1}$. Discrete summation by parts gives the exact equality
$$
 2\operatorname{Re}\langle b^2 f,H f\rangle
 = Y^2+\sum_{\{x,y\}} (b_x^2-b_y^2)
             \operatorname{Re}\big(\bar f_y(f_x-f_y)\big).
$$
The left side has modulus at most $2M_{k-1,j}M_{k-1,j+1}$. For $k\ge2$,
$$
 b_x^2-b_y^2\le 2(k-1)b_x w_x^{k-2}(w_x-w_y)
 \le 2e^{3/4}(k-1)b_x w_y^{k-2}(w_x-w_y).
$$
The error sum therefore has modulus at most $2e^{3/4}\sqrt{C_2}(k-1)M_{k-2,j}Y$ by (M3) at the lower endpoint. It vanishes for $k=1$. Solving the resulting quadratic inequality and using the current estimate yields
$$
 \left|\frac{dM_{k,j}}{d\tau}\right|
 \le C_3 k\left(\sqrt{M_{k-1,j}M_{k-1,j+1}}
                       +(k-1)M_{k-2,j}\right) .          \tag{M4}
$$
The second term is omitted at $k=1$. All constants so far are independent of $p,k,j$, chain length and time.

## Closing the induction

Define $A=a\sqrt p$ and $B(\tau)=b_0(p^{3/4}+\tau p^{1/4})$ for large absolute $a,b_0$. Then
$$
 M_{k,j}(\tau)\le A^j B(\tau)^k .                          \tag{M5}
$$
For $k=0$ this follows from (M2) with $a\ge C_0$. At time zero $H^j\phi$ has support in $N\le j\le p$, so $w\le(2p+1)^{3/4}$ there. This gives (M5) initially for $b_0\ge3^{3/4}$. Induct on $k$ simultaneously for all $j\le p-k$. In (M4) the two lower levels bound the derivative by
$$
 C_3 k A^j B^{k-1}
       \left(\sqrt A+\frac{k-1}{B}\right)
 \le C_3 k A^j B^{k-1}(\sqrt a+1/b_0)p^{1/4}.
$$
Choose $b_0$ with $b_0\ge C_3(\sqrt a+1/b_0)$. The last expression is bounded by the derivative of $A^j B^k$. Integration proves (M5).

Since $Q^{3p}\le N^{3p/2}\le w^{2p}$, (M5) implies $\|Q\|_{L^{3p}}\le B^{2/3}$. Taking $p=\lceil r/3\rceil$ gives the first bound of (M1). The triangle inequality gives the centered version with twice the constant. For either variable apply Markov's inequality at order $r=c_0\min(x^2,x^6/\tau^4)$, with $c_0>0$ small enough to give $\|Q\|_{L^r}\le x/2$ and likewise for the centered variable. If $r<1$, enlarge the tail prefactor and use the trivial bound one. This proves (M1).

## Infinite-chain limit and moments

Label sites so the left half ends at zero. For a chain with $a$ particles and $b$ holes, the $i$-th particle from the right at position $x_i$ determines a part $\lambda_i=x_i-(1-i)$, the number of holes to its left. These form a partition in an $a$ by $b$ rectangle, with size $N$, and edges add or remove one box. Pad by zero parts to embed all the finite spaces into the same space of square-summable functions on partitions.

For each fixed $j$, $H^j\phi$ stabilizes as both sides grow since only partitions of size at most $j$ and their immediate neighbors are used. The series for $\psi_\tau$ converges in vector norm uniformly in both lengths for $\tau$ in compact sets, by (M2) and convergence of $\sum_j(C_0\tau)^j/\sqrt{j!}$. Thus the embedded vectors have a unit-norm limit. Their coordinate probability laws converge in total variation by Cauchy–Schwarz. The count $Q=\#\{i:\lambda_i\ge i\}$ is the same function on every embedded configuration. Its moments of any fixed positive order converge by uniform integrability, using (M1) at a strictly higher order. The means therefore converge too, and the same argument applies to centered moments. This proves all assertions in the order of limits of the problem.
