# Sharp slope and upper power

Continuation of [the irrational proof](irrational.md). Recall $L=2T$, $M=\lfloor CL\rfloor$, $q\le M<q'$ consecutive denominators, and $s_j$ the increasing singular values of $Y=I-PU|_V$. In this file $k$ starts at one. The constants in bounds may depend on the angle and on any fixed margin $0<\epsilon<1$.

## 1. Lower bound from sites almost contained in the polynomial space

For $k\le(1-\epsilon)T/2$, the coordinate vector $e_k$ satisfies
$$
 \|(I-P)e_k\|\le e^{-c_\epsilon T}
 \tag{20}
$$
for large $T$ and sufficiently large $n$. To prove it identify sequences with their functions $\sum_{k\ge1} v_k z^{k-1}$ of square-summable Taylor coefficients. Put $B_r(z)=(z-r)/(1-rz)$. Orthogonality to $V$ is exactly vanishing of the first $n$ Taylor data at $r$ (orders zero through $n-1$). Thus $V^\perp=B_r^n H^2$ where $H^2$ is this sequence space. Multiplication by $B_r$ is isometric by its unit modulus on the circle. Conversely a zero at $r$ permits division by $B_r$ in $H^2$ since its reciprocal is bounded on circles sufficiently near the boundary and the pole is removable. Parseval on the basis $B_r^n z^j$ of the complement gives
$$
 \|(I-P)e_k\|^2=\sum_{l=0}^{k-1}|[z^l] B_r(z)^n|^2.
$$
For $0<u<1$ the modulus on $|z|=u$ is at most $((r+u)/(1+ru))^n$, tending to $\exp[-T(1-u)/(1+u)]$. Cauchy's estimate costs at most $u^{-k}$ per coefficient. Taking $u$ fixed sufficiently close to one proves (20) since $(1-u)/(1+u)+(1-\epsilon)(\log u)/2>0$.

Now use **any** consecutive denominators $q,q'$, without imposing the relation to $M$ in this lower bound. Set $J=\lfloor(1-\epsilon)T/(2q)\rfloor$. The coordinate span of $e_{jq}$ for $1\le j\le J$ has projection error at most $\sqrt J e^{-c_\epsilon T}$. The phases on these sites are within $2\pi J/q'$ of one. Projecting this span into $V$ and using $Yv=P(I-U)v$ gives
$$
 s_J\le C_8\big(J/q'+\sqrt J e^{-c_\epsilon T}\big)\quad(J\ge1).
 \tag{21}
$$
For a subsequence with $(\log q')/q\to\beta\in(0,\infty)$ take $T=q^2$. Then $-\log s_J\ge\log q'-O(\log q)$. Use the upper bound in (14) on the first $J$ singular values, the positive log bound on all remaining values and (13). Thus for fixed $d=1-\rho>0$ small,
$$
 F(t)\ge T+J(\log q'-O(\log q)+\log d)-O(dT)-o_d(T).
$$
Letting first $T$ grow, then $d,\epsilon$ go to zero gives $\limsup F/T\ge1+\beta/2$. The case $\beta=0$ already follows from the lower limit. If $(\log q')/q\to\infty$ on a subsequence, take $T=A_0\log q'$ with fixed $A_0$ large enough that $c_\epsilon A_0>2$. Since $\log J=o(\log q')$, the same bound from (21) gives $F(t)\ge c T^2/q$ there. This proves (11) for infinite $\beta$.

## 2. How many singular values can be exponentially small?

We prove the reverse bound for $\beta<\infty$. Return to $q\le M<q'$. Choose $C$ sufficiently large both for (15) and for $(2/3)\log(2C)>\beta+1$. Set
$$
 R=\{k\ge1:\|k\alpha\|_{\mathbb R/\mathbb Z}<1/(4q)\}.
$$
By (16) its first element is at least $q$ and gaps are at least $q$. For $v\in V$ of norm one write $s=\|Yv\|$. The real part estimate gives
$$
 \|v_{R^c}\|^2\le O(q^2 s).
 \tag{22}
$$

Let $H_* =D^*(m+1)D$ from (7). In one-based indices its diagonal is $k-1+r^2 k$ and its $(k,k+1)$ entry is $-rk$. The restriction to $V$ has norm at most $n(1-r^2)\le L$. For integers $1\le l<q/2$ and real $K\ge 2(l+1)$ we claim
$$
 \|v_{R\cap[K,\infty)}\|^2
 \le C_9 l \exp\!\left[O(l^2/K)+2lT/n\right]
 \left[(L/(4K))^{2l}+q^2 s\right].
 \tag{23}
$$
For each $k\in R$, $k\ge K$, the row of $H_*^l$ meets no other site in $R$. Its diagonal element is at least $[r(k-l-1)]^l\binom{2l}l$. Indeed every returning path has an even number of off-diagonal steps and the diagonal at site $j$ is at least $2r(j-1)$. The sum of returning path weights for steps with weights $1,2,1$ is the central binomial coefficient. The absolute row sum is at most $[4(k+l+1)]^l$. Solve the row equation for $v_k$, bounding the off-diagonal contribution by this row sum times the local norm of $v_{R^c}$ within distance $l$. These neighborhoods are disjoint. Square and sum, using $\|H_*^l v\|\le L^l$, (22), and $4^l/\binom{2l}l\le2\sqrt l$. This proves (23).

Take $K=(1+\epsilon)L/4$, then $l$ a sufficiently large constant depending on $\epsilon$. On the right singular subspace with $s_j<q^{-3}$ every unit vector has $s<q^{-3}$. By (22)–(23) it has positive mass on $R\cap[1,K)$ for all large $T$ and sufficiently large $n$. Restriction there is injective. Thus there are at most $\lfloor K/q\rfloor$ such singular values.

## 3. Cost per small singular value

When $q'<q^3$, (17) already bounds the total contribution of the exceptional values by $O((T/q)\log q)=o(T)$. Suppose $q'\ge q^3$. In (23) take $K=q'/2$ and $l=\lfloor q/3\rfloor$. Since $q'>CL$, $L/(4K)<1/(2C)$. By the choice of $C$, $\log q'\le(\beta+o(1))q$ and the first term including its prefactor is $o(1/q')$. Also $l^2/K=o(1)$. For each fixed $T$ we may make $lT/n$ arbitrarily small. Together with (22), the squared mass outside $R\cap[1,q'/2)$ is therefore at most
$$
 o(1/q')+O(q^3 s).
 \tag{24}
$$
For $k<q'/2$ a nonmultiple of $q$ has distance at least $1/(2q)$ from an integer after multiplication by $\alpha$, by comparison with $p/q$. On the remaining sites in $R$ all $\sin(2\pi k\alpha)$ have the same sign and modulus at least $c/q'$: the unwrapped error $k(\alpha-p/q)$ has size below $1/(2q)$ and at least $1/(q+q')$. Using the imaginary part of $\langle v,Yv\rangle$ on this set and bounding the rest by (24) gives
$$
 s\ge c/q'-o(1/q')-O(q^3s),\qquad
 s_1\ge c'/(q^3 q').
 \tag{25}
$$
The imaginary part prevents counting twice the logarithmic loss from a near-zero phase.

By (14) the negative log cost for each exceptional value is at most $\log q'+O(\log q)$. With (18) and the count in Section 2, this gives
$$
 \limsup F/T\le1+(1+\epsilon)\beta/2 .
$$
Here the nonexceptional errors vanish in the order given after (18). Sending $\epsilon$ to zero proves (11).

## 4. Power exponents

For finite $b$ in (3), each $b_1>b$ gives $\log q'\le q^{b_1}$ eventually. Then
$$
 \min(T,\log q')/q\le T^{1-1/b_1}
$$
by splitting at $q=T^{1/b_1}$. Equation (19) implies the required upper power. When $b=\infty$ use $F=o(T^2)$. The lower power is one by the lower limit and its attaining sequence. For $b>1$ take a subsequence with $\log\log q'/\log q\to b$, so $(\log q')/q\to\infty$. Section 1 gave $F\ge c T^2/q$ for $T=A_0\log q'$, proving the matching upper power. For $b=1$ the lower power suffices. This finishes the proof.
