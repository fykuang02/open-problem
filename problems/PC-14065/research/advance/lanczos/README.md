# Microscopic bounds on the alternating Lanczos products

[Definitions and Jacobi reduction](../../further/jacobi.md) · [Single-cut estimates](../../further/cut.md) · [Rational certificate](certify.py) · [Output](output.txt)

Use the infinite XXX chain with $H=\sum_i S_i\cdot S_{i+1}$, $S=\sigma/2$ and product trace. Let $\mathcal L=[H,\cdot]$, $j=(S_0\times S_1)^z$, $m_0=\|j\|_2^2=1/8$, $e_0=j/\sqrt{m_0}$. Use $\mathcal L e_k=b_{k+1}e_{k+1}+b_k e_{k-1}$, $b_0=0$. Write
$$
 d_0=1,\quad d_{i+1}=d_i b_{2i+1}/b_{2i+2},\quad
 w_i=d_i^2,\quad \ell_i=(w_i b_{2i+1}^2)^{-1},\quad
 x_n=\sum_{i<n}\ell_i,\quad
 \mathcal M(x)=\sum_{x_i\le x}w_i,\quad M_n=\mathcal M(x_n).
$$
All logarithms are natural. The following estimates require no power-law hypothesis.
$$
\begin{aligned}
 x_n&\le n, & M_n&\le (n+1)(3n+2)/2,\\
 \liminf_{n\to\infty}\frac{\sqrt{x_n M_n}}{(\log n)^2}&\ge\frac5{14},
 &\frac{x^2+1}{2x}&\le\mathcal M(x)\le C x^4\qquad(x\ge1).
\end{aligned}                                                     \tag{1}
$$
In particular $x_n\ge c(\log n)^{4/5}$ for large $n$, and $\liminf M_n/(\log n)^2\ge5/(14\sqrt2)$. There are arbitrarily large $x$ with $\mathcal M(x)\le Cx^3$. If the proposed asymptotic $\mathcal M(x)\sim Ax^2$ holds, then necessarily
$$
 \liminf_{n\to\infty}\frac{x_n}{(\log n)^{4/3}}\ge\left(\frac{225}{1568A}\right)^{1/3}.       \tag{2}
$$
The finite-frequency data also give $\mathcal M(x)/x^2>2.486$ throughout $0<x\le1.81$ and $>2.086$ throughout $0<x\le2.08$. Neither bound determines a limit.

## 1. Exact projections of a spin step and an ordered charge

The two cumulative sums are squared norms of projections in the tracial Hilbert space. This identifies the zero-frequency polynomials with physical functionals even at finite depth. Each nonzero Pauli term of a bond commutator changes the number of occupied sites by exactly one. Indeed the applied Pauli matrix must anticommute at one site and commute at the other, toggling the latter between identity and that matrix. Each increase can enlarge the hull of sites visited to date by at most one. A term reaching two occupied sites in at most $2n$ steps has made at most $n$ increases.

Let $\Pi_o$ project onto $e_1,e_3,\ldots,e_{2n-1}$ and put
$$
 A_n=\tfrac12\sum_{r=1}^n(S_r^z-S_{1-r}^z).
$$
Writing $j_i=(S_i\times S_{i+1})^z$, continuity gives $i\mathcal L A_n=j-(j_{-n}+j_n)/2$. Both edge terms are orthogonal to $e_{2k}$ for $k<n$ by the hull bound. Thus $a_k=(e_{2k+1},iA_n/\sqrt{m_0})$ satisfies
$$
 b_{2k}a_{k-1}+b_{2k+1}a_k=\delta_{k0},\qquad
 a_k=\frac{(-1)^k}{b_{2k+1}d_k},\quad 0\le k<n .
$$
Consequently $x_n=\|\Pi_o A_n\|_2^2/m_0\le\|A_n\|_2^2/m_0=n$. Equivalently $m_0 x_n$ is the maximum of $|(v,A_n)|^2$ over unit odd Krylov trials of degree through $2n-1$.

Let $\Pi_e$ project onto $e_0,e_2,\ldots,e_{2n}$. On an interval $I=[a,b]$ well beyond the support of all these vectors and their first commutators, put $Q_I=\sum_{r<t\in I}(S_r\times S_t)^z$. The open-chain identity is $i[H_I,Q_I]=(S_a^z-S_b^z)/2$. On one bond all pairs with an outside site combine into its cross product with the conserved two-site spin. The remaining identity $i[S_r\cdot S_{r+1},j_r]=(S_r^z-S_{r+1}^z)/2$ follows by writing exchange as half the swap minus $1/4$. This proves the telescoping formula. Pairing it with $e_{2k+1}$ for $k<n$ gives
$$
 (e_{2k},Q_I/\sqrt{m_0})=(-1)^k d_k\quad(0\le k\le n),\qquad
 M_n=\|\Pi_e Q_I\|_2^2/m_0 .
$$
Truncate the pair sum to $\max(t,1)-\min(r,0)\le n+1$ without changing the projection, by the visited-hull bound. There are $(n+1)(n+2)/2$ pairs straddling the original bond and $n(n+1)/2$ on each side. Their contributions are orthogonal with squared norm $m_0$ each. This proves the second upper bound in (1).

## 2. The one-dimensional commutator estimate

We need a bound on **products**, so no smoothness of individual $b_k$ is assumed. We use the following spectral diameter bound on every interval of $r$ bonds.
$$
 \operatorname{diam}\operatorname{spec} H_{[1,r+1]}\le a r +9,\qquad a=7/10.
$$
An elementary alternative with $a=3/4$ groups successive bonds in pairs. Two adjacent bonds have energies $-1,0,1/2$ by coupling the outer spins to the middle one, and one bond has diameter one. The sharper constant uses overlapping intervals, as follows.

Write $P_j=1/4-S_j\cdot S_{j+1}$ for the singlet projection. For ten consecutive bonds choose $c_j=[j(11-j)]^2$ for $1\le j\le10$, $C=\sum c_j$. We certify $\|\sum c_jP_j\|<7C/10$. It suffices to work in the sector with five down spins because the operator commutes with global rotations and every irreducible multiplet on eleven sites contains a weight $1/2$. Change the sign of each spin configuration by $(-1)$ to the power of the number of down spins on even sites. Then twice the weighted sum has the nonnegative matrix $D$ acting by
$$
 (Dv)_w=\sum_{j:w_j\ne w_{j+1}} c_j(v_w+v_{w^{(j)}}),
$$
where $w^{(j)}$ interchanges sites $j,j+1$. For $v=D^{99}\mathbf 1$, the [integer certificate](block.py) checks $v>0$ and $10Dv<14 C v$ in all $462$ components ([output](block_output.txt)). Conjugation by the diagonal with entries $v_w$ bounds the spectral radius by the largest weighted row sum $\max_w (Dv)_w/v_w$, proving the claim. No floating point diagonalization is used.

For $r\ge10$ sum the $r-9$ translates of this weighted block, each divided by $C$. Every bond receives weight at most one and the total missing weight is nine. Add the missing nonnegative multiples of $P_j$, each of norm one. The norm of the full singlet sum is at most $a(r-9)+9$. For $r<10$ use the trivial bound $r$. The diameter statement follows since the singlet sum is a scalar minus the open Hamiltonian.

Start with the original bond. After $q$ expansions, split the next commutator into the full internal one on $q+1$ bonds and the two separate outside bonds. Their respective operator norms on the tracial Hilbert space are at most $10+aq$ and one each by the spectral diameters. Keep the expanded interval even when the word shrinks. A nonnegative majorant therefore satisfies
$$
 u_{0,q}=\delta_{q0},\qquad
 u_{k+1,q}=(10+a q)u_{k,q}+2u_{k,q-1},\qquad u_{k,-1}=0 .
$$
The generating function $\sum_{k,q}u_{k,q}z^k y^q/k!=\exp(10z+2y(e^{az}-1)/a)$ follows by differentiation. The unique outward Lanczos path and the positive series imply, for every $z>0$,
$$
 \prod_{j=1}^k b_j\le\|\mathcal L^k e_0\|_2
 \le k!z^{-k}\exp\big(10z+2(e^{az}-1)/a\big).
$$
Choose $az=\log k-2\log\log k$ at large $k$. The logarithm of the bound is $\log k!+k(\log a-\log\log k)+o(k)$. With $h_j=a j/\log(j+1)$ this yields $S_k=\sum_{j\le k}\log(b_j/h_j)\le o(k)$, since the average of $\log\log(j+1)$ differs from $\log\log k$ by $o(1)$ (split at $k/\log k$).

For any $\epsilon>0$ one has $S_k\le C_\epsilon+\epsilon k$. The weights $1/h_j$ decrease, so summation by parts bounds $\sum_{j\le k}h_j^{-1}\log(b_j/h_j)$ above by $C_\epsilon/h_1+\epsilon\sum_{j\le k}1/h_j$. Use $e^{-v}\ge1-v$ and let $\epsilon$ decrease to zero. This gives
$$
 \left(\tfrac57-o(1)\right)(\log n)^2
 \le\sum_{j=1}^{2n}b_j^{-1}
 =\sum_{i<n}\sqrt{\ell_i}\,(\sqrt{w_i}+\sqrt{w_{i+1}})
 \le 2\sqrt{x_n M_n}.                                         \tag{3}
$$
The factor $5/7$ is $1/(2a)$. This proves the product lower bound.

For (2), suppose $\mathcal M(x)\sim Ax^2$. Then $x_{i+1}/x_i\to1$ by comparing $\mathcal M(x_i)$ and $\mathcal M(x_{i+1}^-)$. Also $w_i=o(x_i^2)$. Partition $[0,1]$ into a fixed number $p$ of equal intervals. In each $[u,v)$ sum separately the two terms in (3) with $x_i/x_n\in[u,v)$. The sums of $\ell_i/x_n$ converge to $v-u$, and both sums of $w_i/x_n^2$ and $w_{i+1}/x_n^2$ converge to $A(v^2-u^2)$. Cauchy–Schwarz within each block, followed by $p\to\infty$, gives
$$
 \limsup_n x_n^{-3/2}\sum_{j=1}^{2n}b_j^{-1}
 \le 2\int_0^1\sqrt{2Au}\,du=\tfrac43\sqrt{2A}.
$$
Combining this with (3) proves (2).

## 3. Bounds at every length

Write $R(s)=m(s)/(m_0s^2)$ for the reciprocal of the string minimum in [the Jacobi reduction](../../further/jacobi.md). Two elementary one-sided estimates, valid for every $x>0$, are
$$
 \frac1{R(s)}\le\frac1x+s^2\mathcal M(x),\qquad
 R(s)\le x+\frac1{s^2\mathcal M(x)}.                            \tag{4}
$$
The first uses the trial $(1-y/x)_+$ sampled at the nodes. The second follows by letting $v$ be the smallest modulus on $[0,x]$ of the linearly interpolated trial with initial value one. Its cost is at least $(1-v)^2/x+s^2\mathcal M(x)v^2$. Minimize over $0\le v\le1$.

For each momentum $k$ the current has squared norm $1/8$, and $\|S_0^z\|_k^2=1/4$. Thus the projected memory $D(k,s)\le 1/(2s)$. The [exact Schur formula (11)](../../push/infrared.md) gives
$$
 m(s)\le\int_{-\pi}^\pi\frac{s^2/4}{2s^2+4\sin^2(k/2)}\,\frac{dk}{2\pi}
 =\frac{s}{8\sqrt{s^2+2}} .
$$
Insert this in the first inequality of (4), with $s^2=2/(x^2-1)$ for $x>1$, to obtain the lower mass bound in (1). At $x=1$ use $w_0=1$.

If $R(s)\ge c s^{-\gamma}$, set $x=c s^{-\gamma}/2$ in the second inequality of (4) to obtain $\mathcal M(x)\le Cx^{2/\gamma-1}$. [The established cut bounds](../../further/cut.md) give $\gamma=2/5$ at every sufficiently small $s$ and $\gamma=1/2$ along a sequence. Indeed $V(1/s)\le 8m_0 R(s)$ by the spectral multiplier bound. This proves the remaining assertions in (1). In particular the exponent four is a uniform bound, while exponent three is a subsequence bound.

## 4. Continuing past the last known node without estimating any new commutators

Use [the first six positive nodes](../../further/jacobi_output.txt) and [nine pointwise enclosures](../../further/local/output.txt) for $m(s)$. Removing a mass $w$ changes the reciprocal energy from $R$ to $R/(1-s^2wR)$. Removing a massless interval of length $h$ subtracts $h$. Both identities follow by minimizing over the single potential at the next junction. They are increasing operations on the physical ranges. The script checks the denominators before removing all known atoms, up to and including $X=x_6$, retaining the unknown gap after $X$. Denote the resulting interval by $[l_s,u_s]$.

For $t=x-X>0$ put $B(t)=\mathcal M(x)-M_6$. By (4),
$$
 B(t)\ge\max\left(0,\max_s\frac{1/u_s-1/t}{s^2}\right),\qquad
 B(t)\le\min_{s:\,l_s>t}\frac{1}{s^2(l_s-t)}.
$$
For the two uniform numerical claims, check the left mass of each known node, then $M_6$ up to $x=1.79$. On $[1.79,1.81]$ or $[1.79,2.08]$ the function $M_6+1/u_1-1/(x-X)-a x^2$ is concave for either positive threshold $a$. Strict positivity at the two endpoints suffices. These checks use exact rationals.

The script slightly improves the upper bound by using earlier lower bounds. On a grid $0=t_0<t_1<\cdots<t_i=t$ let $L_j$ be nondecreasing certified lower bounds for $B(t_j)$ with $L_0=0$. Put masses $L_j-L_{j-1}$ at $t_j$ for $1\le j<i$, and the remaining $B(t)-L_{i-1}$ at $t$. Discard mass farther right. This only decreases the minimum energy. Indeed one may restrict to nonnegative nonincreasing trials by taking running minima of the modulus, and the delayed distribution has smaller cumulative mass everywhere. Its reciprocal energy is therefore at least $l_s$. Strip these mandatory masses and preceding gaps from this lower bound, clipping negative gap remainders to zero. With remaining lower bound $r>0$ immediately before $t$, the terminal mass is at most $1/(s^2r)$. The script rounds lower bounds down and upper bounds up using integers.

| $x$ | Certified interval for $\mathcal M(x)$ |
|---:|---:|
| 1.5 | [8.028438, 12.949359] |
| 1.75 | [8.028438, 32.668205] |
| 2 | [8.844118, 86.424166] |
| 2.5 | [9.554799, 1465.417347] |

Run `python -I -B certify.py` to reproduce [the full table](output.txt). The wide upper bounds show the loss of information in continuing the string. A ratio above a target over a finite range is consistent with later convergence to that target.
