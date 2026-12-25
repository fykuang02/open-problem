# The velocity law from a finite-spin trace identity

With $J=1$ and the notation of [the propagation proof](velocity.md), the probability law of $D_*$ in $s^+$ is
$$
 d\nu(v)=2(s^+,dE_{D_*}(v)s^+)
        =\frac1\pi {\bf1}_{[-\pi/2,\pi/2]}(v)\,dv .
 \tag{L1}
$$
The same holds for $s^-$. In particular the normalized spin correlation in (V2) tends to $\operatorname{sinc}(\pi up/2)$, with the value one at the origin. We prove (L1) using polynomial traces on a finite ring. The finite ring is used only to compute moments of the limiting operator (V1).

## 1. A rational deformation

Let $S_j^a=\sigma_j^a/2$ on $N\ge 2$ sites, $S_{\rm tot}^a=\sum_j S_j^a$, and $C_{ij}=\mathbf S_i\times\mathbf S_j$. Write $\tau_N$ for the normalized trace. Use distinct nonzero parameters $z_1,\ldots,z_N$, and define
$$
 W_{ij}=\frac{z_i+z_j}{z_i-z_j},\qquad
 g_{ij}=W_{ij}^2-1,\qquad
 p_i=\frac12\sum_{j\ne i}W_{ij}.
$$
Thus $W_{ji}=-W_{ij}$ and $g_{ji}=g_{ij}$. Use $\mathrm i=\sqrt{-1}$ and set
$$
 G=\sum_{i<j}g_{ij}\mathbf S_i\cdot\mathbf S_j,\qquad
 Y=\sum_{i<j}W_{ij}C_{ij}^3,\qquad
 Q=\sum_i p_i S_i^3+\mathrm iY .
$$
We claim that the trace of every word in $Q,S_{\rm tot}^1,S_{\rm tot}^2,S_{\rm tot}^3$ is independent of the parameters. This claim is algebraic. The word need not be Hermitian, and no adjoints of parameter-dependent matrices enter it.

For the derivation $\partial=\sum_i p_i z_i\partial_{z_i}$, direct differentiation gives
$$
 \partial W_{ij}=-\tfrac12 g_{ij}(p_i-p_j),\qquad
 \partial p_i=-\tfrac14\sum_{j\ne i}g_{ij}W_{ij}.
 \tag{L2}
$$
For the second identity expand $p_i-p_j=W_{ij}+\tfrac12\sum_{k\ne i,j}(W_{ik}-W_{jk})$. The extra terms cancel in pairs by
$$
 g_{ij}(W_{ik}-W_{jk})+g_{ik}(W_{ij}-W_{kj})=0 .
$$
Indeed $g_{ij}=4z_i z_j/(z_i-z_j)^2$ and the first term equals
$-8z_i z_j z_k/[(z_i-z_j)(z_i-z_k)(z_j-z_k)]$, antisymmetric in $j,k$.

The single-bond identities in spin-half normalization are
$$
 \mathrm i[\mathbf S_i\cdot\mathbf S_j,S_i^3]=-C_{ij}^3,\qquad
 \mathrm i[\mathbf S_i\cdot\mathbf S_j,C_{ij}^3]=(S_i^3-S_j^3)/2 .
$$
They follow from $\mathbf S_i\cdot\mathbf S_j=P_{ij}/2-1/4$ with $P_{ij}$ the swap. In $\mathrm i[G,Y]$ the three contributions on $i<j<k$ multiply the third components of $C_{ij}\times\mathbf S_k$, $C_{jk}\times\mathbf S_i$, $C_{ki}\times\mathbf S_j$. The coefficients are
$$
 g_{ij}(W_{jk}-W_{ik}),\qquad
 g_{jk}(W_{ij}-W_{ik}),\qquad
 g_{ik}(W_{ij}+W_{jk}).
$$
Each equals $8z_i z_j z_k/[(z_i-z_j)(z_i-z_k)(z_j-z_k)]$. The three vector products sum to zero since the three sites commute with each other. Consequently
$$
 \begin{aligned}
 \mathrm i[G,Q]&=-\sum_{i<j}g_{ij}(p_i-p_j)C_{ij}^3
       +\frac{\mathrm i}{2}\sum_{i<j}g_{ij} W_{ij}(S_i^3-S_j^3),\\
 \partial Q&=-\tfrac12[G,Q].
 \end{aligned}
 \tag{L3}
$$
For the last line multiply the first by $\mathrm i/2$ and use (L2), including the opposite signs for the two ends of each pair. The same commutator equation holds for each total spin since $G$ is rotationally invariant. Both sides are derivations, so the trace $F$ of every indicated word satisfies $\partial F=0$.

To see why this single equation suffices, take $q_j=z_j/z_{j+1}$ for $1\le j<N$. For $i<j$ the ratio $z_i/z_j$ is the product $q_i\cdots q_{j-1}$. Thus $F$ is rational in the $q_j$ and analytic at their common origin. There $W_{ij}=-1$ for $i<j$ and $p_i=i-(N+1)/2$. On functions of the ratios,
$$
 \partial=\sum_{j=1}^{N-1}(p_j-p_{j+1})q_j\partial_{q_j},
 \qquad p_j-p_{j+1}=-1+O(|q|).
$$
If $F-F(0)$ had a lowest nonzero homogeneous Taylor term $F_m$ of degree $m>0$, the degree-$m$ term of $\partial F$ would be $-mF_m$. This proves constancy first near zero and then everywhere the rational expressions are defined.

## 2. Comparing the ring and the equally spaced fields

Take $z_j=e^{-2\pi\mathrm i j/N}$. Then $\mathrm i W_{ij}=\cot(\pi(j-i)/N)$ and every $p_i$ vanishes by pairing opposite displacements. Thus $\pi Q/N$ equals
$$
 J_N^3=\frac{\pi}{N}\sum_{i<j}\cot\left(\frac{\pi(j-i)}N\right)C_{ij}^3.
$$
At the common origin of the ratios the same matrix expression becomes
$$
 A_N+B_N,\qquad
 A_N=\sum_j v_j S_j^3,\quad
 v_j=\frac\pi N\left(j-\frac{N+1}{2}\right),\quad
 B_N=-\frac{\mathrm i\pi}N\sum_{i<j}C_{ij}^3 .
$$
Let $s_N^\pm=N^{-1/2} S_{\rm tot}^\pm$ and $\operatorname{ad}_A X=[A,X]$. Applying the trace identity to each term of the expanded commutators yields, for every integer $n\ge0$,
$$
 \tau_N\!\left(s_N^-\,\operatorname{ad}_{J_N^3}^{\,n}s_N^+\right)
   =\tau_N\!\left(s_N^-\,\operatorname{ad}_{A_N+B_N}^{\,n}s_N^+\right).
 \tag{L4}
$$
In particular this comparison requires no unitary conjugacy with the generally non-Hermitian matrix on the right.

We give the sector estimates used on both sides. For $T=\sum_{i<j}a_{ij} C_{ij}^3$ put $M^2=\max_i\sum_{j\ne i}|a_{\min(i,j),\max(i,j)}|^2$. On the tracial Hilbert space of the finite system,
$$
 \|\operatorname{ad}_T X\|_2\le C_b M\|X\|_2
 \quad\text{if $X$ has at most $b$ occupied sites in every Pauli word.}
 \tag{L5}
$$
The image has at most $b+1$ occupied sites. In the part adding a site, each output word admits at most $C_b$ choices of the new position, the other acting position and the Pauli letters. They determine the input. The squared coefficients of transitions from each input sum to at most $C_b M^2$ before duplicates are combined. Cauchy-Schwarz on each output proves the estimate for that part. The removal part is the adjoint of the addition part for $T^\dagger$. These exhaust the nonzero commutators since exactly one endpoint has an occupied letter anticommuting with the acting letter. This proof does not require translation invariance.

In (L5) the value of $M$ for $B_N$ is $O(N^{-1/2})$. The one-site commutator $\operatorname{ad}_{A_N}$ preserves each occupied set and has norm at most $b\max_j|v_j|$ on this sector. In a product of $n$ commutators starting at $s_N^+$ only sizes up to $n+1$ are involved. Thus for fixed $n$ dropping $B_N$ on the right of (L4) costs $O_n(N^{-1/2})$, by telescoping powers and $\|s_N^\pm\|_2^2=1/2$. Since $[A_N,S_j^+]=v_j S_j^+$, the right side is
$$
 \frac1{2N}\sum_{j=1}^N v_j^n+O_n(N^{-1/2})
          \ \longrightarrow\ \frac1{2\pi}\int_{-\pi/2}^{\pi/2}v^n\,dv .
 \tag{L6}
$$

## 3. Passing the moments to the line

The left side of (L4) tends to $(s^+,D_*^n s^+)$. To verify this, first truncate on the ring to shorter circular bond distance at most $m$, and on the line to distance at most $m$. At shorter distance $r\le N/2$ the magnitude of the ring coefficient is at most $1/r$ since $0\le(\pi r/N)\cot(\pi r/N)\le1$. Thus the discarded ring terms have $M\le C/\sqrt m$ in (L5), with a uniform bound on the full coefficients. The line has the same sector estimates by Section 1 of the propagation proof. Telescoping the powers shows that truncation changes either moment by at most $C_n/\sqrt m$, uniformly in $N$.

For fixed $m,n$ and $N>4(n+1)m$, one may start the nested commutators at $S_0^+$ on the ring by translation invariance. Indeed the two total-spin normalizations in (L4) cancel the sum over the initial site. Each commutator can enlarge the support by at most $m$ on each side, so the result lifts to the interval $[-nm,nm]$ on the line. The remaining sum of trace pairings with $S_j^-$ only sees sites in this interval. A directed bond crossing the ring seam has the same coefficient in lifted coordinates by the periodicity of the cotangent and the antisymmetry of $C_{ij}$. For each fixed positive lifted displacement $r\le m$ the coefficient tends to $1/r$. We have a finite calculation, which therefore tends to the zero-momentum pairing on the line at this cutoff. Sending $m$ to infinity gives the claimed moment convergence.

By (L4)–(L6), every moment of the probability measure in (L1) agrees with that of the stated uniform law. Its even moments bound the mass outside any larger interval by Markov's inequality with arbitrarily high powers. Compact support and polynomial approximation now give (L1). A spin rotation by $\pi$ about the first axis takes $s^+$ to $s^-$ and $D_*$ to $-D_*$, preserving the uniform law.
