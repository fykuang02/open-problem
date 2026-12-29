# A bound on the far-separation diagnostic

Use the periodic Euclidean distance and average over ordered site pairs. Put
$$
 \mathcal F=\{r\mid |r|_{\rm per}\ge L/(2\sqrt2)\},\qquad M=|\mathcal F| .
$$
Take the connected diagnostic $Q_L$ to subtract the normal Wick contractions built from the state's one-body density matrix, as specified below. There is no translation assumption on the state. Put $m=\max_q P_q$ for that same state. Then
$$
 |Q_L|\le C m^{3/4}+4/M,\qquad M\ge V/4 . \tag{11}
$$
In particular a corner in the equation of state implies **$Q_L=O(L^{-3/4})$** on the entire exact canonical ground space. This is a sufficient condition for decay. The precise power uses the geometry of the mask.

## The raw average

With $B_q=V^{-1}\sum_x e^{iq\cdot x}\Delta_x$, Fourier inversion gives
$$
 V^{-1}\sum_x\langle\Delta_x^\dagger\Delta_{x+r}\rangle
 =\sum_q e^{-iq\cdot r}P_q,\qquad
 \sum_q P_q\le1.
$$
The last bound follows from $\|\Delta_x\|\le1$ by the normalized bond-singlet estimate. Thus the average over $\mathcal F$ is $\sum_q a_q P_q$ with $a_q=M^{-1}\sum_{\mathcal F}e^{-iq\cdot r}$. The displacements with first coordinate at periodic distance at least $3L/8$ already give $M\ge L(L+1-2\lceil 3L/8\rceil)\ge V/4$ for $4\mid L$. Parseval gives $\sum |a_q|^2=V/M\le4$.

Write $q=2\pi j/L$ with $-L/2\le j_i<L/2$. For each integer $1\le R\le L/2$ we claim
$$
 \sum_{|j|_\infty\ge R}|a_q|^2\le C/R .
$$
Indeed shifting the mask by $u$ steps in one coordinate changes at most $2Lu$ sites for $u\ge1$, since each axial section is a cyclic interval or the empty or full circle. Parseval applied to the difference gives $\sum |a_q|^2|1-e^{iq_i u}|^2\le 2VLu/M^2$. Average from $u=1$ to $K=\lceil L/R\rceil$. At $|j_i|\ge R$ the averaged complex exponential has modulus at most
$$
 \frac1{K|\sin(\pi j_i/L)|}\le\frac L{2K|j_i|}\le\frac12.
$$
Hence the averaged squared multiplier is at least one there. The right hand side averages to $O(K/L)=O(1/R)$. Sum the two coordinate bounds to prove the claim. For $R>L/2$ the tail is empty.

Dyadic shells $s\le |j|_\infty<2s$ have $O(s^2)$ points. Cauchy-Schwarz and the tail bound give $\ell^1$ mass $O(\sqrt s)$ on each shell. Thus the raw average has magnitude at most
$$
 C\left(m\sqrt R+\sqrt{m/R}\right),
$$
by summing shells below $R$ including the zero mode and using $\sum P_q^2\le m$ above it. If $m>0$ take $R=\lceil m^{-1/2}\rceil$. The case $m=0$ is immediate.

## The disconnected part

Let $\gamma_{ij}=\langle c_i^\dagger c_j\rangle$. For each ordered product $c_i^\dagger c_j^\dagger c_k c_l$ in $\Delta_x^\dagger\Delta_y$ subtract $\gamma_{il}\gamma_{jk}-\gamma_{ik}\gamma_{jl}$. No anomalous contractions occur at fixed number. For fixed spin and displacement labels, each factor links one orbital determined by $x$ and one by $y$. Its squared magnitudes sum over all $x,y$ to at most $\operatorname{tr}\gamma^2\le\operatorname{tr}\gamma=N\le V$, since each of the two index maps is injective. Therefore each product sums in absolute value to at most $V$ even with the mask, by Cauchy-Schwarz. There are $8^2$ pairs of terms with coefficient magnitude $1/32$, and two contractions per pair. Division by $VM$ gives $4/M$. The same estimate works if the one-body matrix is first averaged over translations. This proves (11).

## A fixed origin

For clarity, a single origin in a non-translation-invariant state gives a different observable. For $A_x=M^{-1}\sum_{r\in\mathcal F}\Delta_{x+r}$ the coefficient vector in the unordered spin-orbital pair basis has squared norm at most $1/(2M)$. Before combining repeated pairs there are $8M$ coefficients of modulus $1/(4\sqrt2 M)$, and each pair appears at most twice. Consequently
$$
 |\langle\Delta_x^\dagger A_x\rangle|
 \le \sqrt{\lambda_{\max}(\Gamma)/(2M)} .
$$
The normal subtraction at this origin costs at most $4/M$ by the preceding argument with the row bound $\sum_j|\gamma_{ij}|^2\le1$. Thus the [full-matrix estimate](FULL.md) at a corner gives $O(L^{-1/2})$ even at a prescribed origin. In a translation-invariant state the fixed-origin average equals the all-origin average, so (11) applies directly.
