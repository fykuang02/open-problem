# PC-12326 · A quartic logarithmic lower bound for moment lengths on arbitrarily large tori

## Conditional result

Use the complex Hermitian ensemble of the question. Each block has $M=W^2$ scalar coordinates and the variances on the five allowed blocks are $1/(5M)$. Distances $d$ here are periodic sup distances in block units. Fix $I\Subset(-2,2)$ of positive length and $p>0$. Write
$$
 D_p(\psi)=\min_z\left(\sum_x d(x,z)^p\|\psi(x)\|^2\right)^{1/p}.
$$
Conditional on the spectral comparison below, there are $c_p,b_p>0$ and $S=\lfloor\exp(c_p W^4)\rfloor$ such that uniformly for **all** $L\ge S$ and large $W$,
$$
 \frac{1}{ML^2}\mathbb E\#\{j: \lambda_j\in I,\ D_p(\psi_j)\le S^{b_p}\}
 \le S^{-2/3}.
$$
The result concerns positive moments and hence controlled exponential envelopes. A half-mass radius alone gives insufficient control of the truncation error in this proof.

## Input from the complex comparison

[Fan, Lai, Yang and Yin, Theorem 1.4 and §12.2](https://hexagonmath.org/pdf/2612.02012v2#page=206) treat the complex ensemble on a comparison torus with an **upper** limit on its logarithmic volume. Their Theorem 1.5 for arbitrarily large volumes concerns the real ensemble. I use intermediate estimates of their preprint without independently establishing them. The step here is to count truncated complex quasimodes on a cover, retaining the low-rank error even though the truncated vectors have different energies and need not be orthogonal.

Put $a=\min(1/24,p/16)$, $0<\delta<a/100$, $V=S^2$, $n=MV$. Choose $c_p$ sufficiently small for §12.2 with this loss and a sufficiently high fixed failure power. Then $M=o(\log V)$ and $\log V\le 2c_pM^2$. On a comparison torus with Hamiltonian $K$, take $h\asymp V^{-1+\delta}$, $\eta=h^{2/3}$. Equations (12.8), (12.9), (12.14) and the rank bound before (12.14) give, outside probability $O(V^{-3})$, the following simultaneous estimate on a grid of spacing between $\eta/2$ and $\eta$ covering a fixed enlargement of $I$ inside the bulk, at centers $E$ within $o(1)$ of $I$. For
$$
 A_t=(1+(K-E)^2/t^2)^{-1/2}
$$
there exists an orthogonal projection $P$ of rank at most $n V^{-1+2\delta}$ with
$\max_i\|(1-P)A_\eta e_i\|^2\le V^{-1/3+5\delta}$.

Following (12.16), keep every $\lfloor R\rfloor$-th center, $R=V^{1/6-a}$, and use
$w=R\eta\asymp V^{-1/2-a+2\delta/3}$. There are $O(1/w)$ centers and each energy in $I$ is within $w$ of a retained one. The projection $Q_E$ onto $A_w A_\eta^{-1}\operatorname{ran}P$ has unchanged rank and
$$
 \|(1-Q_E)A_w e_i\|^2\le V^{-2a+5\delta}.
$$
Indeed, use the image of $P A_\eta e_i$ under $A_w A_\eta^{-1}$ as an approximant. This map has norm at most $R$ by scalar comparison.

## Transfer to unrestricted volume

Cover the large torus by $O(L^2/V)$ squares of side $S$ with centers on a grid of $\lceil4L/S\rceil$ nearly equally spaced sites along each axis. Every site is within $S/8+1$ of a center. Complete the internal edges of each square by independent periodic wrap edges with the correct law, even when $L=S$. Each completed square has the comparison law. Also require each internal block to have norm at most $V^\delta$. The extra failure probability is $O(V^{-3})$ by a Gaussian union bound over entries with threshold $V^\delta/M$. No independence between squares is needed.

Assign each counted state to a square near a minimizing $z$. On that square use the same scalar cutoff $\chi$ for every assignment, equal to one to distance $S/4$ from its center, zero beyond $3S/8$ and with slope $O(1/S)$. Restrict after multiplication, writing $u_j=\chi\psi_j$. Put $b_p=a/2$, so $D_p\le V^{a/4}$. The ball $B$ about $z$ of radius $V^{a/2}$ satisfies $\|1_Bu_j\|=1-o(1)$ by the moment bound. The same bound gives mass at distance at least $cS$ from $z$ of order at most $V^{-p(1/2-a/4)}$. On a good square the nearest-neighbor commutator is supported in this outer region, including a one-step buffer. Wrap terms vanish. By the bounded number of adjacent blocks,
$$
 \|(K-\lambda_j)u_j\|\le C V^{-1/2+\delta-p(1/2-a/4)/2}=o(w).
$$
Here $p(1/2-a/4)/2>a+\delta$.

Assign the state to a nearest retained $E$. By spectral calculus and the $1/w$ Lipschitz bound on $s\mapsto\sqrt{1+(s-E)^2/w^2}$,
$$
 A_w^{-1}u_j=\gamma_j u_j+o(1),\qquad
 1\le\gamma_j=\sqrt{1+(\lambda_j-E)^2/w^2}\le\sqrt2 .
$$
Consequently $u_j=\gamma_j A_w u_j+o(1)$. The Hilbert–Schmidt estimate
$$
 \|1_B A_w(1-Q_E)\|^2\le CM V^a V^{-2a+5\delta}=o(1)
$$
and $\|A_w\|\le1$ now imply $\|Q_Eu_j\|\ge1/3$. It matters here that the projection acts on the original cutoffs. The whole family in a square satisfies $\sum_j u_j u_j^*\le1$ by orthogonality before restriction. Thus each center accounts for at most $9\operatorname{rank}Q_E$ vectors. On a bad square the same inequality and $\|u_j\|\ge1/2$ give a bound $4n$. Taking expectations and summing over the cover yields
$$
 C(V^{-1+2\delta}/w+V^{-3})\le V^{-1/3},
$$
as claimed.

## Normalization and interpretation

The bulk contains at least $c_I ML^2$ states with probability tending to one uniformly in these volumes. For clarity, the expected empirical law converges to the semicircle law by fixed moments. In a closed walk of length $2k$ every independent centered entry must recur. A connected pattern with $v$ distinct vertices contributes at most $C_k M^{v-1-k}$ after normalizing, since every new vertex has at most $5M$ choices. Equality in the exponent requires a tree with each edge traversed twice, once each way. Rooted ordered tree walks are counted by the Catalan number and each sums to $1+O_k(M^{-1})$ by variance row sums and excluding previously used vertices. Odd moments vanish. Moment determinacy gives the stated expected density. Revealing independent upper triangular rows changes the count in an interval by at most four per resampled row by rank interlacing, giving concentration by bounded differences. Markov's inequality therefore gives the typical-state interpretation.

Suppose a normalized state obeys a pointwise squared-amplitude envelope $A\exp(-d_{\rm phys}/\ell)$ with $\ell\ge1$ in lattice units. Block distance is at most physical distance plus two. Summing lattice shells outside $r\ge1$ bounds tail mass by $\min(1,CA\ell^2 e^{-r/(2\ell)})$. Integrating the tail against $p r^{p-1}$ gives $D_p\le C_p(1+\ell\log(2+A\ell^2))$. Thus for polynomial prefactors in $W,\ell$, a typical bulk state cannot have $\log\ell=O(W^2)$, and must have $\log\ell\ge c'_p W^4$. This gives no matching upper bound, no constraint on an asymptotic slope with an unrestricted prefactor, and no proof of localization.

## Research record

[PC-12326](https://openrsi.foundation/openrsi-physics/commons/p/PC-012326/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks 16 complex widening, residual and cutoff inequalities and 100 choices of moment order. These tests do not check the random matrix input.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
