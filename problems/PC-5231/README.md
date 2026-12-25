# A non-Hermitian droplet band isolated by short Hermitian returns

[PC-5231](https://openrsi.foundation/openrsi-physics/commons/p/PC-005231/). Set $p=(1+\gamma)/2,\ q=(1-\gamma)/2,\ V=-U$, and $L=2N=4m+2$. My result for fixed parameters is
$$
V>2-pq\quad\Longrightarrow\quad
w_L=\exp[-\Theta(N)],\qquad
\liminf_{L\to\infty}\Delta_L\ \ge\
V-2+\frac{\sqrt{V^2+8pq}-V}{2}>0 .
$$
This gives a sufficient attraction, including an interval below $V=2$. The bound is one-sided on the gap. It leaves open whether the exact boundary is $V=1$ and does not determine the sharp decay exponent.

The motivation is the attractive regime of [Many-body topology of non-Hermitian systems](https://arxiv.org/pdf/2202.02548) and the activity transition in [Karevski and Schütz](https://arxiv.org/pdf/1606.04248). The [repulsive spectrum](https://arxiv.org/abs/2201.12653) and the [antiferromagnetic XXZ analysis](https://arxiv.org/abs/cond-mat/9509026) concern different regimes. The argument below uses no Bethe string or thermodynamic ansatz.

## Interface energies

Subtract $-V(N-1)$ from the Hamiltonian. Because $N$ is odd, a hop across the seam has the same sign as in the interior. In the occupation basis write the shifted matrix as $A-T$, where $T$ has nonnegative hop weights $p,q$. A configuration with $c$ occupied runs has $A=V(c-1)$ and both row and column sum of $T$ equal to $c$. Use $P$ for the $L$ droplets ($c=1$) and $Q$ for everything else. Set $B=A_Q-T_{QQ}$, $g=V-2$. For $\Re z<g$, every row of $B-z$ is strictly diagonally dominant with margin at least $g-\Re z$ since $V>1$. Hence its inverse has maximum absolute row sum at most $(g-\Re z)^{-1}$ by considering the largest component of a solution. The same applies if all hop weights are replaced by $\sqrt{pq}$, since $2\sqrt{pq}\le1$.

The distance in hops between distinct droplets is at least $N$. For an odd shift the sum of particle positions changes by $N$ modulo $2N$. For an even nonzero shift $j$ with $2\le j\le L-2$, take the first density harmonic $\sum_{x\ \mathrm{occupied}}\exp(2\pi i x/L)$. The modulus of its net change is $2|\sin(\pi j/L)|/\sin(\pi/L)$, and one hop changes it by at most $2\sin(\pi/L)$. This requires at least $2\cot(\pi/L)\ge N$ hops, the last inequality following from monotonicity of $x\cot x$ on $(0,\pi/6]$ and its value at $\pi/6$. Every closed path shorter than $N$ has equally many hops in each direction, since the net signed count vanishes modulo $L$.

## A one-droplet reference

For $\Re z<g$ the remaining eigenvalue equation on $P$ has determinant given, up to a nonzero factor, by
$$
\det(z I+K(z))=0,\qquad
K(z)=T_{PQ}(B-z)^{-1}T_{QP}.
$$
Translation makes this matrix circulant. Use $K_\theta$ for the Fourier scalar at $\theta=2\pi j/L$. Replace both hop weights by $\sqrt{pq}$, and take one diagonal entry of the resulting $K$ as $k(z)$. Equivalently
$$
k(z)=w^T(B_s-z)^{-1}w
=\sum_i \frac{d_i}{\lambda_i-z},
\qquad d_i\ge0,\quad\lambda_i\ge g ,
$$
where $B_s$ is the symmetric restriction to $Q$, and $w$ couples one droplet to its two neighbors in $Q$.

On this one droplet together with $Q$ the symmetric matrix has lowest eigenvalue $E$ bounded by
$$
E\le e_*=\frac{V-\sqrt{V^2+8pq}}2<\min(0,g).
$$
Indeed, take the trial span of the droplet and the normalized sum of its two neighboring configurations. The latter has energy at most $V$ and their coupling to the droplet in this basis has magnitude $\sqrt{2pq}$. The strict inequality follows from $V>2-pq$. Thus $E+k(E)=0$. For all $\Re z<g$,
$$
z+k(z)=(z-E)\left(1+\sum_i\frac{d_i}{(\lambda_i-z)(\lambda_i-E)}\right).
$$
The bracket has real part at least one. This controls complex zeros globally on the left.

## Uniform error and count

Choose $e_*<\alpha<g$ and let $r=\max(2/(V-\alpha),1/V)<1$. In the Neumann expansion use $D=(A_Q-z)^{-1}$ and powers of $DT_{QQ}$. On $\Re z\le\alpha$ their base has maximum absolute row sum at most $\sup_{c\ge2}c/[V(c-1)-\alpha]\le r$. Also $\|T_{PQ}\|_\infty\le1$ and $\|T_{QP}\|_\infty\le2$ since a configuration one hop from a droplet has two runs. These estimates include the symmetric case.

Terms $T_{PQ}(DT_{QQ})^j D T_{QP}$ use $j+2$ hops. For $j+2<N$ they contribute only to the diagonal, and match the symmetric terms exactly by the closed-path count. Bounding the two tails separately now gives
$$
|K_\theta(z)-k(z)|\le \epsilon_N=
\frac{4r^{N-2}}{(V-\alpha)(1-r)} .
$$
All left-half-plane zeros with $\Re z\le\alpha$ lie in $|z-E|\le\epsilon_N$. For $2\epsilon_N<\alpha-e_*$, Rouché's theorem on the circle of radius $2\epsilon_N$ gives precisely one per momentum, counted algebraically. The other real parts exceed $\alpha$. This proves $w_L\le 2\epsilon_N$ and $\Delta_L\ge\alpha-e_*-\epsilon_N$. Take the lower limit for each fixed $\alpha$, then let $\alpha$ increase to $g$.

## A lower bound on width

For this part fix $\alpha<\min(0,g)$ still above $e_*$. The isolated roots $z_0,z_\pi$ are real by conjugation and uniqueness at these two momenta. Gershgorin gives $z_0\ge-1$. For real $z\le\alpha$ the excursion series is nonnegative before the Fourier transform. Thus $K_0(z_0)-K_\pi(z_0)$ retains twice the weight of all odd shifts. Translate one droplet by one step in the favored direction by moving its leading particle first and then each successive particle into the vacancy. All $N-1$ intermediate states have two runs. It follows that
$$
K_0(z_0)-K_\pi(z_0)\ge
\frac{2\max(p,q)^N}{(V+1)^{N-1}}.
$$
The derivative of $z+K_\pi(z)$ on the segment between the two roots has absolute value at most $1+2/(g-\alpha)^2$ by the inverse bound and the two coupling norms. Its values at the endpoints differ by the left side above. Hence $w_L\ge |z_\pi-z_0|$ is bounded below by the displayed exponential divided by this derivative bound. The argument does not rely on nonnormal approximate eigenvectors.

## Reproduction

Run `python -I -B -X utf8 check.py` with NumPy and SciPy to reproduce [output.txt](output.txt). The finite checks test hop distance, the symmetric comparison root and the left-plane bounds. The auxiliary cut need not yet isolate all $L$ states at a small size.
