# When does the XXZ domain-wall return have a linear logarithm?

We use the conventions of [Physics Commons PC-14085](https://openrsi.foundation/openrsi-physics/commons/p/PC-014085/). Write $\alpha=\gamma/\pi\in(0,1)$, $\Delta=\cos\gamma$, and

$$
 F(t)=-\log|\langle {\rm DW}|e^{-itH}|{\rm DW}\rangle|,\qquad
 T=t\sin\gamma/2,\quad t>0.
$$

The bond Hamiltonian is $S^xS^x+S^yS^y+\Delta(S^zS^z-1/4)$ with $S^a=\sigma^a/2$. The initial occupied sites are $j\le0$. Occupation means spin up. All constants below may depend on the fixed angle.

## Results

1. If $\alpha=p/q$ is reduced, then with $h=q/(q-1)$,
   $$
     F(t)=\frac{h^2-1}{6}T^2+O_\alpha(T).
     \tag{1}
   $$
   Thus the conjectured amplitude coefficient is correct, including for numerators other than one.
2. If $\alpha$ is irrational with continued-fraction denominators $q_j$, then
   $$
   \liminf_{t\to\infty}\frac{F(t)}T=1,\qquad F(t)=o(T^2),\qquad
   \frac{F(t)}T\longrightarrow1\quad\Longleftrightarrow\quad
   \frac{\log q_{j+1}}{q_j}\longrightarrow0 .
   \tag{2}
   $$
   In particular this proves the candidate rate $\sin\gamma/2$ for every angle of finite irrationality exponent. It also disproves an unrestricted irrational linear law. In the exceptional cases there is no single asymptotic linear coefficient, even allowing an infinite one.
3. Put $\beta=\limsup_j(\log q_{j+1})/q_j$. We prove $\limsup F/T=1+\beta/2$, allowing infinity. A finer statement about possible powers uses
   $$
   b=\max\left(1,\limsup_j\frac{\log\log q_{j+1}}{\log q_j}\right).
   \quad
   \limsup_{t\to\infty}\frac{\log F(t)}{\log T}=2-\frac1b ,
   \tag{3}
   $$
   with $1/\infty=0$. The lower power is always one for irrationals. For example, begin a continued fraction with $[0;2,\ldots]$ and recursively take $a_{j+1}=\lceil\exp(q_j^2)\rceil$ for $j\ge1$. This single fixed irrational has lower power one and upper power $3/2$.

The proof gives estimates through all large real times. It takes the infinite-chain limit first. No joint uniformity as the angle varies or subleading logarithmic coefficient in (1) is asserted. The proof also shows that the amplitude has no real zero.

## 1. The lattice hidden in the real-time determinant

For a weight $w$ on points $x$ bounded below and tending to infinity, set
$$
 D_n(w)=\det\left[\sum_x w(x)e^{-2\eta x}x^{j+k}\right]_{0\le j,k<n},
 \qquad G_n=\prod_{j=0}^{n-1}(j!)^2,\qquad \eta=T/n .
$$
Let $\omega=e^{2i\gamma}$. The reduction we need is
$$
 \langle {\rm DW}|e^{itH}|{\rm DW}\rangle
 =\lim_{n\to\infty}\frac{(2\sinh\eta)^{n^2}}{G_n}
 D_n\big(1-\omega^k,\ k=1,2,\ldots\big).
 \tag{4}
$$
The sign of time in (4) is immaterial to the modulus.

Our one external determinant input is the finite homogeneous six-vertex identity with domain-wall boundaries, reproduced in [Stéphan 2017, Eqs. (6)–(8) and Fig. 3](https://arxiv.org/pdf/1707.06625#page=8). With weights $a=1$, $b_0=\sin\epsilon/\sin(\gamma+\epsilon)$, $c_0=\sin\gamma/\sin(\gamma+\epsilon)$, the partition function is
$$
 Z_n=\frac{(\sin\epsilon)^{n^2}}{G_n}
 \det[(-\partial_\epsilon)^{j+k}m(\epsilon)],\quad
 m(\epsilon)=\cot\epsilon-\cot(\epsilon+\gamma).
$$
Indeed the moment integral in (7) of that paper is $m$ by expanding the denominator separately on the two half-lines and pairing the partial fractions of cotangent, initially for $0<\epsilon<\pi-\gamma$. The finite identity continues meromorphically. At $\epsilon=i\eta$ one has the absolutely convergent series
$$
 m(i\eta)=-2i\sum_{k\ge1}(1-\omega^k)e^{-2\eta k}.
$$
Each negative derivative introduces $-2ik$. All factors combine to give exactly the expression before the limit in (4). We use no analytic continuation of a large-time expansion.

Here are details justifying the limit, including the slightly curved Trotter path. Put $\epsilon=z\sin\gamma/(2n)$. For even then odd bonds, apply parallel gates acting by one on equal spins and by $\left(\begin{smallmatrix}c_0&b_0\\b_0&c_0\end{smallmatrix}\right)$ on unequal spins. Repeat this pair of layers $n$ times. The domain-wall matrix element is $Z_n$. Indeed, number layers from zero with bond $j$ joining $j,j+1$ and $j\equiv\ell\bmod 2$. Forward and backward freezing give $|j|\le\min(\ell,2n-2-\ell)$ for any active vertex of a returning path. The coordinates $(\ell+j)/2,(\ell-j)/2$ thus run through the square $0,\ldots,n-1$ on each axis with the fixed domain-wall boundary arrows. The final odd layer is frozen.

Since $b_0=z/(2n)+O(n^{-2})$ and $c_0=1-\Delta z/(2n)+O(n^{-2})$, one pair has first derivative $H$ in $z/n$. At fixed Taylor order $s$ no more than $s$ swaps can occur and all relevant coefficients can be computed on a fixed finite interval around the wall. Hence the coefficients converge to $\langle H^s\rangle/s!$ by the finite matrix product limit. To control the tails on $|z|\le R$, bound $|b_0|\le C_R/n$ and $|c_0|\le1+C_R/n$ for sufficiently large $n$. After at most $k$ swaps there are at most $k$ inversions (hole to the left of a particle). If there are $d$ adjacent hole-particle pairs there are at least $d(d+1)/2$ inversions. Thus each layer has at most $D_k=\lceil1+2\sqrt{2k}\rceil$ unequal bonds. Record, in fixed order, the binary swap decisions at active vertices and pad with zeros to length $2nD_k$. This code uniquely determines the path. The total absolute weight at $k\ge1$ swaps is at most
$$
 {2nD_k\choose k}(C_R/n)^k e^{2C_R D_k}
 \le (2e C_R D_k/k)^k e^{2C_R D_k}.
$$
This is summable in $k$, and the zero-swap term is bounded too. Local boundedness and coefficient convergence therefore give convergence on compact sets. The same moment series describes the infinite wall: on states with at most $s$ inversions the Hamiltonian maps into at most $s+1$ and its norm there is $O(\sqrt{s+1})$ by the row and column sums. The resulting exponential series on the wall converges in norm at every fixed time, uniformly in open-chain size with polarized ends sufficiently far away (the inversion bound also holds on finite intervals). This proves (4) without an exchange of the Trotter and long-time limits.

For later comparison, the reference grid $x_j=hj+c$, $j\ge1$, with constant mass $h>0$ has
$$
 \frac{(2\sinh\eta)^{n^2}}{G_n}D_n({\rm grid})
 = e^{-(h+2c)T}
 \left(\frac{h\sinh\eta}{\sinh(h\eta)}\right)^{n^2}.
 \tag{5}
$$
To check this, the zeroth moment is $h e^{-(h+2c)\eta}/(2\sinh h\eta)$. Successive moments are obtained by differentiating in $-2\eta$. For the corresponding Hankel determinants, the adjacent-minor identity gives $D_{n+1}D_{n-1}=D_nD_n''-(D_n')^2$ in that variable. Substitution with $D_0=1$ gives (5). In particular the full integer lattice has prefactor $e^{-T}$.

## 2. Proof map and interpretation

The remaining arguments are in three companion files. They are part of the proof.

* [Lattice estimates and the rational theorem](lattice.md) proves (1). Zeros of the weight in (4) delete every $q$-th site. Comparing the surviving grid with an equally spaced grid of the same density gives the entire quadratic cost by (5). The nonconstant complex weights cost at most order $T$ in the logarithm at fixed $q$.
* [Irrational angles and near resonances](irrational.md) proves (2) and (3). No sites disappear. The bulk of the determinant after (5) has zero linear logarithmic rate. A site whose weight is exponentially close to zero can nevertheless cause a macroscopic dip in the return amplitude. The first few multiples of a very good denominator are almost fully sampled by the polynomial subspace. This is the source of the exceptional times. The [sharp slope and power argument](resonances.md) supplies the matching constants.

The conjecture was stated for the probability in [Stéphan 2017, Eq. (29) and the paragraph following it](https://arxiv.org/pdf/1707.06625#page=15) and discussed again in [Stéphan 2022, around Eqs. (129)–(130)](https://arxiv.org/pdf/2112.12092#page=27). We compare coefficients using the problem statement and the 2017 probability divided on the log scale by two. At $q=2$ the surviving sites are odd with mass two, so (5) with $h=2,c=-1$ gives exactly $F=t^2/8$. This checks the spin, time and amplitude normalization.
