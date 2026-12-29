# From fixed Schmidt mass to a full area law for isolated finite-dimensional bands

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-13210](https://openrsi.foundation/openrsi-physics/commons/p/PC-013210/).

Let $P$ be a spectral band of dimension at most $g$ in a finite, bounded-degree spin system of uniformly bounded local dimension, interaction range and summed interaction norm per site. Take the band in an interval of width at most $W$ separated from all remaining energies by $\Delta>0$ on both sides where present. These parameters are uniform. In particular exponentially small ground-band splittings are allowed.

Given a cut, let $A$ be the smaller side, $v=|A|$ and $b$ the number of crossing edges. Write $w_R(\psi)$ for the sum of the largest $R$ **squared** Schmidt coefficients. Suppose that $\inf_{\psi\in\mathrm{ran} P,\ \|\psi\|=1}w_R(\psi)\ge a>0$. Then

$$
\sup_{\psi\in\mathrm{ran} P,\ \|\psi\|=1} S(\psi_A)
\le \frac{C g}{a}\big[\log R+\log(g^2+1)+b+\log(1+v)+1\big].
$$

The constant depends only on the uniform local and spectral parameters. On connected geometries with $\log(1+v)=O(b)$ this gives the area law for $R=\lceil e^{C' b}\rceil$ and any fixed positive $a$. No accuracy improving with volume is needed. Conversely an area law implies a fixed mass in such a rank by Markov's inequality on minus log Schmidt weight. The criterion applies, for instance, when an isoperimetric inequality $v\le C b^k$ holds, irrespective of genus or a global planar embedding.

## A trial mixture for the entire band

The best squared overlap with a unit rank-at-most-$R$ vector is $w_R$, by Schmidt truncation. Consider the convex hull of the compressions $P|\phi\rangle\langle\phi|P$ of these trials. For any density matrix on the band choose its leading eigenvector and a corresponding trial. The pairing by trace is at least $a/g$ because the leading eigenvalue is at least $1/g$. By finite-dimensional bilinear minimax, one compression in the convex hull dominates $(a/g)P$. Carathéodory's theorem gives a mixture $\rho$ of at most $g^2+1$ trials with this compression. Thus $S(\rho_A)\le\log R+\log(g^2+1)$.

## Converting the projection to a time ensemble

Take the lower interval endpoint as energy zero. Choose a smooth compactly supported real function equal to one on $[0,W']$, where $W'\le W$ is the actual interval width, vanishing outside $(-\Delta/2,W'+\Delta/2)$. Translated fixed smooth steps at the two ends give uniform derivative bounds. With the Fourier normalization absorbed in $f$, obtain

$$
P=\int f(t)e^{-itH}\,dt,\quad K=\int |f(t)|\,dt,\quad
\sigma=K^{-1}\int |f(t)|\rho(t)\,dt,\quad \rho(t)=e^{-itH}\rho e^{itH}.
$$

Both $K\ge1$ and the absolute first moment are uniformly bounded above by integration by parts. Weighted Cauchy–Schwarz on $\rho^{1/2}P u$ for each vector $u$ gives $P\rho P\le K^2\sigma$. Hence $\sigma\ge [a/(gK^2)]|\psi\rangle\langle\psi|$ for every band vector of norm one. Partial trace and concavity imply $S(\psi_A)\le(gK^2/a)S(\sigma_A)$.

## Entropy of a continuous mixture

Purify $\rho$ on the opposite side. The small incremental entangling theorem applied term by term bounds $S(\rho(t)_A)\le S(\rho_A)+C b|t|$. Only interactions crossing the cut contribute, each has bounded support, and each touches a bounded-radius neighborhood of a crossing edge.

The remaining mixing cost must not scale with Hilbert-space dimension. The trace distance between two reduced states at times $s,t$ is at most $Jv|t-s|$, by differentiating and discarding commutators fully outside $A$. Group time into intervals of length $1/M$ with $M=\lceil1+Jv\rceil$. The Shannon entropy of the integer interval index is at most $\log M+O(1)$ by comparison with the normalized law proportional to $\exp(-|j|/M)$ and the uniform first moment.

Inside each interval, recursively reveal the binary half containing the sample time drawn from $|f|/K$. At depth $k$ the diameter in trace distance is at most $2^{-k}$. For each parent of positive probability the entropy gain of mixing its two child averages is the mutual information between a **single bit** and the spin subsystem. The corresponding classical-quantum state is within trace distance $e=2^{-k}$ of the product of its marginals by convexity. Winter's bound applied to the conditional entropy of the bit bounds the gain by

$$
2 e\log 2+(1+e)h_2(e/(1+e)).
$$

Average over parents and sum over $k\ge0$. This costs a constant. For each fixed finite system the weighted entropies of the finest averages converge to the integral of the entropies by continuity and bounded convergence. The initial interval-label cost, the binary costs and the entangling bound prove the stated inequality. There is no continuous Shannon entropy assumption.

## Prior work and scope

No direct earlier Commons submission was found for PC-13210. [Goel, Theorem 1.3](https://hexagonmath.org/pdf/2612.03656v1) already reports an unconditional result for narrow bounded-dimensional lowest bands on square grids and tori. I do not use that preprint as a premise. The increment here is a quantitative fixed-mass criterion applicable beyond those geometries and without requiring the band to be lowest.

[Cho](https://arxiv.org/abs/1404.7616) studies a sufficient condition for nondegenerate systems. I use the [small incremental entangling bound](https://arxiv.org/abs/1411.0680) and [Winter's conditional entropy continuity inequality](https://arxiv.org/abs/1507.07775).

The positive Schmidt-weight condition remains to be proved from the gap alone in general. I do not assert a new resolution on square grids or tori. The transfer also applies to other geometries and to isolated excited bands.

## Reproduce

Run `python -B -X utf8 check.py` with Python 3 (standard library). Compare with [check_output.txt](check_output.txt). The finite test checks the filter domination identity for a two-level band using integer frequencies, a complex weighted trial mixture and an exact discrete Fourier average up to floating-point tolerance. It does not establish the thermodynamic hypothesis.
