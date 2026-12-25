# PC-90224. A thermal-side velocity below 2.455 and a pressure test for the entropy slope

**Partial result.** Use the exact open XXZ junction, couplings and time units of [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090224/). Write $h=(XX+YY+3ZZ)/4$ and $Q(t)$ for the total mean energy on bonds wholly in the initially maximally mixed right side, in the limit at fixed time. Set
$$
 p(b)=\lim_{N\to\infty}\frac1N\log\left(2^{-N}\operatorname{Tr}e^{bH_N^{\rm open}}\right),
 \qquad I(x)=\sup_b (bx-p(b)),
$$
where $H_N^{\rm open}$ sums $h$ on $N$ sites. I obtain the following bound along **any** sequence $t\to+\infty$ with $Q(t)/t\to j$:
$$
 \liminf S(t)/t\ \ge\ v I(j/v)\ \ge\ \frac{j^2}{2v},
 \qquad v=1/\operatorname{arsinh}(1/2.38825)<2.455. \tag{1}
$$
The original strict $3/8$ question remains open. No nonzero current is assumed in the propagation theorem below or proved for this quench. For example the quadratic test would need $\liminf |Q(t)|/t>\sqrt{3v/4}$. The pressure test can be used directly with either sign.

[Issue 2432](https://github.com/OpenRSI-Foundation/physics-commons/issues/2432) proves a transport test with $2\mathrm e$ instead of $v$ and the single-bond log partition function instead of $p$. I use its physical-right deficit argument and the idea of copying a spin for a **different bipartition**. The main change is a weighted Hilbert–Schmidt propagation estimate on the isolated right chain with a separate price for sampling in the actual time-dependent state. Tracing with the normalized identity at positive time without paying that price would be unwarranted.

## 1. Price of the right marginal

Number the right spins $1,\ldots,L$ with interface $(0,1)$. Let $\rho_R(u)$ be their reduced physical state, and $D=2^L$. Then
$$
 D\|\rho_R(u)\|_{\rm op}\le 2 e^{2u},\qquad u\ge0. \tag{2}
$$
Purify with all auxiliary systems on the **left** for this estimate only. Split the ket by the spin at 0. In each sector $s=0,1$ regard its coefficients as a matrix $M_s$ with rows the rest of the left side and columns the physical right. Thus $\rho_R$ is the transpose of $\sum_s M_s^\dagger M_s$. Initially both operator norms are at most $D^{-1/2}$. In the diagonal sector of the Hamiltonian all terms act by left or right multiplication, including the two incident longitudinal interactions. Their propagator preserves matrix operator norm. Between sectors there are exactly two terms, one raising or lowering on site $-1$, the other on site 1, each with coefficient $1/2$ and unit matrix norm before this coefficient. Variation of constants gives
$$
 \|M_s(u)\|_{\rm op}\le D^{-1/2}+\int_0^u \|M_{1-s}(y)\|_{\rm op}\,dy.
$$
Taking the maximum and applying Gronwall proves (2). This proof also works with a mixed left preparation independent of the thermal side.

## 2. A forest in the isolated chain

Use normalized Hilbert–Schmidt norm $\|\cdot\|_2$ on the right alone. In the orthonormal Pauli strings omit the scalar and let $d(P)$ denote the leftmost occupied site of a string. For $a>0$ define $W P=e^{-a d(P)}P$. Let $G=i[H_R,\cdot]$ for the isolated right side. The Hermitian part of $WGW^{-1}$ has norm at most
$$
 c\sinh a,\qquad c=2.38825 . \tag{3}
$$
Indeed $G$ is skew-adjoint. Transitions at fixed $d$ give zero in that part. A growth to the left by one multiplies a string whose first letter is $\sigma$ by a term $\tau\tau$ on the crossing bond, with $\tau\ne\sigma$. It creates the pair $(\tau,\sigma')$ with all three letters distinct. Its absolute weight in $G$ is $w_X=w_Y=1/2$, $w_Z=3/2$ according to $\tau$. The reverse steps are the only possible retreats by skew-adjointness. In particular each child has **at most one parent**, reconstructed from its first two letters. Conjugation followed by taking the Hermitian part multiplies the absolute edge weights by $\sinh a$.

For an edge from parent to child with new letter $\tau$, majorize its unsigned quadratic form by
$$
 2w_\tau |f_{\rm par} f_{\rm ch}|
 \le w_\tau^2 r_\tau |f_{\rm par}|^2+r_\tau^{-1}|f_{\rm ch}|^2.
$$
Take $r_X=r_Y=x=1.2734$, $r_Z=z=0.57093$. The largest possible vertex cost is at most
$$
 \max\{1/x+x/4+9z/4,\ 1/z+x/2\}<c.
$$
This proves (3) in every size, including the end vertices. Consequently, if a centered $O$ is initially supported on sites $\ge k$ and $\mathcal P_1$ denotes strings reaching site 1,
$$
 \|\mathcal P_1 e^{sG} O\|_2
 \le e^{-a(k-1)+cs\sinh a}\|O\|_2 . \tag{4}
$$
This follows by differentiating the weighted squared norm. No operator-norm light cone at this velocity is needed.

## 3. Sampling the propagated observable

With $u=t-s$, Duhamel compares the true expectation of $O$ at $t$ to the isolated one (zero) by integrating the expectation in the full state at $u$ of $i[h_{0,1},e^{sG}O]$. Only $\mathcal P_1 e^{sG}O=B$ contributes. For Hermitian $O$, the expectation of this commutator in absolute value is at most
$$
 2\|h+I/4\|_{\rm op}\big(\operatorname{Tr}\rho_R(u) B^2\big)^{1/2}
 \le 2\sqrt2 e^u\|B\|_2
$$
by state Cauchy–Schwarz and (2). Set $a=\operatorname{arsinh}(1/c)$ so $c\sinh a=1$. We have proved the volume-uniform inequality
$$
 |\langle O(t)\rangle|\le 2\sqrt2\,t\,e^{t-a(k-1)}\|O\|_2. \tag{5}
$$
In particular the sum of absolute bond energies beyond $k=\lceil vt+\sqrt t\rceil$ tends to zero, $v=1/a$. The fixed-time limit for each bond follows from finite-range locality, or the explicit factorial estimate in [the prior transport note](https://github.com/DelicateNorman/pc-90224/blob/96ee8d2e7a924d714f5c2295690f0a5fb8869eb6/transport.md). Equation (5) permits summation after this limit. The total $Q$ is also the time integral of the single interface current $i[h_{0,1},h_{1,2}]$ by telescoping, hence $Q(t)/t$ is bounded.

## 4. Energy to entropy

The full physical entropy is $L\log 2$. Subadditivity and restriction of the right relative entropy to its first $N$ sites give
$$
 S_L(t)\ge L\log 2-S(\rho_R(t))\ge
 b\langle H_N^{\rm open}\rangle-\log(2^{-N}\operatorname{Tr}e^{bH_N^{\rm open}})
$$
for any real $b$. Take $L\to\infty$ at fixed $t$, choosing $N=\lceil vt+\sqrt t\rceil+1$. By (5) the energy in this bound is $Q(t)+o(1)$ at late times. Cutting a chain into blocks changes the log partition function by at most $5|b|/4$ per cut by interpolation. This proves existence of $p$ by taking long chains tiled with fixed blocks then letting the block size grow. It also bounds the error of the size-$N$ normalized pressure by $5|b|/(4N)$. Divide by time and take a subsequential liminf at fixed $b$ before optimizing to prove the first inequality in (1).

Golden–Thompson at the last bond, followed by the normalized trace at the last site, gives a scalar factor $2^{-2}\operatorname{Tr}e^{bh}$ by the common spin-flip and axial rotation symmetries. Iterate to obtain $p(b)\le\log(2^{-2}\operatorname{Tr}e^{bh})$. The latter vanishes to first order at zero and has curvature at most one by spectral range two. Thus $p(b)\le b^2/2$. The gain over the earlier quadratic coefficient is a factor $2\mathrm e/v>2.21$. The pressure bound remains a sufficient test and need not capture entropy stored in nonlocal correlations.

## Reproduction

Run `python -IB check.py`. The speed certificate uses rational arithmetic. The finite enumeration checks edges directly by Pauli multiplication, independently of the norm estimate.
