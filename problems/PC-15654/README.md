# PC-15654 · Uniform dephasing to a static intensity profile on the block ring

I obtain a reduction of the long-time problem to a static problem, with rates. At deterministic late times it applies on a smaller range than the conjectured one. For smooth time averages the lower endpoint is within a logarithmic factor of the proposed scale. In both cases the error is controlled in total variation, uniformly in the size of the ring, including sizes far larger than the observation time. The static profile can also be computed in a ring with only $O(W^2\log W)$ sites. Its actual limit on the $W^2$ scale is still missing.

## 1. Statements

Use exactly the real Gaussian block model in [Fan and Zou, Definition 1.1 and the quantum transition probability question](https://arxiv.org/pdf/2609.23389). Label the initial site zero in block zero and represent displacements in $(-N/2,N/2]$, extending distributions by zero to $\mathbb Z$. Let $P_N(t)$ denote the averaged transition law and let
$$
 D_N(x)=\mathbb E\sum_a |\psi_a(0)|^2|\psi_a(x)|^2 .
$$
This probability measure uses all normalized real eigenvectors. The spectrum is simple almost surely by absolute continuity and the nonzero discriminant polynomial. Let $w$ be a fixed smooth probability density supported on $[1,2]$ and put $\overline P_N(T)=\int w(s)P_N(sT)\,ds$. Write $\gg$ for a ratio tending to infinity. As $W\to\infty$, uniformly over ring lengths $N=nW$ with $n\ge100$,
$$
\begin{split}
 \|P_N(t)-D_N\|_1&=o(1)
       \quad\text{if } t\gg W^{7/2}(\log W)^{3/2},\\
 \|\overline P_N(T)-D_N\|_1&=o(1)
       \quad\text{if } T\gg W^2\log W . \tag{1}
\end{split}
$$
The same proof permits any fixed compactly supported smooth averaging density, replacing $2T$ by a fixed multiple of $T$ in the propagation comparison. By approximation in $L^1$ the second conclusion thus holds for any fixed probability density in the averaging variable. In particular one can take the ordinary Cesàro mean from zero. Finally for an absolute, sufficiently large $A$, put
$M_0=W\lceil A W\log(2W)\rceil$. Then
$$
 \sup_{N\ge M_0}\|D_N-D_{M_0}\|_1=o(1). \tag{2}
$$
The use of $D_{\min(N,M_0)}$ in place of $D_N$ is therefore allowed in (1). One must not infer that arbitrary $N/W^2\to\infty$ already permits replacing $D_N$ by the same size-independent profile.

The inputs are the two-level Minami estimate [Fan and Zou, Lemma 2.1](https://arxiv.org/pdf/2609.23389) and the **open** eigenfunction-correlator estimate [Drogin, Theorem 1](https://arxiv.org/pdf/2508.05802). No periodic eigenfunction localization or eigenvalue-eigenvector independence is assumed.

## 2. Dephasing in finite volume

Use a smooth cutoff $0\le h\le1$, identically one on $[-3,3]$ and supported on $[-4,4]$. Write a superscript $h$ for using $h(H)e^{itH}$ in the transition law and the factor $h(E_a)^2$ in the diagonal ensemble. We first prove, at every $N$,
$$
 \|P^h_N(t)-D^h_N\|_1\le C N\sqrt{NW}/t,\qquad
 \|\overline P^h_N(T)-D^h_N\|_1\le C_w N/T,\qquad t,T>0 . \tag{3}
$$

For any fixed $B$ and $b>0$, the expected number of ordered distinct pairs of eigenvalues in $[-B,B]$ at distance at most $b$ is at most $C_B N^2 b$. For $b\le1$ cover by $O_B(1/b)$ intervals of length $3b$ chosen so every such pair occurs together in one, and apply the second factorial moment bound. For $b>1$ counting suffices. Consequently
$$
 \mathbb E\sum_{a\ne b:\, |E_a|,|E_b|\le B}
 (1+u|E_a-E_b|)^{-2}\le C_B N^2/u . \tag{4}
$$
Use a core of radius $1/u$ and dyadic shells. The same bound holds for the spectra of matrices scaled to Euclidean radius $\sqrt{d/(3W)}$ in the $d$ independent entry coordinates, as follows.

Write $H=R H_*$ with $R=\chi_d/\sqrt d$, $d=N(3W+1)/2$, and $H_*$ independent of $R$. All $d$ independent variables have the same variance. For an angular pair in the indicated compact set and separation $b$ the actual pair is in twice that set and separation $2b$ whenever $1/2\le R\le2$. This independent event has probability bounded below. This proves (4) for $H_*$ without conditioning the Minami inequality on an event of probability zero.

For the averaged-time estimate the off-diagonal kernel is bounded by $C_w(1+T|E_a-E_b|)^{-2}$ on the cutoff support. For fixed time, average over $R$ first. Take a smooth cutoff $\chi$ supported on $[1/2,2]$ and equal to one on $[3/4,5/4]$. The contribution weighted by $1-\chi(R)$ costs $C e^{-cd}$ in the difference of the two measures. The remaining off-diagonal kernel at angular eigenvalues $a,b$ is
$$
 \int p_d(r)\chi(r)h(ra)h(rb)e^{itr(a-b)}\,dr,
 \qquad p_d(r)=c_d r^{d-1}e^{-dr^2/2},\quad r>0.
$$
It vanishes unless $|a|,|b|\le8$. Its absolute value is at most $C(1+t|a-b|/\sqrt d)^{-2}$. Indeed $\|p_d'\|_1=O(\sqrt d)$ and $\|p_d''\|_1=O(d)$ by the logarithmic derivative $(d-1)/r-dr$, the identity $\mathbb E R^{-2}=d/(d-2)$ and integration by parts. This proves the estimate with an additive $C e^{-cd}$, already sufficient for (1).

To see (3) literally even for arbitrarily large times, one may dispense with $\chi$. Use a smooth dyadic partition on $r>0$ with pieces on $[a_0/2,2a_0]$, $a_0=2^j$, and uniformly bounded first two derivatives in the rescaled variable. On such a piece the angular eigenvalues are at most $8/a_0$. The argument of (4) with the larger interval costs at most $C(1+a_0^{-1})$ times the stated bound, by counting intervals. For $1/4\le a_0\le4$ the preceding derivative bounds suffice. For all other pieces, the sum of the zeroth and first two rescaled derivative norms of $a_0 p_d(a_0 s)$ on $1/2\le s\le2$ is bounded by $C d^{5/2}(1+a_0^4)\sup_{r\in[a_0/2,2a_0]}(r e^{(1-r^2)/2})^d$ by Stirling's bound. Thus the cost of using (4) with $u=t a_0$, including both $a_0^{-1}$ factors, is summable with an absolute bound. This also controls the tails for (3).

To finish both estimates, the sum over the final site of $|\psi_a(x)\psi_b(x)|$ is at most one. For any of the nonnegative spectral majorants just obtained, the expectation of the remaining sum weighted by $|\psi_a(0)\psi_b(0)|$ is independent of the initial site by block translations and permutations inside each block. Averaging over that site gives a factor at most $1/N$ by the same inequality. This step is after the final-site absolute values. No invariance of signed displacements under permutations inside a block is required. Applying (4) gives (3).

## 3. Removing the dependence on the circumference

We need an estimate for comparing two filtered transition laws directly on the signed coordinate line. For any rings of sizes at least $M$ (multiples of $W$, $M\ge100W$), one has
$$
 \|P_N^h(t)-P_{N'}^h(t)\|_1
 \le C W^C(1+|t|)\exp(-cM/W^2)+C_p M^{-p}\quad(M\ge W^2). \tag{5}
$$
Couple a common open chain of complete blocks around zero with endpoints at distances between $M/8$ and $M/3$ from zero. Its Hamiltonian is $H_o$, with embedding $I$ into either ring. Boundary edges are independent of $H_o$. Set $V=HI-IH_o$. Only the two end blocks feed $V$. By Drogin's theorem at fixed $E_0=5$, for any bounded spectral multiplier $g$ supported on $[-5,5]$ with $|g|\le1$,
$$
 \mathbb E\|V e^{isH_o}g(H_o)\delta_0\|
 \le C W^C e^{-cM/W^2}.
$$
Indeed each input coordinate at the boundary is bounded by its absolute eigenfunction correlator. The mean norms of the outside coupling matrices cost at most polynomial factors by their second moments. This applies for arbitrary $s$.

Duhamel's formula starting from $h(H_o)\delta_0$ bounds the expected discrepancy due to propagation by the first term in (5). The initial filter mismatch
$\mathbb E\|(h(H)I-Ih(H_o))\delta_0\|$
is at most $C_p M^{-p}$ for every fixed $p$. For clarity, one cannot simply apply the compact-energy correlator estimate to unfiltered free evolution. Instead put $k=\lfloor M/(16W)\rfloor$. Taylor polynomials through degree $k-1$ of the two unfiltered evolutions at zero agree. By the spectral theorem the remainder on a unit starting vector $\delta_0$ is bounded by $|s|^k\|H^k\delta_0\|/k!$ for real time $s$, and similarly for $H_o$.

To estimate this moment, expand into at most $3^k$ block paths. Each block $B$ has $(\mathbb E\|B\|^k)^{1/k}\le C(1+\sqrt{k/W})$ in operator norm. Indeed testing the Gaussian bilinear form on two fixed $1/4$ nets of size at most $9^W$ gives a tail bounded by $\min(1,2\cdot81^W e^{-c W u^2})$ at level $u$, including the symmetric blocks. Hölder on each path needs no independence. The expected Taylor remainder is at most
$[C|s|(1+\sqrt{k/W})/k]^k$.
This is at most $2^{-k}$ for $|s|\le c_0\sqrt M$ and sufficiently small $c_0$ since $M\ge W^2$. Integrate against the Fourier transform of $h$ and bound larger times by unitarity and rapid decay. This proves the filter assertion. Finally the $\ell^1$ difference of squared moduli is at most twice the vector error for vectors of norm at most one. Comparing both rings to the common open filtered vector proves (5).

Let $M\le N,N'\le2M$. In (5) take $t=M^{p+3}$ and compare each ring to its own diagonal law by (3). For $M\ge M_0$ and $A$ large enough depending on the chosen $p\ge2$, the result is
$$
 \|D_N^h-D_{N'}^h\|_1\le C_p M^{-p}.
$$
Telescope over doublings, using the last comparison for a ratio in $[1,2]$. This gives the same order for any two sizes at least $M$, uniformly in the larger size. In particular the filtered measures have an $\ell^1$ infinite-size limit at each fixed $W$.

For (1), at scale $s=t$ or $s=T$ choose $M(s)=W\lceil A W\log(2W(2+s))\rceil$. If $N>M(s)$, apply (5) throughout the time interval of interest and replace $D_N^h$ by $D_{M(s)}^h$ by the preceding estimate. Otherwise work directly on the ring of size $N$. Thus in (3) we may replace the volume in the upper bounds by $\min(N,M(s))$, at an additive cost $O_p(M(s)^{-p})$ for the specified compactly supported averaging density. These bounds vanish at the two respective scales in (1), even if $\log s/\log W$ diverges.

It remains to remove $h$. Uniformly in $N$ the expected mass of $\delta_0$ at $|E|>3$ is $o(1)$ as $W\to\infty$. For completeness take a fixed even moment $2l$. Closed walks with an edge visited only once vanish. A walk with at most $l$ vertices costs $O_l(W^{-1})$ after summing embeddings with one fixed root, since each newly discovered site has at most $3W$ choices and each product costs $O_l(W^{-l})$. Walks with $l+1$ vertices are doubled trees with at most the Catalan count of discovery patterns and each contributes at most one after embedding. The spectral tail is therefore bounded in upper limit by $4^l/9^l$. Let $l$ increase after taking the upper limit in $W$. Unitarity and Cauchy–Schwarz now remove the cutoff uniformly in time and size, and the diagonal tail is bounded by the same spectral mass. This proves (1) and (2).

## 4. A constraint on possible limits

For a character with $\theta=2\pi k/N$, let $b(x)$ be the site at the start of the block of $x$. The Fourier transform of the block-displacement version of $D_N$ is exactly
$$
 \frac1N\mathbb E\sum_a
 \left|\sum_x e^{i\theta b(x)}|\psi_a(x)|^2\right|^2 .
$$
Average over the starting site, translating blocks and permuting within the initial block. This gives the identity including the zero block. Replacing $b(x)$ by $x$ in the characteristic function costs at most $|\theta| W$. Given tightness along a subsequence on scale $W^2$ with $N/W^2\to\infty$, approximate any fixed scaled frequency $\xi$ by a mesh point $\theta W^2$ within $\pi W^2/N$. The discrepancy tends to zero by tightness. Every such limit in (1) is thus even and has nonnegative characteristic function. A stronger identification still needs the static autocorrelation of the eigenvector intensity at this scale. The bounds do not prove tightness on removing the logarithm, nor dephasing at every unaveraged $t\gg W^2$.

## Computational checks

The [script](check.py) verifies the radial decomposition, angular dephasing average, static intensity identity, boundary comparison and moment matching on small explicit ensembles. The [output](check_output.txt) tests these steps only. It is not a scaling fit.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
