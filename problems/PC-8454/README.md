# Basin arithmetic and long periods in the critical parallel sandpile

[PC-8454](https://openrsi.foundation/openrsi-physics/commons/p/PC-008454/) concerns initial states uniform on $\{0,1,2,3\}^N$ at fixed sum $N$. [Dall'Asta](https://arxiv.org/pdf/cond-mat/0601267) describes traveling periodic configurations and reports small-system fits for their basins in Fig. 3. Here an arithmetic statistic of the initial state controls the entire orbit. In particular, two of the basin growth rates inferred at small sizes are asymptotically equal to the growth rate of the total count.

## Results

For $N\ge3$ let $T$ be the least eventual period and $a$ the eventual fraction of active sites. Define
$$
M=-\sum_{i=0}^{N-1}i(z_i-1)\pmod N,\qquad 0\le M<N.
$$
Then
$$
a=\frac{\min(M,N-M)}{N},\qquad
\frac N{\gcd(N,M)}\mid T,\qquad T\mid N .
$$
In the stated random ensemble the law of $M$ is exponentially close to uniform in total variation. Put $\epsilon_N=N(2N+1)(2/3)^N$. For example,

* $\Pr(T=1)=1/N+O(\epsilon_N)$, and the same holds for $T=2$ along even sizes. The limiting distribution of $a$ is uniform on $[0,1/2]$.
* $\Pr(T=N)\ge\varphi(N)/N-\epsilon_N$, with $\varphi$ Euler's totient. This proves the proposed limit for primes, and more generally when $\sum_{p\mid N,\ p\text{ prime}}1/p=o(1)$.
* At unrestricted sizes, for $1\le K\le N$,
  $$
  \Pr(T\le K)\le\frac{1}{N}\sum_{\substack{d\mid N\\d\le K}}\varphi(d)+\epsilon_N.
  $$
  Consequently $\log T/\log N\to1$ in probability. This leaves open the exact-period conjecture at unrestricted composite sizes.

All statements about periods extend to energy $2N$ by the sitewise involution $z_i\mapsto3-z_i$, which exchanges active and inactive sites and commutes with the dynamics. The interval of heights from 0 to 3 is invariant.

## 1. Dynamics on cumulative heights

Choose integer heights $h_i$ cyclically with $h_i-h_{i-1}=z_i-1$. They exist by the energy constraint. Let $f_i={\bf1}_{h_i>h_{i-1}}$ be the firing indicator. Use the lift
$$
h'_i=h_i-f_i+f_{i+1}.
$$
Its differences give exactly the parallel update. It preserves the sum of heights, which is congruent to $M$ by summing the defining differences with weights $i$. A shift of every height by the same integer is immaterial. With the sum fixed there is a unique lift of each visited state, so the two least periods agree.

The energy increment is
$$
\sum_i (h'_i)^2-\sum_i h_i^2
=-2\sum_i f_i(h_i-h_{i-1})+\sum_i(f_i-f_{i+1})^2\le0.
$$
Indeed the last sum is twice the number of runs of ones, and every firing has a positive integer rise. All sites cannot fire. On a periodic orbit each step is an equality. All rises are therefore of size one and isolated. The update swaps disjoint adjacent pairs $(b,b+1)$ into $(b+1,b)$.

The periodic heights have range at most one. Otherwise label the entries at the highest and lowest levels. Each maximum can only move left and each minimum can only move right. A maximum cannot pass a minimum, since such a swap would require their difference to be one. Fix one minimum and lift its position to the line. For each maximum take the lift initially to its right within one ring length. Its distance from that minimum stays positive, bounding its total left motion. Yet at every step there is a leftmost entry of some cyclic run of maxima. It must move left, since the preceding height is smaller. This contradiction proves the assertion.

Subtracting the minimum leaves a binary traffic rule $01\mapsto10$, with exactly $M$ ones. If $M=0$ the configuration is fixed. Otherwise list the numbers of holes in front of the successive ones in the direction of motion. In one step each nonempty gap sends a single hole to the next gap in a fixed cyclic order. Thus
$$
g'_i=(g_i-1)_++{\bf1}_{g_{i-1}>0}.
$$
The number of zeros never increases. On a periodic orbit of gaps (labels can return up to a cyclic permutation) every zero must therefore move forward one place, and no zero can encounter a gap of size at least two immediately ahead. A gap of size at least two persists at its location until such an encounter, which is inevitable if a zero exists. Hence either all gaps are positive or all are at most one. Respectively all ones move left or all holes move right. The rate and the period now follow. The least period is the least spatial period of the binary word, and it contains $N/T$ copies of a block. In particular $N/T$ divides $M$.

The case $M=N/2$ gives alternating heights and period two. Conversely $T=2$ forces $M=N/2$ by divisibility and exclusion of $M=0$. This identifies both short-period basins exactly without stepping through transients.

## 2. Counting all initial states in a residue

Write $A_N=[u^N]\,(1+u+u^2+u^3)^N$. For a Fourier index $0\le j<N$ let $q=N/\gcd(N,j)$ and $r=q/\gcd(q,2)$. The discrete Fourier sum of $e^{2\pi i j M/N}$ over initial states equals
$$
(-1)^{j(N-1)}[u^N](1-(-u)^q)^{N/q}(1-(-u^2)^r)^{N/r}.
$$
The sign comes from the subtraction of one in each initial height difference. The coefficient identity follows by factoring $1+x+x^2+x^3=(1+x)(1+x^2)$ and multiplying over the roots of unity of orders $q$ and $r$.

When $q\ge3$ the modulus is at most $2^{N/q+N/r}\le2^N$. For $q=2$ first combine factors as $(1-u^4)^{N/2}(1+u^2)^{N/2}$ to get the same bound. Also $A_N\ge3^N/(2N+1)$ since the middle coefficient of $(1+u+u^2)^N$ is maximal by symmetry and unimodality (convolution with three consecutive ones preserves this). Fourier inversion yields absolute error $\le 2^N/A_N$ for each residue probability. Summing gives the claimed error even for arbitrary sets of residues.

In particular the fixed basin count is $(A_N/N)(1+o(1))$, and likewise for the alternating basin along even sizes. Their ratios to the total count are polynomially small. The formula for $a$ gives the limit law by a Riemann sum.

## 3. Period consequences

In the cyclic group of order $N$ the order of residue $M$ is $N/\gcd(N,M)$. There are exactly $\varphi(d)$ elements of order $d$ for each divisor $d$. Section 1 now gives both claimed probability bounds, using $\varphi(N)/N=\prod_{p\mid N}(1-1/p)$. For any $\eta>0$, taking $K=N^{1-\eta}$ bounds the probability by $N^{-\eta}\tau(N)+\epsilon_N$. Here $\tau(N)=N^{o(1)}$ since for any $s>0$, $e+1\le p^{se}$ for primes $p\ge 2^{1/s}$ and the finitely many smaller primes cost bounded factors. This proves the logarithmic limit. Order alone cannot distinguish a repeated binary block from an aperiodic word of the same weight.

[check.py](check.py) enumerates all initial states for $N=3,\ldots,10$ and iterates the original rule. It compares the activity, divisibility, two exact short-basin counts and nontrivial Fourier bounds with the predictions. The [output](output.txt) gives the total number of states and the histogram of their eventual periods.
