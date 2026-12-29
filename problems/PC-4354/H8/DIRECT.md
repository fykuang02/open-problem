# Direct all-momentum audit and sharper worst-case gaps

[grid_direct.py](grid_direct.py) independently verifies the charge and longitudinal spin claims on the [pinned 32 × 32 NN-GPEPS file](https://github.com/ChenAo-Phys/NeuralHubbard/blob/f9f5918aa3d8dc020b1c73bb06a6fd82951e9cef/weights/tp0_L32_nngpeps_spins.npz). It reads this file as data, checks its SHA-256, decodes the bits and verifies 448 particles of each spin in each of the 8,192 records. It imports no other analysis script.

~~~sh
python -IBO grid_direct.py PATH_TO_NEURALHUBBARD
~~~

## Quantity certified

Let $N=8192$, $L=32$, $V=L^2$. Use integer momentum indices $q$ modulo 32 in units of $2\pi/L$. For configuration $i$, set

$$
 P_i(q)=\frac{1}{d V}\left|\sum_r f_i(r)\exp(2\pi i_{\rm im} q\cdot r/L)\right|^2 ,
$$

where $i_{\rm im}$ is the imaginary unit. For charge take $f=n-7/8$ and $d=1$. For longitudinal spin take $f=n_\uparrow-n_\downarrow$ and $d=4$. The latter factor accounts for $S^z=f/2$. The targets $Q$ are $(4,0)$ and $(14,16)$, respectively. Define

$$
 G=\min_{q\ne\pm Q}\ \min_{361\le h_i\le961}
 \frac{\sum_i h_i [P_i(Q)-P_i(q)]}{\sum_i h_i}.
$$

The weights are independent choices in this interval, with common rescaling immaterial. They include the full range $[0.76^2,1.24^2]$ after multiplying by 625. All 1,022 nonpartner momenta are checked separately. A lower bound for $G$ holds simultaneously for every admissible weight vector and every competitor. The optimizing weights can differ between spin and charge. The theorem concerns these finite records only.

## Enclosed direct transform

The two-dimensional phase depends on the single residue $q\cdot r$ modulo 32. Round both components at scale $S=2^{20}$. The script uses Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ with 14 terms per alternating series, bounding each remainder by its next term. On the first quadrant the cosine approximation is its Taylor polynomial through degree 21 with error at most $x^{22}/22!$ plus the argument error since cosine is 1-Lipschitz. The code checks the rounding interval lies strictly within a single cell of width $1/S$. Symmetries give all 32 phase entries.

For nonzero charge modes use the integer field $n-1$, which changes only the zero mode. Both physical zero modes vanish by the counts. For either integer field $\sum_r |f_i(r)|\le V$. The direct dot products with the phase table give real and imaginary integers $a,b$ at scale $S$ with errors bounded individually by $e=\lceil \sum_r |f_i(r)|/2\rceil$. Sum the component enclosures $[\max(0,|a|-e)^2,(|a|+e)^2]$ and the corresponding interval for $b$. Subtract competitor bounds from target bounds in opposite order. Divide by $J=2^{24}$ with outward integer rounding to obtain integers $l_i(q),u_i(q)$ that bracket the true power difference in units of $1/D$, where $D=dVS^2/J$.

All partial dot products are bounded in magnitude by $VS=2^{30}$, so signed 32-bit products and sums suffice. Squares use signed 64-bit integers. A power numerator and the absolute difference of any two power endpoints are at most $M=2(VS+V/2)^2$. The two remaining range checks are $M+J<2^{63}$ and $961N\lceil M/J\rceil<2^{63}$. The second bounds every partial sum, product and sum of products in the weighting calculation. Exact rational comparisons use Python integers.

## Optimizing the denominator

For a vector $v$ of integer lower or upper endpoints, sort it into $v_{(1)}\le\cdots\le v_{(N)}$. Its minimum normalized weighted mean is

$$
 F(v)=\min_{0\le k\le N}
 \frac{361\sum_i v_i+600\sum_{j=1}^k v_{(j)}}{361N+600k}.
$$

Indeed, let $m$ denote the actual minimum, attained by compactness. The minimum of $\sum_i h_i(v_i-m)$ is then zero. A minimizing choice for this linear expression uses weight 961 below $m$ and 361 above $m$, with ties arbitrary. Thus a sorted prefix suffices. The formula includes both uniform choices. This directly accounts for the dependence of the denominator on the weights.

The function $F$ is coordinatewise nondecreasing. Integer floor commutes with the finite minimum. Therefore $a=\min_q\lfloor F(l(q))\rfloor$ and $b=1+\min_q\lfloor F(u(q))\rfloor$ yield $a/D\le G<b/D$.

| Channel | $a$ | $b$ | $D$ | Strict lower bound |
|---|---:|---:|---:|---:|
| Charge | 21877624 | 21878993 | 67108864 | 0.32600 |
| Longitudinal spin | 4426500748 | 4426540465 | 268435456 | 16.49000 |

For comparison, directly replacing the denominator by $961N$ after proving a positive weighted numerator gives the weaker but still rigorous bounds $87256691688176/528315337146368$ and $14140071022694271/2113261348585472$. Both exceed the conservative fractions in the original H8 all-grid calculation. The independent check uses no floating-point comparison.
