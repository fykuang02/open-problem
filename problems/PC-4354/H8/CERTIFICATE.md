# What the integer calculation proves

The probability space in the numerical statements below consists of the **8,192 archived configurations in each file**, counted with multiplicity. We make no independence assumption for these inequalities. A separate issue is how well this finite measure represents any quantum state. No statistical error bar is needed to prove a statement about file contents, and none of these guarantees covers unsampled configurations.

The [exact angle check](PHASE.md), [direct triple count](DISTANCE.md) and [direct momentum calculation](DIRECT.md) use independent implementations. The last one strengthens the peak bounds below by optimizing the denominator as well as the numerator.

## Phase, amplitude and separation

Write $V=L^2$, $s_r=(n_{r\uparrow}-n_{r\downarrow})/2$, $\rho=7/8$, $K=(7\pi/8,\pi)$ and $Q=(\pi/4,0)$. Define on a single configuration

$$
 Z=V^{-1}\sum_r s_r e^{iK\cdot r},\qquad
 C=V^{-1}\sum_r(n_r-\rho)e^{2iK\cdot r}.
$$

Here $2K=-Q$ modulo reciprocal lattice vectors. The charge sign is important. Both $C$ and $Z^2$ acquire the same phase under translation. Spin inversion leaves both unchanged. The cubic invariant is a longitudinal version of a familiar [spin and charge stripe coupling](https://doi.org/10.1103/PhysRevB.57.1422). The measurements below use the joint distribution in a single occupation basis.

For any positive weights write $E$ for the corresponding normalized average. Set $u=\operatorname{Re}(\overline C Z^2)$, $v=|Z|^4$, $w=|C|^2$, and $B=Eu$. Provided $Ev,Ew>0$, a real coefficient $\alpha$ with zero intercept explains the following fraction of uncentered charge power at this one mode.

$$
 R_\alpha=1-\frac{E|C-\alpha Z^2|^2}{Ew}
 =\frac{2\alpha B-\alpha^2 Ev}{Ew},
 \qquad \sup_{\alpha\in\mathbb R}R_\alpha=R=\frac{B^2}{Ev\,Ew}.
$$

The optimum is $\alpha=B/Ev$. This is a within-file fit, with no claim of independent prediction. The simple choice $3/2$ was selected after inspection and is then held fixed across files and weight variations. A positive $u$ means a phase mismatch less than $\pi/2$. If also $2u^2>vw$, the mismatch is less than $\pi/4$. Modes of zero magnitude fail both strict tests. In a sinusoidal description a positive in-phase harmonic puts excess electron density near the antinodes of the staggered spin envelope. A statement about this harmonic alone does not locate every individual hole.

To remove coincident and nearby insertions, define $z_y=L^{-1}\sum_x s_{x,y}e^{iK\cdot(x,y)}$ and $c_y=L^{-1}\sum_x(n_{x,y}-\rho)e^{2iK\cdot(x,y)}$. Let $p=L/4$, $T=(p+1)(p+2)/2$. The separated statistic is the mean of

$$
 d=\frac{1}{LT}\sum_y
 \sum_{a=p}^{2p}\sum_{b=p}^{3p-a}
 \operatorname{Re}(\overline{c_y} z_{y+a} z_{y-b}),\qquad D=Ed.
$$

For fixed charge row, order the two distinct spin rows clockwise. The three successive gaps are $a,L-a-b,b$. Requiring all three to be at least $p$ is equivalent to the stated torus distance condition on every pair. It leaves $T$ possibilities. Interchanging the two spin rows doubles both sum and count. Every retained triple is separated by at least $L/4$ in the direction parallel to the stripes. The rotated test swaps the coordinates **before** applying the definition. A nonzero result on this subset excludes a purely contact contribution to that statistic. It does not imply a nonzero limit.

## Exact ring and signs

[Source manifest](chen.json) pins the input bytes. [source.py](source.py) unpacks big-endian bits in spin, $x$, $y$ order and checks both particle counts. For $\zeta=e^{i\pi/8}$, [harmonic.py](harmonic.py) multiplies in $\mathbb Z[t]/(t^8+1)$ and evaluates at $t=\zeta$. The row numerators are $2L z_y$ and $L\overline{c_y}$. The subtracted density drops out in each row because the charge wave sums to zero. Conjugation sends $t^j$ to $-t^{8-j}$ for $1\le j<8$. The exact denominators of $u,d,v,w$ are respectively

$$
 4L^6,\qquad 4L^4 T,\qquad 16L^8,\qquad L^4.
$$

Reduction cannot increase the coefficient 1-norm. For individual spin and charge sums the norms are bounded by $V$ and $2V$ respectively. Hence the four numerator norms are at most $2V^3,2L^4T,V^4,4V^2$. These bounds also cover partial sums in each convolution. Even the largest sum over the file fits within $2^{53}$ for these sizes. Signed 64-bit operations suffice up to this point.

We bracket $\sqrt{x}$ by taking the integer square root of $\lfloor 10^{56}x\rfloor$ and using one unit of width on scale $10^{28}$. Nested application gives outward bounds on $\sqrt{2\pm\sqrt 2}/2$ and $\sqrt 2/2$. Together with 0, 1 and sign changes these enclose every required cosine. [locking.py](locking.py) uses Python integers for these scaled endpoint products and rational arithmetic for aggregate ratios. The sign and angle counts are lower bounds, with any unclassified records omitted. In [exact.json](results/exact.json) each aggregate stores an eight-term numerator and a denominator including the file length. Interval endpoints and power lower bounds are divided by the recorded scale. Subset power coefficients use the full C2 denominator before division by total power.

For the main 32 square the sign counts are 8,189 positive and 3 negative. At least 8,153 meet the stricter angular test and carry more than 99.7944% of this charge-mode power. On the main 16 square the respective counts are 7,887 positive, 303 negative and 6,639 within the strict angular tolerance.

## All bounded changes of measure

For arbitrary real weights $361\le h_i\le961$ one has, for real $a_i$,

$$
 \min_h \sum_i h_i a_i = \sum_i\min(361 a_i,961 a_i).
$$

This follows by choosing each endpoint separately. It holds with an integral in place of the sum for any base law and bounded measurable reweighting. The interval comes from the amplitude factor $1-0.03e/\sqrt{1+(e/8)^2}$ in [issue 13477](https://github.com/OpenRSI-Foundation/physics-commons/issues/13477). Its square is in $[0.76^2,1.24^2]$, which gives the above range after scaling by 625. Our test includes adversarial choices unrelated to energy. Applying this range to the 32 square is a sensitivity test. The actual issue used a 16 square. Its pass A and B records differ from the snapshots tested here.

For $R_{3/2}>r>0$ apply the formula with $a_i=3u_i-9v_i/4-rw_i$. For $D-D_{\rm rot}>t$ with common weights in the two orientations use $d_i-d_{{\rm rot},i}-t$. A lower bound for each summand suffices because the minimum is monotone. [robust.py](robust.py) tests integer thresholds on scale $10^9$, taking lower endpoints for positive coefficients and upper endpoints for negative ones. The margins in [robust.csv](results/robust.csv) are unnormalized integers after clearing denominators. The worst-case claims use the two positive margin columns. The separate last column compares charge only with $(\pi,\pi)$. A failed sufficient test makes no converse claim.

| Archive | Guaranteed $R_{3/2}$ above | Guaranteed $10^6(D-D_{\rm rot})$ above |
|---|---:|---:|
| 16 NN-GPEPS, 4 | 0.451013042 | 208.386 |
| 16 NN-GPEPS, 3 | 0.477268813 | 229.522 |
| 16 NN-fPEPS | 0.590279471 | 356.682 |
| 32 NN-GPEPS, 3 | 0.842753682 | 386.129 |
| 32 NN-fPEPS | 0.875704916 | 544.659 |

## Every momentum

[allgrid.py](allgrid.py) uses the same endpoint test for each target-minus-competitor difference, with integer intervals for a separable discrete Fourier transform. The input is $n$ away from the zero mode or $2s$ for spin. It has 1-norm at most $V$. Set both zero modes exactly to zero using the counts. Compute every sine and cosine of multiples of $\pi/16$ by half-angle intervals and reflection. Check a unique rounded integer on scale $S=8192$. Each complex coefficient then has error less than $1/S$. Multiplying the two coordinate factors costs at most $2/S+1/S^2$ absolute error. Rounding the final real and imaginary sums to scale $S$ costs at most another half unit per component in integer units. Thus an enclosure for each component on that scale has radius

$$
 e=2V+2 > (2+1/S)V+1/2.
$$

For an approximate integer component $r$, use $[\max(0,|r|-e)^2,(|r|+e)^2]$. Add the two component bounds. The intensity denominator is $S^2 V$ for charge or $4S^2V$ for spin. Form each difference with the target lower and competitor upper endpoint. If its endpoint-minimized sum is positive, dividing by $961$ times the sample count and the intensity denominator gives a uniform lower bound on the normalized gap. Competing momenta include all directions except the target and its exact conjugate. The axes and central square tests are separate restrictions.

The first integer transform is bounded by $SV$ per component, and the second numerator including rounding is bounded by $2S^2V+S/2$. Each squared modulus upper numerator is at most $2(SV+2e)^2$. The program checks $32\cdot961\cdot2(SV+2e)^2<2^{63}$ before summing a block. **Totals across blocks require arbitrary precision.** The code uses Python integers, including for the spin margin below which exceeds the signed 64-bit range.

On the 32 NN-GPEPS file the guaranteed gaps against all 1,022 competitors are at least

$$
 \frac{83030019429960828}{540994905237880832}>0.15347
 \quad\text{and}\quad
 \frac{14439331112405460180}{2163979620951523328}>6.67258
$$

for charge and longitudinal spin respectively. These fractions are in [allgrid.csv](results/allgrid.csv) as weighted_margin divided by gap_den. The decimal column is for display. [audit.py](audit.py) compares the calculation with direct numerical FFTs and tests the residuals using trigonometric modes. [audit_mix.py](audit_mix.py) independently enumerates ordered row triples on the two main files. The exact claims rest on the integer inequalities.
