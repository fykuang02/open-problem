# PC-90930 · Linear memory cost of band-limited Gaussian echoes under unrestricted controls

[Physics Commons PC-90930](https://openrsi.foundation/openrsi-physics/commons/p/PC-090930/) asks for a comparison uniform over all physical correlations and finite horizons. I obtain it on a family with an increasing delay and arbitrarily many resolvable time cells. Both complexities diverge even at fixed small error. No claim for general spectra is made.

Fix two eigenvalues of $S$ of difference $\delta>0$. Let $L=4096$, $H=mL$, $T=2H$ for positive integers $m$, and set
$$
 f(s)=\frac{\sin^2 s}{\pi s^2},\quad
 \alpha(s)=\frac{f(s)+[f(s-H)+f(s+H)]/2}{\delta^2 H}.
$$
Use the continuous value at zero. The Fourier transform is $(1-|\omega|/2)_+(1+\cos H\omega)/(\delta^2 H)$, so this is an admissible vacuum correlation under the two-sided spectral convention of the question. For $0<\varepsilon\le1/200$,
$$
 \chi_{\rm TTI}(\varepsilon)\ge c_d m,\qquad
 m/4\le N_{\rm PM}(2\varepsilon)
 \le C_\delta(m+\log(1/\varepsilon)).
$$
Consequently the desired inequality holds with $p=q=1$ in this regime. Constants absorb the fixed cell width. This is a family result in which the input spectrum varies with the horizon.

## A uniform two-block experiment

Repeat swaps of the two eigenstates, so their path difference is $\delta y(t)$, $y=\pm1$. Correct the final basis permutation. The absolute coherence factor of a centered Gaussian vacuum is
$$
 K=\exp[-\Gamma],\quad
 \Gamma=\tfrac12\delta^2\int_0^T\!\int_0^T y(t)y(s)\operatorname{Re}\alpha(t-s)\,ds\,dt.
$$
Indeed the two conditional linear oscillator evolutions are displacements times phases because field commutators are scalars. Their vacuum overlap has magnitude the exponential of minus half the squared displacement difference. The same argument applies after vacuum dilation of passive damped linear modes, or by contracting the two Gaussian time-ordered series. For this real target the commutator phase vanishes. Replacing ideal swaps by square pulses of width tending to zero gives these target values by dominated convergence in the control interaction picture. In that picture the toggled system operator is uniformly bounded. The absolutely convergent estimate below justifies the limit. Pulse sequences on each half can start and finish in the original frame, moving endpoint swaps slightly inward.

Take constant cell values $u,v\in[-1,1]^m$ in the two halves. Intermediate values are obtained by increasingly rapid duty cycling. For every fixed pair of bounded continuous kernels this gives the required double integrals by weak convergence of the bounded signs against continuous test functions, then finite sums of product approximations. All limiting tests below use arbitrarily accurate **finite** controls. In the TTI argument only signs are needed.

Write $z=(u,v)$. Then $\Gamma=z^TWz/(2m)$ with $W$ the cell integrals of the three translated kernels in the numerator divided by $L$. With $B$ having identity diagonal blocks and off-diagonal blocks $I/2$,
$$
 \|W-B\|_\infty<0.01,\qquad
 \left|\Gamma-\frac{\|u\|^2+\|v\|^2+u^Tv}{2m}\right|<0.01,\qquad
 0\le\Gamma\le2.
$$
For one untranslated kernel the same-cell mass is at least $1-2(3/2+\log L)/(\pi L)$, integrating $\min(1,s^{-2})/\pi$ against the triangular loss. All other cells have at most the missing mass in total. On the infinite grid the absolute row error is at most twice that loss. Translate by exactly $m$ cells before restricting to the finite interval and sum the three bounds. The final upper bound also follows from the absolute row sum of $W$ being at most two.

## Robust rank for the TTI class

Take a binary code of distance at least $m/4$ and cardinality at least $2^{m(1-h_2(1/4))}$ by greedy packing, where $h_2$ is binary entropy. Use codewords as row controls and their negatives as columns. For distinct rows $u,w$, column $-u$ gives a difference in exponents at least $1/4-0.02$, hence a real coherence difference greater than $0.03$.

For any finite collection of pulses approximating these experiments, use time steps dividing $H$. For each step the matrix of output coherence coefficients has complex rank at most $d^2\chi$, by cutting the contraction over the system operator and bond at $H$. This uses the model in the question and the time-discrete factorization of [Link, Tu and Strunz](https://arxiv.org/pdf/2307.01802). The input matrix unit has trace norm one, so each entry error is bounded by the diamond error. First fix finite pulse widths, then take a common sufficiently fine step for that finite collection under the stated pointwise limsup. Pass to a convergent subsequence of bounded matrices as widths and extra error go to zero. The rank bound is closed. No uniform Trotter convergence in the control norm is used.

The real parts now have rank at most $2d^2\chi$ and their rows are in a radius-two sup-norm ball with mutual distances at least $0.02$. Volume comparison in their real row space gives at most $201^{2d^2\chi}$ rows, which proves the first bound.

## Pseudomode lower and upper bounds

For $N$ passive modes the positive-lag correlation is $g^\dagger e^{At}g$ with $A=-ih-\Gamma_{\rm damp}^\dagger\Gamma_{\rm damp}/2$. This follows from the linear Heisenberg equation and vacuum stationarity. At the cut the exponential factors into future and past matrices, so the real cross-cell block has rank at most $2N$, including for Jordan blocks. If $2N<m/2$, intersect its right kernel with the unit cube. At a vertex at least $m-2N$ coordinates are saturated, since fewer active coordinates leave a line through that point. For this vector $v$, compare $(v,v)$ and $(-v,v)$. The mode model predicts identical magnitudes. The target exponents differ by at least $1/2-0.02$, hence the magnitudes differ by more than $4\varepsilon$. Use duty cycling only after fixing the competing model, for which its kernel is continuous. This proves the lower bound.

For the upper bound use positive quadrature on the spectral measure $J\,d\omega/(2\pi)$ supported in $[-2,2]$, of mass $a=\alpha(0)$. Matching degrees through $r-1$ takes at most $r$ nodes by convexity of the normalized moment vector in dimension $r-1$ (compact convex hull). Independent vacuum modes at those nodes with squared couplings equal to the weights give uniform kernel error
$$
 \eta\le2a(2T)^r/r!\le2a(2eT/r)^r
$$
by real-variable Taylor remainder. Arbitrarily small positive damping can be added with arbitrarily small additional error. Compare [Müller and Strunz](https://arxiv.org/pdf/2604.06466) for the general physical exponential correspondence.

For clarity a direct all-controls estimate suffices. Set $b(s)=|\alpha(s)|+\eta$ and $I=\int_{[0,T]^2} b(t-s)\,dt\,ds$. Expand the interaction-picture nested commutators on system and ancilla. At order $2k$ there are at most $2^{2k}$ words and $(2k)!/(2^k k!)$ Gaussian pairings, odd orders vanish. Bounding each toggled operator by one, summing pairings restores symmetry of the absolute integrand, so ordered integrals divide by $(2k)!$. For the difference mark one of the $k$ pairs and bound it by $\eta$. The total is bounded in diamond norm by $2T^2\eta e^{2I}$, uniformly up to $T$. The expansions follow also by Dyson iteration on vacuum vectors, whose $j$-field products have norm bounded by the square root of the $(2j-1)!!$ moment bound times the maximal field standard deviation to power $j$. The ordered factorial makes these series converge. Here $I\le4/\delta^2+T^2\eta$. Choosing $r\ge4eT$ and then large enough that $T^2\eta\le\varepsilon e^{-8/\delta^2-2}/2$ costs $O_\delta(T+\log(1/\varepsilon))$ nodes. This proves the stated comparison.

Run `python -B -I -X utf8 check.py` with SciPy and NumPy. The [outputs](check_output.txt) independently compare cell integrals to numerical quadrature and test finite row witnesses. The proof uses the analytic loss estimate.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
